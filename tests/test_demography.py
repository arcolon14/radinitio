'''
Custom demographic models: files, samples, and the check for models that never finish.
'''
import re

import msprime
import pytest

import radinitio as ri
from helpers import plant, random_sequence, read_outputs, run_command, write_fasta

SPLIT = '''
time_units: generations
demes:
  - name: old
    epochs: [{start_size: 1000, end_time: 500}]
  - name: a
    ancestors: [old]
    epochs: [{start_size: 1000}]
  - name: b
    ancestors: [old]
    epochs: [{start_size: 1000}]
'''


@pytest.fixture(scope='module')
def genome(tmp_path_factory):
    path = tmp_path_factory.mktemp('genome') / 'genome.fa.gz'
    seqs = {}
    for i, chrom in enumerate(['chr1', 'chr2']):
        seq = random_sequence(12000, seed=50+i, avoid=['GAATTC'])
        for position in (3000, 6000, 9000):
            seq = plant(seq, position, 'GAATTC')
        seqs[chrom] = seq
    write_fasta(path, seqs)
    return path


@pytest.fixture
def split_file(tmp_path):
    path = tmp_path / 'my_model.yaml'
    path.write_text(SPLIT)
    return path


def model(sizes, migration=(), events=(), growth=None):
    '''Populations a, b, c, etc. Migration is a list of (from, to, rate), going back in time.'''
    demography = msprime.Demography()
    for name, size in zip('abcdef', sizes):
        demography.add_population(name=name, initial_size=size, growth_rate=(growth or {}).get(name, 0))
    for source, dest, rate in migration:
        demography.set_migration_rate(source, dest, rate)
    for function, options in events:
        getattr(demography, function)(**options)
    demography.sort_events()
    return demography


SPLIT_EVENT = ('add_population_split', dict(time=100, derived=['a', 'b'], ancestral='c'))
VALID = {
    'one population' : (model([100]), 'a'),
    'growth' : (model([100], growth={'a' : 0.01}), 'a'),
    'one-way migration' : (model([100, 100], [('a', 'b', 0.01)]), 'ab'),
    'migration through another population' : (model([100] * 3, [('a', 'c', 0.01), ('b', 'c', 0.01)]), 'ab'),
    'split' : (model([100] * 3, events=[SPLIT_EVENT]), 'ab'),
    'admixture' : (model([100] * 4, events=[
        ('add_admixture', dict(time=50, derived='c', ancestral=['a', 'b'], proportions=[0.5, 0.5])),
        ('add_population_split', dict(time=100, derived=['a', 'b'], ancestral='d'))]), 'abc'),
    'mass migration' : (model([100, 100], events=[('add_mass_migration', dict(time=50, source='a', dest='b', proportion=1))]), 'ab'),
    'past migration' : (model([100, 100], events=[('add_symmetric_migration_rate_change', dict(time=50, populations=['a', 'b'], rate=0.01))]), 'ab'),
    'isolated population without samples' : (model([100, 100]), 'a'),
    'decline after a constant size' : (model([100], growth={'a' : -0.001}, events=[
        ('add_population_parameters_change', dict(time=50, population='a', initial_size=200, growth_rate=0))]), 'a'),
}
NEVER_FINISH = {
    'no migration' : (model([100, 100]), 'ab', 'always separated: a / b'),
    'migration stops in the past' : (model([100, 100], [('a', 'b', 0.01), ('b', 'a', 0.01)], [
        ('add_symmetric_migration_rate_change', dict(time=50, populations=['a', 'b'], rate=0))]), 'ab', 'always separated'),
    'two separate groups' : (model([100] * 4, [('a', 'b', 0.01), ('b', 'a', 0.01), ('c', 'd', 0.01), ('d', 'c', 0.01)]), 'ac', 'a, b / c, d'),
    'migration to two populations' : (model([100] * 3, [('a', 'b', 0.01), ('a', 'c', 0.01)]), 'a', 'always separated: b / c'),
    'incomplete split' : (model([100] * 4, events=[SPLIT_EVENT]), 'abd', 'always separated: c / d'),
    'partial mass migration' : (model([100, 100], events=[
        ('add_mass_migration', dict(time=50, source='a', dest='b', proportion=0.5))]), 'ab', 'always separated'),
    'decline' : (model([100], growth={'a' : -0.01}), 'a', 'larger the further back'),
}


@pytest.mark.parametrize('name', VALID)
def test_valid_models(name):
    demography, samples = VALID[name]
    options = ri.PopulationOptions(demography, { pop : 3 for pop in samples })
    # They do finish
    ts = msprime.sim_ancestry(options.samples, demography=demography, sequence_length=100, random_seed=1)
    assert ts.first().num_roots == 1


@pytest.mark.parametrize('name', NEVER_FINISH)
def test_models_that_never_finish(name):
    demography, samples, message = NEVER_FINISH[name]
    with pytest.raises(SystemExit, match=re.escape(message)):
        ri.PopulationOptions(demography, { pop : 3 for pop in samples })


def test_examples_are_valid():
    for name in ri.get_example_demographies():
        options = ri.demography_model(name, n_seq_indv=4)
        assert set(options.samples.values()) == {4}
        assert 'ancestral' not in options.samples


def test_custom_file_and_samples(split_file):
    assert ri.demography_model(str(split_file)).samples == {'a' : 10, 'b' : 10}
    assert ri.demography_model(str(split_file), samples={'b' : 2}).samples == {'b' : 2}
    # Samples follow the order of the model
    assert list(ri.demography_model(str(split_file), samples={'b' : 2, 'a' : 1}).samples) == ['a', 'b']


def test_wrong_files_and_samples(split_file, tmp_path):
    with pytest.raises(SystemExit, match='not found. It must be the path .* founder, island'):
        ri.demography_model('no_such_model')
    with pytest.raises(SystemExit, match='`old` does not exist in the present'):
        ri.demography_model(str(split_file), samples={'old' : 2})
    with pytest.raises(SystemExit, match='`c` is not in the demographic model'):
        ri.demography_model(str(split_file), samples={'c' : 2})
    for text in ('', 'not a model', '{ [', SPLIT.replace('start_size', 'size'), SPLIT.replace('[old]', '[other]')):
        split_file.write_text(text)
        with pytest.raises(SystemExit, match='is not a valid demes file'):
            ri.demography_model(str(split_file))


def test_parse_samples():
    assert ri.parse_samples('main=10,founder=5') == {'main' : 10, 'founder' : 5}
    assert ri.parse_samples(' main = 10 , founder = 5 ') == {'main' : 10, 'founder' : 5}
    for text in ('', 'main', 'main=', '=5', 'main=0', 'main=-1', 'main=1.5', 'main=5,', 'main=5;founder=5'):
        with pytest.raises(SystemExit, match='not a valid number of samples'):
            ri.parse_samples(text)
    with pytest.raises(SystemExit, match='more than once'):
        ri.parse_samples('main=5,main=6')


def test_command_with_custom_file(genome, split_file, tmp_path):
    run = run_command(tmp_path / 'run', '--genome', genome, '--enz', 'EcoRI', '--coverage', 2, '--seed', 1,
                      '--demography', split_file, '--samples', 'b=1,a=2')
    outputs = read_outputs(run)
    assert outputs['popmap.tsv'] == 'ri_a_1\ta\nri_a_2\ta\nri_b_1\tb\n'
    # The file is saved with the results, without changes
    assert outputs['demography.yaml'] == SPLIT
    assert 'Fst between the simulated populations:\n    a - b: ' in outputs['radinitio.log']
    assert len([ name for name in outputs if name.startswith('rad_reads/') ]) == 6


def test_island_model_in_command(genome, tmp_path):
    '''The default, the example, and the file saved by a run are the same model.'''
    options = ['--genome', genome, '--make-population', '--seed', 1, '--n-seq-indv', 2]
    default = run_command(tmp_path / 'default', *options)
    results = read_outputs(default)
    saved = tmp_path / 'default' / 'demography.yaml'
    copies = tmp_path / 'copies'
    copies.mkdir()
    assert len(ri.copy_example_demographies(copies)) == 5
    for i, name in enumerate(['island', saved, copies / 'island.yaml']):
        other = read_outputs(run_command(tmp_path / f'run_{i}', *options, '--demography', name))
        assert other['ref_loci_vars/ri_master.vcf.gz'] == results['ref_loci_vars/ri_master.vcf.gz']
        assert other['popmap.tsv'] == results['popmap.tsv']


def test_samples_in_island_model(genome, tmp_path):
    run = run_command(tmp_path / 'run', '--genome', genome, '--make-population', '--n-pops', 3, '--samples', 'pop1=1,pop3=2')
    assert (run / 'popmap.tsv').read_text() == 'ri_pop1_1\tpop1\nri_pop3_1\tpop3\nri_pop3_2\tpop3\n'


@pytest.mark.parametrize('options, message', [
    (['--demography', 'split', '--n-pops', 2], '--n-pops only applies to the island model'),
    (['--demography', 'split', '--pop-mig-rate', 0.001], '--pop-mig-rate only applies'),
    (['--samples', 'pop1=2', '--n-seq-indv', 2], 'cannot be used together'),
    (['--mut-kappa', 4, '--mut-subs-model', 'equal'], 'cannot be used together'),
    (['--mut-kappa', 0], 'must be larger than 0'),
])
def test_incompatible_options(genome, tmp_path, options, message):
    with pytest.raises(SystemExit, match=message):
        run_command(tmp_path / 'run', '--genome', genome, *options)


def test_copy_demographies(tmp_path):
    '''It does not need the other options, and does not replace existing files.'''
    with pytest.raises(SystemExit) as finished:
        run_command(tmp_path / 'run', '--copy-demographies', tmp_path)
    assert not finished.value.code
    (tmp_path / 'island.yaml').write_text('modified')
    with pytest.raises(SystemExit, match='already exist'):
        ri.copy_example_demographies(tmp_path)
    assert (tmp_path / 'island.yaml').read_text() == 'modified'


def test_model_without_demes_equivalent(tmp_path, capsys):
    ri.save_demography(ri.island_model(growth_rate=0.001), tmp_path / 'demography.yaml')
    assert 'cannot be saved' in capsys.readouterr().out
    assert not (tmp_path / 'demography.yaml').exists()


def test_reported_diversity():
    '''Two chromosomes give the same result as a direct calculation over both.'''
    options = ri.island_model(n_seq_indv=5, pop_immigration_rate=1e-4)
    diversity = ri.PopulationDiversity(options)
    trees = [ msprime.sim_mutations(msprime.sim_ancestry(options.samples, demography=options.demography,
              sequence_length=length, random_seed=length), rate=1e-6, random_seed=1) for length in (1000, 3000) ]
    for ts in trees:
        diversity.add(ts)
    samples = [ [ ts.samples(population=i) for i in (0, 1) ] for ts in trees ]
    within = [ (ts.diversity(s) * ts.sequence_length) for ts, s in zip(trees, samples) ]
    between = sum( ts.divergence(s) * ts.sequence_length for ts, s in zip(trees, samples) )
    assert list(diversity.diversity().values()) == pytest.approx(sum(within) / 4000)
    assert diversity.fst()[('pop1', 'pop2')] == pytest.approx(1 - sum(within).mean() / between)
