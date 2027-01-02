'''
Demographic models, and their parameters.
'''
import gzip
import importlib.resources

import demes
import msprime
import numpy as np
import pytest

import radinitio as ri
from helpers import random_sequence, run_command, write_fasta

EXAMPLES = importlib.resources.files('radinitio') / 'demographies'
MUTATION_RATE = 7e-8


def load_example(name):
    return msprime.Demography.from_demes(demes.loads((EXAMPLES / f'{name}.yaml').read_text()))


def diversity_and_fst(demography, populations):
    '''Mean diversity in each population, and Fst of each one with the first, for many short sequences.'''
    values = []
    replicates = msprime.sim_ancestry({ name : 10 for name in populations }, demography=demography,
                                      sequence_length=1000, num_replicates=1500, random_seed=1)
    for ts in replicates:
        samples = [ ts.samples(demography[name].id) for name in populations ]
        within = ts.diversity(samples, mode='branch')
        between = [ ts.divergence([samples[0], other], mode='branch') for other in samples[1:] ]
        values.append([*within, *between])
    values = np.mean(values, axis=0) * MUTATION_RATE
    within, between = values[:len(populations)], values[len(populations):]
    return within, [ 1 - (within[0] + w) / 2 / b for w, b in zip(within[1:], between) ]


@pytest.mark.parametrize('options, message', [
    (dict(n_pops=2, pop_immigration_rate=0.0), 'never share an ancestor'),
    (dict(n_pops=2, pop_immigration_rate=-0.1), 'migration rate'),
    (dict(n_pops=2, pop_immigration_rate=1.1), 'migration rate'),
    (dict(n_pops=2, growth_rate=-0.001), 'growth rate'),
    (dict(n_pops=1, growth_rate=-0.001), 'growth rate'),
    (dict(n_pops=0), 'number of populations'),
    (dict(n_pops=2, n_seq_indv=0), 'number of individuals'),
    (dict(n_pops=2, pop_eff_size=0.0), 'population size'),
    (dict(n_pops=2, pop_eff_size=float('nan')), 'population size'),
    (dict(n_pops=2, mutation_rate=-1e-8), 'mutation rate'),
])
def test_wrong_island_model_parameters(options, message):
    '''Some of these used to run forever, without any message (bug 12).'''
    for island_model in (ri.island_model, ri.simple_msp_island_model):
        with pytest.raises(SystemExit, match=message):
            island_model(**{'n_seq_indv' : 5, 'pop_eff_size' : 5000.0, **options})


@pytest.mark.parametrize('options', [
    dict(n_pops=1, pop_immigration_rate=0.0),
    dict(n_pops=2, pop_immigration_rate=1e-5),
    dict(n_pops=3, growth_rate=0.01),
])
def test_valid_island_model_parameters(options):
    model = ri.island_model(n_seq_indv=5, pop_eff_size=5000.0, **options)
    ts = msprime.sim_ancestry(model.samples, demography=model.demography, sequence_length=1e4, random_seed=1)
    assert ts.num_individuals == 5 * options['n_pops']


def test_wrong_parameter_in_command(tmp_path):
    genome = tmp_path / 'genome.fa.gz'
    write_fasta(genome, {'chr1' : random_sequence(2000, seed=1)})
    with pytest.raises(SystemExit, match='never share an ancestor'):
        run_command(tmp_path / 'run', '--genome', genome, '--make-population', '--pop-mig-rate', 0)


def test_island_example_is_the_default_model():
    default = ri.island_model().demography
    example = load_example('island')
    assert [ p.name for p in example.populations ] == [ p.name for p in default.populations ] == ['pop1', 'pop2']
    assert [ p.initial_size for p in example.populations ] == [ p.initial_size for p in default.populations ]
    assert np.array_equal(example.migration_matrix, default.migration_matrix)
    assert example.num_events == 0


def test_example_files():
    names = sorted( path.name for path in EXAMPLES.iterdir() )
    assert names == ['bottleneck.yaml', 'founder.yaml', 'island.yaml', 'split.yaml', 'stepping_stone.yaml']


def test_island_example():
    within, (fst,) = diversity_and_fst(load_example('island'), ['pop1', 'pop2'])
    # Theory: diversity is 4 x total size x mutation rate
    assert within == pytest.approx([0.0028, 0.0028], rel=0.1)
    assert 0 < fst < 0.06


def test_split_example():
    within, (fst,) = diversity_and_fst(load_example('split'), ['pop1', 'pop2'])
    # Theory: mean time to the common ancestor, before and after the split
    size, ancestral, time = 5000, 10000, 2000
    p_older = np.exp(-time / (2 * size))
    time_within = 2 * size * (1 - p_older) + p_older * 2 * ancestral
    time_between = time + 2 * ancestral
    assert within == pytest.approx([2 * MUTATION_RATE * time_within] * 2, rel=0.1)
    assert fst == pytest.approx(1 - time_within / time_between, abs=0.04)


def test_bottleneck_example():
    (diversity,), _ = diversity_and_fst(load_example('bottleneck'), ['pop1'])
    constant = 4 * 10000 * MUTATION_RATE
    assert 0.2 * constant < diversity < 0.9 * constant


def test_stepping_stone_example():
    _, fst = diversity_and_fst(load_example('stepping_stone'), ['pop1', 'pop2', 'pop3', 'pop4'])
    # Isolation by distance
    assert 0 < fst[0] < fst[1] < fst[2]


def test_founder_example():
    demography = load_example('founder')
    # Years are converted to generations
    assert max( event.time for event in demography.events ) == 12000
    (main, founder), (fst,) = diversity_and_fst(demography, ['main', 'founder'])
    assert founder < main / 2
    assert fst > 0.3


def simulate_sites(population_opts, tmp_path, length=40_000, seed=1):
    '''Positions and alleles (sites x sequences) of the VCF of one chromosome.'''
    chromosome = ri.Chromosome('chr1', 'A' * length)
    chromosome.rec = 3e-8
    ri.sim_one_chromosome(population_opts, chromosome, tmp_path / 'chr1.vcf.gz', seed)
    with gzip.open(tmp_path / 'chr1.vcf.gz', 'rt') as vcf:
        records = [ line.rstrip('\n').split('\t') for line in vcf if not line.startswith('#') ]
    positions = [ int(record[1]) for record in records ]
    return positions, np.array([ [ int(a) for gt in record[9:] for a in gt.split('|') ] for record in records ])


def test_old_msprime_arguments():
    '''Scripts can still use the arguments of the old msprime.simulate() function.'''
    options = dict(n_seq_indv=5, pop_eff_size=2000, n_pops=3, mutation_rate=1e-7, pop_immigration_rate=0.002, growth_rate=0.001)
    new = ri.island_model(**options)
    old = ri.get_population_options(ri.simple_msp_island_model(**options))
    assert old.demography.is_equivalent(new.demography)
    assert old.samples == new.samples == {'pop1' : 5, 'pop2' : 5, 'pop3' : 5}
    assert old.mut_rate == new.mut_rate


def test_old_msprime_arguments_with_custom_model(tmp_path):
    '''Different sizes and samples, a population without samples, and a split.'''
    arguments = {
        'mutation_rate' : 1e-7,
        'population_configurations' : [
            msprime.PopulationConfiguration(sample_size=4, initial_size=1000),
            msprime.PopulationConfiguration(sample_size=6, initial_size=3000, metadata={'name' : 'north'}),
            msprime.PopulationConfiguration(initial_size=5000)],
        'demographic_events' : [
            msprime.MassMigration(time=100, source=0, dest=2),
            msprime.MassMigration(time=100, source=1, dest=2)],
        'random_seed' : 5}
    model = ri.get_population_options(arguments)
    assert model.samples == {'pop1' : 2, 'north' : 3}
    # The arguments given by the user do not change
    assert arguments['population_configurations'][0].metadata is None
    ri.write_popmap(tmp_path / 'popmap.tsv', arguments)
    assert (tmp_path / 'popmap.tsv').read_text() == 'ri_pop1_1\tpop1\nri_pop1_2\tpop1\nri_north_1\tnorth\nri_north_2\tnorth\nri_north_3\tnorth\n'
    # Its own seed replaces the one of the run
    first, second = ( simulate_sites(arguments, tmp_path, seed=seed) for seed in (1, 2) )
    assert first[0] == second[0]
    assert first[1].shape[1] == 10


def test_wrong_population_options():
    with pytest.raises(SystemExit, match='not supported by RADinitio: length, num_replicates'):
        ri.get_population_options({**ri.simple_msp_island_model(5, 5000, 2), 'length' : 1000, 'num_replicates' : 2})
    demography = ri.island_model().demography
    with pytest.raises(SystemExit, match='`pop6` is not in the demographic model'):
        ri.PopulationOptions(demography, {'pop6' : 3})
    with pytest.raises(SystemExit, match='No individuals'):
        ri.PopulationOptions(demography, {'pop1' : 0})


def test_popmap_with_many_populations(tmp_path):
    ri.write_popmap(tmp_path / 'popmap.tsv', ri.island_model(n_seq_indv=1, n_pops=11))
    lines = (tmp_path / 'popmap.tsv').read_text().splitlines()
    assert lines[0] == 'ri_pop01_1\tpop01' and lines[-1] == 'ri_pop11_1\tpop11'


def named_demography(*names):
    '''Populations connected by migration. Names with accents or underscores are valid in msprime.'''
    demography = msprime.Demography.island_model([1000] * len(names), 0.01)
    for population, name in zip(demography.populations, names):
        population.name = name
    return demography


def test_sample_names():
    '''The numbers start again in each population, and have the length of the largest one.'''
    options = ri.PopulationOptions(named_demography('main', 'north_sea', 'Lake2'), {'Lake2' : 10, 'main' : 2})
    names = options.get_sample_names()
    assert names[:3] == [('ri_main_01', 'main'), ('ri_main_02', 'main'), ('ri_Lake2_01', 'Lake2')]
    assert names[-1] == ('ri_Lake2_10', 'Lake2') and len(names) == 12
    assert ri.island_model(n_seq_indv=100).get_sample_names()[0][0] == 'ri_pop1_001'
    assert ri.island_model(n_seq_indv=9).get_sample_names()[0][0] == 'ri_pop1_1'


def test_samples_in_vcf(tmp_path):
    '''The columns of the VCF have the genotypes of the sample and population in their name.'''
    options = ri.PopulationOptions(named_demography('b', 'a'), {'a' : 2, 'b' : 3}, mutation_rate=1e-5)
    chromosome = ri.Chromosome('chr1', random_sequence(5000, seed=1))
    chromosome.rec = 3e-8
    ts = ri.sim_one_chromosome(options, chromosome, tmp_path / 'chr1.vcf.gz', seed=1)
    with gzip.open(tmp_path / 'chr1.vcf.gz', 'rt') as vcf:
        rows = [ line.rstrip('\n').split('\t')[9:] for line in vcf if not line.startswith('##') ]
    assert rows[0] == ['ri_b_1', 'ri_b_2', 'ri_b_3', 'ri_a_1', 'ri_a_2']
    genotypes = ts.genotype_matrix()
    assert len(genotypes) == len(rows) - 1 > 0
    for population, name in enumerate('ba'):
        nodes = ts.samples(population=population)
        columns = [ i for i, sample in enumerate(rows[0]) if sample.startswith(f'ri_{name}_') ]
        assert [ ''.join( row[i].replace('|', '') for i in columns ) for row in rows[1:] ] == [ ''.join( str(g) for g in site[nodes] ) for site in genotypes ]


@pytest.mark.parametrize('name', ['north_sea', 'a' * 21, 'bahía'])
def test_wrong_population_names(name):
    demography = named_demography('main', name)
    with pytest.raises(SystemExit, match=f'name of the population `{name}` is not valid'):
        ri.PopulationOptions(demography, {'main' : 1, name : 1})
    # It does not matter if it is not sampled
    assert ri.PopulationOptions(demography, {'main' : 1}).samples == {'main' : 1}


def test_population_names_that_differ_in_case():
    with pytest.raises(SystemExit, match='`Lake` and `lake` only differ in upper and lower case'):
        ri.PopulationOptions(named_demography('Lake', 'lake'), {'Lake' : 1, 'lake' : 1})


def test_name_of_the_model():
    assert 'Demographic model:       island\n' in str(ri.island_model())
    assert 'Demographic model:       founder\n' in str(ri.demography_model('founder'))


def test_simulated_sites(tmp_path):
    '''One variant per position, which differs between the samples, even with a very high mutation rate.'''
    positions, alleles = simulate_sites(ri.island_model(n_seq_indv=3, mutation_rate=1e-5), tmp_path, length=2000)
    assert len(positions) > 500
    assert positions == sorted(set(positions))
    assert min(positions) >= 1 and max(positions) <= 2000
    assert set(np.unique(alleles)) <= {0, 1, 2, 3}
    # All the sites have variation in the samples
    assert all( len(set(site)) > 1 for site in alleles )


def test_simulations_match_theory(tmp_path):
    '''Diversity from the VCF files, for the default model.'''
    model = ri.island_model(n_seq_indv=6)
    diversity = []
    for seed in range(200):
        _, alleles = simulate_sites(model, tmp_path, length=20_000, seed=seed)
        freq = (alleles[:, :12] > 0).mean(axis=1)
        diversity.append(np.sum(2 * freq * (1 - freq)) * 12 / 11 / 20_000)
    error = np.std(diversity) / np.sqrt(len(diversity))
    assert abs(np.mean(diversity) - 4 * 10_000 * MUTATION_RATE) < 4 * error
