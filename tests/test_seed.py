'''
Simulations with a seed can be repeated.
'''
import pytest

import radinitio as ri
from helpers import plant, random_sequence, read_master_vcf, read_outputs, run_command, write_fasta

OPTIONS = ['--enz', 'EcoRI', '--n-seq-indv', 2, '--coverage', 2]
PCR = ['--pcr-model', 'inheff', '--pcr-cycles', 5]


@pytest.fixture(scope='module')
def genome(tmp_path_factory):
    path = tmp_path_factory.mktemp('genome') / 'genome.fa.gz'
    seqs = {}
    for i, chrom in enumerate(['chr1', 'chr2']):
        seq = random_sequence(12000, seed=20+i, avoid=['GAATTC'])
        for position in (3000, 6000, 9000):
            seq = plant(seq, position, 'GAATTC')
        seqs[chrom] = seq
    write_fasta(path, seqs)
    return path


@pytest.fixture(scope='module')
def seed_1(genome, tmp_path_factory):
    return run_command(tmp_path_factory.mktemp('seed') / 'run', '--genome', genome, '--seed', 1, *OPTIONS, *PCR)


def test_same_seed_gives_same_output(genome, seed_1, tmp_path):
    repeat = run_command(tmp_path / 'run', '--genome', genome, '--seed', 1, *OPTIONS, *PCR)
    assert read_outputs(repeat) == read_outputs(seed_1)


def test_different_seeds_give_different_output(genome, seed_1, tmp_path):
    other = read_outputs(run_command(tmp_path / 'run', '--genome', genome, '--seed', 2, *OPTIONS, *PCR))
    for name, contents in read_outputs(seed_1).items():
        if name.startswith(('msprime_variants/', 'rad_reads/')) or name.endswith(('ri_master.vcf.gz', 'sequenced_clone_distrib.tsv')):
            assert contents != other[name], name


def test_seed_in_log_repeats_the_run(genome, tmp_path):
    '''Without `--seed`, the seed is chosen at random and written to the log.'''
    first = run_command(tmp_path / 'first', '--genome', genome, *OPTIONS)
    lines = [ line for line in open(first / 'radinitio.log') if line.startswith('Random seed: ') ]
    assert len(lines) == 1
    repeat = run_command(tmp_path / 'repeat', '--genome', genome, '--seed', lines[0].split()[-1], *OPTIONS)
    assert read_outputs(repeat) == read_outputs(first)


def test_separate_stages_match_full_run(genome, seed_1, tmp_path):
    '''`--make-population` followed by `--make-library-seq` is the same as a single run.'''
    population = run_command(tmp_path / 'population', '--make-population', '--genome', genome, '--seed', 1, *OPTIONS)
    library = run_command(tmp_path / 'library', '--make-library-seq', '--make-pop-sim-dir', population,
                          '--genome', genome, '--seed', 1, *OPTIONS, *PCR)
    stages = {**read_outputs(population), **read_outputs(library)}
    full = read_outputs(seed_1)
    assert set(stages) == set(full)
    for name in set(full) - {'radinitio.log'}:
        assert stages[name] == full[name], name


def test_chromosomes_are_independent(genome, seed_1, tmp_path):
    '''The variants of a chromosome do not depend on the other chromosomes.'''
    (tmp_path / 'chroms.txt').write_text('chr2\n')
    single = run_command(tmp_path / 'run', '--make-population', '--genome', genome, '--seed', 1,
                         '--chromosomes', tmp_path / 'chroms.txt', *OPTIONS)
    vcf = 'ref_loci_vars/ri_master.vcf.gz'
    variants = read_master_vcf(single / vcf)
    assert list(variants) == ['chr2']
    assert variants['chr2'] == read_master_vcf(seed_1 / vcf)['chr2']


def test_derived_seeds():
    # Changing these values changes the results of all seeds
    assert ri.derive_seed(1, 'msprime', 'chr1', n_bits=32) == 1008950918
    assert ri.derive_seed(1, 'sequence_library', 'msp_0') == 195631945151976440751453350226669838134
    tasks = [ (seed, stage, task) for seed in (0, 1, 12) for stage in ('msprime', 'merge_vcf') for task in ('chr1', 'chr12', '') ]
    assert len({ ri.derive_seed(*task) for task in tasks }) == len(tasks)
    assert all( 0 < ri.derive_seed(*task, n_bits=32) < 2**32 for task in tasks )


@pytest.mark.parametrize('seed', ['-1', '1.5', 'abc'])
def test_invalid_seed(genome, tmp_path, seed, capsys):
    with pytest.raises(SystemExit) as error:
        run_command(tmp_path / 'run', '--genome', genome, '--seed', seed)
    assert error.value.code == 2
    assert 'is not an integer of 0 or larger' in capsys.readouterr().err
