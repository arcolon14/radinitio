'''
Demographic models, and their parameters.
'''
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
    with pytest.raises(SystemExit, match=message):
        ri.simple_msp_island_model(**{'n_seq_indv' : 5, 'pop_eff_size' : 5000.0, **options})


@pytest.mark.parametrize('options', [
    dict(n_pops=1, pop_immigration_rate=0.0),
    dict(n_pops=2, pop_immigration_rate=1e-5),
    dict(n_pops=3, growth_rate=0.01),
])
def test_valid_island_model_parameters(options):
    model = ri.simple_msp_island_model(n_seq_indv=5, pop_eff_size=5000.0, **options)
    msprime.simulate(**model, length=1e4, recombination_rate=3e-8, random_seed=1)


def test_wrong_parameter_in_command(tmp_path):
    genome = tmp_path / 'genome.fa.gz'
    write_fasta(genome, {'chr1' : random_sequence(2000, seed=1)})
    with pytest.raises(SystemExit, match='never share an ancestor'):
        run_command(tmp_path / 'run', '--genome', genome, '--make-population', '--pop-mig-rate', 0)


def test_island_example_is_the_default_model():
    model = ri.simple_msp_island_model(n_seq_indv=10, pop_eff_size=5000.0, n_pops=2)
    default = msprime.Demography.from_old_style(
        model['population_configurations'], migration_matrix=model['migration_matrix'], ignore_sample_size=True)
    example = load_example('island')
    assert [ p.name for p in example.populations ] == ['pop0', 'pop1']
    assert [ p.initial_size for p in example.populations ] == [ p.initial_size for p in default.populations ]
    assert np.array_equal(example.migration_matrix, default.migration_matrix)
    assert example.num_events == 0


def test_example_files():
    names = sorted( path.name for path in EXAMPLES.iterdir() )
    assert names == ['bottleneck.yaml', 'founder.yaml', 'island.yaml', 'split.yaml', 'stepping_stone.yaml']


def test_island_example():
    within, (fst,) = diversity_and_fst(load_example('island'), ['pop0', 'pop1'])
    # Theory: diversity is 4 x total size x mutation rate
    assert within == pytest.approx([0.0028, 0.0028], rel=0.1)
    assert 0 < fst < 0.06


def test_split_example():
    within, (fst,) = diversity_and_fst(load_example('split'), ['pop0', 'pop1'])
    # Theory: mean time to the common ancestor, before and after the split
    size, ancestral, time = 5000, 10000, 2000
    p_older = np.exp(-time / (2 * size))
    time_within = 2 * size * (1 - p_older) + p_older * 2 * ancestral
    time_between = time + 2 * ancestral
    assert within == pytest.approx([2 * MUTATION_RATE * time_within] * 2, rel=0.1)
    assert fst == pytest.approx(1 - time_within / time_between, abs=0.04)


def test_bottleneck_example():
    (diversity,), _ = diversity_and_fst(load_example('bottleneck'), ['pop0'])
    constant = 4 * 10000 * MUTATION_RATE
    assert 0.2 * constant < diversity < 0.9 * constant


def test_stepping_stone_example():
    _, fst = diversity_and_fst(load_example('stepping_stone'), ['pop0', 'pop1', 'pop2', 'pop3'])
    # Isolation by distance
    assert 0 < fst[0] < fst[1] < fst[2]


def test_founder_example():
    demography = load_example('founder')
    # Years are converted to generations
    assert max( event.time for event in demography.events ) == 12000
    (main, founder), (fst,) = diversity_and_fst(demography, ['main', 'founder'])
    assert founder < main / 2
    assert fst > 0.3
