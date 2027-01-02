'''
Mutation models.
'''
import msprime
import numpy as np
import pytest

import radinitio as ri

TRANSITIONS = {'A' : 'G', 'G' : 'A', 'C' : 'T', 'T' : 'C'}


# Probability of the transition, and of each of the two transversions
@pytest.mark.parametrize('model, transition, transversion', [
    ('equal', 1/3, 1/3),
    ('ts',    1/2, 1/4),
    ('tv',    1/5, 2/5)])
@pytest.mark.parametrize('ref_i, ref', list(enumerate('ACGT')))
def test_substitution_probabilities(model, transition, transversion, ref_i, ref):
    alleles, probabilities = ri.MutationModel(substitution_matrix=model, indel_prob=0.0).mutation_matrix[ref_i]
    observed = { a : p for a, p in zip(alleles, probabilities) if a in 'ACGT' }
    expected = { a : transition if a == TRANSITIONS[ref] else transversion for a in 'ACGT' if a != ref }
    assert observed == pytest.approx(expected)


@pytest.mark.parametrize('name, kappa', [('equal', 1), ('ts', 2), ('tv', 0.5)])
def test_kappa_of_named_models(name, kappa):
    named, custom = ri.MutationModel(substitution_matrix=name), ri.MutationModel(kappa=kappa)
    assert named.kappa == kappa
    assert named.mutation_matrix == custom.mutation_matrix


@pytest.mark.parametrize('kappa', [0.5, 1, 4, 10])
def test_kappa_matches_msprime(kappa):
    model = ri.MutationModel(kappa=kappa)
    assert model.sub_mat[0][2] == pytest.approx(kappa * model.sub_mat[0][1])
    assert model.substitution_model().transition_matrix == pytest.approx(msprime.HKY(kappa=kappa).transition_matrix)


def test_any_kappa_is_accepted():
    '''msprime.HKY() fails with some of these values.'''
    ts = msprime.sim_ancestry(2, sequence_length=10, random_seed=1)
    for kappa in np.geomspace(1e-3, 1e3, 500):
        msprime.sim_mutations(ts, rate=0, model=ri.MutationModel(kappa=kappa).substitution_model())


@pytest.mark.parametrize('options, message', [
    (dict(substitution_matrix='other'), 'Substitution model .* equal, ts, tv'),
    (dict(indel_prob=0.3), 'Probability of indels'),
    (dict(ins_del_ratio=-1), 'Insertion/deletion ratio'),
])
def test_wrong_options(options, message):
    with pytest.raises(SystemExit, match='^Error: ' + message):
        ri.MutationModel(**options)


@pytest.mark.parametrize('kappa', [0, -1, float('nan'), float('inf')])
def test_wrong_kappa(kappa):
    with pytest.raises(SystemExit, match='must be larger than 0'):
        ri.MutationModel(kappa=kappa)


def test_random_mutation(capsys):
    np.random.seed(1)
    model = ri.MutationModel()
    for ref in 'ACGT':
        mutations = [ model.random_mutation(ref) for _ in range(3000) ]
        assert set(mutations) == set('ACGT') - {ref}
        assert all( mutations.count(alt) == pytest.approx(1000, abs=130) for alt in set(mutations) )
    assert model.random_mutation('N') == 'N' and capsys.readouterr().err == ''
    assert model.random_mutation('R') == 'N' and 'Mutating a non' in capsys.readouterr().err


def test_mutate():
    '''Alleles of the variants from other sources.'''
    np.random.seed(1)
    model = ri.MutationModel(indel_prob=0.2, ins_del_ratio=3)
    alleles = [ model.mutate(1, 'ACGTACGT') for _ in range(5000) ]
    assert sum( len(alt) > 1 for _, alt in alleles ) / 5000 == pytest.approx(0.15, abs=0.025)
    assert sum( len(ref) > 1 for ref, _ in alleles ) / 5000 == pytest.approx(0.05, abs=0.015)
    assert { alt for ref, alt in alleles if len(ref) == len(alt) } == set('AGT')
    assert model.mutate(1, 'ANG') == ('N', 'N')
