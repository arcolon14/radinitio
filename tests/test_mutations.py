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


@pytest.mark.parametrize('kappa', [0, -1, float('nan'), float('inf')])
def test_wrong_kappa(kappa):
    with pytest.raises(SystemExit, match='must be larger than 0'):
        ri.MutationModel(kappa=kappa)
