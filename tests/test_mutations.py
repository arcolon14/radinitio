'''
Mutation models.
'''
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
