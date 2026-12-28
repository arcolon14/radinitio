'''
PCR duplicates and PCR errors.
'''
import numpy as np
import pytest
from scipy.stats import binom, poisson

import radinitio as ri

BASE = 2 ** 0.1


@pytest.mark.parametrize('n', [2, 3, 10, 1000, 10**9])
def test_mutated_molecules_match_exact_distribution(n):
    '''With one mutation in a clone of n molecules, m have it with probability n / ((n-1) m (m+1)).'''
    np.random.seed(1)
    n_iter = 100_000
    n_mut = ri.mutated_node_freq(n, n_iter)
    assert len(n_mut) == n_iter
    assert n_mut.min() >= 1 and n_mut.max() < n
    for m in {1, 2, 5, 50, n // 2}:
        if 1 <= m < n:
            expected = n / (n-1) * (1 - 1 / (m+1))      # P(M <= m)
            error = np.sqrt(expected * (1 - expected) / n_iter)
            assert abs(np.mean(n_mut <= m) - expected) <= 5 * error + 1e-12


def test_clone_and_error_probabilities():
    '''Compare with a direct calculation of the formula, one term at a time.'''
    sizes = [ ri.get_clone_class_representative_value(i, BASE) for i in range(45) ]
    p_a = [ None if a is None else 1.0 for a in sizes ]
    total = sum( p for p in p_a if p is not None )
    p_a = [ None if p is None else p / total for p in p_a ]
    np.random.seed(1)
    errors = ri.adjust_dist_of_ampl_errors(p_a, 150, BASE, 50, 1e-3)
    ratio = 0.5
    result = ri.generate_pcr_dups_error_log_distrib(p_a, ratio, BASE, errors)
    mean = sum( a * p for a, p in zip(sizes, p_a) if a is not None )
    p_0 = sum( p * poisson.pmf(0, ratio * a / mean) for a, p in zip(sizes, p_a) if a is not None )
    assert result[0] == [0.0]
    assert len(result) > 4
    for s in range(1, 5):
        assert len(result[s]) == s + 1
        for r in range(s + 1):
            expected = 0.0
            for a, p, clone_errors in zip(sizes, p_a, errors):
                if a is None:
                    continue
                for n_mut, p_mut in zip(*clone_errors):
                    expected += p * poisson.pmf(s, ratio * a / mean) * p_mut * binom.pmf(r, s, n_mut / a)
            assert result[s][r] == pytest.approx(expected / (1 - p_0), rel=1e-9, abs=1e-15)


@pytest.mark.parametrize('options', [
    dict(pcr_main_model='lognormal', log_normal_sd=0.2),
    dict(pcr_main_model='logskewnormal', log_normal_sd=0.2, log_normal_skew=-1),
    dict(pcr_main_model='inheff', pcr_cycles=12, inheff_mean=0.7, inheff_sd=0.1),
    dict(pcr_main_model='inheffbeta', pcr_cycles=12, inheff_mean=0.7, inheff_sd=0.1),
], ids=lambda options: options['pcr_main_model'])
def test_models_with_large_clones(options):
    '''These clones have up to a billion molecules, which used to be simulated one at a time (bug 9).'''
    low, high = ( ri.PCRDups(**options, deco_ratio=ratio, seed=1) for ratio in (0.1, 2.0) )
    for pcr in (low, high):
        assert sum(pcr.seq_clone_errors_freq) == pytest.approx(1)
        assert min(pcr.seq_clone_errors_freq) >= 0
        clone_size, n_errors = pcr.determine_seq_clone_size_error()
        assert 0 <= n_errors <= clone_size and clone_size >= 1
    # Without any noise in the amplification, the rate is 1 - (1 - exp(-ratio)) / ratio
    assert 0.048 < low.perc_duplicates < high.perc_duplicates < 1


def test_no_errors_without_polymerase_errors():
    pcr = ri.PCRDups('lognormal', log_normal_sd=0.2, deco_ratio=1.0, pol_error=0.0, seed=1)
    assert all( p == 0 for p, (_, n_errors) in zip(pcr.seq_clone_errors_freq, pcr.seq_clone_errors_vals) if n_errors )


@pytest.mark.parametrize('ratio', [10.0, 25.0, 50.0])
def test_duplicate_rate_with_high_ratio(ratio):
    '''With a high ratio, nearly all templates are sequenced, so there is one kept read in every `ratio` (bug 10).'''
    pcr = ri.PCRDups('lognormal', log_normal_sd=0.2, deco_ratio=ratio, seed=1)
    assert pcr.perc_duplicates == pytest.approx(1 - 1 / ratio, abs=1e-3)


def test_ratio_too_high():
    '''Stop if the clones are larger than the maximum size, instead of reporting a wrong rate.'''
    with pytest.raises(SystemExit, match='too high for this PCR model'):
        ri.PCRDups('lognormal', log_normal_sd=0.2, deco_ratio=1000.0, seed=1)
