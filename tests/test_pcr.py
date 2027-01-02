'''
PCR duplicates and PCR errors.
'''
import numpy as np
import pytest
from scipy.stats import binom, poisson

import radinitio as ri

BASE = 2 ** 0.1


def clone_class(size):
    '''Class of amplified clones with the size closest to this one, and its size.'''
    sizes = { i : ri.get_clone_class_representative_value(i, BASE) for i in range(300) }
    return min(( (i, a) for i, a in sizes.items() if a is not None ), key=lambda x: abs(x[1] - size))


def sequenced_errors(distrib, clone_size, n_reads):
    '''Probabilities of 0, 1, 2, etc. reads with an error, among `n_reads` of an amplified clone.'''
    n_mut, probs = distrib
    return np.array([ np.sum(probs * binom.pmf(r, n_reads, n_mut / clone_size)) for r in range(n_reads + 1) ])


def test_error_free_molecules_in_small_clones():
    '''Compare with the probabilities calculated by hand.'''
    m = 0.1
    distribs = ri.get_error_free_distribs({1, 2, 3}, m)
    assert distribs[1] == pytest.approx([0, 1])
    # The copy has an error, or not
    assert distribs[2] == pytest.approx([0, m, 1-m])
    # The third is a copy of the one with an error or of the one without, or both have no errors
    assert distribs[3] == pytest.approx([0, m*(1 - (1-m)/2), m*(1-m)/2 + (1-m)*m, (1-m)**2])


@pytest.mark.parametrize('size, pol_error', [(100, 3e-5), (100, 1e-4), (6000, 1e-5), (6000, 1e-4)])
def test_errors_match_simulated_clones(size, pol_error):
    '''Compare with clones simulated one copy at a time. Those over 2,000 use an approximation.'''
    class_i, size = clone_class(size)
    n_clones = 10_000
    rng = np.random.default_rng(1)
    mut_prob = 1 - (1 - pol_error) ** 300
    n_ok = np.ones(n_clones)
    for n in range(1, size):
        n_ok += rng.random(n_clones) < n_ok / n * (1 - mut_prob)
    distrib = ri.get_ampl_error_distrib([1.0] * (class_i + 1), 300, BASE, pol_error)[class_i]
    result = sequenced_errors(distrib, size, 4)
    for r in range(5):
        simulated = binom.pmf(r, 4, 1 - n_ok / size)
        error = simulated.std() / np.sqrt(n_clones)
        assert abs(result[r] - simulated.mean()) < 5 * error + 1e-6


@pytest.mark.parametrize('pol_error, max_difference', [(4.4e-7, 1e-5), (1e-5, 2e-4), (1e-3, 2e-3)])
def test_groups_match_ungrouped_errors(pol_error, max_difference):
    '''Compare the full distribution with and without groups.'''
    distrib_size = 201
    grouped, full = ( ri.get_ampl_error_distrib([1.0] * distrib_size, 300, BASE, pol_error, n_groups)
                      for n_groups in (100, None) )
    for size in (20, 200, 2000, 20_000, 1_000_000):
        class_i, size = clone_class(size)
        assert len(grouped[class_i][0]) <= 101
        for (n_mut, probs) in (grouped[class_i], full[class_i]):
            assert probs.sum() == pytest.approx(1)
            # There is always one molecule without errors
            assert n_mut.min() >= 0 and n_mut[probs > 0].max() < size
        means = [ np.sum(n_mut * probs) for n_mut, probs in (grouped[class_i], full[class_i]) ]
        assert means[0] == pytest.approx(means[1])
        for n_reads in (1, 5, 30):
            a, b = ( sequenced_errors(d[class_i], size, n_reads) for d in (grouped, full) )
            assert np.abs(a - b).sum() / 2 < max_difference
            if pol_error == 4.4e-7:
                # Including rare results
                assert a == pytest.approx(b, rel=0.01, abs=1e-9)


def get_error_rate(pcr):
    '''Proportion of the reads of a library with a PCR error.'''
    n_reads, n_errors = np.array(pcr.seq_clone_errors_vals).T
    return np.sum(n_errors * pcr.seq_clone_errors_freq) / np.sum(n_reads * pcr.seq_clone_errors_freq)


def test_errors_increase_with_cycles():
    '''Clones could only have one mutation, so the errors became rarer in large clones (bug 11).'''
    rates = []
    for cycles in (4, 12, 20):
        pcr = ri.PCRDups('inheff', cycles, inheff_mean=0.7, inheff_sd=0.1, seed=1)
        rates.append(get_error_rate(pcr))
    assert rates == sorted(rates)
    assert rates[0] == pytest.approx(0.00025, rel=0.05)
    assert rates[-1] == pytest.approx(0.0015, rel=0.05)


def test_clone_and_error_probabilities():
    '''Compare with a direct calculation of the formula, one term at a time.'''
    sizes = [ ri.get_clone_class_representative_value(i, BASE) for i in range(45) ]
    p_a = [ None if a is None else 1.0 for a in sizes ]
    total = sum( p for p in p_a if p is not None )
    p_a = [ None if p is None else p / total for p in p_a ]
    errors = ri.get_ampl_error_distrib(p_a, 300, BASE, 1e-3)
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


@pytest.mark.parametrize('base', [BASE, 1.5, 3.0])
def test_size_classes(base):
    '''Every clone size is in a single class, and the size used for the class is one of them.'''
    sizes = []
    for i in range(10):
        clone_class = ri.get_sizes_in_clone_class(i, base)
        size = ri.get_clone_class_representative_value(i, base)
        assert (clone_class is None) == (size is None)
        if clone_class is not None:
            sizes += clone_class
            assert size in clone_class
    assert sizes == list(range(1, len(sizes) + 1))


def test_duplicates_from_clone_sizes():
    freqs, vals = ri.get_seq_pcr_error_lists([[0.0], [0.4, 0.1], [0.2, 0.05, 0.05]])
    assert vals == [(0, 0), (1, 0), (1, 1), (2, 0), (2, 1), (2, 2)]
    # The probabilities are adjusted to add up to 1
    assert freqs == pytest.approx([0, 0.5, 0.125, 0.25, 0.0625, 0.0625])
    distrib = ri.get_duplicate_only_distrib(freqs, vals)
    assert distrib == pytest.approx([0, 0.625, 0.375])
    # In 1000 clones there are 1375 reads, and 375 of them are duplicates
    assert ri.calculate_perc_duplicates(distrib) == pytest.approx(375 / 1375)


def test_without_pcr(tmp_path):
    pcr = ri.PCRDups()
    assert pcr.ampl_model is None and pcr.perc_duplicates == 0
    assert { pcr.determine_seq_clone_size_error() for _ in range(100) } == {(1, 0)}
    pcr.print_seq_clone_dist(str(tmp_path))
    assert (tmp_path / 'sequenced_clone_distrib.tsv').read_text() == 'clone_size\tn_errors\tclone_prob\n0\t0\t0\n1\t0\t1\n'


def test_sampled_clones():
    '''Same clones as with `np.random.choice()`.'''
    pcr = ri.PCRDups('lognormal', log_normal_sd=0.5, deco_ratio=2.0, pol_error=1e-4, seed=1)
    np.random.seed(5)
    clones = [ pcr.determine_seq_clone_size_error() for _ in range(1000) ]
    np.random.seed(5)
    n = len(pcr.seq_clone_errors_vals)
    assert clones == [ pcr.seq_clone_errors_vals[np.random.choice(n, p=pcr.seq_clone_errors_freq)] for _ in range(1000) ]
    assert len(set(clones)) > 5


@pytest.mark.parametrize('options, model', [
    (dict(), None),
    (dict(pcr_cycles=0), None),
    (dict(pcr_cycles=None), None),
    # Default model and parameters, which are the same as in the command line
    (dict(pcr_cycles=12), 'inheff:12:0.7:0.1'),
    (dict(pcr_main_model='inheff', pcr_cycles=12), 'inheff:12:0.7:0.1'),
    (dict(pcr_main_model='inheffbeta', pcr_cycles=12, inheff_mean=0.5), 'inheffbeta:12:0.5:0.1'),
    (dict(pcr_main_model='lognormal'), 'lognormal:0.2'),
    (dict(pcr_main_model='logskewnormal'), 'logskewnormal:0.2:-1'),
    (dict(pcr_main_model='LogNormal', log_normal_sd=0.2, inheff_mean=0.7), 'lognormal:0.2'),
    (dict(pcr_main_model='logskewnormal', log_normal_sd=0.2, log_normal_skew=-1), 'logskewnormal:0.2:-1'),
    (dict(pcr_main_model='inheff', pcr_cycles=12, inheff_mean=0.7, inheff_sd=0.1), 'inheff:12:0.7:0.1'),
])
def test_model_description(options, model):
    assert ri.check_input_pcrmodel_parameters(**options) == model


@pytest.mark.parametrize('options', [
    dict(pcr_main_model='other'),
    dict(pcr_main_model='lognormal', log_normal_sd=0.0),
    dict(pcr_main_model='logskewnormal', log_normal_skew=float('nan')),
    dict(pcr_main_model='inheff'),
    dict(pcr_main_model='inheff', pcr_cycles=51),
    dict(pcr_main_model='inheff', pcr_cycles=0),
    dict(pcr_cycles=-1),
    dict(pcr_cycles=2.5),
    dict(pcr_main_model='inheff', pcr_cycles=12, inheff_mean=1.0, inheff_sd=0.1),
    dict(deco_ratio=0.0),
    dict(pol_error=1.0),
])
def test_invalid_options(options):
    with pytest.raises(SystemExit, match='^Error: '):
        ri.PCRDups(**options)


def test_integers_are_valid():
    assert ri.PCRDups('lognormal', log_normal_sd=1, deco_ratio=1, pol_error=0).ampl_model == 'lognormal:1'


@pytest.mark.parametrize('options', [dict(pcr_main_model=model, pcr_cycles=cycles) for model, cycles in
                                     [(None, 6), ('inheff', 6), ('inheffbeta', 6), ('lognormal', 0), ('logskewnormal', 0)]])
def test_default_parameters(options):
    '''All the models work without their parameters.'''
    assert 0 < ri.PCRDups(**options, seed=1).perc_duplicates < 1


def test_models_that_decoratio_rejects():
    with pytest.raises(SystemExit, match='inheffbeta:6:0.5:0.9'):
        ri.PCRDups('inheffbeta', 6, inheff_mean=0.5, inheff_sd=0.9)
    with pytest.raises(SystemExit, match='needs the number of PCR cycles'):
        ri.PCRDups('inheff', inheff_mean=0.5, inheff_sd=0.1)


def test_errors_only_in_sequenced_bases():
    '''Bases lost to the barcodes do not count for the PCR errors.'''
    options = dict(pcr_cycles=8, deco_ratio=1.0, pol_error=1e-5, seed=1)
    def error_rate(**library_options):
        return get_error_rate(ri.PCRDups('inheff', inheff_mean=0.7, inheff_sd=0.1, library_opts=ri.LibraryOptions(**library_options), **options))
    without, with_barcodes = ( error_rate(barcode_len=a, barcode2_len=b) for a, b in ((0, 0), (30, 30)) )
    assert with_barcodes / without == pytest.approx(240 / 300, rel=0.02)
