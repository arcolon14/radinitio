'''
Library options.
'''
import pickle

import numpy as np
import pytest

import radinitio as ri


def test_insert_sizes():
    # The range is the mean -/+ two standard deviations
    options = ri.LibraryOptions(insert_mu=400, insert_sigma=50)
    assert (options.ins_mu, options.ins_sig, options.ins_min, options.ins_max) == (400, 50, 300, 500)
    # The range replaces the mean and standard deviation
    options = ri.LibraryOptions(insert_mu=400, insert_sigma=50, insert_min=200, insert_max=500)
    assert (options.ins_mu, options.ins_sig, options.ins_min, options.ins_max) == (350, 75, 200, 500)


def test_insert_size_distribution():
    np.random.seed(1)
    options = ri.LibraryOptions(insert_mu=400, insert_sigma=50)
    sizes = [ options.ins_len() for _ in range(10_000) ]
    assert all( type(size) is int for size in sizes )
    # Decimals are removed, so the mean is 0.5 smaller
    assert np.mean(sizes) == pytest.approx(399.5, abs=2.5)
    assert np.std(sizes) == pytest.approx(50, abs=2)


def test_error_probabilities():
    '''They increase linearly from the 5' to the 3' end.'''
    scale, probabilities = ri.LibraryOptions(read_len=100, ierr=0.001, ferr=0.01).err_probs
    assert probabilities / scale == pytest.approx(np.linspace(0.001, 0.01, 100), abs=2e-6)


@pytest.mark.parametrize('options, message', [
    (dict(library_type='other'),                  'Library type'),
    (dict(coverage=0),                            'Coverage'),
    (dict(read_len=1, barcode_len=0),             'Read length'),
    (dict(insert_sigma=0),                        'standard deviation .* greater than 0'),
    (dict(insert_min=400, insert_max=300),        'smaller than the maximum'),
    (dict(library_type='ddRAD', insert_mu=200),   'Minimum insert size .126. must be greater than read length'),
    (dict(insert_mu=950),                         'Maximum insert size'),
    (dict(insert_mu=1000),                        'Insert size mean .* smaller than base locus'),
    (dict(insert_mu=150),                         'Insert size mean .* greater than read length'),
    (dict(insert_min=200),                        'must be used together'),
    (dict(insert_max=500),                        'must be used together'),
    (dict(insert_min=100, insert_max=500),        'Minimum insert size'),
    (dict(insert_min=200, insert_max=1000),       'Maximum insert size'),
    (dict(max_n_prop=1),                          'proportion of Ns'),
    (dict(min_distance=999),                      'distance between loci'),
    (dict(barcode_len=150),                       'Barcode 1'),
    (dict(barcode2_len=150),                      'Barcode 2 length .150.'),
    (dict(barcode_len=-1),                        'Barcode 1'),
    (dict(ferr=1.0),                              "at the 3' end"),
    (dict(ierr=0.02),                             "cannot be smaller than at the 5' end"),
    (dict(output_format='bam'),                   'fasta or fastq'),
])
def test_wrong_options(options, message):
    with pytest.raises(SystemExit, match='^Error: .*' + message):
        ri.LibraryOptions(**options)


def test_insert_sizes_close_to_the_read_length():
    '''In sdRAD, the inserts are only longer than the reads. The range from the mean and stdev does not matter.'''
    library_opts = ri.LibraryOptions(insert_mu=200, read_len=150)
    sizes = [ ri.sample_a_template([('t0p:one:a1 cig=1000M', 'A' * 1000)], library_opts)[1] for _ in range(500) ]
    assert min(sizes) >= 150 and max(sizes) > 200
    # With a range, the default mean does not matter
    assert ri.LibraryOptions(read_len=400, insert_min=450, insert_max=700).ins_mu == 575


def test_log():
    single, double = str(ri.LibraryOptions(renz_1='EcoRI')), str(ri.LibraryOptions('ddRAD', 'EcoRI', 'MseI'))
    assert 'restriction enzyme:      EcoRI (G/AATTC)' in single and 'std dev:     37 bp' in single and 'MspI' not in single
    assert 'restriction enzyme 2:    MseI (T/TAA)' in double and 'insert size max:         424 bp' in double
    # The other lines are the same
    assert single.splitlines()[5:] == double.splitlines()[7:]


def test_options_can_be_sent_to_other_processes():
    '''Needed for multiprocessing.'''
    library_opts, mutation_opts = pickle.loads(pickle.dumps((ri.LibraryOptions(), ri.MutationModel(kappa=4))))
    assert library_opts.ins_len() > 0
    assert mutation_opts.kappa == 4 and mutation_opts.indel_s() >= 0
