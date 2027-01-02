'''
Finding RAD loci in the genome.
'''
import gzip
import random

import pytest

import radinitio as ri
from helpers import plant, random_sequence


@pytest.mark.parametrize('insert_len, kept', [(299, False), (300, True), (400, True), (401, False)])
@pytest.mark.parametrize('enzyme, cutsite, remainder_len', [('MspI', 'CCGG', 3), ('AluI', 'AGCT', 2), ('NlaIII', 'CATG', 4)])
def test_double_digest_insert_range(enzyme, cutsite, remainder_len, insert_len, kept):
    '''The insert includes the remainder of the second cutsite. The limits of the range are included.'''
    library_opts = ri.LibraryOptions(library_type='ddRAD', renz_2=enzyme, insert_min=300, insert_max=400)
    position = insert_len - remainder_len
    seq = plant('A' * 1000, position, cutsite)
    assert ri.double_digest(seq, library_opts.renz_2, library_opts) == ([position] if kept else [])
    if kept:
        assert ri.sample_a_template([('t0p:one:a1 cig=1000M', seq)], library_opts)[1] == insert_len


def test_double_digest_without_cutsites():
    library_opts = ri.LibraryOptions(library_type='ddRAD', renz_2='MspI')
    assert ri.double_digest('A' * 1000, library_opts.renz_2, library_opts) is None


SITE, SITE_2 = 'GAATTC', 'CCGG'


def make_sequence(length, *motifs):
    '''Random sequence with motifs at the given positions, and no other cutsites.'''
    seq = random_sequence(length, seed=1, avoid=[SITE, SITE_2])
    for position, motif in motifs:
        seq = plant(seq, position, motif)
    return seq


def extract(tmp_path, seq, **options):
    '''Loci, and the status of each side of each cutsite.'''
    library_opts = ri.LibraryOptions(renz_1='EcoRI', **options)
    loci = ri.extract_reference_rad_loci({'chr1' : ri.Chromosome('chr1', seq)}, str(tmp_path / 'loci'), library_opts)
    with gzip.open(tmp_path / 'loci/reference_rad_loci.stats.gz', 'rt') as stats:
        lines = [ line.split() for line in stats ][1:]
    return list(loci['chr1'].values()), { (int(cut), strand) : status for _, cut, strand, status in lines }


def test_sdrad_loci(tmp_path, capsys):
    seq = make_sequence(6000, (3000, SITE))
    loci, status = extract(tmp_path, seq)
    assert status == {(3000, 'neg') : 'kept', (3000, 'pos') : 'kept'}
    negative, positive = loci
    assert (negative.id, negative.dir, negative.sta, negative.end) == ('t0n', 'negative', 2005, 3004)
    assert (positive.id, positive.dir, positive.sta, positive.end) == ('t1p', 'positive', 3001, 4000)
    assert positive.seq == seq[3001:4001] and negative.seq == ri.rev_comp(seq[2005:3005])
    # Both start with the remainder of the cutsite, and share its position
    for locus in loci:
        assert locus.seq.startswith('AATTC') and len(locus.seq) == 1000
        assert (locus.cut, locus.cut_len, locus.type) == (3000, 6, 'sdrad')
    with gzip.open(tmp_path / 'loci/reference_rad_loci.fa.gz', 'rt') as fasta:
        assert fasta.read() == f'>t0n ref_pos=chr1:2006-3005\n{negative.seq}\n>t1p ref_pos=chr1:3002-4001\n{positive.seq}\n'
    log = capsys.readouterr().out
    assert 'Found a total of 2 EcoRI loci' in log and 'Retained 2 loci (100.0%)' in log


def test_loci_near_the_ends(tmp_path):
    _, status = extract(tmp_path, make_sequence(6000, (900, SITE), (3000, SITE), (5100, SITE)))
    assert [ strand for strand in status.items() if strand[1] != 'kept' ] == \
        [((900, 'neg'), 'rm_chrom_end'), ((5100, 'pos'), 'rm_chrom_end')]


@pytest.mark.parametrize('distance, expected', [(500, 'rm_too_close'), (990, 'rm_too_close'), (1000, 'kept')])
@pytest.mark.parametrize('library', ['sdRAD', 'ddRAD'])
def test_loci_too_close(tmp_path, distance, expected, library):
    '''Only the two loci that face each other are removed.'''
    other = 3000 + distance
    # Second cutsites for the four loci of a ddRAD library
    cuts = [(2650, SITE_2), (3350, SITE_2), (other-350, SITE_2), (other+350, SITE_2)] if library == 'ddRAD' else []
    _, status = extract(tmp_path, make_sequence(8000, (3000, SITE), (other, SITE), *cuts), library_type=library)
    assert status == {(3000, 'neg') : 'kept', (3000, 'pos') : expected, (other, 'neg') : expected, (other, 'pos') : 'kept'}


@pytest.mark.parametrize('n_ns, options, expected', [
    (100, {}, 'kept'), (101, {}, 'rm_excess_Ns'), (200, {'max_n_prop' : 0.2}, 'kept'),
    (0, {'max_n_prop' : 0}, 'kept'), (1, {'max_n_prop' : 0}, 'rm_excess_Ns')])
def test_loci_with_ns(tmp_path, n_ns, options, expected):
    '''Loci with Ns are kept, up to the maximum proportion. The default is 10%.'''
    loci, status = extract(tmp_path, make_sequence(6000, (3000, SITE), (3500, 'N' * n_ns)), **options)
    assert status == {(3000, 'neg') : 'kept', (3000, 'pos') : expected}
    assert [ locus.dir for locus in loci ] == ['negative', 'positive'][:1 + (expected == 'kept')]
    if expected == 'kept':
        assert loci[1].seq.count('N') == n_ns


def test_ns_do_not_replace_other_reasons(tmp_path):
    _, status = extract(tmp_path, make_sequence(6000, (900, SITE), (100, 'N' * 300)))
    assert status == {(900, 'neg') : 'rm_chrom_end', (900, 'pos') : 'kept'}


@pytest.mark.parametrize('first, expected', [(995, 'kept'), (994, 'rm_chrom_end')])
def test_sdrad_loci_that_just_fit(tmp_path, first, expected):
    '''At both ends of the chromosome. The locus starts with the last 5 bp of the cutsite.'''
    seq = make_sequence(4000, (first, SITE))
    for strand, sequence in (('neg', seq), ('pos', ri.rev_comp(seq))):
        _, status = extract(tmp_path, sequence)
        cut = first if strand == 'neg' else 4000 - first - 6
        assert status[(cut, strand)] == expected


def test_ddrad_loci_near_the_ends(tmp_path):
    '''Loci are kept if their second cutsite is in the chromosome, at either end.'''
    seq = make_sequence(3000, (600, SITE), (250, SITE_2), (1000, SITE_2))
    for strand, sequence in (('negative', seq), ('positive', ri.rev_comp(seq))):
        loci, status = extract(tmp_path, sequence, library_type='ddRAD')
        assert list(status.values()) == ['kept', 'kept']
        locus = [ locus for locus in loci if locus.dir == strand ][0]
        assert locus.seq == ri.rev_comp(seq[250:605])


@pytest.mark.parametrize('library', ['sdRAD', 'ddRAD'])
def test_both_strands_have_the_same_loci(tmp_path, library):
    '''Loci of random sequences, and of their reverse complement.'''
    rng = random.Random(1)
    library_opts = ri.LibraryOptions(library_type=library, renz_1='EcoRI', renz_2='MseI')
    n_kept = 0
    for i in range(60):
        seq = random_sequence(12000, seed=i, avoid=[SITE])
        for position in sorted(rng.sample(range(0, 11990, 10), 8)):
            seq = plant(seq, position, SITE)
        seq = plant(seq, rng.randrange(11800), 'N' * 120)
        loci = [ { (tag.dir, tag.sta, tag.end) for tag in ri.find_loci('chr1', s, {}, library_opts)[0] } for s in (seq, ri.rev_comp(seq)) ]
        opposite = {'positive' : 'negative', 'negative' : 'positive'}
        assert loci[0] == { (opposite[strand], 11999 - end, 11999 - sta) for strand, sta, end in loci[1] }
        n_kept += len(loci[0])
    assert n_kept > 50


@pytest.mark.parametrize('position', [None, 10])
def test_no_loci(tmp_path, capsys, position):
    '''Without cutsites, or if all the loci are removed.'''
    motifs = [] if position is None else [(position, SITE)]
    loci, status = extract(tmp_path, make_sequence(900, *motifs))
    assert loci == []
    assert set(status.values()) == (set() if position is None else {'rm_chrom_end'})
    assert 'Retained 0 loci' in capsys.readouterr().out


def test_ddrad_loci(tmp_path, capsys):
    '''The locus includes the second cutsite. Loci without one in the range are removed.'''
    seq = make_sequence(9000, (3000, SITE), (3350, SITE_2), (2700, SITE_2), (6000, SITE), (6500, SITE_2))
    loci, status = extract(tmp_path, seq, library_type='ddRAD')
    # The negative side of the second cutsite does not have any second cutsites
    assert status == {(3000, 'neg') : 'kept', (3000, 'pos') : 'kept', (6000, 'pos') : 'rm_no_dd_cuts'}
    negative, positive = loci
    assert (negative.sta, negative.end) == (2700, 3004) and (positive.sta, positive.end) == (3001, 3353)
    for locus in loci:
        assert locus.seq.startswith('AATTC') and locus.seq.endswith(SITE_2)
    log = capsys.readouterr().out
    assert 'Found a total of 2 EcoRI-MspI loci' in log and 'an additional 1 loci were found outside' in log


def test_locus_numbers_continue_in_other_chromosomes(tmp_path):
    seq = make_sequence(6000, (3000, SITE))
    genome = { f'chr{i}' : ri.Chromosome(f'chr{i}', seq) for i in range(6) }
    loci = ri.extract_reference_rad_loci(genome, str(tmp_path / 'loci'), ri.LibraryOptions(renz_1='EcoRI'))
    assert [ locus for chrom in loci.values() for locus in chrom ] == [ f't{i:02d}{"np"[i % 2]}' for i in range(12) ]
