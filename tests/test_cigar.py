'''
CIGARs of the alleles and reads, compared with alignments made one base at a time.
'''
import random
from itertools import groupby

import pytest

import radinitio as ri


@pytest.mark.parametrize('changes, expected', [
    ({}, '10M'),
    # A deletion of two bases, and an insertion of two
    ({4 : '', 5 : ''}, '4M2D4M'),
    ({4 : 'ACC'}, '5M2I5M'),
    # Next to each other
    ({3 : 'AC', 4 : ''}, '4M1I1D5M'),
    ({3 : '', 4 : 'AC'}, '3M1D1M1I5M'),
    # At the ends
    ({8 : '', 9 : ''}, '8M2D'),
    ({9 : 'AC'}, '10M1I'),
])
def test_build(changes, expected):
    bases = [ changes.get(i, 'A') for i in range(10) ]
    assert ri.build_cigar(bases, set(changes)) == expected
    # Elements without indels do not change it
    assert ri.build_cigar(bases, set(range(10))) == expected


def test_split():
    assert ri.split_cigar_str('100M2D50M13I1M') == ['100M', '2D', '50M', '13I', '1M']


@pytest.mark.parametrize('start, read_len, expected', [
    (0, 30, (1, '30M')),
    (30, 30, (31, '20M5D10M')),
    # Right before and after the deletion
    (20, 30, (21, '30M')),
    (50, 30, (56, '20M4I6M')),
    # From inside the insertion, and only inside
    (72, 27, (76, '2I25M')),
    (71, 2, (76, '2I')),
])
def test_read_cigar(start, read_len, expected):
    assert ri.extract_read_cigar('50M5D20M4I25M', start, read_len) == expected


def test_read_past_the_end():
    with pytest.raises(AssertionError, match='past the end'):
        ri.extract_read_cigar('50M5D20M', 60, 11)


@pytest.mark.parametrize('cigar, insert_len, expected', [
    ('1000M', 350, '150M50N150M'),
    # The reads overlap, or are next to each other
    ('1000M', 250, '250M'),
    ('1000M', 300, '300M'),
    ('1000M', 301, '150M1N150M'),
    # Deletion and insertion in read 1, between the reads, and in read 2
    ('100M2D898M', 350, '100M2D50M50N150M'),
    ('170M2D828M', 350, '150M52N150M'),
    ('300M2D698M', 350, '150M50N100M2D50M'),
    ('100M2I900M', 350, '100M2I48M50N150M'),
    ('170M2I830M', 350, '150M48N150M'),
    ('300M2I700M', 350, '150M50N100M2I48M'),
    # Deletion at the end of read 1, and at the start of read 2
    ('150M2D848M', 350, '150M52N150M'),
    ('200M2D798M', 350, '150M52N150M'),
    ('150M2D848M', 300, '150M2D150M'),
    # Only an insertion between the reads
    ('150M50I850M', 350, '150M50I150M'),
])
def test_template_cigar(cigar, insert_len, expected):
    assert ri.build_template_cigar(cigar, insert_len, 150, 150) == expected


def test_template_details():
    # The deletion and the insertion are not in the reads
    assert ri.get_template_details('150M200N150M', '250M2D748M', 150, 150) == {
        'insert_len' : 498, 'gap' : 198, 'gap_cigar' : '100M2D98M', 'overlap' : 0, 'read1' : (1, '150M'), 'read2' : (351, '150M')}
    assert ri.get_template_details('150M200N150M', '250M2I750M', 150, 150)['insert_len'] == 502
    details = ri.get_template_details('250M', '1000M', 150, 150)
    assert (details['insert_len'], details['gap'], details['gap_cigar'], details['overlap'], details['read2']) == (250, 0, '', 50, (101, '150M'))


def to_cigar(bases):
    return ''.join( f'{len(list(group))}{op}' for op, group in groupby(bases) )


def test_random_reads_and_templates():
    rng = random.Random(1)
    n_gaps = n_details = 0
    for _ in range(3000):
        # Operation of each base. Indels are separated by matches.
        bases = 'M' * rng.randint(1, 60)
        for _ in range(rng.randint(0, 5)):
            bases += rng.choice('ID') * rng.randint(1, 8) + 'M' * rng.randint(1, 60)
        cigar = to_cigar(bases)
        in_allele = [ i for i, op in enumerate(bases) if op != 'D' ]
        read_len = rng.randint(1, len(in_allele))
        start = rng.randint(0, len(in_allele) - read_len)
        first, last = in_allele[start], in_allele[start + read_len - 1]
        before = len(bases[:first].replace('I', ''))
        assert ri.extract_read_cigar(cigar, start, read_len) == (before + 1, to_cigar(bases[first:last+1]))
        # Template with two reads
        insert_len = rng.randint(1, len(in_allele))
        fw_len, rv_len = ( rng.randint(1, min(insert_len, 40)) for _ in range(2) )
        end = in_allele[insert_len - 1] + 1
        expected = bases[:end]
        if fw_len + rv_len < insert_len:
            fw_end, rv_start = in_allele[fw_len - 1] + 1, in_allele[insert_len - rv_len]
            gap = len(bases[fw_end:rv_start].replace('I', ''))
            if gap > 0:
                expected = bases[:fw_end] + 'N' * gap + bases[rv_start:end]
                n_gaps += 1
        template_cigar = ri.build_template_cigar(cigar, insert_len, fw_len, rv_len)
        assert template_cigar == to_cigar(expected)
        # The place of a read inside an insertion is not known
        if 'N' in template_cigar and 'M' not in template_cigar.split('N')[1]:
            continue
        n_details += 1
        details = ri.get_template_details(template_cigar, cigar, fw_len, rv_len)
        assert details['insert_len'] == insert_len
        assert details['gap'] - details['overlap'] == insert_len - fw_len - rv_len
        assert details['read2'] == ri.extract_read_cigar(cigar, insert_len - rv_len, rv_len)
    assert n_gaps > 500 and n_details > 2800, (n_gaps, n_details)
