'''
CIGARs of the reads, compared with an alignment made one base at a time.
'''
import random
from itertools import groupby

import pytest

import radinitio as ri


def test_split():
    assert ri.split_cigar_str('100M2D50M13I1M') == ['100M', '2D', '50M', '13I', '1M']


@pytest.mark.parametrize('start, expected', [
    (0, ['30M', '70H']),
    (30, ['30H', '20M', '5D', '10M', '35H']),
    # Right after the deletion
    (50, ['55H', '20M', '4I', '6M', '19H']),
    # Inside the insertion
    (72, ['75H', '2I', '25M']),
])
def test_read_cigar(start, expected):
    read_len = 27 if start == 72 else 30
    assert ri.extract_read_cigar('50M5D20M4I25M', start, read_len, 'N' * 100) == expected


def test_random_reads():
    rng = random.Random(1)
    for _ in range(2000):
        # Operation of each base. Indels are separated by matches.
        bases = 'M' * rng.randint(1, 60)
        for _ in range(rng.randint(0, 5)):
            bases += rng.choice('ID') * rng.randint(1, 8) + 'M' * rng.randint(1, 60)
        cigar = ''.join( f'{len(list(group))}{op}' for op, group in groupby(bases) )
        ref_len = len(bases.replace('I', ''))
        in_allele = [ i for i, op in enumerate(bases) if op != 'D' ]
        read_len = rng.randint(1, len(in_allele))
        start = rng.randint(0, len(in_allele) - read_len)
        first, last = in_allele[start], in_allele[start + read_len - 1]
        before, after = ( len(part.replace('I', '')) for part in (bases[:first], bases[last+1:]) )
        expected = [ f'{len(list(group))}{op}' for op, group in groupby(bases[first:last+1]) ]
        expected = [f'{before}H'] * (before > 0) + expected + [f'{after}H'] * (after > 0)
        assert ri.extract_read_cigar(cigar, start, read_len, 'N' * ref_len) == expected
