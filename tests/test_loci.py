'''
Finding RAD loci in the genome.
'''
import pytest

import radinitio as ri
from helpers import plant


@pytest.mark.parametrize('position, expected', [
    (299, []), (300, [300]), (400, [400]), (401, [])])
def test_double_digest_insert_range(position, expected):
    '''The limits of the insert range are included.'''
    library_opts = ri.LibraryOptions(library_type='ddRAD', renz_2='MspI', insert_min=300, insert_max=400)
    seq = plant('A' * 1000, position, 'CCGG')
    assert ri.double_digest(seq, library_opts.renz_2, library_opts) == expected


def test_double_digest_without_cutsites():
    library_opts = ri.LibraryOptions(library_type='ddRAD', renz_2='MspI')
    assert ri.double_digest('A' * 1000, library_opts.renz_2, library_opts) is None
