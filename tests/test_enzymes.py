'''
Restriction enzymes, and the functions in utils.py.
'''
import re

import pytest

import radinitio as ri


@pytest.mark.parametrize('name, cutsite, remainder, overhang', [
    ('SbfI',   'CCTGCAGG', 'TGCAGG', 4),
    ('PstI',   'CTGCAG',   'TGCAG',  4),
    ('EcoRI',  'GAATTC',   'AATTC',  4),
    ('NdeI',   'CATATG',   'TATG',   2),
    ('MspI',   'CCGG',     'CGG',    2),
    ('NlaIII', 'CATG',     'CATG',   4),
    ('EcoRV',  'GATATC',   'ATC',    0)])
def test_enzyme(name, cutsite, remainder, overhang):
    for enzyme in (ri.RestrictionEnzyme(name), ri.RestrictionEnzyme(name.upper())):
        assert enzyme.name == name
        assert enzyme.cutsite == cutsite
        assert enzyme.remainder == remainder
        assert enzyme.olap_len() == overhang


def test_all_enzymes():
    '''All the cutsites are palindromes, and the remainder is at least half of the cutsite.'''
    assert len(ri.known_enz_names) == len(ri.known_enz_set) == 39
    for name in ri.known_enz_names:
        enzyme = ri.RestrictionEnzyme(name)
        assert ri.rev_comp(enzyme.cutsite) == enzyme.cutsite
        assert len(enzyme.remainder) >= len(enzyme.cutsite) / 2
        assert str(enzyme) == f'{name} ({enzyme.cut_pattern})'


def test_unknown_enzyme():
    with pytest.raises(SystemExit, match="'OtherI' is not an available enzyme. Enzymes include: AgeI AluI"):
        ri.RestrictionEnzyme('OtherI')


def test_reverse_complement():
    assert ri.rev_comp('AACGTN') == 'NACGTT'
    assert ri.rev_comp('aacg') == 'CGTT'
    assert ri.rev_comp('ARYU-') == 'NNNNT'
    assert ri.rev_comp('') == ''


def test_dates_and_dependencies(capsys):
    assert re.fullmatch(r'\d{4}-\d\d-\d\d \d\d:\d\d:\d\d', ri.now())
    assert re.fullmatch(r'\d{8}', ri.date())
    ri.print_dependencies()
    assert re.fullmatch(r'Dependency versions:\n(    \w+: +\S+\n){4}\n', capsys.readouterr().out)
