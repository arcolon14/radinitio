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


@pytest.mark.parametrize('name, pattern', [
    ('EcoRI', 'G/AATTC'), ('EcoT22I', 'ATGCA/T'), ('HindIII', 'A/AGCTT'), ('KpnI', 'GGTAC/C'), ('NlaIII', 'CATG/'), ('NsiI', 'ATGCA/T'),
    ('PstI', 'CTGCA/G'), ('SacI', 'GAGCT/C'), ('SbfI', 'CCTGCA/GG'), ('SphI', 'GCATG/C')])
def test_position_of_the_cut(name, pattern):
    '''Shown in the log. Includes all the enzymes with a 3' overhang.'''
    assert str(ri.RestrictionEnzyme(name)) == f'{name} ({pattern})'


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
    assert re.fullmatch(r'Dependency versions:\n(    \w+: +\S+\n){8}\n', capsys.readouterr().out)


def test_directories(tmp_path):
    ri.make_out_dir(str(tmp_path / 'one/two'))
    ri.make_out_dir(str(tmp_path / 'one/two'))
    ri.check_alleles_dir(str(tmp_path / 'one/two'))
    (tmp_path / 'file').write_text('text')
    with pytest.raises(SystemExit, match='output directory .*file. is a file'):
        ri.make_out_dir(str(tmp_path / 'file'))
    for name in ('file', 'missing'):
        with pytest.raises(SystemExit, match=f'alleles .*{name}. does not exist'):
            ri.check_alleles_dir(str(tmp_path / name))
