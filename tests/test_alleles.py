'''
Alleles made from known variants, compared with their exact expected sequence.

Genome: one 6,000 bp chromosome with a single EcoRI cutsite (G/AATTC), so there
is one positive and one negative locus. Only the first allele of the first
sample carries the variant (genotypes = '1000').
'''
import pytest

import radinitio as ri
from helpers import alleles_from_variants, expected_allele, make_variant, plant, random_sequence

ECORI = 'GAATTC'
MSPI = 'CCGG'
CUT = 3000
STRANDS = ['positive', 'negative']
CARRIER = 0
NON_CARRIERS = [(0, 1), (1, 0), (1, 1)]


@pytest.fixture(scope='module')
def seq():
    return plant(random_sequence(6000, seed=1, avoid=[ECORI, MSPI]), CUT, ECORI)


@pytest.fixture(scope='module')
def sdrad():
    return ri.LibraryOptions(library_type='sdRAD', renz_1='EcoRI')


@pytest.fixture(scope='module')
def ddrad():
    return ri.LibraryOptions(library_type='ddRAD', renz_1='EcoRI', renz_2='MspI')


@pytest.mark.parametrize('distance', [50, 400, 900])
@pytest.mark.parametrize('kind', ['substitution', 'insertion', 'deletion'])
@pytest.mark.parametrize('strand', STRANDS)
def test_variant_inside_locus(seq, sdrad, tmp_path, strand, kind, distance):
    position = CUT + distance if strand == 'positive' else CUT - distance
    variant = make_variant(seq, position, kind, '1000')
    loci, alleles = alleles_from_variants(seq, [variant], sdrad, tmp_path)
    locus = loci[strand]
    assert alleles[(0, strand, CARRIER)] == expected_allele(seq, locus, [variant])
    for sample, allele in NON_CARRIERS:
        assert alleles[(sample, strand, allele)] == locus.seq


@pytest.mark.parametrize('strand', STRANDS)
def test_several_variants_in_one_locus(seq, sdrad, tmp_path, strand):
    side = 1 if strand == 'positive' else -1
    kinds = ['insertion', 'substitution', 'deletion', 'insertion', 'deletion', 'substitution']
    variants = [ make_variant(seq, CUT + side * (100 * (i + 1)), kind, '1000') for i, kind in enumerate(kinds) ]
    loci, alleles = alleles_from_variants(seq, variants, sdrad, tmp_path)
    assert alleles[(0, strand, CARRIER)] == expected_allele(seq, loci[strand], variants)


@pytest.mark.parametrize('base', range(len(ECORI)))
@pytest.mark.parametrize('strand', STRANDS)
def test_cutsite_substitution_drops_allele(seq, sdrad, tmp_path, strand, base):
    # Both loci share the cutsite, so both must lose the allele
    variant = make_variant(seq, CUT + base, 'substitution', '1000')
    loci, alleles = alleles_from_variants(seq, [variant], sdrad, tmp_path)
    assert (0, strand, CARRIER) not in alleles
    for sample, allele in NON_CARRIERS:
        assert alleles[(sample, strand, allele)] == loci[strand].seq


@pytest.mark.parametrize('start', [CUT - 2, CUT + 4], ids=['from_before', 'to_after'])
@pytest.mark.parametrize('strand', STRANDS)
def test_deletion_over_cutsite_edge_drops_allele(seq, sdrad, tmp_path, strand, start):
    variant = make_variant(seq, start, 'deletion', '1000')
    mutated = seq[:start] + variant[2] + seq[start+len(variant[1]):]
    assert ECORI not in mutated
    _, alleles = alleles_from_variants(seq, [variant], sdrad, tmp_path)
    assert (0, strand, CARRIER) not in alleles


@pytest.mark.parametrize('strand', STRANDS)
def test_ddrad_second_cutsite_loss_drops_allele(seq, ddrad, tmp_path, strand):
    # Place the second cutsite 300 bp into the locus, inside the insert size range
    if strand == 'positive':
        second_cut, other_cut = CUT + 1 + 300, CUT + 4 - 300 - 3
    else:
        second_cut, other_cut = CUT + 4 - 300 - 3, CUT + 1 + 300
    dd_seq = plant(plant(seq, second_cut, MSPI), other_cut, MSPI)
    variant = make_variant(dd_seq, second_cut + 1, 'substitution', '1000')
    loci, alleles = alleles_from_variants(dd_seq, [variant], ddrad, tmp_path)
    for sample, allele in NON_CARRIERS:
        assert alleles[(sample, strand, allele)] == loci[strand].seq
    assert (0, strand, CARRIER) not in alleles
