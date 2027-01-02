'''
Alleles made from known variants, compared with their exact expected sequence.

Genome: one 6,000 bp chromosome with a single EcoRI cutsite (G/AATTC), so there
is one positive and one negative locus. Only the first allele of the first
sample carries the variant (genotypes = '1000').
'''
import gzip
import itertools

import pytest

import radinitio as ri
from helpers import alleles_from_variants, expected_allele, make_variant, other_base, plant, random_sequence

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


@pytest.mark.parametrize('distance', [0, 2, 50, 900], ids=['cutsite', 'cutsite_2', 'near', 'far'])
@pytest.mark.parametrize('strand', STRANDS)
def test_three_alternative_alleles(seq, sdrad, tmp_path, strand, distance):
    '''Each copy has its own allele. All of them alter the cutsite if the variant is there.'''
    position = CUT + distance if strand == 'positive' or distance < 6 else CUT - distance
    ref = seq[position]
    alts = [ base for base in 'TGCA' if base != ref ]
    loci, alleles = alleles_from_variants(seq, [(position, ref, ','.join(alts), '0231')], sdrad, tmp_path)
    for (sample, allele), genotype in zip([(0, 0), (0, 1), (1, 0), (1, 1)], (0, 2, 3, 1)):
        carried = [(position, ref, alts[genotype-1], '')] if genotype > 0 else []
        expected = expected_allele(seq, loci[strand], carried) if genotype == 0 or distance >= 6 else None
        assert alleles.get((sample, strand, allele)) == expected


def test_alleles_that_alter_the_cutsite(sdrad):
    '''Only the copies with these alleles are dropped.'''
    seq = sdrad.renz_1.remainder + 'ACGTACGT'
    variant = ri.RADVariant('t1p', 5, seq[5], ['C', 'G'], '0120', [False, True])
    dropped = [ ri.create_allele(seq, [variant], allele, sample, sdrad)[2] for sample in (0, 1) for allele in (0, 1) ]
    assert dropped == [False, False, True, False]


def test_dropped_alleles(sdrad):
    '''Losing the main cutsite, by a variant or by the sequence.'''
    seq = sdrad.renz_1.remainder + 'ACGTACGT'
    cut = ri.RADVariant('t1p', 1, 'A', ['C'], '01', [True])
    assert ri.create_allele(seq, [cut], 0, 0, sdrad) == (seq, f'{len(seq)}M', False)
    assert ri.create_allele(seq, [cut], 1, 0, sdrad)[2]
    assert ri.create_allele('C' + seq, [], 0, 0, sdrad)[2]


def test_reasons_of_dropped_alleles(ddrad):
    '''1 for the main cutsite, including if both are lost, and 2 for the second.'''
    remainder = ddrad.renz_1.remainder
    seq = remainder + 'A' * 300 + MSPI + 'A' * 100
    second = len(remainder) + 300
    cut = ri.RADVariant('t1p', 1, 'A', ['C'], '0101', [True])
    lost = ri.RADVariant('t1p', second, 'C', ['T'], '0011')
    dropped = [ ri.create_allele(seq, [cut, lost], allele, sample, ddrad)[2] for sample in (0, 1) for allele in (0, 1) ]
    assert dropped == [0, 1, 2, 1]
    # An insertion moves the second cutsite out of the insert size range
    moved = ri.RADVariant('t1p', 50, 'A', ['A' + 'T' * 150], '11')
    assert ri.create_allele(seq, [moved], 0, 0, ddrad)[2] == 2


def test_variants_at_the_ends(sdrad):
    '''Variants outside of the locus are ignored, and deletions stop at its end.'''
    seq = sdrad.renz_1.remainder + 'ACGTACGT'
    n = len(seq)
    outside = [ ri.RADVariant('t1p', position, 'A', ['C'], '11') for position in (-1, n) ]
    assert ri.create_allele(seq, outside, 0, 0, sdrad)[0] == seq
    deletion = ri.RADVariant('t1p', n - 3, 'CGTTT', ['C'], '11')
    assert ri.create_allele(seq, [deletion], 0, 0, sdrad)[:2] == (seq[:-2], f'{n-2}M2D')
    insertion = ri.RADVariant('t1p', n - 1, 'T', ['TGG'], '11')
    assert ri.create_allele(seq, [insertion], 0, 0, sdrad)[:2] == (seq + 'GG', f'{n}M2I')


def write_vcf_header(tmp_path, samples):
    path = str(tmp_path / 'ri_master.vcf.gz')
    with gzip.open(path, 'wt') as vcf:
        vcf.write('##fileformat=VCFv4.2\n')
        vcf.write('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT', *samples]) + '\n')
    return path


@pytest.mark.parametrize('with_log', [True, False])
def test_allele_files(sdrad, tmp_path, with_log):
    '''Files of each sample, and table of dropped alleles.'''
    seq = sdrad.renz_1.remainder + 'ACGTACGT'
    loci = {'chr1' : { name : ri.ReferenceRADLocus(name, 'chr1', 0, 1, len(seq), seq) for name in ('t1p', 't2p') }}
    variants = {'t1p' : [ri.RADVariant('t1p', 0, 'A', ['C'], '0100', [True])],
                't2p' : [ri.RADVariant('t2p', 6, 'C', ['G'], '1001')]}
    for variant, position in ((variants['t1p'][0], 1), (variants['t2p'][0], 7)):
        variant.chrom_pos, variant.chrom_alleles = position, [variant.ref, *variant.alts]
    (tmp_path / 'popmap.tsv').write_text('one\tpop0\ntwo\tpop1\n')
    vcf = write_vcf_header(tmp_path, ['one', 'two'])
    log = gzip.open(tmp_path / 'dropped.gz', 'wt') if with_log else None
    ri.extract_rad_alleles(loci, variants, str(tmp_path / 'popmap.tsv'), vcf, str(tmp_path / 'alleles'), sdrad, log_f=log)
    alternative = seq[:6] + 'G' + seq[7:]
    assert ri.load_sample_alleles('one', str(tmp_path / 'alleles')) == [
        ('t1p:one:a1 cig=13M', seq), ('t2p:one:a1 cig=13M', alternative), ('t2p:one:a2 cig=13M', seq)]
    assert ri.load_sample_alleles('two', str(tmp_path / 'alleles')) == [
        ('t1p:two:a1 cig=13M', seq), ('t1p:two:a2 cig=13M', seq), ('t2p:two:a1 cig=13M', seq), ('t2p:two:a2 cig=13M', alternative)]
    if with_log:
        with gzip.open(tmp_path / 'dropped.gz', 'rt') as table:
            assert table.read() == 'locus\tallele\tone\ttwo\nt1p\ta1\t0\t0\nt1p\ta2\t1\t0\nt2p\ta1\t0\t0\nt2p\ta2\t0\t0\n'


def test_summary_of_dropped_alleles(tmp_path, capsys):
    path = str(tmp_path / 'dropped.tsv.gz')
    with gzip.open(path, 'wt') as table:
        table.write('locus\tallele\ta\tb\tc\n')
        for row in ('t0n a1 0 1 1', 't0n a2 0 2 0', 't0p a1 0 0 0', 't0p a2 0 0 0', 't1p a1 1 1 2', 't1p a2 2 1 1'):
            table.write(row.replace(' ', '\t') + '\n')
    samples, loci = ri.summarize_dropped_alleles(path)
    def counts(name, *values):
        return dict(zip(('alleles', 'dropped', 'main_cutsite', 'second_cutsite', f'{name}_one_allele', f'{name}_missing'), values))
    assert samples == {'a' : counts('loci', 6, 2, 1, 1, 0, 1), 'b' : counts('loci', 6, 4, 3, 1, 0, 2), 'c' : counts('loci', 6, 3, 2, 1, 1, 1)}
    assert loci == {'t0n' : counts('samples', 6, 3, 2, 1, 1, 1), 't0p' : counts('samples', 6, 0, 0, 0, 0, 0), 't1p' : counts('samples', 6, 6, 4, 2, 0, 3)}
    assert all( type(value) == int for group in (samples, loci) for values in group.values() for value in values.values() )
    ri.report_dropped_alleles(path)
    log = capsys.readouterr().out
    for text in ('Dropped 9 (50.00%) of the 18 alleles', 'main cutsite: 6', '(ddRAD): 3', 'The average sample lost 3.0 of its 6 alleles (range: 2 - 4)', 'alleles: 2 (66.67%) of 3',
                 'all the samples: 1', 'homozygous: 1 (11.11%)', 'missing: 4 (44.44%)'):
        assert text in log
    assert ri.get_sample_dropped_alleles(path, 'b') == {
        't0n' : {'a1' : 'main_cutsite', 'a2' : 'second_cutsite'}, 't1p' : {'a1' : 'main_cutsite', 'a2' : 'main_cutsite'}}
    assert ri.get_sample_dropped_alleles(path, 'c')['t0n'] == {'a1' : 'main_cutsite', 'a2' : 'kept'}
    with pytest.raises(SystemExit, match="'d' is not in .*dropped.tsv.gz, which has: a, b, c"):
        ri.get_sample_dropped_alleles(path, 'd')
    with gzip.open(path, 'wt') as table:
        table.write('#CHROM\tPOS\n')
    with pytest.raises(SystemExit, match='not a table of dropped alleles'):
        ri.summarize_dropped_alleles(path)


def test_popmap_samples(tmp_path):
    ri.write_popmap(str(tmp_path / 'popmap.tsv'), ri.island_model(n_seq_indv=6))
    assert ri.read_popmap_samples(str(tmp_path / 'popmap.tsv')) == [ f'ri_pop{pop}_{i}' for pop in (1, 2) for i in range(1, 7) ]


def test_samples_are_found_by_name(tmp_path):
    '''The population map can have some of the samples, in any order, and empty lines.'''
    vcf = write_vcf_header(tmp_path, ['s0', 's1', 's2', 's3'])
    popmap = tmp_path / 'popmap.tsv'
    popmap.write_text('s3\tpop1\n\ns1\tpop0\r\ns2\n\n')
    assert list(ri.get_sample_indexes(str(popmap), vcf).items()) == [('s3', 3), ('s1', 1), ('s2', 2)]


@pytest.mark.parametrize('text, message', [
    ('\n', 'population map .*popmap.tsv.*does not have any samples'),
    ('s0\tpop0\ns1\tpop0\ns0\tpop1\n', 'population map .*popmap.tsv.*repeated: s0'),
    ('s0\tpop0\nnew\tpop0\n', 'population map .*1 of its 2 samples are not in the variants file .*ri_master.vcf.gz.*: new\n.*has: s0, s1'),
])
def test_wrong_popmaps(tmp_path, text, message):
    vcf = write_vcf_header(tmp_path, ['s0', 's1'])
    (tmp_path / 'popmap.tsv').write_text(text)
    with pytest.raises(SystemExit, match=message):
        ri.get_sample_indexes(str(tmp_path / 'popmap.tsv'), vcf)


def test_vcf_without_samples(tmp_path):
    (tmp_path / 'popmap.tsv').write_text('s0\tpop0\n')
    with pytest.raises(SystemExit, match='variants file .*does not have any samples'):
        ri.get_sample_indexes(str(tmp_path / 'popmap.tsv'), write_vcf_header(tmp_path, []))


def digest(mutated, change, locus, enzyme):
    '''
    Allele of a locus from the sequence of the chromosome with one indel, or None if the cutsite is lost.
    The cutsite can only be at the same distance as before from one of the two ends of the chromosome.
    '''
    size = len(enzyme.cutsite)
    cuts = sorted( cut for cut in {locus.cut, locus.cut + change} if mutated.startswith(enzyme.cutsite, cut) )
    if not cuts:
        return None
    if locus.dir == 'positive':
        return mutated[cuts[-1] + size - len(enzyme.remainder):locus.end + 1 + change]
    return ri.rev_comp(mutated[locus.sta:cuts[0] + len(enzyme.remainder)])


@pytest.mark.parametrize('enzyme, before, after', [
    ('EcoRI', 'ACG', 'CCA'), ('EcoRI', 'AAG', 'TCT'), ('EcoRI', 'GAA', 'TTC'), ('EcoRI', 'TTC', 'ATTC'), ('SbfI', 'CCC', 'GGT'), ('SbfI', 'TGC', 'AGG')])
def test_indels_at_the_cutsite(tmp_path, enzyme, before, after):
    '''All the small indels around the cutsite, compared with digesting the sequence of each allele.'''
    library_opts = ri.LibraryOptions(renz_1=enzyme)
    cutsite = library_opts.renz_1.cutsite
    seq = plant(random_sequence(6000, seed=3, avoid=[cutsite]), CUT - len(before), before + cutsite + after)
    assert seq.count(cutsite) == 1
    loci = ri.extract_reference_rad_loci({'chr1' : ri.Chromosome('chr1', seq)}, str(tmp_path), library_opts)['chr1'].values()
    assert sorted( locus.dir for locus in loci ) == ['negative', 'positive']
    bases = [ ''.join(b) for n in (1, 2, 3) for b in itertools.product('ACGT', repeat=n) ]
    # These make two cutsites
    copies = [cutsite, cutsite[1:] + cutsite[:1], cutsite[-1:] + cutsite[:-1]]
    kept = dropped = 0
    for position in range(CUT - 5, CUT + len(cutsite) + 4):
        base = seq[position]
        indels = [ (seq[position:position+n+1], base) for n in range(1, 9) ] + [ (base, base + b) for b in bases ]
        # Next to the cutsite, they are new cutsites, which are not supported
        indels += [ (base, base + b) for b in copies if ri.is_in_cutsite(position, base, base + b, CUT, CUT + len(cutsite)) ]
        for ref, alt in indels:
            mutated = seq[:position] + alt + seq[position+len(ref):]
            for locus in loci:
                moved = ri.move_indel_from_cutsite(locus, position, ref, alt, seq, len(cutsite))
                assert seq[:moved[0]] + moved[2] + seq[moved[0]+len(moved[1]):] == mutated
                variant = ri.variant_vcf_to_rad(locus, *moved[:2], [moved[2]], '01', library_opts)
                allele, _, discard = ri.create_allele(locus.seq, [variant], 1, 0, library_opts)
                expected = digest(mutated, len(alt) - len(ref), locus, library_opts.renz_1)
                assert discard == (expected is None), (position, ref, alt, locus.dir)
                if not discard:
                    assert allele == expected, (position, ref, alt, locus.dir)
                if ri.is_in_cutsite(position, ref, alt, CUT, CUT + len(cutsite)):
                    kept += not discard
                    dropped += discard
    assert kept > 20 and dropped > 20


def test_indels_that_are_not_moved(seq, sdrad, tmp_path):
    '''Substitutions, variants outside of the cutsite, and those from another genome.'''
    locus = next(iter(ri.extract_reference_rad_loci({'chr1' : ri.Chromosome('chr1', seq)}, str(tmp_path), sdrad)['chr1'].values()))
    other = other_base(seq[CUT])
    for variant in [(CUT, 'G', 'A'), (CUT + 100, seq[CUT+100], seq[CUT+100] + 'A'), (CUT, other, other + 'G'), (CUT, 'GA', 'TTT')]:
        assert ri.move_indel_from_cutsite(locus, *variant, seq, 6) == variant
