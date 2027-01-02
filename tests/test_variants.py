'''
Variants of the merged VCF, in the coordinates of the RAD loci.
'''
import gzip

import msprime
import pytest
import tszip

import radinitio as ri
from helpers import plant, random_sequence, write_master_vcf

ECORI = 'GAATTC'
CUT = 3000


@pytest.fixture(scope='module')
def seq():
    return plant(random_sequence(6000, seed=1, avoid=[ECORI]), CUT, ECORI)


@pytest.fixture(scope='module')
def library_opts():
    return ri.LibraryOptions(library_type='sdRAD', renz_1='EcoRI')


@pytest.fixture
def loci_dict(seq, library_opts, tmp_path):
    return ri.extract_reference_rad_loci({'chr1' : ri.Chromosome('chr1', seq)}, str(tmp_path), library_opts)


def get_locus(loci_dict, strand):
    return next( locus for locus in loci_dict['chr1'].values() if locus.dir == strand )


def test_merge_several_chromosomes(tmp_path):
    '''Sorted by ID, with a single header, and overlaps with indels do not continue in the next one.'''
    for chrom, record in {'b' : '9\t.\tA\tACC', 'a' : '9\t.\tAC\tA', 'c' : '1\t.\tA\tG'}.items():
        with gzip.open(tmp_path / f'{chrom}.vcf.gz', 'wt') as vcf:
            vcf.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tone\n')
            vcf.write(f'1\t{record}\t.\tPASS\t.\tGT\t0|1\n')
    genome = { chrom : ri.Chromosome(chrom, 'ACGTACGTAC') for chrom in 'bca' }
    ri.merge_vcf(genome, str(tmp_path), str(tmp_path / 'merged'))
    with gzip.open(tmp_path / 'merged/ri_master.vcf.gz', 'rt') as vcf:
        lines = vcf.read().splitlines()
    assert [ line.split('\t')[9:] for line in lines if line.startswith('#CHROM') ] == [['one']]
    assert [ line for line in lines if line.startswith('##contig') ] == [ f'##contig=<ID={chrom},length=10>' for chrom in 'abc' ]
    assert [ line.split('\t')[:2] for line in lines if not line.startswith('#') ] == [['a', '9'], ['b', '9'], ['c', '1']]


def test_read_trees(tmp_path):
    '''Same records as the VCF of the same variants. The names are also in the file.'''
    options = ri.island_model(n_seq_indv=3, mutation_rate=2e-5)
    chromosome = ri.Chromosome('chr1', random_sequence(5000, seed=1))
    chromosome.rec = 3e-8
    for name in ('chr1.trees.tsz', 'chr1.trees', 'chr1.vcf.gz'):
        ri.sim_one_chromosome(options, chromosome, tmp_path / name, 1, ri.MutationModel(indel_prob=0.1))
    trees, vcf = list(ri.read_trees(str(tmp_path / 'chr1.trees.tsz'))), list(ri.read_vcf(str(tmp_path / 'chr1.vcf.gz')))
    assert trees[0] == vcf[0] == [ name for name, _ in options.get_sample_names() ]
    assert len(trees) > 100 and any( ',' in record[4] for record in trees[1:] )
    # The chromosome is not in the records
    assert [ record[1:] for record in trees[1:] ] == [ record[1:] for record in vcf[1:] ]
    # The compressed file is smaller, and has the same contents
    tree_seq = tszip.load(tmp_path / 'chr1.trees.tsz')
    assert tree_seq.equals(tszip.load(tmp_path / 'chr1.trees'), ignore_timestamps=True)
    assert (tmp_path / 'chr1.trees.tsz').stat().st_size < (tmp_path / 'chr1.trees').stat().st_size / 2
    assert tree_seq.metadata == {'chromosome' : 'chr1'}
    assert tree_seq.individual(5).metadata == {'name' : 'ri_pop2_3'}


def test_wrong_simulated_variants(tmp_path):
    with pytest.raises(SystemExit, match="variants of 'chr1' are not in .*chr1.trees.tsz or chr1.vcf.gz"):
        ri.read_simulated_variants(str(tmp_path), 'chr1')
    path = str(tmp_path / 'chr1.trees')
    for ploidy, message in ((2, 'do not have a name'), (1, 'must be diploid')):
        msprime.sim_ancestry(2, ploidy=ploidy, random_seed=1).dump(path)
        with pytest.raises(SystemExit, match=message):
            list(ri.read_simulated_variants(str(tmp_path), 'chr1'))
    # It is not clear which one to use
    (tmp_path / 'chr1.vcf.gz').touch()
    with pytest.raises(SystemExit, match='several files .* chr1.trees, chr1.vcf.gz. Keep only one'):
        ri.read_simulated_variants(str(tmp_path), 'chr1')


def test_positions_of_loci(loci_dict):
    '''They include the whole cutsite, and the loci of both strands share it.'''
    positive, negative = ( get_locus(loci_dict, strand) for strand in ('positive', 'negative') )
    positions = ri.create_rad_pos_set_dict(loci_dict)['chr1']
    assert (min(positions), max(positions)) == (negative.sta, positive.end)
    assert len(positions) == positive.end - negative.sta + 1
    for bp, loci in positions.items():
        expected = [ locus.id for locus in (negative, positive) if min(locus.sta, CUT) <= bp <= max(locus.end, CUT + 5) ]
        assert sorted(loci) == sorted(expected)
    assert all( len(positions[bp]) == 2 for bp in range(CUT, CUT + 6) )


@pytest.mark.parametrize('ref, alt, kind', [('A', 'G', 'substitution'), ('ACC', 'A', 'deletion'), ('A', 'ACC', 'insertion')])
def test_rad_variant(ref, alt, kind):
    variant = ri.RADVariant('t1p', 5, ref, [alt], '0110')
    assert variant.type == kind and variant.cut_variants == [False]
    assert [ variant.get_genotype(sample, allele) for sample in (0, 1) for allele in (0, 1) ] == [0, 1, 1, 0]
    assert str(variant) == f't1p\t5\t{ref}\t{alt}\t0110\tFalse'


def test_rad_variant_with_several_alleles():
    variant = ri.RADVariant('t1p', 5, 'A', ['C', 'G'], '0120', [False, True])
    assert variant.type == 'substitution'
    assert [ variant.get_genotype(sample, allele) for sample in (0, 1) for allele in (0, 1) ] == [0, 1, 2, 0]
    assert str(variant) == 't1p\t5\tA\tC,G\t0120\tFalse,True'
    with pytest.raises(AssertionError, match='only supported in substitutions'):
        ri.RADVariant('t1p', 5, 'A', ['C', 'AG'], '0120')


@pytest.mark.parametrize('ref_len, alt', [(1, 'G'), (4, None), (1, 'indel')], ids=['substitution', 'deletion', 'insertion'])
def test_variant_coordinates(seq, loci_dict, library_opts, ref_len, alt):
    '''In both strands, the REF allele is the sequence of the locus at the position of the variant.'''
    for strand, position in (('positive', CUT + 200), ('negative', CUT - 200)):
        locus = get_locus(loci_dict, strand)
        ref = seq[position:position+ref_len]
        alternative = {None : ref[0], 'indel' : ref + 'AACGG'}.get(alt, alt)
        variant = ri.variant_vcf_to_rad(locus, position, ref, [alternative], '01', library_opts)
        assert locus.seq.startswith(variant.ref, variant.pos)
        assert (len(variant.ref), len(variant.alts[0])) == (len(ref), len(alternative))
        assert variant.cut_variants == [False]


def test_filter_variants(seq, loci_dict, library_opts, tmp_path, capsys):
    '''Loci of each variant. Those outside of the loci, or in other chromosomes, are not included.'''
    positive, negative = ( get_locus(loci_dict, strand) for strand in ('positive', 'negative') )
    def substitution(position):
        return (position, seq[position], 'A' if seq[position] != 'A' else 'C', '0110')
    before = negative.sta - 2
    variants = [ substitution(position) for position in (negative.sta - 10, CUT - 100, CUT, CUT + 100, positive.end + 1) ]
    # Deletion that starts before the locus, but reaches it
    variants.append((before, seq[before:before+4], seq[before], '1000'))
    write_master_vcf(tmp_path / 'ri_master.vcf.gz', variants)
    positions = ri.create_rad_pos_set_dict(loci_dict)
    found = ri.filter_rad_variants(loci_dict, positions, str(tmp_path), {'chr1' : ri.Chromosome('chr1', seq)}, library_opts)
    assert [ (v.type, v.cut_variants[0], v.geno) for v in found[negative.id] ] \
        == [('deletion', False, '1000'), ('substitution', False, '0110'), ('substitution', True, '0110')]
    assert [ (v.type, v.cut_variants[0]) for v in found[positive.id] ] == [('substitution', True), ('substitution', False)]
    # The variant in the cutsite is in both loci, but it is only counted once
    log = capsys.readouterr().out
    n_loci = sum( len(loci) for loci in loci_dict.values() )
    assert f'Found 4 of the 6 variants in the {n_loci} retained loci (mean of {5 / n_loci:.1f} per locus)' in log
    assert 'where they drop alleles: 1\n' in log and f'Loci without variants: {n_loci - 2} ' in log
    write_master_vcf(tmp_path / 'ri_master.vcf.gz', variants, chrom='chr2')
    assert ri.filter_rad_variants(loci_dict, positions, str(tmp_path), {'chr1' : ri.Chromosome('chr1', seq)}, library_opts) == {}


def test_loci_vcf_records(seq, loci_dict, library_opts, tmp_path):
    '''
    Variants in each part of the cutsite (G/AATTC), deletions at the end of a locus, and samples
    in another order. Variants that the selected samples do not have are not included.
    '''
    positive, negative = ( get_locus(loci_dict, strand) for strand in ('positive', 'negative') )
    end = positive.end
    variants = [(CUT, 'G', 'A', '100000'), (CUT + 1, 'A', 'C,T', '002100'), (CUT + 5, 'C', 'G', '001000'), (CUT + 50, seq[CUT+50], ri.rev_comp(seq[CUT+50]), '000110'),
                (CUT + 60, seq[CUT+60], ri.rev_comp(seq[CUT+60]), '110000'),
                (end - 1, seq[end-1:end+3], seq[end-1], '000010'), (end, seq[end:end+3], seq[end], '000011')]
    write_master_vcf(tmp_path / 'ri_master.vcf.gz', variants)
    for locus in (positive, negative):
        locus.chrom = 'chr1;a=b' # These characters have another meaning in the INFO column
    found = ri.filter_rad_variants(loci_dict, ri.create_rad_pos_set_dict(loci_dict), str(tmp_path), {'chr1' : ri.Chromosome('chr1', seq)}, library_opts)
    def write(samples, dropped):
        ri.write_loci_vcf(loci_dict, found, samples, dropped, str(tmp_path / 'loci.vcf.gz'))
        with gzip.open(tmp_path / 'loci.vcf.gz', 'rt') as vcf:
            records = [ line.rstrip('\n').split('\t') for line in vcf if not line.startswith('#') ]
        return { locus.id : [ [r[1], r[3], r[4], r[7], *r[9:]] for r in records if r[0] == locus.id ] for locus in (positive, negative) }
    cut = { (locus.id, 0) for locus in (positive, negative) }
    first = { (locus.id, allele) for locus in (positive, negative) for allele in (0, 1) }
    records = write({'c' : 2, 'b' : 1, 'a' : 0}, {'a' : cut, 'b' : first, 'c' : set()})
    info = [ f'ref_pos=chr1%3Ba%3Db:{CUT+1+i};ref_alleles={alleles};cutsite' for i, alleles in ((0, 'G,A'), (1, 'A,C,T'), (5, 'C,G')) ]
    base = { i : seq[CUT+i] for i in (50, 60) }
    assert records[positive.id] == [
        ['1', 'A', 'C,T', info[1], '0|0', '.|.', '.|0'],
        ['5', 'C', 'G', info[2], '0|0', '.|.', '.|0'],
        ['50', base[50], ri.rev_comp(base[50]), f'ref_pos=chr1%3Ba%3Db:{CUT+51};ref_alleles={base[50]},{ri.rev_comp(base[50])}', '1|0', '.|.', '.|0'],
        ['60', base[60], ri.rev_comp(base[60]), f'ref_pos=chr1%3Ba%3Db:{CUT+61};ref_alleles={base[60]},{ri.rev_comp(base[60])}', '0|0', '.|.', '.|1'],
        ['999', seq[end-1:end+1], seq[end-1], f'ref_pos=chr1%3Ba%3Db:{end};ref_alleles={seq[end-1:end+3]},{seq[end-1]}', '1|0', '.|.', '.|0']]
    # The first G of the cutsite is outside of the positive locus, and the last C of the negative
    assert records[negative.id] == [
        ['4', 'T', 'G,A', info[1], '0|0', '.|.', '.|0'],
        ['5', 'C', 'T', info[0], '0|0', '.|.', '.|0']]
    only_c = write({'c' : 2}, {'c' : set()})
    assert [ record[0] for record in only_c[positive.id] ] == ['50', '999'] and only_c[negative.id] == []
