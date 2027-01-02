'''
Shared functions for the RADinitio tests.

Positions are 0-based genome indexes unless noted. Variants are tuples of
(position, ref, alt, genotypes), where the genotypes are a string with two
characters per sample, e.g., '1000' for two samples.
'''
import gzip
import itertools
import random
import re
import sys
from unittest import mock

import tszip

import radinitio as ri
import radinitio.__main__


def random_sequence(length, seed, avoid=()):
    '''Random sequence without any of the motifs in `avoid`.'''
    rng = random.Random(seed)
    seq = rng.choices('ACGT', k=length)
    while True:
        text = ''.join(seq)
        found = [ text.find(motif) for motif in avoid if motif in text ]
        if not found:
            return text
        for i in found:
            seq[i+1] = rng.choice('ACGT')


def plant(seq, position, motif):
    '''Write a motif over the sequence.'''
    return seq[:position] + motif + seq[position+len(motif):]


def other_base(base):
    return {'A' : 'C', 'C' : 'A', 'G' : 'T', 'T' : 'G'}[base]


def make_variant(seq, position, kind, genotypes, size=3):
    '''Make a variant following the VCF rules: indels start with the base before the change.'''
    ref = seq[position]
    if kind == 'substitution':
        return (position, ref, other_base(ref), genotypes)
    if kind == 'insertion':
        # Not a palindrome, so an insertion in the wrong orientation is detected
        return (position, ref, ref + 'AACGG'[:size], genotypes)
    if kind == 'deletion':
        return (position, seq[position:position+size+1], ref, genotypes)
    raise ValueError(kind)


def apply_variants(seq, start, end, variants):
    '''Sequence from start to end (inclusive) in a chromosome carrying the variants.'''
    out = []
    i = start
    for position, ref, alt, _ in sorted(variants):
        if position + len(ref) <= start or position > end:
            continue
        assert start <= position, 'variant crosses the start of the region'
        out.append(seq[i:position])
        out.append(alt)
        i = position + len(ref)
    out.append(seq[i:end+1])
    return ''.join(out)


def expected_allele(seq, locus, variants):
    '''Expected sequence of an allele, computed independently from RADinitio's variant code.'''
    allele = apply_variants(seq, locus.sta, locus.end, variants)
    return ri.rev_comp(allele) if locus.dir == 'negative' else allele


def expected_cigar(locus, variants):
    '''Expected CIGAR of an allele, made one base at a time in the direction of the chromosome.'''
    ops = { i : 'M' for i in range(locus.sta, locus.end + 1) }
    for position, ref, alt, _ in variants:
        for i in range(position + 1, position + len(ref)):
            if i in ops:
                ops[i] = 'D'
        # Variants outside of the locus do not matter
        if len(alt) > 1 and position in ops:
            ops[position] += 'I' * (len(alt) - 1)
    text = ''.join( ops[i] for i in sorted(ops) )
    if locus.dir == 'negative':
        text = text[::-1]
    return ''.join( f'{len(list(group))}{op}' for op, group in itertools.groupby(text) )


def cigar_lengths(cigar):
    '''Number of bases in the reference and in the allele.'''
    sizes = { op : sum( int(size) for size in re.findall(rf'(\d+){op}', cigar) ) for op in 'MID' }
    return sizes['M'] + sizes['D'], sizes['M'] + sizes['I']


def write_master_vcf(path, variants, chrom='chr1'):
    n_samples = len(variants[0][3]) // 2
    samples = [ f'msp_{i}' for i in range(n_samples) ]
    with gzip.open(path, 'wt') as fh:
        fh.write('##fileformat=VCFv4.2\n')
        fh.write('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT'] + samples) + '\n')
        for position, ref, alt, genotypes in sorted(variants):
            gts = [ f'{genotypes[i*2]}|{genotypes[i*2+1]}' for i in range(n_samples) ]
            fh.write('\t'.join([chrom, str(position+1), '.', ref, alt, '.', 'PASS', '.', 'GT'] + gts) + '\n')
    return samples


def read_master_vcf(path):
    '''Returns { chromosome : [variants] }'''
    variants = {}
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            genotypes = ''.join( gt[0] + gt[2] for gt in fields[9:] )
            variants.setdefault(fields[0], []).append((int(fields[1])-1, fields[3], fields[4], genotypes))
    return variants


def read_alleles(path):
    '''Returns { (locus_id, allele_index) : sequence }'''
    alleles = {}
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            if line.startswith('>'):
                locus, _, allele = line[1:].split(' ')[0].split(':')
            else:
                alleles[(locus, int(allele[1:]) - 1)] = line.rstrip('\n')
    return alleles


def alleles_from_variants(seq, variants, library_opts, work_dir):
    '''
    Run the steps from the genome-wide VCF to the alleles of each sample.

    Returns:
        loci:    { direction : locus }, for a genome with a single cutsite
        alleles: { (sample_index, direction, allele_index) : sequence }, without dropped alleles
    '''
    genome = {'chr1' : ri.Chromosome('chr1', seq)}
    write_master_vcf(work_dir / 'ri_master.vcf.gz', variants)
    loci_dict = ri.extract_reference_rad_loci(genome, str(work_dir), library_opts)
    loci = { locus.dir : locus for locus in loci_dict['chr1'].values() }
    assert sorted(loci) == ['negative', 'positive']
    positions = ri.create_rad_pos_set_dict(loci_dict)
    rad_variants = ri.filter_rad_variants(loci_dict, positions, str(work_dir), genome, library_opts)
    alleles = {}
    for sample in range(len(variants[0][3]) // 2):
        for direction, locus in loci.items():
            for allele in (0, 1):
                allele_seq, cigar, dropped = ri.create_allele(
                    locus.seq, rad_variants.get(locus.id, []), allele, sample, library_opts)
                if not dropped:
                    assert cigar_lengths(cigar) == (len(locus.seq), len(allele_seq))
                    alleles[(sample, direction, allele)] = allele_seq
    return loci, alleles


def write_fasta(path, genome):
    with gzip.open(path, 'wt') as fh:
        for chrom, seq in genome.items():
            fh.write(f'>{chrom}\n{seq}\n')


def run_command(out_dir, *options):
    '''Run the `radinitio` command in a new output directory.'''
    out_dir.mkdir()
    argv = ['radinitio', '--out-dir', str(out_dir)] + [ str(option) for option in options ]
    with mock.patch.object(sys, 'argv', argv):
        radinitio.__main__.main()
    return out_dir


def trees_to_text(path):
    '''Contents of a tree sequence, without the provenances, which have dates.'''
    tables = tszip.load(path).dump_tables()
    tables.provenances.clear()
    lines = [ f'{tables.sequence_length} {tables.metadata}' ]
    for name, table in tables.table_name_map.items():
        lines.append(name)
        lines += [ f'{column} {list(values)}' for column, values in sorted(table.asdict().items()) if column != 'metadata_schema' ]
    return '\n'.join(lines)


def read_outputs(out_dir):
    '''
    Returns { file : contents }, uncompressed. Leaves out what changes between identical
    runs: the date and version in the VCF header, and the version, times, command,
    paths, and versions of Python, tszip, and demes in the log.
    '''
    outputs = {}
    for path in sorted(out_dir.rglob('*')):
        if not path.is_file():
            continue
        if path.name.endswith('.trees.tsz'):
            outputs[path.relative_to(out_dir).as_posix()] = trees_to_text(path)
            continue
        with (gzip.open if path.suffix == '.gz' else open)(path, 'rt') as fh:
            text = fh.read()
        if path.name in ('ri_master.vcf.gz', 'rad_loci.vcf.gz'):
            skip = ('##fileDate=', '##source=')
        elif path.name == 'radinitio.log':
            skip = ('RADinitio version', 'radinitio.', 'Command: ', '    python: ', '    tszip: ', '    demes: ')
            text = text.replace(str(out_dir), 'OUT_DIR')
        else:
            skip = ()
        if skip:
            text = ''.join( line for line in text.splitlines(True) if not line.startswith(skip) )
        outputs[path.relative_to(out_dir).as_posix()] = text
    return outputs
