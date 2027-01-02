'''
True alignments of the reads, compared with the genome, the loci, and the variants.
'''
import gzip
import re

import pytest

import radinitio as ri
from helpers import plant, random_sequence, read_master_vcf, read_outputs, run_command, write_fasta

SBFI = 'CCTGCAGG'
N_SAMPLES = 2  # One per population


@pytest.fixture(scope='module')
def genome(tmp_path_factory):
    genome = {}
    for i, chrom in enumerate(['chr1', 'chr2:a']):
        genome[chrom] = random_sequence(40000, seed=20+i, avoid=[SBFI])
        for position in range(2500, 38000, 2500):
            genome[chrom] = plant(genome[chrom], position, SBFI)
    path = tmp_path_factory.mktemp('genome') / 'genome.fa.gz'
    write_fasta(path, genome)
    return path, genome


OPTIONS = ['--n-seq-indv', 1, '--coverage', 10, '--genome-mut-rate', 5e-7, '--mut-indel-prob', 0.2, '--lib-5-error', 0, '--lib-3-error', 0, '--seed', 1]


@pytest.fixture(scope='module', params=[('sdRAD', 'fasta'), ('ddRAD', 'fastq')], ids=['sdRAD', 'ddRAD'])
def run(request, genome, tmp_path_factory):
    library_type, out_fmt = request.param
    out_dir = run_command(tmp_path_factory.mktemp('run') / 'out', '--genome', genome[0], '--library-type', library_type, '--read-out-fmt', out_fmt,
                          '--read-sam', 'both', *OPTIONS)
    return out_dir, genome[1], out_fmt


def read_sam(path):
    '''Returns the lines of the header, and the fields of each alignment.'''
    with open(path) as sam:
        lines = sam.read().splitlines()
    return [ line.split('\t') for line in lines if line.startswith('@') ], [ line.split('\t') for line in lines if not line.startswith('@') ]


def read_loci(out_dir):
    with gzip.open(out_dir / 'ref_loci_vars/reference_rad_loci.fa.gz', 'rt') as fasta:
        lines = fasta.read().splitlines()
    return { line[1:].split(' ')[0] : (line.split(' ref_pos=')[1], seq) for line, seq in zip(lines[::2], lines[1::2]) }


def aligned_bases(position, cigar, seq):
    '''Returns [ (position in the reference, base) ], 1-based.'''
    bases, i = [], 0
    for size, op in re.findall(r'(\d+)([A-Z])', cigar):
        assert op in 'MID'
        if op == 'M':
            bases += [ (position + n, seq[i+n]) for n in range(int(size)) ]
        if op != 'D':
            i += int(size)
        if op != 'I':
            position += int(size)
    assert i == len(seq)
    return bases


def sample_names(out_dir):
    return [ line.split('\t')[0] for line in open(out_dir / 'popmap.tsv') ]


@pytest.mark.parametrize('coordinates', ['genome', 'locus'])
def test_bases_match_the_reference(run, coordinates):
    '''Without sequencing errors, the bases are those of the reference, except at the substitutions.'''
    out_dir, genome, _ = run
    references = genome if coordinates == 'genome' else { locus_id : seq for locus_id, (_, seq) in read_loci(out_dir).items() }
    substitutions = { (chrom, v[0] + 1) for chrom, variants in read_master_vcf(out_dir / 'ref_loci_vars/ri_master.vcf.gz').items()
                      for v in variants if len(v[1]) == len(v[2].split(',')[0]) }
    spans = { locus_id : (ref_pos.rsplit(':', 1)[0], *map(int, ref_pos.rsplit(':', 1)[1].split('-'))) for locus_id, (ref_pos, _) in read_loci(out_dir).items() }
    n_mismatches = n_indels = 0
    for sample in sample_names(out_dir):
        header, records = read_sam(out_dir / f'rad_alignments/{coordinates}/{sample}.sam')
        assert { f[1][3:] : int(f[2][3:]) for f in header if f[0] == '@SQ' } == { name : len(seq) for name, seq in references.items() }
        assert len(records) > 200
        for fields in records:
            reference = references[fields[2]]
            n_indels += fields[5] != f'{len(fields[9])}M'
            for position, base in aligned_bases(int(fields[3]), fields[5], fields[9]):
                if reference[position-1] != base:
                    n_mismatches += 1
                    if coordinates == 'locus':
                        chrom, start, end = spans[fields[2]]
                        site = (chrom, start + position - 1 if fields[2].endswith('p') else end - position + 1)
                    else:
                        site = (fields[2], position)
                    assert site in substitutions, fields[0]
    assert n_mismatches > 100 and n_indels > 100, (n_mismatches, n_indels)


@pytest.mark.parametrize('coordinates', ['genome', 'locus'])
def test_records(run, coordinates):
    '''Same reads, in the same order, with consistent flags, mates, and tags.'''
    out_dir, _, out_fmt = run
    suffix, n_lines = {'fasta' : ('fa', 2), 'fastq' : ('fq', 4)}[out_fmt]
    flags = set()
    for sample in sample_names(out_dir):
        header, records = read_sam(out_dir / f'rad_alignments/{coordinates}/{sample}.sam')
        assert ['@RG', f'ID:{sample}', f'SM:{sample}'] in header
        templates = list(ri.get_sample_templates(sample, str(out_dir / 'rad_reads'), str(out_dir / 'rad_alleles')))
        reads = [ gzip.open(out_dir / f'rad_reads/{sample}.{i}.{suffix}.gz', 'rt').read().splitlines() for i in (1, 2) ]
        assert len(records) == 2 * len(templates) == 2 * len(reads[0]) // n_lines
        for i, (name, details) in enumerate(templates):
            pair = records[2*i:2*i+2]
            negative = coordinates == 'genome' and name.split(':')[0].endswith('n')
            assert [ int(fields[1]) for fields in pair ] == ([83, 163] if negative else [99, 147])
            flags.add(negative)
            for fields, mate, lines in zip(pair, pair[::-1], reads):
                seq = lines[n_lines*i+1]
                assert fields[0] == name
                assert fields[9] == (ri.rev_comp(seq) if int(fields[1]) & 16 else seq)
                assert fields[10] == (lines[n_lines*i+3] if out_fmt == 'fastq' else '*')
                assert fields[6:8] == ['=', mate[3]]
                assert fields[11:] == [f'RG:Z:{sample}', f"MI:Z:{name.split(':')[4]}", f"XI:i:{details['insert_len']}"]
            spans = [ aligned_bases(int(fields[3]), fields[5], fields[9]) for fields in pair ]
            lengths = [ int(fields[8]) for fields in pair ]
            # The reads start and end with aligned bases, except if there is an insertion there
            if not any( re.search(r'^\d+I|I$', fields[5]) for fields in pair ):
                length = max( span[-1][0] for span in spans ) - min( span[0][0] for span in spans ) + 1
                assert sorted(lengths) == [-length, length]
            assert (lengths[0] < 0) == negative
    assert flags == ({True, False} if coordinates == 'genome' else {False})


def test_same_positions_in_both_files(run):
    '''The position of each base in the locus is the same base in the genome.'''
    out_dir, _, _ = run
    loci = read_loci(out_dir)
    for sample in sample_names(out_dir):
        in_genome, in_locus = ( read_sam(out_dir / f'rad_alignments/{name}/{sample}.sam')[1] for name in ('genome', 'locus') )
        for a, b in zip(in_genome, in_locus, strict=True):
            assert a[0] == b[0]
            chrom, span = loci[b[2]][0].rsplit(':', 1)
            start, end = map(int, span.split('-'))
            assert a[2] == chrom
            positions = [ position for position, _ in aligned_bases(int(b[3]), b[5], b[9]) ]
            expected = [ start + i - 1 for i in positions ] if b[2].endswith('p') else [ end - i + 1 for i in positions ][::-1]
            assert [ position for position, _ in aligned_bases(int(a[3]), a[5], a[9]) ] == expected


def test_optional_output(run, genome, tmp_path):
    '''The option only adds files. The others, including the reads, are always the same.'''
    with_sam, _, out_fmt = run
    library_type = {'fasta' : 'sdRAD', 'fastq' : 'ddRAD'}[out_fmt]
    without = read_outputs(run_command(tmp_path / 'out', '--genome', genome[0], '--library-type', library_type, '--read-out-fmt', out_fmt, *OPTIONS))
    outputs = read_outputs(with_sam)
    extra = { name for name in outputs if name.startswith('rad_alignments/') }
    assert len(extra) == 2 * N_SAMPLES and outputs.keys() - without.keys() == extra
    assert any( name.startswith('rad_reads/') for name in without )
    assert all( outputs[name] == text for name, text in without.items() if name != 'radinitio.log' )


@pytest.mark.parametrize('coordinates, directories', [('genome', ['genome']), ('locus', ['locus'])])
def test_sam_of_a_finished_run(run, tmp_path, coordinates, directories):
    '''The files can be made later in Python, and are the same.'''
    out_dir, genome, _ = run
    lengths = { chrom : len(seq) for chrom, seq in genome.items() } if coordinates == 'genome' else None
    def write(sam_format, chrom_lens, loci_file='ref_loci_vars/reference_rad_loci.fa.gz'):
        ri.write_sam_files(str(tmp_path / 'sam'), sam_format, str(out_dir / 'popmap.tsv'), str(out_dir / 'rad_reads'), str(out_dir / 'rad_alleles'),
                           str(out_dir / loci_file), chrom_lens)
    write(coordinates, lengths)
    assert [ path.name for path in (tmp_path / 'sam').iterdir() ] == directories
    for sample in sample_names(out_dir):
        name = f'{coordinates}/{sample}.sam'
        assert read_sam(tmp_path / 'sam' / name) == read_sam(out_dir / 'rad_alignments' / name)
    with pytest.raises(SystemExit, match='must be one of: genome, locus, both'):
        write('chromosome', lengths)
    with pytest.raises(SystemExit, match='lengths of the chromosomes are needed'):
        write('both', None)
    with pytest.raises(SystemExit, match='lengths of these chromosomes are needed.*: chr1, chr2:a'):
        write('genome', {'other' : 10})
    with pytest.raises(SystemExit, match='do not exist'):
        write('locus', None, 'missing.fa.gz')


@pytest.mark.parametrize('position, cigar, expected', [
    (1, '150M', (1851, '150M')),
    (201, '100M2D50M', (1649, '50M2D100M')),
    (201, '100M3I47M', (1654, '47M3I100M')),
])
def test_negative_loci(position, cigar, expected):
    '''Locus in 1001-2000, which starts at the position 2000.'''
    assert ri.convert_to_genome(position, cigar, 1001, 2000, True) == expected
    assert ri.convert_to_genome(position, cigar, 1001, 2000, False) == (1000 + position, cigar)
