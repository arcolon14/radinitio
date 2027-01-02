'''
Reads made from known alleles.
'''
import gzip
import random

import numpy as np
import pytest

import radinitio as ri
from helpers import plant, random_sequence

MSPI = 'CCGG'


@pytest.fixture(autouse=True)
def seeds():
    random.seed(1)
    np.random.seed(1)


def library(library_type='sdRAD', **options):
    options = {'ierr' : 0.0, 'ferr' : 0.0, 'coverage' : 10, **options}
    return ri.LibraryOptions(library_type=library_type, renz_1='EcoRI', renz_2='MspI', **options)


def make_alleles(n_loci=5, second_cut=None):
    alleles = []
    for i in range(n_loci * 2):
        seq = random_sequence(1000, seed=i, avoid=[MSPI])
        if second_cut is not None:
            seq = plant(seq, second_cut, MSPI)
        alleles.append((f't{i // 2}p:one:a{i % 2 + 1} cig=1000M', seq))
    return alleles


def read_records(path, lines_per_read):
    '''Returns a list with the lines of each read.'''
    with gzip.open(path, 'rt') as fh:
        lines = fh.read().splitlines()
    assert len(lines) % lines_per_read == 0
    return [ lines[i:i+lines_per_read] for i in range(0, len(lines), lines_per_read) ]


@pytest.mark.parametrize('n_alleles, coverage, expected', [(0, 20, 0), (10, 20, 100), (11, 20, 110), (1, 20, 10), (4, 2.5, 5)])
def test_number_of_reads(n_alleles, coverage, expected):
    assert ri.target_reads(n_alleles, coverage) == expected


def test_sdrad_templates():
    opts = library()
    alleles = make_alleles()
    templates = [ ri.sample_a_template(alleles, opts) for _ in range(2000) ]
    assert { allele for allele, _ in templates } == set(alleles)
    sizes = np.array([ size for _, size in templates ])
    assert sizes.min() >= opts.rlen
    assert abs(sizes.mean() - opts.ins_mu) < 5 * opts.ins_sig / 2000 ** 0.5


def test_ddrad_templates():
    '''Inserts end after the remainder of the second cutsite. Alleles without this cutsite are not used.'''
    opts = library('ddRAD')
    alleles = make_alleles(2, second_cut=300)
    alleles.append(('t9p:one:a1 cig=1000M', random_sequence(1000, seed=99, avoid=[MSPI])))
    templates = [ ri.sample_a_template(alleles, opts) for _ in range(200) ]
    assert { size for _, size in templates } == {300 + len(opts.renz_2.remainder)}
    assert { allele for allele, _ in templates } == set(alleles[:-1])


@pytest.mark.parametrize('library_type', ['sdRAD', 'ddRAD'])
@pytest.mark.parametrize('barcodes', [(5, 0), (0, 8)])
@pytest.mark.parametrize('out_fmt', ['fasta', 'fastq'])
def test_reads_match_alleles(tmp_path, library_type, barcodes, out_fmt):
    '''Without errors, read 1 is the start of the allele, and read 2 is the reverse complement of the end of an insert.'''
    opts = library(library_type, barcode_len=barcodes[0], barcode2_len=barcodes[1], read_len=100, output_format=out_fmt)
    alleles = make_alleles(second_cut=300)
    ri.sequence_sample('one', str(tmp_path), alleles, opts)
    suffix, first, n_lines = {'fasta' : ('fa', '>', 2), 'fastq' : ('fq', '@', 4)}[out_fmt]
    reads1, reads2 = ( read_records(tmp_path / f'one.{i}.{suffix}.gz', n_lines) for i in (1, 2) )
    assert len(reads1) == len(reads2) == 50
    sequences = { header.split(' ')[0] : seq for header, seq in alleles }
    for clone_i, (read1, read2) in enumerate(zip(reads1, reads2)):
        name = read1[0].removeprefix(first).removesuffix('/1')
        assert read2[0] == f'{first}{name}/2'
        allele, cigar, clone, duplicate = name.rsplit(':', 3)
        assert (clone, duplicate) == (str(clone_i + 1), '1')
        seq = sequences[allele]
        assert (len(read1[1]), len(read2[1])) == (100 - barcodes[0], 100 - barcodes[1])
        assert seq.startswith(read1[1])
        end = seq.find(ri.rev_comp(read2[1])) + len(read2[1])
        assert end >= 100
        gap = end - len(read1[1]) - len(read2[1])
        assert cigar == (f'{len(read1[1])}M{gap}N{len(read2[1])}M' if gap > 0 else f'{end}M')
        if library_type == 'ddRAD':
            assert end == 303
        if out_fmt == 'fastq':
            assert [ read[2:] for read in (read1, read2) ] == [ ['+', 'F' * len(read[1])] for read in (read1, read2) ]


def test_sequencing_errors():
    '''Error rate at each position, which increases from the start to the end of the sequence.'''
    opts = library(read_len=100, ierr=0.01, ferr=0.2)
    seq = random_sequence(100, seed=1)
    n = 5000
    errors = sum( np.array([ a != b for a, b in zip(ri.seq_error(seq, opts.err_probs), seq) ], dtype=int) for _ in range(n) )
    expected = np.linspace(0.01, 0.2, 100)
    assert np.all(np.abs(errors / n - expected) < 5 * np.sqrt(expected * (1 - expected) / n))


@pytest.mark.parametrize('barcodes', [(0, 0), (5, 0), (0, 8), (6, 6)])
def test_errors_along_reads(barcodes):
    '''In both reads, errors increase from the start to the end. The barcode has the first positions.'''
    opts = library(read_len=100, ierr=0.01, ferr=0.2, barcode_len=barcodes[0], barcode2_len=barcodes[1])
    seq = random_sequence(1000, seed=1)
    n = 5000
    pairs = [ ri.sequence_read_pair(('t0p:one:a1 cig=1000M', seq), 400, opts) for _ in range(n) ]
    for read_i, (barcode_len, template) in enumerate(zip(barcodes, (seq, ri.rev_comp(seq[:400])))):
        reads = np.array([ list(pair[read_i]) for pair in pairs ])
        assert reads.shape == (n, 100 - barcode_len)
        errors = (reads != np.array(list(template[:100 - barcode_len]))).mean(axis=0)
        expected = np.linspace(0.01, 0.2, 100)[barcode_len:]
        assert np.all(np.abs(errors - expected) < 5 * np.sqrt(expected * (1 - expected) / n))


@pytest.mark.parametrize('out_fmt, suffix', [('fasta', 'fa'), ('fastq', 'fq')])
@pytest.mark.parametrize('n_alleles', [0, 1])
def test_samples_with_few_alleles(tmp_path, out_fmt, suffix, n_alleles):
    '''One allele has half of the coverage of a locus. Without alleles, the files are empty.'''
    ri.sequence_sample('one', str(tmp_path), make_alleles()[:n_alleles], library(output_format=out_fmt))
    for i in (1, 2):
        assert len(read_records(tmp_path / f'one.{i}.{suffix}.gz', {'fa' : 2, 'fq' : 4}[suffix])) == 5 * n_alleles


@pytest.mark.parametrize('barcodes', [(0, 0), (5, 8)])
def test_pcr_mutations(barcodes):
    '''One substitution, in the positions of the reads, without those lost to the barcodes.'''
    opts = library(read_len=100, barcode_len=barcodes[0], barcode2_len=barcodes[1])
    seq = random_sequence(1000, seed=1)
    positions = set()
    for _ in range(3000):
        mutated = ri.introduce_pcr_mutation(seq, 400, opts)
        assert len(mutated) == len(seq)
        changed = [ i for i, (a, b) in enumerate(zip(mutated, seq)) if a != b ]
        assert len(changed) == 1
        positions.add(changed[0])
    assert positions == set(range(100 - barcodes[0])) | set(range(300 + barcodes[1], 400))


def test_clones(tmp_path, monkeypatch):
    '''The reads of a clone are from the same template. The last ones share a PCR mutation.'''
    pcr_opts = ri.PCRDups()
    monkeypatch.setattr(pcr_opts, 'determine_seq_clone_size_error', lambda: (4, 2))
    ri.sequence_sample('one', str(tmp_path), make_alleles(1), library(coverage=10), pcr_opts=pcr_opts)
    pairs = list(zip(*( read_records(tmp_path / f'one.{i}.fa.gz', 2) for i in (1, 2) )))
    # Three clones are needed to reach 10 reads
    assert [ read1[0].rsplit(':', 2)[1:] for read1, _ in pairs ] == [ [str(c), f'{d}/1'] for c in (1, 2, 3) for d in (1, 2, 3, 4) ]
    for i in range(0, 12, 4):
        ok, ok_2, mutated, mutated_2 = [ (read1[1], read2[1]) for read1, read2 in pairs[i:i+4] ]
        assert ok == ok_2 and mutated == mutated_2
        # The mutation is in both reads if they overlap
        assert sum( a != b for a, b in zip(''.join(ok), ''.join(mutated)) ) in (1, 2)


def test_library_is_repeatable(tmp_path):
    '''One pair of files per sample. The reads of a sample do not depend on the other samples.'''
    (tmp_path / 'alleles').mkdir()
    for sample in ('one', 'two'):
        with gzip.open(tmp_path / f'alleles/{sample}.alleles.fa.gz', 'wt') as fasta:
            for header, seq in make_alleles():
                fasta.write(f'>{header}\n{seq}\n')
    reads = []
    for i, samples in enumerate((['one', 'two'], ['two'])):
        (tmp_path / 'popmap.tsv').write_text(''.join( f'{sample}\tpop0\n' for sample in samples ))
        ri.sequence_library(str(tmp_path / f'reads{i}'), str(tmp_path / 'popmap.tsv'), str(tmp_path / 'alleles'), library(), seed=1)
        assert sorted( path.name for path in (tmp_path / f'reads{i}').iterdir() ) == [ f'{s}.{r}.fa.gz' for s in samples for r in (1, 2) ]
        reads.append(read_records(tmp_path / f'reads{i}/two.2.fa.gz', 2))
    assert reads[0] == reads[1]


@pytest.mark.parametrize('pcr_opts', [dict(), dict(pcr_cycles=12, deco_ratio=2.0, pol_error=1e-4)], ids=['no_pcr', 'pcr'])
def test_reported_reads(tmp_path, capsys, pcr_opts):
    '''The numbers in the log are those in the files, and the PCR duplicates have the expected rate.'''
    sequences = { f't{i}p' : random_sequence(1000, seed=i) for i in range(1, 41) }
    (tmp_path / 'popmap.tsv').write_text('one\tpop1\ntwo\tpop1\n')
    for sample, n_loci in (('one', 40), ('two', 20)):
        with gzip.open(tmp_path / f'{sample}.alleles.fa.gz', 'wt') as fasta:
            for locus in list(sequences)[:n_loci]:
                fasta.write(''.join( f'>{locus}:{sample}:a{allele} cig=1000M\n{sequences[locus]}\n' for allele in (1, 2) ))
    opts = ri.LibraryOptions(coverage=100, read_len=100)
    pcr = ri.PCRDups(**pcr_opts, library_opts=opts, seed=1)
    ri.sequence_library(str(tmp_path / 'reads'), str(tmp_path / 'popmap.tsv'), str(tmp_path), opts, pcr_opts=pcr, seed=1)
    log = capsys.readouterr().out
    n_reads, n_duplicates = [], 0
    for sample in ('one', 'two'):
        with gzip.open(tmp_path / f'reads/{sample}.1.fa.gz', 'rt') as fasta:
            names = [ line.split('/')[0] for line in fasta if line.startswith('>') ]
        n_reads.append(len(names))
        n_duplicates += sum( not name.endswith(':1') for name in names )
    total = sum(n_reads)
    assert f'Sequenced {total:,} read pairs in 2 samples.' in log
    assert f'PCR duplicates: {n_duplicates:,} ({n_duplicates / total:.2%})' in log
    assert f'{total / 2:,.1f} read pairs (range: {min(n_reads):,} - {max(n_reads):,})' in log
    assert n_duplicates / total == pytest.approx(pcr.perc_duplicates, abs=0.02)
    assert ('With PCR errors: 0 ' in log) == (len(pcr_opts) == 0)


def test_warning_for_samples_without_reads(tmp_path, capsys):
    (tmp_path / 'popmap.tsv').write_text('one\tpop1\n')
    gzip.open(tmp_path / 'one.alleles.fa.gz', 'wt').close()
    ri.sequence_library(str(tmp_path / 'reads'), str(tmp_path / 'popmap.tsv'), str(tmp_path), seed=1)
    log = capsys.readouterr().out
    assert 'Sequenced 0 read pairs in 1 samples.' in log and 'Warning: 1 samples do not have any reads.' in log
