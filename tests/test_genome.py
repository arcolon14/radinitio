'''
Loading the genome, and the list of chromosomes.
'''
import gzip
import random

import pytest

import radinitio as ri


def load(tmp_path, text, name='genome.fa', **options):
    path = tmp_path / name
    with gzip.open(path, 'wt') if name.endswith('.gz') else open(path, 'w') as fasta:
        fasta.write(text)
    return { name : chromosome.seq for name, chromosome in ri.load_genome(str(path), **options).items() }


FASTA = '''# comment
>chr1 description of the sequence
ACGT

acgtn
>chr2
GG
>chr3\tother
TTTT
'''


@pytest.mark.parametrize('name', ['genome.fa', 'genome.fa.gz'])
def test_load_genome(tmp_path, capsys, name):
    assert load(tmp_path, FASTA, name) == {'chr1' : 'ACGTACGTN', 'chr2' : 'GG', 'chr3' : 'TTTT'}
    log = capsys.readouterr().out
    assert 'Read 3 sequences' in log and 'Loaded 3 chromosome' in log


def test_select_sequences(tmp_path, capsys):
    '''By name and length. This includes the last sequence, which is not followed by a header.'''
    assert list(load(tmp_path, FASTA, min_seq_len=4)) == ['chr1', 'chr3']
    assert list(load(tmp_path, FASTA, min_seq_len=5)) == ['chr1']
    assert list(load(tmp_path, FASTA, chrom_selection=['chr3', 'chr2'])) == ['chr2', 'chr3']
    assert list(load(tmp_path, FASTA, chrom_selection=['chr3', 'chr2'], min_seq_len=4)) == ['chr3']
    assert 'Read 3 sequences from the input FASTA.\n    Loaded 1 chromosome' in capsys.readouterr().out


def test_invalid_characters(tmp_path):
    text = '>chr1\nACGT\n>chr2\nACRT\n'
    with pytest.raises(SystemExit, match='non-canonical characters'):
        load(tmp_path, text)
    # Only the selected sequences are checked
    assert load(tmp_path, text, chrom_selection=['chr1']) == {'chr1' : 'ACGT'}


def test_chromosome():
    chromosome = ri.Chromosome('chr1', 'ACGT' * 500)
    assert chromosome.len == 2000 and chromosome.rec is None
    assert str(chromosome) == 'chr1 : 2,000 bp : None'


def test_chromosome_list(tmp_path, capsys):
    path = tmp_path / 'chromosomes.txt'
    path.write_text('# comment\nchr2 \n\n\tchr1\n')
    assert ri.parse_chrom_file(str(path)) == ['chr2', 'chr1']
    assert capsys.readouterr().out == ''
    path.write_text('>chr1\n')
    assert ri.parse_chrom_file(str(path)) == ['>chr1']
    output = capsys.readouterr()
    assert "'>' found" in output.out and "'>' found" in output.err


@pytest.mark.parametrize('line', ['chr1 chr2', 'chr1\t1e-8', 'chr1;chr2', 'chr1, chr2'])
def test_wrong_chromosome_list(tmp_path, line):
    path = tmp_path / 'chromosomes.txt'
    path.write_text(line + '\n')
    with pytest.raises(SystemExit, match='single column'):
        ri.parse_chrom_file(str(path))
    with pytest.raises(SystemExit, match='not found'):
        ri.parse_chrom_file(str(tmp_path / 'other.txt'))


def test_fix_genome_bases(tmp_path):
    random.seed(1)
    ambiguous = {'R' : 'AG', 'Y' : 'CT', 'S' : 'CG', 'W' : 'AT', 'K' : 'GT', 'M' : 'AC', 'B' : 'CGT',
                 'D' : 'AGT', 'H' : 'ACT', 'V' : 'ACG', 'U' : 'T', 'N' : 'N', 'X' : 'N', 'A' : 'A'}
    seq = ''.join(ambiguous) * 100
    genome = {'chr1' : ri.Chromosome('chr1', seq), 'chr2' : ri.Chromosome('chr2', 'ACGT')}
    ri.fix_genome_bases(genome, str(tmp_path / 'fixed.fa'), line_width=50)
    fixed = ri.load_genome(str(tmp_path / 'fixed.fa.gz'))
    assert fixed['chr2'].seq == 'ACGT'
    for character, bases in ambiguous.items():
        assert { new for old, new in zip(seq, fixed['chr1'].seq, strict=True) if old == character } == set(bases)
    with gzip.open(tmp_path / 'fixed.fa.gz', 'rt') as fasta:
        assert { len(line.strip()) for line in list(fasta)[1:28] } == {50}
