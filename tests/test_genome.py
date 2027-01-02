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
    with pytest.raises(SystemExit, match=r"genome FASTA \(.*genome.fa\): non-canonical characters(.|\n)*Characters: 'R'\n *Sequences: chr2\n"):
        load(tmp_path, text)
    # Only the selected sequences are checked
    assert load(tmp_path, text, chrom_selection=['chr1']) == {'chr1' : 'ACGT'}


@pytest.mark.parametrize('text, message', [
    ('', 'does not have any sequences'),
    ('# comment\n', 'does not have any sequences'),
    ('ACGT\n>chr1\nACGT\n', 'line 1 is before the first header'),
    ('>chr1\nACGT\n>\nACGT\n', 'the header in line 3 does not have an ID'),
    ('>chr1 a\nACGT\n>chr1 b\nAC\n>chr2\nA\n', 'several sequences have the same ID.*: chr1$'),
    ('>chr1\n>chr2\nACGT\n>chr3\n', 'these sequences are empty: chr1, chr3$'),
])
def test_errors_in_the_fasta(tmp_path, text, message):
    '''The message has the name of the file.'''
    with pytest.raises(SystemExit, match=r'^Error in the genome FASTA \(.*genome.fa\): .*' + message):
        load(tmp_path, text)


def test_slashes_in_ids(tmp_path):
    '''They are file names. They do not matter in other sequences, or after the ID.'''
    path = tmp_path / 'genome.fa'
    path.write_text('>chr1 a/b\nACGT\n>chr2/a\nACGT\n')
    with pytest.raises(SystemExit, match=r"genome FASTA \(.*genome.fa\): sequence IDs cannot have a '/'.*: chr2/a\n"):
        ri.load_genome(str(path))
    with pytest.raises(SystemExit, match="cannot have a '/'"):
        ri.load_genome(str(path), ['chr2/a'])
    assert list(ri.load_genome(str(path), ['chr1'])) == ['chr1']


def test_problems_in_other_sequences(tmp_path):
    '''Repeated and empty sequences do not matter if they are not selected, or are too short.'''
    text = '>chr1\nACGT\n>chr2\nAC\n>chr2\nAC\n>chr3\n'
    assert load(tmp_path, text, chrom_selection=['chr1']) == {'chr1' : 'ACGT'}
    assert load(tmp_path, '>chr1\nACGT\n>chr3\n', min_seq_len=2) == {'chr1' : 'ACGT'}


def test_ids_missing_in_the_genome(tmp_path):
    with pytest.raises(SystemExit, match=r'^Error in the chromosome list: 2 of its 3 IDs are not in the genome FASTA \(.*genome.fa\): Chr1, chr9\n.* has: chr1, chr2, chr3$'):
        load(tmp_path, FASTA, chrom_selection=['chr9', 'chr2', 'Chr1'])
    with pytest.raises(SystemExit, match='chr1,chr2\n(.|\n)*write one per line'):
        load(tmp_path, FASTA, chrom_selection=['chr1,chr2'])
    # Some assemblies have commas in their IDs
    assert load(tmp_path, '>scaffold1,size4\nACGT\n', chrom_selection=['scaffold1,size4']) == {'scaffold1,size4' : 'ACGT'}


def test_all_sequences_too_short(tmp_path):
    with pytest.raises(SystemExit, match='minimum length .* of 1,000 bp'):
        load(tmp_path, FASTA, min_seq_len=1000)


def test_ids_in_messages():
    assert ri.join_ids(['a', 'b']) == 'a, b'
    assert ri.join_ids([ str(i) for i in range(8) ]) == '0, 1, 2, 3, 4, and 3 more'


def test_chromosome():
    chromosome = ri.Chromosome('chr1', 'ACGT' * 500)
    assert chromosome.len == 2000 and chromosome.rec is None
    assert str(chromosome) == 'chr1 : 2,000 bp : None'


def test_chromosome_list(tmp_path, capsys):
    path = tmp_path / 'chromosomes.txt'
    path.write_text('# comment\nchr2 \n\n\tchr1\n')
    assert ri.parse_chrom_file(str(path)) == ['chr2', 'chr1']
    assert capsys.readouterr().out == ''
    for text, message in (('>chr1\nchr2\n', "'>' .* must be removed: >chr1$"), ('# comment\n', 'does not have any IDs')):
        path.write_text(text)
        with pytest.raises(SystemExit, match=r'^Error in the chromosome list \(.*chromosomes.txt\): .*' + message):
            ri.parse_chrom_file(str(path))


@pytest.mark.parametrize('line', ['chr1 chr2', 'chr1\t1e-8', 'chr1;chr2', 'chr1, chr2'])
def test_wrong_chromosome_list(tmp_path, line):
    path = tmp_path / 'chromosomes.txt'
    path.write_text('# comment\n' + line + '\n')
    with pytest.raises(SystemExit, match=r'chromosome list \(.*chromosomes.txt\): line 2 has more than one column'):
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


@pytest.mark.parametrize('name', ['zebra.fa.gz', 'zebra.fa', 'fixed.gz.gz'])
def test_path_of_the_fixed_genome(tmp_path, name):
    '''Only the extension is removed, and existing files are not replaced.'''
    genome = {'chr1' : ri.Chromosome('chr1', 'ACGT')}
    ri.fix_genome_bases(genome, str(tmp_path / name))
    expected = name if name.endswith('.gz') else f'{name}.gz'
    assert [ path.name for path in tmp_path.iterdir() ] == [expected]
    with pytest.raises(SystemExit, match='already exists'):
        ri.fix_genome_bases(genome, str(tmp_path / name))


def test_relative_path_of_the_fixed_genome(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    ri.fix_genome_bases({'chr1' : ri.Chromosome('chr1', 'ACGT')}, './genome.fa.gz')
    assert (tmp_path / 'genome.fa.gz').exists()


@pytest.mark.parametrize('name, compress', [('genome.fa', True), ('genome.fa.gz', False), ('genome.gzip', True)])
def test_wrong_extension(tmp_path, name, compress):
    '''Gzipped files are found from their contents.'''
    path = tmp_path / name
    path.write_bytes(gzip.compress(FASTA.encode()) if compress else FASTA.encode())
    assert set(ri.load_genome(str(path))) == {'chr1', 'chr2', 'chr3'}
