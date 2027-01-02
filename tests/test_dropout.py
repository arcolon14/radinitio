'''
Allele dropout at the level of the reads.
'''
import gzip

import radinitio as ri


def test_read_dropout(tmp_path):
    names = {'one' : ['t01p:one:a1:150M50N150M:1:1', 't01p:one:a1:150M50N150M:1:2', 't01p:one:a1:150M50N150M:2:1', 't01p:one:a2:150M50N150M:3:1', 't10n:one:a2:150M50N150M:4:1'],
             'two' : ['t01p:two:a2:150M50N150M:1:1', 't01p:two:a2:150M50N150M:2:1']}
    for sample, reads in names.items():
        with gzip.open(tmp_path / f'{sample}.1.fa.gz', 'wt') as fasta:
            fasta.write(''.join( f'>{name}/1\nACGT\n' for name in reads ))
    # The second read of the first clone is a duplicate
    assert [ str(read) for read in ri.extract_sample_reads('one', str(tmp_path)) ] == [
        't1p\tone\t0\t1', 't1p\tone\t0\t2', 't1p\tone\t1\t3', 't10n\tone\t1\t4']
    assert ri.extract_reads_all_samples(['one', 'two'], str(tmp_path)) == {'t1p' : [[2, 0], [1, 2]], 't10n' : [[0, 0], [1, 0]]}
    ri.write_read_dropout_log(['one', 'two'], str(tmp_path), str(tmp_path), min_cov=2)
    assert (tmp_path / 'dropped_alleles_reads.tsv').read_text() == \
        'allele_id\tone\ttwo\nt10n_a1\t1\t1\nt10n_a2\t1\t1\nt1p_a1\t0\t1\nt1p_a2\t1\t0\n'
