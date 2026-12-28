'''
Compare the output of seeded runs with a saved baseline, to show that a refactor does not
change any result.

The baseline has a checksum for each output file. Results depend on the versions of the
packages below, so the tests are skipped if they do not match those of the baseline.

When a change in the results is expected, save a new baseline and commit it along with
the change:

    pytest tests/test_baseline.py --update-baseline
'''
import hashlib
import importlib.metadata
import json
import pathlib

import pytest

from helpers import plant, random_sequence, read_outputs, run_command, write_fasta

BASELINE = pathlib.Path(__file__).with_name('baseline.json')
PACKAGES = ['decoratio', 'msprime', 'numpy', 'scipy', 'tskit']

COMMON = ['--enz', 'EcoRI', '--n-seq-indv', 2, '--coverage', 3, '--seed', 1]
# Many variants, including indels
VARIANTS = ['--genome-mut-rate', 3e-7, '--mut-indel-prob', 0.2]
RUNS = {
    'sdrad' : [*VARIANTS],
    'sdrad_defaults_one_pop' : ['--n-pops', 1],
    'sdrad_fastq' : ['--read-out-fmt', 'fastq', '--lib-bar1-len', 7, '--lib-bar2-len', 6, *VARIANTS],
    'sdrad_inheff' : ['--pcr-model', 'inheff', '--pcr-cycles', 8, '--pcr-deco-ratio', 1.0, '--pcr-pol-error', 1e-4],
    'sdrad_inheffbeta' : ['--pcr-model', 'inheffbeta', '--pcr-cycles', 8, '--pcr-deco-ratio', 1.0, '--pcr-pol-error', 1e-4],
    'sdrad_lognormal' : ['--pcr-model', 'lognormal', '--pcr-deco-ratio', 1.0],
    'sdrad_logskewnormal' : ['--pcr-model', 'logskewnormal', '--pcr-deco-ratio', 1.0],
    'sdrad_ts' : ['--mut-subs-model', 'ts', *VARIANTS],
    'sdrad_tv' : ['--mut-subs-model', 'tv', *VARIANTS],
    'ddrad' : ['--library-type', 'ddRAD', *VARIANTS],
    'ddrad_insert_range' : ['--library-type', 'ddRAD', '--enz2', 'MseI', '--min-insert', 200, '--max-insert', 600, *VARIANTS],
    'min_seq_len' : ['--min-seq-len', 5000],
    'tally' : ['--tally-rad-loci'],
    'tally_ddrad' : ['--tally-rad-loci', '--library-type', 'ddRAD'],
}


@pytest.fixture(scope='module')
def genome(tmp_path_factory):
    '''Genome with loci that are kept, and with all the reasons to remove them.'''
    seqs = {}
    for i, chrom in enumerate(['chr1', 'chr2']):
        seq = random_sequence(20000, seed=30+i, avoid=['GAATTC'])
        # The first cutsite is too close to the end, and the second and third are too close together
        for position in (500, 3000, 3700, 6500, 9500, 12500, 15500, 18000):
            seq = plant(seq, position, 'GAATTC')
        # Next to one locus with too many Ns, and one with a few
        seq = plant(seq, 9800, 'N' * 400)
        seq = plant(seq, 12800, 'N' * 20)
        seqs[chrom] = seq
    seqs['scaffold_1'] = random_sequence(3000, seed=32, avoid=['GAATTC'])
    path = tmp_path_factory.mktemp('genome') / 'genome.fa.gz'
    write_fasta(path, seqs)
    return path


@pytest.mark.parametrize('name', RUNS)
def test_output_matches_baseline(name, genome, tmp_path, request):
    update = request.config.getoption('--update-baseline')
    versions = { package : importlib.metadata.version(package) for package in PACKAGES }
    baseline = json.loads(BASELINE.read_text()) if BASELINE.exists() else {}
    if not update and versions != baseline['versions']:
        needed = ' '.join( f'{package}=={version}' for package, version in baseline['versions'].items() )
        pytest.skip(f'the baseline needs other package versions: pip install {needed}')
    outputs = read_outputs(run_command(tmp_path / 'run', '--genome', genome, *COMMON, *RUNS[name]))
    checksums = { file : hashlib.sha256(text.encode()).hexdigest()[:16] for file, text in outputs.items() }
    if update:
        runs = baseline.get('runs', {}) if baseline.get('versions') == versions else {}
        runs[name] = checksums
        runs = { run : runs[run] for run in RUNS if run in runs }
        BASELINE.write_text(json.dumps({'versions' : versions, 'runs' : runs}, indent=1) + '\n')
        return
    expected = baseline['runs'][name]
    different = sorted( file for file in set(checksums) | set(expected) if checksums.get(file) != expected.get(file) )
    assert not different, 'these files do not match the baseline'
