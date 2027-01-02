'''
Command-line options, their documentation, and functions shared by the stages of the pipeline.
'''
import gzip
import argparse
import re
import sys
from pathlib import Path
from unittest import mock

import pytest

import radinitio as ri
import radinitio.__main__ as command
from helpers import plant, random_sequence, read_outputs, run_command, write_fasta

README = Path(__file__).parent.parent / 'README.md'


@pytest.fixture(scope='module')
def genome(tmp_path_factory):
    path = tmp_path_factory.mktemp('genome') / 'genome.fa.gz'
    write_fasta(path, {'chr1' : plant(random_sequence(8000, seed=1, avoid=['CCTGCAGG']), 4000, 'CCTGCAGG')})
    return path


def parse(genome, out_dir, *options):
    argv = ['radinitio', '--genome', str(genome), '--out-dir', str(out_dir)] + [ str(option) for option in options ]
    with mock.patch.object(sys, 'argv', argv):
        return command.parse_args()


def documented_options(text, pattern):
    '''Returns { option : default value }, from the start of each item.'''
    options = {}
    for item in re.split(r'\n(?=\s*`?-)', text):
        match = re.match(pattern, item)
        if match:
            default = re.search(r"\(default = [`']?([^)`']*)", item)
            options[match[1]] = default[1] if default else None
    return options


@pytest.fixture(scope='module')
def parser_options(genome, tmp_path_factory):
    '''Options of the parser, and their values without any options.'''
    parsers = []
    parse_args = argparse.ArgumentParser.parse_args
    def save_parser(parser):
        parsers.append(parser)
        return parse_args(parser)
    with mock.patch.object(argparse.ArgumentParser, 'parse_args', save_parser):
        args = parse(genome, tmp_path_factory.mktemp('out'))
    actions = { string : action.dest for action in parsers[0]._actions for string in action.option_strings if string.startswith('--') }
    return { option : getattr(args, dest, None) for option, dest in actions.items() }


@pytest.mark.parametrize('source', ['help', 'README'])
def test_documented_options(parser_options, source):
    '''All the options are documented, with the default values of the code.'''
    if source == 'help':
        documented = documented_options(command.usage, r'\s*(?:-\w, )?(--[\w-]+)')
        missing = set()
    else:
        documented = documented_options(README.read_text(), r'`(?:-\w`, `)?(--[\w-]+)`')
        missing = {'--version'}
    assert set(documented) == set(parser_options) - missing
    for option, default in documented.items():
        if default is None or option == '--seed':
            continue
        value = parser_options[option]
        assert (float(default) if isinstance(value, (int, float)) else default) == (value if value is not None else 'None'), option


def test_options_reach_the_simulation(genome, tmp_path):
    args = parse(genome, tmp_path, '--library-type', 'ddRAD', '--enz', 'EcoRI', '--min-insert', 200, '--max-insert', 400, '--coverage', 7,
                 '--read-length', 100, '--lib-bar1-len', 3, '--lib-bar2-len', 4, '--lib-5-error', 0.02, '--lib-3-error', 0.03,
                 '--lib-base-len', 900, '--lib-min-dist', 950, '--lib-max-prop-n', 0.2, '--read-out-fmt', 'FASTQ',
                 '--mut-kappa', 4, '--mut-indel-prob', 0.05, '--pcr-model', 'lognormal', '--pcr-lognormal-sd', 0.3, '--pcr-deco-ratio', 0.5, '--seed', 1)
    library = command.get_library_opts(args)
    assert (library.type, library.renz_1.name, library.renz_2.name) == ('ddrad', 'EcoRI', 'MspI')
    assert (library.ins_min, library.ins_max, library.cov, library.rlen) == (200, 400, 7, 100)
    assert (library.bar_len, library.bar2_len, library.ierr, library.ferr) == (3, 4, 0.02, 0.03)
    assert (library.base_len, library.min_dist, library.max_n_prop, library.out_fmt) == (900, 950, 0.2, 'fastq')
    pcr = command.get_pcr_opts(args, library)
    assert (pcr.ampl_model, pcr.ratio) == ('lognormal:0.3', 0.5)
    assert str(command.get_mutation_opts(args)) == str(ri.MutationModel(kappa=4, indel_prob=0.05))


@pytest.mark.parametrize('options, message', [
    (['--chromosomes', 'missing.txt'], "'missing.txt' not found"),
    (['--mut-kappa', '0'], 'must be larger than 0'),
    (['--mut-kappa', '2', '--mut-subs-model', 'ts'], 'cannot be used together'),
    (['--samples', 'pop1=1', '--n-seq-indv', '2'], 'cannot be used together'),
    (['--demography', 'founder', '--n-pops', '3'], 'only applies to the island model'),
    (['--pcr-deco-ratio', '0.1'], '--pcr-deco-ratio is not used, since there is no PCR.*--pcr-cycles'),
    (['--pcr-cycles', '12', '--pcr-lognormal-sd', '0.2'], 'does not apply to the inheff'),
    (['--pcr-model', 'lognormal', '--pcr-cycles', '12'], '--pcr-cycles does not apply to the lognormal'),
    (['--pcr-model', 'lognormal', '--pcr-lognormal-skew', '1'], 'does not apply'),
    (['--pcr-model', 'inheff', '--pcr-cycles', '12', '--pcr-lognormal-sd', '0.2'], 'does not apply'),
    (['--make-pop-sim-dir', '.'], 'only used with --make-library-seq'),
    (['--genome-rec-rate', '-1'], 'must be 0 or more'),
])
def test_invalid_options(genome, tmp_path, options, message):
    with pytest.raises(SystemExit, match=message):
        parse(genome, tmp_path, *options)


@pytest.mark.parametrize('options, model, cycles', [
    ([], None, 0),
    (['--pcr-cycles', 0], None, 0),
    (['--pcr-cycles', 0, '--pcr-inheff-mean', 0.5], None, 0),
    (['--pcr-cycles', 12], 'inheff:12:0.7:0.1', 12),
    (['--pcr-cycles', 12, '--pcr-inheff-mean', 0.5], 'inheff:12:0.5:0.1', 12),
    (['--pcr-cycles', 12, '--pcr-model', 'inheffbeta'], 'inheffbeta:12:0.7:0.1', 12),
    (['--pcr-model', 'lognormal'], 'lognormal:0.2', None),
])
def test_default_pcr_model(genome, tmp_path, options, model, cycles):
    '''There is no PCR without cycles, and `inheff` is the default model with them.'''
    args = parse(genome, tmp_path, *options)
    pcr = command.get_pcr_opts(args, command.get_library_opts(args))
    assert (pcr.ampl_model, pcr.pcr_cyc) == (model, cycles)
    assert (pcr.perc_duplicates > 0) == (model is not None)


@pytest.mark.parametrize('option', ['--pcr-cycles', '--min-insert', '--max-insert'])
def test_options_that_are_not_integers(genome, tmp_path, capsys, option):
    with pytest.raises(SystemExit):
        parse(genome, tmp_path, option, '12.5')
    assert f"{option}: invalid int value: '12.5'" in capsys.readouterr().err


@pytest.mark.parametrize('name', ['ref_loci_vars', 'popmap.tsv'])
def test_previous_results_are_kept(genome, tmp_path, name):
    '''The run stops before replacing the log.'''
    (tmp_path / 'radinitio.log').write_text('Random seed: 5\n')
    (tmp_path / name).mkdir()
    argv = ['radinitio', '--genome', str(genome), '--out-dir', str(tmp_path)]
    with mock.patch.object(sys, 'argv', argv), pytest.raises(SystemExit, match=f'already has the results of a previous run.*: {name}'):
        command.main()
    assert (tmp_path / 'radinitio.log').read_text() == 'Random seed: 5\n'


def test_run_again_after_an_input_error(genome, tmp_path):
    '''Errors in the input files do not leave any results, so the same directory can be used.'''
    path = tmp_path / 'chromosomes.txt'
    path.write_text('missing\n')
    out_dir = tmp_path / 'out'
    options = ('--genome', genome, '--chromosomes', path, '--n-seq-indv', 1, '--coverage', 1, '--seed', 1)
    with pytest.raises(SystemExit, match='not in the genome'):
        run_command(out_dir, *options)
    assert [ file.name for file in out_dir.iterdir() ] == ['radinitio.log']
    path.write_text('chr1\n')
    with mock.patch.object(sys, 'argv', ['radinitio', '--out-dir', str(out_dir), *map(str, options)]):
        command.main()
    assert 'completed' in (out_dir / 'radinitio.log').read_text()


def test_command_in_the_log(genome, tmp_path, capsys):
    '''With quotes if needed. Options that are not used by the stage have a warning.'''
    out_dir = run_command(tmp_path / 'my out', '--genome', genome, '--tally-rad-loci', '--n-pops', 3, '--seed', 1)
    log = (out_dir / 'radinitio.log').read_text()
    assert f"Command: radinitio --out-dir '{out_dir}' --genome {genome} --tally-rad-loci --n-pops 3 --seed 1\n" in log
    message = 'Warning: --tally-rad-loci does not use these options: --n-pops\n'
    assert message in log and message in capsys.readouterr().err


def test_missing_paths(genome, tmp_path):
    with pytest.raises(SystemExit, match='not found'):
        parse(tmp_path / 'genome.fa', tmp_path)
    with pytest.raises(SystemExit, match='output directory does not exist'):
        parse(genome, tmp_path / 'other')


@pytest.mark.parametrize('stage, name, directories', [
    ('--make-population', 'make_population', ['msprime_variants', 'ref_loci_vars']),
    ('--tally-rad-loci', 'tally_rad_loci', ['ref_loci_vars']),
    ('--simulate-all', 'simulate', ['msprime_variants', 'rad_alleles', 'rad_reads', 'ref_loci_vars']),
])
def test_stages(genome, tmp_path, stage, name, directories):
    '''Each stage makes its own files, reports to the log, and restores the output of the program.'''
    stdout = sys.stdout
    out_dir = run_command(tmp_path / 'out', '--genome', genome, '--n-seq-indv', 1, '--coverage', 1, '--seed', 1, stage)
    assert sys.stdout is stdout
    assert sorted( path.name for path in out_dir.iterdir() if path.is_dir() ) == directories
    log = (out_dir / 'radinitio.log').read_text()
    assert f'radinitio.{name} started on' in log
    assert f'radinitio.{name} completed' in log.splitlines()[-1]
    assert ('Random seed: 1' in log) == (name != 'tally_rad_loci')


@pytest.mark.parametrize('stage', ['--tally-rad-loci', '--simulate-all'])
def test_genome_without_loci(tmp_path, stage):
    '''The tally reports 0 loci. The library stops with a clear error, which is also in the log.'''
    genome = tmp_path / 'genome.fa.gz'
    write_fasta(genome, {'chr1' : random_sequence(5000, seed=1, avoid=['GAATTC'])})
    args = (tmp_path / 'out', '--genome', genome, '--enz', 'EcoRI', '--n-seq-indv', 1, '--seed', 1, stage)
    if stage == '--tally-rad-loci':
        run_command(*args)
    else:
        with pytest.raises(SystemExit, match='No RAD loci were retained'):
            run_command(*args)
    log = (tmp_path / 'out/radinitio.log').read_text()
    assert 'Retained 0 loci' in log
    assert ('Error: No RAD loci were retained' in log) == (stage == '--simulate-all')


def test_input_errors_are_in_the_log(genome, tmp_path, capsys):
    path = tmp_path / 'chromosomes.txt'
    path.write_text('chr1\nmissing\n')
    with pytest.raises(SystemExit, match='not in the genome FASTA') as error:
        run_command(tmp_path / 'out', '--genome', genome, '--chromosomes', path)
    log = (tmp_path / 'out/radinitio.log').read_text()
    assert error.value.code in log and 'completed' not in log


def test_library_needs_a_population(genome, tmp_path):
    with pytest.raises(SystemExit, match='needs a population'):
        run_command(tmp_path / 'out', '--genome', genome, '--make-library-seq')
    (tmp_path / 'population').mkdir()
    for name, message in (('other', 'does not exist'), ('population', 'not found: popmap.tsv, ref_loci_vars'), ('out2', 'different directories')):
        out_dir = tmp_path / 'out2'
        if out_dir.exists():
            out_dir.rmdir()
        with pytest.raises(SystemExit, match=message):
            run_command(out_dir, '--genome', genome, '--make-library-seq', '--make-pop-sim-dir', tmp_path / name)


def test_recombination_rates():
    genome = { name : ri.Chromosome(name, 'ACGT') for name in ('a', 'b') }
    ri.set_recombination_rates(genome, 1e-8)
    assert [ chrom.rec for chrom in genome.values() ] == [1e-8, 1e-8]
    ri.set_recombination_rates(genome, {'a' : 1e-9, 'b' : 0.0, 'c' : 1e-7})
    assert [ chrom.rec for chrom in genome.values() ] == [1e-9, 0.0]
    with pytest.raises(AssertionError):
        ri.set_recombination_rates(genome, {'a' : 1e-9})


def test_target_sequences(capsys):
    ri.print_target_sequences(None, 0)
    ri.print_target_sequences(None, 5000)
    ri.print_target_sequences(['a', 'b'], 5000)
    lines = capsys.readouterr().out.splitlines()
    assert [ line.split('.')[0] for line in lines ] == [
        'Target sequences not specified', 'Target sequences not specified',
        '    Keeping sequences larger than 5,000 bp', 'Simulating for 2 target sequences']


def test_edited_popmap(genome, tmp_path):
    '''Samples have the same alleles and reads after removing and reordering others.'''
    population = run_command(tmp_path / 'population', '--genome', genome, '--make-population', '--n-seq-indv', 3, '--seed', 1)
    options = ('--genome', genome, '--make-library-seq', '--make-pop-sim-dir', population, '--coverage', 2, '--seed', 1)
    full = run_command(tmp_path / 'full', *options)
    popmap = population / 'popmap.tsv'
    lines = popmap.read_text().splitlines(keepends=True)
    kept = [lines[5], lines[1], lines[3]]
    popmap.write_text(''.join(kept))
    subset = run_command(tmp_path / 'subset', *options)
    contents = set()
    for directory, n_files in (('rad_alleles', 3), ('rad_reads', 6)):
        files = [ path for path in (subset / directory).iterdir() if not path.name.startswith(('dropped', 'rad_loci')) ]
        assert len(files) == n_files
        for path in files:
            content = gzip.decompress(path.read_bytes())
            assert content == gzip.decompress((full / directory / path.name).read_bytes())
            if directory == 'rad_alleles':
                contents.add(b''.join(content.split(b'\n')[1::2]))
    # The samples are different, so mixing them would be found
    assert len(contents) == 3
    # Errors do not leave any results
    popmap.write_text('renamed\tpop1\n')
    with pytest.raises(SystemExit, match='are not in the variants file'):
        run_command(tmp_path / 'renamed', *options)
    assert [ path.name for path in (tmp_path / 'renamed').iterdir() ] == ['radinitio.log']


def test_formats_of_the_variants(genome, tmp_path):
    '''Tree sequences and VCFs give the same results, including variants with three alleles and indels.'''
    options = ('--genome', genome, '--n-seq-indv', 2, '--coverage', 2, '--seed', 1, '--genome-mut-rate', 2e-5, '--mut-indel-prob', 0.1)
    trees, vcf = ( read_outputs(run_command(tmp_path / fmt, *options, '--sim-out-fmt', fmt)) for fmt in ('trees', 'VCF') )
    assert 'of the kept variants have three or more alleles' in trees['radinitio.log']
    assert trees.pop('msprime_variants/chr1.trees.tsz') and vcf.pop('msprime_variants/chr1.vcf.gz')
    assert trees == vcf


SBFI = 'CCTGCAGG'


@pytest.fixture(scope='module')
def population(tmp_path_factory):
    '''Genome of three sequences, and a population with the first two.'''
    path = tmp_path_factory.mktemp('population')
    genome = { f'chr{i}' : plant(random_sequence(8000, seed=i, avoid=[SBFI]), 4000, SBFI) for i in (1, 2, 3) }
    write_fasta(path / 'genome.fa.gz', genome)
    (path / 'list').write_text('chr1\nchr2\n')
    run_command(path / 'pop', '--genome', path / 'genome.fa.gz', '--chromosomes', path / 'list', '--make-population',
                '--n-seq-indv', 2, '--genome-mut-rate', 5e-6, '--seed', 1)
    return path, genome


def run_library(path, tmp_path, genome, chromosomes):
    write_fasta(tmp_path / 'genome.fa.gz', genome)
    (tmp_path / 'list').write_text('\n'.join(chromosomes))
    return run_command(tmp_path / 'out', '--genome', tmp_path / 'genome.fa.gz', '--chromosomes', tmp_path / 'list',
                       '--make-library-seq', '--make-pop-sim-dir', path / 'pop', '--coverage', 2, '--seed', 1)


def test_library_with_some_chromosomes(population, tmp_path):
    '''Not all the simulated chromosomes are needed.'''
    path, genome = population
    out_dir = run_library(path, tmp_path, genome, ['chr2'])
    assert (out_dir / 'rad_reads').exists()


def test_chromosome_without_variants(population, tmp_path):
    path, genome = population
    with pytest.raises(SystemExit, match=r'1 of the 2 selected sequences do not have simulated variants.*: chr3\n.*has: chr1, chr2'):
        run_library(path, tmp_path, genome, ['chr1', 'chr3'])
    # The directory can be used again
    assert [ file.name for file in (tmp_path / 'out').iterdir() ] == ['radinitio.log']


def test_genome_with_other_lengths(population, tmp_path):
    path, genome = population
    with pytest.raises(SystemExit, match=r'different genome.*chr2 \(8,000 bp in the variants, and 8,001 bp in the genome\)'):
        run_library(path, tmp_path, { **genome, 'chr2' : genome['chr2'] + 'A' }, ['chr1', 'chr2'])
    assert not (tmp_path / 'out/rad_reads').exists()


def test_genome_with_other_bases(population, tmp_path):
    '''Same lengths, but one base is different in a variant of a locus.'''
    path, genome = population
    with gzip.open(path / 'pop/ref_loci_vars/ri_master.vcf.gz', 'rt') as vcf:
        variants = [ line.split('\t')[:4] for line in vcf if line.startswith('chr1\t') ]
    position, ref = next( (int(v[1]), v[3]) for v in variants if 4100 < int(v[1]) < 4900 )
    base = next( base for base in 'ACGT' if base != ref[0] )
    other = { **genome, 'chr1' : genome['chr1'][:position-1] + base + genome['chr1'][position:] }
    with pytest.raises(SystemExit, match=f'different genome. In position {position:,} of chr1, their reference allele is {ref}, but the genome has {base}'):
        run_library(path, tmp_path, other, ['chr1', 'chr2'])


def test_lengths_of_other_programs_are_not_checked(tmp_path):
    '''`tskit`, for example, writes lengths that are 1 bp longer.'''
    genome = {'chr1' : ri.Chromosome('chr1', 'ACGT')}
    path = str(tmp_path / 'ri_master.vcf.gz')
    for source, is_valid in [('tskit 1.0.0', True), ('RADinitio version 1.2.5 - radinitio.merge_vcf()', False)]:
        with gzip.open(path, 'wt') as vcf:
            vcf.write(f'##fileformat=VCFv4.2\n##source={source}\n##contig=<ID=chr1,length=5>\n#CHROM\n')
        if is_valid:
            ri.check_variants_genome(path, genome)
        else:
            with pytest.raises(SystemExit, match='different genome'):
                ri.check_variants_genome(path, genome)


@pytest.mark.parametrize('options, message', [
    ([], None),
    (['--n-seq-indv', 5, '--pop-eff-size', 4], r'5 individuals are sampled from the population `pop1`, but its effective size is only 4\.'),
    (['--genome-mut-rate', 2e-4, '--n-seq-indv', 1], r'The mutation rate \(0.0002\) is very high'),
])
def test_warnings(genome, tmp_path, capsys, options, message):
    '''Warnings are in the log and in the standard error, and the run continues.'''
    out_dir = run_command(tmp_path / 'out', '--genome', genome, '--make-population', '--seed', 1, *options)
    log, errors = (out_dir / 'radinitio.log').read_text(), capsys.readouterr().err
    assert 'completed' in log
    if message is None:
        assert 'Warning' not in log + errors
    else:
        assert re.search(f'\nWarning: {message}', log) and re.search(f'Warning: {message}', errors)
