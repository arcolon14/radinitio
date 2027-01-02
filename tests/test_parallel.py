'''
Steps that run in several processes give the same results as with one, and stop if one of them fails.
'''
import os
import signal
import sys
import time

import pytest

import radinitio as ri
from helpers import plant, random_sequence, read_outputs, run_command, write_fasta

SBFI = 'CCTGCAGG'


# Tasks for the tests. They are defined here since the processes have to import them.
def get_process(task, shared):
    return task, shared, os.getpid()


def fail(task, out_dir):
    if task == 1:
        sys.exit('Error: wrong sample')
    time.sleep(0.3)
    open(f'{out_dir}/{task}', 'w').close()


def get_start(task, shared):
    time.sleep(0.8)
    return os.getpid(), len(shared)


def divide(task):
    return 1 / task


def kill_process(task):
    os.kill(os.getpid(), signal.SIGKILL)


def test_order_and_number_of_processes():
    '''Results are in the order of the tasks, and there are not more processes than tasks or `cpus`.'''
    for n_tasks, cpus in [(6, 2), (2, 4)]:
        results = ri.run_tasks(get_process, [ {'task' : i} for i in range(n_tasks) ], {'shared' : 'a'}, cpus)
        assert [ result[:2] for result in results ] == [ (i, 'a') for i in range(n_tasks) ]
        processes = { result[2] for result in results }
        assert os.getpid() not in processes and len(processes) <= 2


@pytest.mark.parametrize('n_tasks, cpus', [(3, 1), (1, 4), (0, 4)])
def test_no_new_processes(n_tasks, cpus):
    '''Nothing is started with one process, or when there is only one task.'''
    results = ri.run_tasks(get_process, [ {'task' : i} for i in range(n_tasks) ], {'shared' : 'a'}, cpus)
    assert results == [ (i, 'a', os.getpid()) for i in range(n_tasks) ]


def test_error_in_a_process(tmp_path):
    '''Our errors reach the main process, and the remaining tasks do not start.'''
    with pytest.raises(SystemExit, match='Error: wrong sample'):
        ri.run_tasks(fail, [ {'task' : i} for i in range(40) ], {'out_dir' : str(tmp_path)}, 2)
    assert len(list(tmp_path.iterdir())) < 20
    with pytest.raises(ZeroDivisionError):
        ri.run_tasks(divide, [{'task' : 1}, {'task' : 0}], {}, 2)


def test_processes_start_together():
    '''Large shared arguments do not make each process wait for the previous one.'''
    results = ri.run_tasks(get_start, [ {'task' : i} for i in range(3) ], {'shared' : bytes(20_000_000)}, 3)
    assert len({ process for process, _ in results }) == 3 and { size for _, size in results } == {20_000_000}


def test_killed_process():
    with pytest.raises(SystemExit, match='stopped unexpectedly.*--cpus'):
        ri.run_tasks(kill_process, [{'task' : 0}, {'task' : 1}], {}, 2)


@pytest.mark.parametrize('cpus', [0, -1, 1.5, None, '2'])
def test_wrong_cpus(cpus):
    with pytest.raises(SystemExit, match='number of processes'):
        ri.run_tasks(get_process, [], {}, cpus)


@pytest.fixture(scope='module')
def genome(tmp_path_factory):
    genome = {}
    for i, chrom in enumerate(['chr1', 'chr2']):
        genome[chrom] = random_sequence(25000, seed=30+i, avoid=[SBFI])
        for position in range(2500, 23000, 2500):
            genome[chrom] = plant(genome[chrom], position, SBFI)
    path = tmp_path_factory.mktemp('genome') / 'genome.fa.gz'
    write_fasta(path, genome)
    return path


OPTIONS = ['--samples', 'pop1=3,pop2=2', '--coverage', 5, '--genome-mut-rate', 5e-7, '--read-sam', 'both']


@pytest.mark.parametrize('options', [
    ['--library-type', 'sdRAD', '--read-out-fmt', 'fastq'],
    ['--library-type', 'ddRAD', '--pcr-model', 'inheff', '--pcr-cycles', 8]], ids=['sdRAD', 'ddRAD'])
def test_same_outputs(genome, tmp_path, options):
    '''All the files and the log are the same with any number of processes.'''
    runs = [ read_outputs(run_command(tmp_path / f'out{cpus}', '--genome', genome, *OPTIONS, *options, '--seed', 1, '--cpus', cpus)) for cpus in (1, 3) ]
    assert len([ name for name in runs[0] if name.startswith('rad_alignments/') ]) == 10
    assert runs[0].keys() == runs[1].keys()
    for name in runs[0]:
        assert runs[0][name] == runs[1][name], name


def test_same_outputs_from_a_population(genome, tmp_path):
    '''`--make-library-seq` also uses the processes.'''
    run_command(tmp_path / 'pop', '--genome', genome, '--make-population', '--samples', 'pop1=2,pop2=1', '--seed', 1)
    runs = [ read_outputs(run_command(tmp_path / f'out{cpus}', '--genome', genome, '--make-library-seq', '--make-pop-sim-dir', tmp_path / 'pop',
                                      '--coverage', 5, '--seed', 1, '--cpus', cpus)) for cpus in (1, 2) ]
    assert runs[0] == runs[1]


def test_samples_differ_without_a_seed(genome, tmp_path):
    '''Each process has a different random state.'''
    out_dir = run_command(tmp_path / 'out', '--genome', genome, *OPTIONS, '--genome-mut-rate', 0, '--seed', 1)
    ri.sequence_library(str(tmp_path / 'reads'), str(out_dir / 'popmap.tsv'), str(out_dir / 'rad_alleles'), cpus=2)
    reads = { text.replace(name.split('.')[0], '') for name, text in read_outputs(tmp_path / 'reads').items() if '.1.' in name }
    assert len(reads) == 5


def test_command_checks_cpus(genome, tmp_path, capsys):
    with pytest.raises(SystemExit, match=r'--cpus \(0\) must be 1 or more'):
        run_command(tmp_path / 'out', '--genome', genome, '--cpus', 0)
    assert list((tmp_path / 'out').iterdir()) == []
    run_command(tmp_path / 'tally', '--genome', genome, '--tally-rad-loci', '--cpus', 2)
    assert 'does not use these options: --cpus' in capsys.readouterr().err
