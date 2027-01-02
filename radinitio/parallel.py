'''
Run the tasks of one step of the pipeline in several processes.
'''
#
# Copyright 2023:
#     Julian Catchen <jcatchen@illinois.edu>
#     Angel G. Rivera-Colon <angelgr2@illinois.edu>
#
# This file is part of RADinitio.
#
# RADinitio is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# RADinitio is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with RADinitio. If not, see <http://www.gnu.org/licenses/>.
#

import multiprocessing
import os
import pickle
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool

# Arguments shared by all the tasks. Only set in the processes started by `run_tasks()`.
_shared = None

def check_cpus(cpus : int) -> None:
    '''
    Stop if the number of processes is not valid.
    Args:
        cpus : (int) Number of processes
    Returns:
        None
    '''
    if not isinstance(cpus, int) or cpus < 1:
        sys.exit(f'Error: The number of processes ({cpus}) must be an integer of 1 or larger.')

def _start_process(shared_path : str) -> None:
    '''Load the shared arguments when a process starts, so they are only read once.'''
    global _shared
    with open(shared_path, 'rb') as shared_file:
        _shared = pickle.load(shared_file)

def _run_task(function, task : dict):
    '''Run one task inside a process.'''
    return function(**task, **_shared)

def run_tasks(function, tasks : list, shared : dict, cpus : int=1, report=None) -> list:
    '''
    Run a function once for each task, e.g., for each sample. With several processes, they are
    started here, and closed when all the tasks are done. There are never more processes than tasks.

    The results are the same with any number of processes, if each task sets its own random seed
    (see `seed_task()`). Tasks must not print anything, since only the main process has the log.
    Args:
        function : (function) Function to run. It must be defined at the top level of a module
        tasks :    (list) Arguments of each task, as dictionaries
        shared :   (dict) Arguments that are the same in all the tasks
        cpus :     (int) Maximum number of processes. With 1, the tasks run in the current process
        report :   (function or None) Called in the main process with each task, when it and all the
                   previous ones are done, e.g., to write the progress to the log
    Returns:
        results : (list) Output of the function for each task, in the order of the tasks
    '''
    check_cpus(cpus)
    n_processes = min(cpus, len(tasks))
    if n_processes <= 1:
        results = []
        for task in tasks:
            results.append(function(**task, **shared))
            if report is not None:
                report(task)
        return results
    # The shared arguments are in a temporary file, and not in `initargs`, since starting a process
    # waits until it has read them. With large arguments, the processes would start one by one.
    with tempfile.TemporaryDirectory(prefix='radinitio_') as tmp_dir:
        shared_path = os.path.join(tmp_dir, 'shared.pickle')
        with open(shared_path, 'wb') as shared_file:
            pickle.dump(shared, shared_file, pickle.HIGHEST_PROTOCOL)
        # `spawn` works in the same way in all the systems
        pool = ProcessPoolExecutor(n_processes, mp_context=multiprocessing.get_context('spawn'),
                                   initializer=_start_process, initargs=(shared_path,))
        try:
            futures = [ pool.submit(_run_task, function, task) for task in tasks ]
            n_reported = 0
            for future in as_completed(futures):
                future.result() # Raises the error of the task, if any
                while report is not None and n_reported < len(tasks) and futures[n_reported].done():
                    futures[n_reported].result()
                    report(tasks[n_reported])
                    n_reported += 1
            return [ future.result() for future in futures ]
        except BrokenProcessPool:
            sys.exit('Error: One of the processes stopped unexpectedly. This can happen if there is not enough memory: '
                     'try again with fewer processes (--cpus). Python scripts that use several processes also need '
                     "to run their code inside `if __name__ == '__main__':`.")
        finally:
            # After an error, do not start the remaining tasks
            pool.shutdown(cancel_futures=True)
