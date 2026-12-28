'''
Seeds of the random number generators.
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

import hashlib
import random

import numpy as np

def derive_seed(seed : int, stage : str, task : str = '', n_bits : int = 128) -> int:
    '''
    Derive an independent seed for one task (e.g., one chromosome or one sample).
    It only depends on the main seed, the stage, and the name of the task, so
    results are the same regardless of the order in which the tasks are run.
    Args:
        seed :   (int) Main seed of the run
        stage :  (str) Name of the pipeline stage
        task :   (str) Name of the task, e.g., chromosome or sample ID
        n_bits : (int) Size of the derived seed, in bits
    Returns:
        task_seed : (int) Derived seed, always larger than 0
    '''
    assert isinstance(seed, int) and seed >= 0, f'Seed ({seed}) must be an integer >= 0.'
    digest = hashlib.sha256(f'{seed}\t{stage}\t{task}'.encode()).digest()
    # msprime seeds must be larger than 0
    return max(1, int.from_bytes(digest, 'big') >> (256 - n_bits))

def seed_task(seed : int, stage : str, task : str = '') -> None:
    '''
    Seed the `random` and `numpy.random` global generators for one task. The global
    generators are used since `decoratio` samples from them. Does nothing if the
    seed is `None`.
    Args:
        seed :  (int or None) Main seed of the run
        stage : (str) Name of the pipeline stage
        task :  (str) Name of the task, e.g., chromosome or sample ID
    Returns:
        None
    '''
    if seed is None:
        return
    task_seed = derive_seed(seed, stage, task)
    random.seed(task_seed)
    # numpy takes the seed as a list of 32-bit integers
    np.random.seed([ (task_seed >> shift) & 0xFFFFFFFF for shift in (0, 32, 64, 96) ])
