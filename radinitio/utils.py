'''
Small functions used by all the other modules.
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

import collections
import datetime
import importlib.metadata
import sys

import decoratio
import msprime
import numpy as np
import scipy as sc

# The version is only set in `pyproject.toml`. It is unknown if RADinitio is not installed.
try:
    __version__ = importlib.metadata.version('radinitio')
except Exception:
    __version__ = 'unknown'

# Complement of each base, for `str.translate()`. The complement of any other character is N.
complement_table = collections.defaultdict(lambda: 'N', str.maketrans('ACGT', 'TGCA'))

def now() -> str:
    '''
    Current date and time, for the log.
    Returns:
        now : (str) Date and time, as YYYY-MM-DD HH:MM:SS
    '''
    return datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')

def date() -> str:
    '''
    Current date, for the header of the VCF files.
    Returns:
        date : (str) Date, as YYYYMMDD
    '''
    return datetime.datetime.now().strftime('%Y%m%d')

def check_option(is_valid : bool, message : str) -> None:
    '''
    Exit with an error if the value of an option is not valid.
    Args:
        is_valid : (bool) Result of the check
        message :  (str) Description of the problem
    Returns:
        None
    '''
    if not is_valid:
        sys.exit(f'Error: {message}')

def print_dependencies() -> None:
    '''
    Print the versions of the main dependencies to the log.
    Returns:
        None
    '''
    print(f'''Dependency versions:
    msprime:                 {msprime.__version__}
    decoratio:               {decoratio.__version__}
    numpy:                   {np.__version__}
    scipy:                   {sc.__version__}\n''', flush=True)

def rev_comp(sequence : str) -> str:
    '''
    Reverse complement of a sequence, in uppercase. Any character other than A, C, G,
    and T is converted to N, including the ambiguous nucleotides (e.g., R and Y).
    Args:
        sequence : (str) DNA sequence
    Returns:
        rev_comp : (str) Reverse complement
    '''
    return sequence.upper().translate(complement_table)[::-1]
