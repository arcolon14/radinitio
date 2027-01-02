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
import gzip
import importlib.metadata
import os
import platform
import sys

import decoratio
import demes
import msprime
import numpy as np
import scipy as sc
import tskit
import tszip

# The version is only set in `pyproject.toml`. It is unknown if RADinitio is not installed.
try:
    __version__ = importlib.metadata.version('radinitio')
except Exception:
    __version__ = 'unknown'

# Compression of all the output files. The default level (9) is over 15 times slower, for slightly smaller
# files. Level 3 is not faster, and level 5 takes more than twice as long in the sequences.
GZIP_LEVEL = 4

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

def warn(message : str) -> None:
    '''
    Print a warning. If the output goes to the log, also print it to the standard error.
    Args:
        message : (str) Description of the problem
    Returns:
        None
    '''
    print(f'\nWarning: {message}', flush=True)
    if sys.stdout is not sys.__stdout__:
        print(f'Warning: {message}', file=sys.stderr)

def open_text(path : str):
    '''
    Open a text file to read it. It can be gzipped, which is found from its contents and not from
    its name.
    Args:
        path : (str) Path to the file
    Returns:
        text_file : (file) Open file
    '''
    with open(path, 'rb') as binary_file:
        is_gzipped = binary_file.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if is_gzipped else open(path)

def make_out_dir(out_dir : str) -> None:
    '''
    Make an output directory, if it does not exist. Exits if there is a file with the same name.
    Args:
        out_dir : (str) Path to the directory
    Returns:
        None
    '''
    if os.path.exists(out_dir) and not os.path.isdir(out_dir):
        sys.exit(f"Error: The output directory '{out_dir}' is a file.")
    os.makedirs(out_dir, exist_ok=True)

def check_alleles_dir(alleles_dir : str) -> None:
    '''
    Exit if the directory with the alleles of the samples does not exist.
    Args:
        alleles_dir : (str) Path to the directory
    Returns:
        None
    '''
    if not os.path.isdir(alleles_dir):
        sys.exit(f"Error: The directory with the alleles '{alleles_dir}' does not exist.")

def print_dependencies() -> None:
    '''
    Print the versions of Python and the main dependencies to the log.
    Returns:
        None
    '''
    print(f'''Dependency versions:
    python:                  {platform.python_version()}
    msprime:                 {msprime.__version__}
    tskit:                   {tskit.__version__}
    tszip:                   {tszip.__version__}
    demes:                   {demes.__version__}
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
