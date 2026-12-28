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

import datetime
import importlib.metadata

import decoratio
import msprime
import numpy as np
import scipy as sc

try:
    __version__ = importlib.metadata.version('radinitio')
except Exception:
    __version__ = 'unknown'

def now():
    '''
    Print current date and time
    '''
    return datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")

def date():
    '''Print today's date'''
    return f'{datetime.datetime.now().strftime("%Y%m%d")}'

def print_dependencies():
    text = f'''Dependency versions:
    msprime:                 {msprime.__version__}
    decoratio:               {decoratio.__version__}
    numpy:                   {np.__version__}
    scipy:                   {sc.__version__}\n'''
    print(text, flush=True)

# function to reverse complete sequence. It finds complement and inverts the order
def rev_comp(sequence):
    rev = []
    for nt in sequence.upper():
        if nt == 'A':
            rev.append('T')
        elif nt == 'C':
            rev.append('G')
        elif nt == 'G':
            rev.append('C')
        elif nt == 'T':
            rev.append('A')
        elif nt not in ['A', 'C', 'G', 'T']:
            rev.append('N')
    return ''.join(rev[::-1])
