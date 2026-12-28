'''
Demographic models: example files, custom files, and their checks.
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

import importlib.resources
import os
import sys

import demes
import msprime
from msprime.demography import Admixture, PopulationSplit

# Directory with the example models, in demes format
EXAMPLES_DIR = importlib.resources.files(__package__) / 'demographies'

def get_example_demographies() -> list:
    '''Names of the example demographic models, in alphabetical order.'''
    return sorted( path.name.removesuffix('.yaml') for path in EXAMPLES_DIR.iterdir() if path.name.endswith('.yaml') )

def copy_example_demographies(out_dir : str) -> list:
    '''
    Copy the example demographic models to a directory, so they can be modified. Exits,
    without copying any of them, if one of the files already exists.
    Args:
        out_dir : (str) Path to an existing directory
    Returns:
        paths : (list) Paths to the new files
    '''
    if not os.path.isdir(out_dir):
        sys.exit(f"Error: '{out_dir}': directory does not exist.")
    paths = { name : os.path.join(out_dir, f'{name}.yaml') for name in get_example_demographies() }
    # Do not replace existing files, since they could have been modified
    existing = [ path for path in paths.values() if os.path.exists(path) ]
    if existing:
        sys.exit(f'Error: These files already exist, and will not be replaced: {", ".join(existing)}')
    for name, path in paths.items():
        with open(path, 'w') as fh:
            fh.write((EXAMPLES_DIR / f'{name}.yaml').read_text())
    return list(paths.values())

def load_demography(name : str) -> tuple:
    '''
    Load a demographic model. Exits if it does not exist, or if the file is not valid.
    Args:
        name : (str) Name of an example, or path to a file in demes format
    Returns:
        demography : (msprime.Demography) Demographic model
        text :       (str) Contents of the file
    '''
    if name in get_example_demographies():
        text = (EXAMPLES_DIR / f'{name}.yaml').read_text()
    elif os.path.isfile(name):
        with open(name) as fh:
            text = fh.read()
    else:
        sys.exit(f"Error: Demographic model '{name}' not found. It must be the path to a demes file, or one of the "
                 f"examples: {', '.join(get_example_demographies())}.")
    # The errors of the demes and YAML parsers have several types
    try:
        demography = msprime.Demography.from_demes(demes.loads(text))
    except Exception as error:
        sys.exit(f"Error: The demographic model '{name}' is not a valid demes file: {error}")
    return demography, text

def get_present_populations(demography : msprime.Demography) -> list:
    '''Names of the populations that exist in the present, i.e., not only in the past.'''
    return [ pop.name for pop in demography.populations if not pop.default_sampling_time ]

def parse_samples(text : str) -> dict:
    '''
    Parse the number of individuals to sample from each population. Exits if the text is
    not valid. It does not check if the populations are in the demographic model.
    Args:
        text : (str) Number of individuals per population, e.g., `main=10,founder=5`
    Returns:
        samples : (dict) Number of individuals: { population : number }
    '''
    samples = {}
    for field in text.split(','):
        name, _, number = ( part.strip() for part in field.partition('=') )
        if not name or not number.isdecimal() or int(number) < 1:
            sys.exit(f"Error: '{field}' is not a valid number of samples. The format is: population=number,population=number")
        if name in samples:
            sys.exit(f"Error: Population '{name}' is more than once in the number of samples.")
        samples[name] = int(number)
    return samples

def get_reachable_populations(epoch : msprime.demography.Epoch) -> dict:
    '''
    Find the populations that are connected by migration during one period of a demographic
    model. This can be through other populations, and in only one direction.
    Args:
        epoch : (msprime.demography.Epoch) Period of time, from the msprime debugger
    Returns:
        reachable : (dict) Populations where the ancestors of each population can be, going
                    back in time: { population number : set of population numbers }
    '''
    active = { pop.id for pop in epoch.active_populations }
    reachable = {}
    for start in active:
        reachable[start], to_visit = {start}, [start]
        while to_visit:
            pop = to_visit.pop()
            for other in active - reachable[start]:
                if epoch.migration_matrix[pop][other] > 0:
                    reachable[start].add(other)
                    to_visit.append(other)
    return reachable

def check_demography(demography : msprime.Demography, samples) -> None:
    '''
    Check that all the samples can share an ancestor, and exit if they cannot. Otherwise,
    `msprime` would run forever.

    Going back in time, find the populations where the ancestors of the samples can be. In
    the oldest period, which has no end, all of them must be able to reach the same
    population, or group of populations with migration.
    Args:
        demography : (msprime.Demography) Demographic model
        samples :    (dict or list) Names of the sampled populations
    Returns:
        None
    '''
    # Populations are identified by their name or number
    ids = lambda pops: { demography[pop].id for pop in pops }
    reached = ids(samples)
    for epoch in demography.debug().epochs:
        # Events at the start of this period
        for event in epoch.events:
            if isinstance(event, PopulationSplit):
                if reached & ids(event.derived):
                    reached = (reached - ids(event.derived)) | ids([event.ancestral])
            elif isinstance(event, Admixture):
                if reached & ids([event.derived]):
                    reached = (reached - ids([event.derived])) | ids(event.ancestral)
            elif isinstance(event, msprime.MassMigration):
                if reached & ids([event.source]) and event.proportion > 0:
                    reached |= ids([event.dest])
                    if event.proportion == 1:
                        reached -= ids([event.source])
        # Migration during this period
        reachable = get_reachable_populations(epoch)
        reached = set().union(*( reachable[pop] for pop in reached if pop in reachable ))
    # Groups of populations that the ancestors cannot leave once they are there
    groups = { frozenset(reachable[pop]) for pop in reached if all( pop in reachable[other] for other in reachable[pop] ) }
    names = lambda group: ', '.join( demography[pop].name for pop in sorted(group) )
    if len(groups) > 1:
        sys.exit('Error: In this demographic model, some samples can never share an ancestor, since these populations are always '
                 f'separated: {" / ".join(sorted(map(names, groups)))}. Add migration, or a shared ancestral population.')
    group, = groups
    # Growth rates in the oldest period
    growth_rates = { pop.id : pop.growth_rate or 0 for pop in epoch.active_populations }
    if all( growth_rates[pop] < 0 for pop in group ):
        sys.exit(f'Error: In this demographic model, the oldest populations ({names(group)}) are larger the further back in time, '
                 'so some samples may never share an ancestor. Their size must be constant in the oldest period.')
