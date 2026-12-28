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

# Names of the example models
def get_example_demographies():
    return sorted( path.name.removesuffix('.yaml') for path in EXAMPLES_DIR.iterdir() if path.name.endswith('.yaml') )

# Copy the example models to a directory, so they can be modified
def copy_example_demographies(out_dir):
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

# Load a demographic model from the name of an example, or the path to a file in demes format
# Returns the msprime.Demography object and the text of the file
def load_demography(name):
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

# Names of the populations that exist in the present
def get_present_populations(demography):
    return [ pop.name for pop in demography.populations if not pop.default_sampling_time ]

# Parse the number of samples per population, e.g., 'main=10,founder=5'
def parse_samples(text):
    samples = {}
    for field in text.split(','):
        name, _, number = ( part.strip() for part in field.partition('=') )
        if not name or not number.isdecimal() or int(number) < 1:
            sys.exit(f"Error: '{field}' is not a valid number of samples. The format is: population=number,population=number")
        if name in samples:
            sys.exit(f"Error: Population '{name}' is more than once in the number of samples.")
        samples[name] = int(number)
    return samples

# Check that all the samples can share an ancestor. Otherwise, msprime would run forever.
#
# Going back in time, find the populations where the ancestors of the samples can be. In the oldest period, which
# has no end, all of them must be able to reach the same population, or group of populations with migration.
def check_demography(demography, samples):
    # Populations are identified by their name or number
    ids = lambda pops: { demography[pop].id for pop in pops }
    reached = ids(samples)
    for epoch in demography.debug().epochs:
        for event in epoch.events:
            if isinstance(event, (PopulationSplit, Admixture)):
                derived = event.derived if isinstance(event, PopulationSplit) else [event.derived]
                ancestral = [event.ancestral] if isinstance(event, PopulationSplit) else event.ancestral
                if reached & ids(derived):
                    reached = (reached - ids(derived)) | ids(ancestral)
            elif isinstance(event, msprime.MassMigration):
                source, = ids([event.source])
                if source in reached and event.proportion > 0:
                    reached |= ids([event.dest])
                    if event.proportion == 1:
                        reached.discard(source)
        # Populations that can be reached from each one by migration during this period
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
        reached = set().union(*( reachable[pop] for pop in reached if pop in active ))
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
