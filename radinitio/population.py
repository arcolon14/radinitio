'''
Population simulations with msprime.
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

import copy
import gzip
import os
import re
import sys

import demes
import msprime
import numpy as np
import tskit
import tszip

from .demography import check_demography, get_present_populations, load_demography
from .genome import Chromosome, join_ids
from .mutations import MutationModel
from .parallel import run_tasks
from .rng import derive_seed, seed_task
from .utils import GZIP_LEVEL, warn

# Populations have shorter names than this, since they are part of the names of the samples and files
MAX_POP_NAME_LENGTH = 20

def check_population_names(names : list) -> None:
    '''
    Check the names of the sampled populations, which are part of the names of the samples
    (`ri_<population>_<number>`), and exit if any of them is not valid. They can only have
    letters and numbers, so that the sample names can always be split by their underscores.
    Args:
        names : (list) Names of the sampled populations
    Returns:
        None
    '''
    for name in names:
        if re.fullmatch(f'[A-Za-z0-9]{{1,{MAX_POP_NAME_LENGTH}}}', name) is None:
            sys.exit(f'Error: The name of the population `{name}` is not valid. Names of sampled populations can only have letters '
                     f'(A-Z, without accents) and numbers, and up to {MAX_POP_NAME_LENGTH} characters, since they are part of the sample names.')
    # Some file systems (e.g., in macOS) would use the same files for both
    seen = {}
    for name in names:
        other = seen.setdefault(name.lower(), name)
        if other != name:
            sys.exit(f'Error: The names of the populations `{other}` and `{name}` only differ in upper and lower case, so their files '
                     'could replace each other. Rename one of them.')

# Mutation rates above this one have a warning. The default is 7e-8.
HIGH_MUTATION_RATE = 1e-4

class PopulationOptions:
    '''
    Options of the simulated populations. Exits if a sampled population is not in the
    demographic model, if its name is not valid, or if the samples may never share an ancestor.
    Args:
        demography :     (msprime.Demography) Demographic model
        samples :        (dict) Number of (diploid) individuals sampled from each population:
                         { population : number }
        mutation_rate :  (float) Mutation rate, per base per generation. It includes both
                         substitutions and indels
        ancestry_model : (msprime.AncestryModel, str, or None) Model used by
                         `msprime.sim_ancestry()`. None is the standard coalescent
        seed :           (int or None) Seed for `msprime`. If None, use the main seed of the run
        name :           (str) Name of the demographic model, for the log
        demes_text :     (str or None) Contents of the demes file, if the model comes from one
    Attributes:
        samples :        (dict) Sampled populations, in the same order as in the model
        mut_rate :       (float) Mutation rate
        demography, ancestry_model, seed, name, demes_text : Same as the arguments
    '''
    def __init__(self,
                 demography,
                 samples,
                 mutation_rate=7e-8,
                 ancestry_model=None,
                 seed=None,
                 name='custom',
                 demes_text=None):
        assert isinstance(demography, msprime.Demography)
        assert type(samples) is dict
        assert mutation_rate >= 0
        names = [ pop.name for pop in demography.populations ]
        for pop, n_indv in samples.items():
            if pop not in names:
                sys.exit(f'Error: Population `{pop}` is not in the demographic model. Its populations are: {", ".join(names)}.')
            assert n_indv >= 0
        # Always sample in the order of the populations in the model
        self.samples = { pop : samples[pop] for pop in names if samples.get(pop, 0) > 0 }
        if not self.samples:
            sys.exit('Error: No individuals are sampled from the demographic model.')
        check_population_names(list(self.samples))
        check_demography(demography, self.samples)
        self.name = name
        self.demes_text = demes_text
        self.demography = demography
        self.mut_rate = mutation_rate
        self.ancestry_model = ancestry_model
        self.seed = seed
    def get_sample_names(self) -> list:
        '''
        Names of the sampled individuals: `ri_<population>_<number>`, e.g., `ri_pop1_01`. The
        numbers start from 1 in each population, and are padded with zeroes to the same length.
        Returns:
            names : (list) Pairs of (sample ID, population), in the same order as in the simulations
        '''
        pad = len(str(max(self.samples.values())))
        return [ (f'ri_{pop}_{i:0{pad}d}', pop) for pop, n_indv in self.samples.items() for i in range(1, n_indv + 1) ]
    def __str__(self):
        text = f'''msprime demographic model options:
    Demographic model:       {self.name}
    Mutation rate:           {self.mut_rate:.6g}
    Number of populations:   {self.demography.num_populations}'''
        for pop in self.demography.populations:
            text += f'''
    {pop.name}:
        Ne:                  {pop.initial_size:g}
        Growth rate:         {pop.growth_rate or 0:g}
        Sampled individuals: {self.samples.get(pop.name, 0)}'''
        if self.demography.num_populations > 1:
            text += '\n    Migration matrix:'
            for row in self.demography.migration_matrix:
                text += f'\n        {[ float(rate) for rate in row ]}'
        if self.demography.num_events > 0:
            text += f'\n    Number of past events:   {self.demography.num_events}'
        return text

def get_population_names(n_pops : int) -> list:
    '''Names of the populations in the island model: pop1, pop2, etc. Padded with zeroes to the same length.'''
    pad = len(str(n_pops))
    return [ f'pop{i:0{pad}d}' for i in range(1, n_pops + 1) ]

def check_island_model_parameters(
        n_seq_indv : int,
        pop_eff_size : float,
        n_pops : int,
        mutation_rate : float,
        pop_immigration_rate : float,
        growth_rate : float) -> None:
    '''
    Check the parameters of the island model, and exit if any of them is not valid. Some
    of them would keep `msprime` running forever, since the samples may never share an
    ancestor. See `island_model()` for the arguments.
    '''
    if n_pops < 1:
        sys.exit(f'Error: The number of populations ({n_pops}) must be 1 or more.')
    if n_seq_indv < 1:
        sys.exit(f'Error: The number of individuals sampled per population ({n_seq_indv}) must be 1 or more.')
    if not 0 < pop_eff_size < float('inf'):
        sys.exit(f'Error: The effective population size ({pop_eff_size:g}) must be greater than 0.')
    if not 0 <= mutation_rate < 1:
        sys.exit(f'Error: The mutation rate ({mutation_rate:g}) must be 0 or more, and smaller than 1.')
    if not 0 <= pop_immigration_rate <= 1:
        sys.exit(f'Error: The migration rate ({pop_immigration_rate:g}) must be between 0 and 1.')
    if n_pops > 1 and pop_immigration_rate == 0:
        sys.exit('Error: The migration rate must be greater than 0 when there is more than one population. '
                 'Without migration, the populations of an island model never share an ancestor.')
    if not 0 <= growth_rate < float('inf'):
        sys.exit(f'Error: The growth rate ({growth_rate:g}) must be 0 or more. With a negative growth rate, the '
                 'populations are larger the further back in time, and may never share an ancestor.')

def island_model(
        n_seq_indv : int=10,
        pop_eff_size : float=5000,
        n_pops : int=2,
        mutation_rate : float=7e-8,
        pop_immigration_rate : float=0.001,
        growth_rate : float=0.0) -> PopulationOptions:
    '''
    Make the island model, which is the default: populations of the same size, which
    exchange migrants at the same rate.
    Args:
        n_seq_indv :           (int) Number of individuals sampled from each population
        pop_eff_size :         (float) Effective size (Ne) of each population
        n_pops :               (int) Number of populations
        mutation_rate :        (float) Mutation rate, per base per generation
        pop_immigration_rate : (float) Total immigration rate of each population, per generation
        growth_rate :          (float) Growth rate of each population, per generation
    Returns:
        population_opts : (PopulationOptions) Options of the populations
    '''
    check_island_model_parameters(n_seq_indv, pop_eff_size, n_pops, mutation_rate, pop_immigration_rate, growth_rate)
    # msprime uses the migration rate between each pair of populations
    pair_rate = pop_immigration_rate / (n_pops - 1) if n_pops > 1 else 0
    demography = msprime.Demography.island_model([pop_eff_size] * n_pops, pair_rate, growth_rate=[growth_rate] * n_pops)
    names = get_population_names(n_pops)
    for pop, name in zip(demography.populations, names):
        pop.name = name
    return PopulationOptions(demography, { name : n_seq_indv for name in names }, mutation_rate, name='island')

def demography_model(name : str, samples : dict=None, n_seq_indv : int=10, mutation_rate : float=7e-8) -> PopulationOptions:
    '''
    Make the population options for a custom demographic model.
    Args:
        name :          (str) Name of an example, or path to a file in demes format
        samples :       (dict or None) Number of individuals sampled from each population:
                        { population : number }. If None, sample `n_seq_indv` from each of the
                        populations that exist in the present
        n_seq_indv :    (int) Number of individuals sampled from each population
        mutation_rate : (float) Mutation rate, per base per generation
    Returns:
        population_opts : (PopulationOptions) Options of the populations
    '''
    if not 0 <= mutation_rate < 1:
        sys.exit(f'Error: The mutation rate ({mutation_rate:g}) must be 0 or more, and smaller than 1.')
    if n_seq_indv < 1:
        sys.exit(f'Error: The number of individuals sampled per population ({n_seq_indv}) must be 1 or more.')
    demography, text = load_demography(name)
    present = get_present_populations(demography)
    if samples is None:
        samples = { pop : n_seq_indv for pop in present }
    for pop in samples:
        if pop in demography and pop not in present:
            sys.exit(f'Error: Population `{pop}` does not exist in the present, so it cannot be sampled. The populations in the present are: {", ".join(present)}.')
    return PopulationOptions(demography, samples, mutation_rate, name=name, demes_text=text)

def simple_msp_island_model(
        n_seq_indv : int,
        pop_eff_size : float,
        n_pops : int,
        mutation_rate : float=7e-8,
        pop_immigration_rate : float=0.001,
        growth_rate : float=0.0) -> dict:
    '''
    Make the arguments of an island model for the old `msprime.simulate()` function. RADinitio
    now uses `island_model()`, which has the same arguments. This is kept for existing scripts.
    Returns:
        msprime_simulate_args : (dict) Arguments of `msprime.simulate()`
    '''
    check_island_model_parameters(n_seq_indv, pop_eff_size, n_pops, mutation_rate, pop_immigration_rate, growth_rate)
    pops = [
        msprime.PopulationConfiguration(
            sample_size = 2 * n_seq_indv,
            initial_size = pop_eff_size,
            growth_rate = growth_rate)
        for _ in range(n_pops) ]
    msprime_simulate_args = {
        'mutation_rate' : mutation_rate,
        'population_configurations' : pops }
    if n_pops > 1:
        # Create the (symmetric) migration matrix.
        # In msprime, each element `M[j,k]` of the migration matrix defines the fraction
        # of population `j` that consists of migrants from population `k` in each generation.
        # Additionally, there should be zeroes on the diagonal.
        m = pop_immigration_rate / (n_pops - 1)
        msprime_simulate_args['migration_matrix'] = [
            [ 0 if k == j else m for k in range(n_pops) ]
            for j in range(n_pops) ]
    return msprime_simulate_args

def get_population_options(population_opts, ploidy : int=2) -> PopulationOptions:
    '''
    Convert the arguments of the old `msprime.simulate()` function into population options.
    Exits if any of the arguments is not supported.
    Args:
        population_opts : (PopulationOptions or dict) Arguments of `msprime.simulate()`. If they
                          are already a PopulationOptions object, return it without changes
        ploidy :          (int) Number of sequences of each individual. The old function
                          samples sequences, instead of individuals
    Returns:
        population_opts : (PopulationOptions) Options of the populations
    '''
    if isinstance(population_opts, PopulationOptions):
        return population_opts
    assert type(population_opts) is dict, 'The population options must be a PopulationOptions object, or a dictionary with msprime.simulate() arguments.'
    args = dict(population_opts)
    pops = copy.deepcopy(args.pop('population_configurations', None))
    mutation_rate = args.pop('mutation_rate', None)
    if pops is None or mutation_rate is None:
        sys.exit('Error: The msprime arguments must include `population_configurations` and `mutation_rate`.')
    migration_matrix = args.pop('migration_matrix', None)
    events = args.pop('demographic_events', None)
    pop_eff_size = args.pop('Ne', None)
    ancestry_model = args.pop('model', None)
    seed = args.pop('random_seed', None)
    # The others are set by RADinitio (e.g., the length), or do not apply to it
    not_supported = [ arg for arg, value in args.items() if value is not None ]
    if not_supported:
        sys.exit(f'Error: These msprime arguments are not supported by RADinitio: {", ".join(not_supported)}.')
    samples = {}
    for pop, name in zip(pops, get_population_names(len(pops))):
        # Keep the names given by the user
        pop.metadata = { 'name' : name, **(pop.metadata or {}) }
        n_seqs = pop.sample_size or 0
        assert n_seqs % ploidy == 0
        samples[pop.metadata['name']] = n_seqs // ploidy
    demography = msprime.Demography.from_old_style(
        pops,
        migration_matrix=migration_matrix,
        demographic_events=events,
        Ne=1 if pop_eff_size is None else pop_eff_size,
        ignore_sample_size=True)
    return PopulationOptions(demography, samples, mutation_rate, ancestry_model, seed)

def write_popmap(popmap_file : str, population_opts) -> None:
    '''
    Write the population map: a tab-separated file with the ID and population of each sample.
    Args:
        popmap_file :     (str) Path to the output file
        population_opts : (PopulationOptions or dict) Options of the populations
    Returns:
        None
    '''
    population_opts = get_population_options(population_opts)
    with open(popmap_file, 'w') as popmap:
        for sample, pop in population_opts.get_sample_names():
            popmap.write(f'{sample}\t{pop}\n')

def read_popmap_samples(popmap_file : str) -> list:
    '''
    Read the samples of a population map. Empty lines are skipped. Exits if there are no samples,
    or if any are repeated.
    Args:
        popmap_file : (str) Path to the population map, made by `write_popmap()`. It can be edited
                      to remove or reorder samples
    Returns:
        samples : (list) Sample IDs, in the order of the file
    '''
    with open(popmap_file, 'r') as popmap:
        samples = [ line.split('\t')[0].strip() for line in popmap if line.strip() ]
    if len(samples) == 0:
        sys.exit(f'Error in the population map ({popmap_file}): it does not have any samples.')
    repeated = sorted({ sample for sample in samples if samples.count(sample) > 1 })
    if len(repeated) > 0:
        sys.exit(f'Error in the population map ({popmap_file}): these samples are repeated: {join_ids(repeated)}')
    return samples

def save_demography(population_opts, path : str) -> None:
    '''
    Save the demographic model in demes format, so that it can be used in other runs. Prints
    a message instead if the model cannot be described in this format.
    Args:
        population_opts : (PopulationOptions or dict) Options of the populations
        path :            (str) Path to the output file
    Returns:
        None
    '''
    population_opts = get_population_options(population_opts)
    text = population_opts.demes_text
    if text is None:
        # Some models do not have an equivalent, e.g., if the oldest populations do not have a constant size
        try:
            text = demes.dumps(population_opts.demography.to_demes())
        except ValueError as error:
            print(f'    The demographic model cannot be saved as a demes file ({error}).', flush=True)
            return
    with open(path, 'w') as fh:
        fh.write(text)

def print_msp_params(population_opts, log_file) -> None:
    '''
    Print the options of the populations.
    Args:
        population_opts : (PopulationOptions or dict) Options of the populations
        log_file :        (file) Open file
    Returns:
        None
    '''
    print(f'\n{get_population_options(population_opts)}', file=log_file, flush=True)

def warn_about_population(population_opts) -> None:
    '''
    Print warnings for options of the populations that are valid, but probably a mistake: more
    individuals than the size of their population, or a very high mutation rate.
    Args:
        population_opts : (PopulationOptions or dict) Options of the populations
    Returns:
        None
    '''
    population_opts = get_population_options(population_opts)
    for pop, n_indv in population_opts.samples.items():
        size = population_opts.demography[pop].initial_size
        if n_indv > size:
            warn(f'{n_indv:,} individuals are sampled from the population `{pop}`, but its effective size is only {size:g}.')
    if population_opts.mut_rate > HIGH_MUTATION_RATE:
        warn(f'The mutation rate ({population_opts.mut_rate:g}) is very high, so the simulation can take a long time and use a lot of memory.')

def remove_invariant_sites(tree_seq : tskit.TreeSequence) -> tskit.TreeSequence:
    '''
    Remove the sites in which all the samples have the same allele. This only happens when
    there are several mutations at the same site, e.g., A > C > A.
    '''
    n_mutations = np.bincount(tree_seq.mutations_site, minlength=tree_seq.num_sites)
    variant = tskit.Variant(tree_seq)
    invariant = []
    for site in np.flatnonzero(n_mutations > 1):
        variant.decode(site)
        if len(np.unique(variant.genotypes)) == 1:
            invariant.append(site)
    return tree_seq.delete_sites(invariant) if invariant else tree_seq

def get_mutation_rate_map(sequence : str, mutation_rate : float) -> msprime.RateMap:
    '''
    Make the map of the mutation rate along a sequence. It is 0 in the positions with Ns.
    Args:
        sequence :      (str) Sequence of the chromosome
        mutation_rate : (float) Mutation rate of the other positions, per base per generation
    Returns:
        rate_map : (msprime.RateMap) Mutation rates
    '''
    bases = np.frombuffer(sequence.encode('ascii'), dtype=np.int8)
    # Find each stretch of the sequence, with and without known bases
    known = np.isin(bases, np.frombuffer(b'ACGT', dtype=np.int8))
    starts = np.concatenate([[0], np.flatnonzero(np.diff(known)) + 1])
    return msprime.RateMap(
        position = np.append(starts, len(bases)),
        rate = np.where(known[starts], mutation_rate, 0.0))

def sim_substitutions(
        tree_seq : tskit.TreeSequence,
        sequence : str,
        mutation_rate : float,
        mutation_opts : MutationModel=MutationModel(),
        seed : int=None) -> tskit.TreeSequence:
    '''
    Add substitutions to the genealogies of a chromosome, using the genome as the ancestral
    sequence.
    Args:
        tree_seq :      (tskit.TreeSequence) Genealogies, without mutations
        sequence :      (str) Sequence of the chromosome
        mutation_rate : (float) Rate of substitutions, per base per generation
        mutation_opts : (MutationModel) Substitution model
        seed :          (int or None) Seed for `msprime`. None uses a random seed
    Returns:
        tree_seq : (tskit.TreeSequence) Genealogies with substitutions
    '''
    assert isinstance(mutation_opts, MutationModel)
    bases = np.frombuffer(sequence.encode('ascii'), dtype=np.int8)
    assert len(bases) == tree_seq.sequence_length
    rate_map = get_mutation_rate_map(sequence, mutation_rate)
    if seed is None:
        seed = np.random.randint(1, 2**32, dtype=np.uint32)
    mutate = lambda ts: msprime.sim_mutations(ts, rate=rate_map, model=mutation_opts.substitution_model(), random_seed=int(seed))
    # By default, msprime chooses the ancestral bases at random, but it keeps those of existing sites.
    # Thus, run it once to find the mutated positions, and again after adding the genome bases to them.
    # Both runs have the same mutated positions, since they use the same seed.
    positions = mutate(tree_seq).sites_position
    tables = tree_seq.dump_tables()
    tables.sites.set_columns(
        position = positions,
        ancestral_state = bases[positions.astype(int)],
        ancestral_state_offset = np.arange(len(positions) + 1, dtype=np.uint32))
    mutated = mutate(tables.tree_sequence())
    if not np.array_equal(mutated.sites_position, positions):
        raise RuntimeError('The two msprime runs have mutations at different positions. This msprime version is not supported.')
    return mutated

def add_indels(
        tree_seq : tskit.TreeSequence,
        sequence : str,
        mutation_rate : float,
        mutation_opts : MutationModel=MutationModel(),
        seed : int=None) -> tskit.TreeSequence:
    '''
    Add indels to genealogies that already have the substitutions. `msprime` simulates which
    samples have each indel, and `MutationModel` its length and sequence. If an indel is at
    the same position as a substitution, only the indel is kept.
    Args:
        tree_seq :      (tskit.TreeSequence) Genealogies, with or without substitutions
        sequence :      (str) Sequence of the chromosome
        mutation_rate : (float) Rate of indels, per base per generation
        mutation_opts : (MutationModel) Model for the type, length, and sequence of the indels.
                        They are chosen with the global random generators
        seed :          (int or None) Seed for `msprime`. None uses a random seed
    Returns:
        tree_seq : (tskit.TreeSequence) Genealogies with substitutions and indels
    '''
    assert isinstance(mutation_opts, MutationModel)
    assert len(sequence) == tree_seq.sequence_length
    if seed is None:
        seed = np.random.randint(1, 2**32, dtype=np.uint32)
    # The alleles are 0 (genome) and 1 (indel)
    indels = msprime.sim_mutations(
        tree_seq,
        rate = get_mutation_rate_map(sequence, mutation_rate),
        model = msprime.BinaryMutationModel(),
        keep = False,
        random_seed = int(seed))
    # Each position has a single variant. Keep the indels, since they are less common
    shared = np.flatnonzero(np.isin(tree_seq.sites_position, indels.sites_position))
    tables = tree_seq.delete_sites(shared).dump_tables()
    for site in indels.sites():
        position = int(site.position)
        ref, alt = mutation_opts.indel(position, sequence, mutation_opts.choose_indel_type())
        site_id = tables.sites.add_row(position=position, ancestral_state=ref)
        for mutation in site.mutations:
            tables.mutations.add_row(
                site = site_id,
                node = mutation.node,
                time = mutation.time,
                derived_state = alt if mutation.derived_state == '1' else ref)
    # Sort the sites by position, and find again which mutations are on top of others
    tables.mutations.parent = np.full(tables.mutations.num_rows, tskit.NULL, dtype=np.int32)
    tables.sort()
    tables.build_index()
    tables.compute_mutation_parents()
    return tables.tree_sequence()

def add_names_to_trees(tree_seq : tskit.TreeSequence, sample_names : list, chrom_name : str) -> tskit.TreeSequence:
    '''
    Add the names of the samples and the chromosome to a tree sequence, as metadata, so that they
    are in its file: `tree_seq.individual(0).metadata['name']` and `tree_seq.metadata['chromosome']`.
    Args:
        tree_seq :     (tskit.TreeSequence) Simulated genealogies and variants
        sample_names : (list) Name of each individual
        chrom_name :   (str) Chromosome ID
    Returns:
        tree_seq : (tskit.TreeSequence) Same genealogies and variants, with the names
    '''
    assert len(sample_names) == tree_seq.num_individuals
    tables = tree_seq.dump_tables()
    schema = tskit.MetadataSchema.permissive_json()
    tables.individuals.metadata_schema = schema
    tables.individuals.packset_metadata([ schema.validate_and_encode_row({'name' : name}) for name in sample_names ])
    tables.metadata_schema = schema
    tables.metadata = {'chromosome' : chrom_name}
    return tables.tree_sequence()

def sim_one_chromosome(
        population_opts,
        chromosome : Chromosome,
        out_path : str,
        seed : int=None,
        mutation_opts : MutationModel=MutationModel()) -> tskit.TreeSequence:
    '''
    Simulate the variants of one chromosome, and write them to a file.
    Args:
        population_opts : (PopulationOptions or dict) Options of the populations
        chromosome :      (Chromosome) Chromosome, including its recombination rate
        out_path :        (str) Path to the output file. It is a tree sequence if it ends in `.trees.tsz`
                          (or `.trees`, not compressed), and a gzipped VCF otherwise
        seed :            (int or None) Main seed of the run. It is not used if the population
                          options have their own seed
        mutation_opts :   (MutationModel) Model for the substitutions and indels
    Returns:
        tree_seq : (tskit.TreeSequence) Simulated genealogies and variants
    '''
    population_opts = get_population_options(population_opts)
    assert isinstance(chromosome, Chromosome)
    assert chromosome.rec is not None and type(chromosome.rec) == float
    # The population options can have their own seed
    if population_opts.seed is not None:
        seed = population_opts.seed
    ancestry_seed, mutation_seed, indel_seed = None, None, None
    if seed is not None:
        ancestry_seed = derive_seed(seed, 'msprime', chromosome.id, n_bits=32)
        mutation_seed = derive_seed(seed, 'msprime_mutations', chromosome.id, n_bits=32)
        indel_seed = derive_seed(seed, 'msprime_indels', chromosome.id, n_bits=32)
    # Simulate the genealogies
    tree_seq = msprime.sim_ancestry(
        population_opts.samples,
        demography = population_opts.demography,
        sequence_length = chromosome.len,
        recombination_rate = chromosome.rec,
        model = population_opts.ancestry_model,
        random_seed = ancestry_seed)
    # Add the mutations. The mutation rate includes both substitutions and indels
    indel_rate = population_opts.mut_rate * mutation_opts.indel_p
    tree_seq = sim_substitutions(tree_seq, chromosome.seq, population_opts.mut_rate - indel_rate, mutation_opts, mutation_seed)
    if indel_rate > 0:
        seed_task(seed, 'indel_alleles', chromosome.id)
        tree_seq = add_indels(tree_seq, chromosome.seq, indel_rate, mutation_opts, indel_seed)
    tree_seq = remove_invariant_sites(tree_seq)
    sample_names = [ sample for sample, _ in population_opts.get_sample_names() ]
    tree_seq = add_names_to_trees(tree_seq, sample_names, chromosome.id)
    if str(out_path).endswith('.trees.tsz'):
        # Short columns are filled up to the chunk size. The default, 8 million values, is slower
        # and uses more memory, and the files are not smaller
        tszip.compress(tree_seq, out_path, chunk_size=2**16)
        return tree_seq
    if str(out_path).endswith('.trees'):
        tree_seq.dump(out_path)
        return tree_seq
    # Convert into the 1-based positions of the VCF
    vcf_positions = lambda positions: np.asarray(positions).astype(int) + 1
    with gzip.open(out_path, 'wt', compresslevel=GZIP_LEVEL) as vcf_file:
        tree_seq.write_vcf(vcf_file, position_transform=vcf_positions, individual_names=sample_names)
    return tree_seq

class PopulationDiversity:
    '''
    Diversity of the simulated populations, over all the chromosomes. It includes all the
    simulated variants, before `merge_vcf()` removes some of them.
    Args:
        population_opts : (PopulationOptions) Options of the populations
    Attributes:
        pops :    (list) Names of the sampled populations
        ids :     (list) Numbers of the populations in the demographic model
        pairs :   (list) Pairs of populations, by their index in `pops`
        within :  (array) Mean number of differences between two sequences of each population
        between : (array) Mean number of differences between the sequences of each pair of populations
        length :  (int) Length of the sequence, in bp
    '''
    def __init__(self, population_opts : PopulationOptions):
        self.pops = list(population_opts.samples)
        self.ids = [ population_opts.demography[pop].id for pop in self.pops ]
        self.pairs = [ (i, j) for j in range(len(self.pops)) for i in range(j) ]
        self.within = np.zeros(len(self.pops))
        self.between = np.zeros(len(self.pairs))
        self.length = 0
    def add(self, tree_seq : tskit.TreeSequence, length : int=None) -> None:
        '''
        Add one chromosome.
        Args:
            tree_seq : (tskit.TreeSequence) Simulated genealogies and variants
            length :   (int or None) Number of positions that can have variants, i.e., without
                       Ns. None uses the length of the chromosome
        '''
        samples = [ tree_seq.samples(population=i) for i in self.ids ]
        self.within += tree_seq.diversity(samples, span_normalise=False)
        if self.pairs:
            self.between += tree_seq.divergence(samples, indexes=self.pairs, span_normalise=False)
        self.length += tree_seq.sequence_length if length is None else length
    def merge(self, other) -> None:
        '''
        Add the chromosomes of another object, with the same populations.
        Args:
            other : (PopulationDiversity) Diversity of other chromosomes
        '''
        assert self.pops == other.pops
        self.within += other.within
        self.between += other.between
        self.length += other.length
    def diversity(self) -> dict:
        '''Nucleotide diversity (pi): { population : pi }. It is NaN if the length is 0.'''
        length = self.length or float('nan')
        return { pop : float(n / length) for pop, n in zip(self.pops, self.within) }
    def fst(self) -> dict:
        '''
        Fst of each pair of populations: { (population 1, population 2) : Fst }. This is
        1 - (differences within / differences between). It is NaN if there are no differences.
        '''
        fst = {}
        for (i, j), between in zip(self.pairs, self.between):
            within = (self.within[i] + self.within[j]) / 2
            fst[(self.pops[i], self.pops[j])] = float(1 - within / between) if between > 0 else float('nan')
        return fst
    def __str__(self):
        text = 'Nucleotide diversity (pi) of the simulated populations:'
        for pop, value in self.diversity().items():
            text += f'\n    {pop}: {value:.5f}'
        fst = self.fst()
        if fst:
            text += '\nFst between the simulated populations:'
            values = [ value for value in fst.values() if not np.isnan(value) ]
            # Only show a summary if there are too many pairs
            if len(self.pops) <= 10:
                for (pop_1, pop_2), value in fst.items():
                    text += f'\n    {pop_1} - {pop_2}: {value:.4f}'
            elif values:
                text += f'\n    Mean: {np.mean(values):.4f}; range: {min(values):.4f} - {max(values):.4f} ({len(fst):,} pairs)'
        return text

def sim_chromosome_diversity(
        chromosome : Chromosome,
        population_opts : PopulationOptions,
        out_dir : str,
        suffix : str,
        seed : int=None,
        mutation_opts : MutationModel=MutationModel()) -> PopulationDiversity:
    '''
    Simulate one chromosome of `sim_all_chromosomes()`. Only the diversity is returned, and not the
    tree sequence, since it can be large and may have to be sent from another process.
    Args:
        chromosome : (Chromosome) Chromosome, including its recombination rate
        suffix :     (str) Extension of the output file
        The others are the same as in `sim_all_chromosomes()`
    Returns:
        diversity : (PopulationDiversity) Diversity of this chromosome
    '''
    tree_seq = sim_one_chromosome(population_opts, chromosome, f'{out_dir}/{chromosome.id}.{suffix}', seed, mutation_opts)
    diversity = PopulationDiversity(population_opts)
    diversity.add(tree_seq, chromosome.len - chromosome.seq.count('N'))
    return diversity

def sim_all_chromosomes(
        population_opts,
        genome_dict : dict,
        out_dir : str,
        seed : int=None,
        mutation_opts : MutationModel=MutationModel(),
        out_fmt : str='trees',
        cpus : int=1) -> PopulationDiversity:
    '''
    Simulate the variants of all the chromosomes, and print the diversity of the populations.
    Args:
        population_opts : (PopulationOptions or dict) Options of the populations
        genome_dict :     (dict) Genome sequences: { chromosome ID : Chromosome object }
        out_dir :         (str) Path to an existing directory, for one file per chromosome
        seed :            (int or None) Main seed of the run
        mutation_opts :   (MutationModel) Model for the substitutions and indels
        out_fmt :         (str) Format of the files: `trees` (tree sequences) or `vcf`
        cpus :            (int) Number of processes, each one with a different chromosome
    Returns:
        diversity : (PopulationDiversity) Diversity of the simulated populations
    '''
    population_opts = get_population_options(population_opts)
    assert os.path.isdir(out_dir)
    suffix = {'trees' : 'trees.tsz', 'vcf' : 'vcf.gz'}[out_fmt]
    # Start with the longest chromosomes, so that one of them is not left alone at the end. Each
    # process only receives the sequence of its chromosome, and not the genome, to save memory.
    chromosomes = sorted(genome_dict.values(), key=lambda chromosome : (-chromosome.len, chromosome.id))
    shared = dict(population_opts=population_opts, out_dir=out_dir.rstrip('/'), suffix=suffix, seed=seed, mutation_opts=mutation_opts)
    results = run_tasks(sim_chromosome_diversity, [ dict(chromosome=chromosome) for chromosome in chromosomes ], shared, cpus,
                        report=lambda task : print(f"    {task['chromosome'].id}: done", flush=True))
    diversity = PopulationDiversity(population_opts)
    for _, result in sorted(zip([ chromosome.id for chromosome in chromosomes ], results), key=lambda item : item[0]):
        diversity.merge(result)
    print(f'\n{diversity}', flush=True)
    return diversity
