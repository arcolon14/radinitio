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

import gzip
import os
import sys

import msprime
import numpy as np

from .genome import Chromosome
from .rng import derive_seed

# Function to generate the popmap from msprime model
def write_popmap(popmap_file, population_configurations, ploidy = 2):
    popmap = open(popmap_file, 'w')
    sample = 0
    sam_list = []
    # parse the population configurations and count samples
    for i, pop in enumerate(population_configurations):
        assert pop.sample_size % ploidy == 0
        for _ in range(pop.sample_size // ploidy):
            sam_list.append( (sample, i) )
            sample += 1
    # determine padding for samples and populations
    pad_s = '0{}d'.format(len(str(sam_list[-1][0])))
    pad_p = '0{}d'.format(len(str(sam_list[-1][1])))
    # Write popmap from sample list
    for s in sam_list:
        sam = 'msp_' + str(format(s[0], pad_s))
        pop = 'pop'  + str(format(s[1], pad_p))
        popmap.write('{}\t{}\n'.format(sam, pop))

# Check the parameters of the island model
# Some of them would keep msprime running forever, since the samples may never share an ancestor
def check_island_model_parameters(n_seq_indv, pop_eff_size, n_pops, mutation_rate, pop_immigration_rate, growth_rate):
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

# Make simple msprime island model
# TODO: Upgrade to MSPRIME v1
def simple_msp_island_model(n_seq_indv, pop_eff_size, n_pops, mutation_rate=7e-8, pop_immigration_rate=0.001, growth_rate=0.0):
    # Check the parameters
    check_island_model_parameters(n_seq_indv, pop_eff_size, n_pops, mutation_rate, pop_immigration_rate, growth_rate)
    # Msprime parameters
    # Create the population(s).
    pops = [
        msprime.PopulationConfiguration(
            sample_size = 2 * n_seq_indv,
            initial_size = pop_eff_size,
            growth_rate = growth_rate)
        for i in range(n_pops) ]
    msprime_simulate_args = {
        'mutation_rate' : mutation_rate,
        'population_configurations' : pops }
    if n_pops > 1:
        # Create the (symmetric) migration matrix.
        # In msprime, each element `M[j,k]` of the migration matrix defines the fraction
        # of population `j` that consists of migrants from population `k` in each generation.
        # Additionally, there should be zeroes on the diagonal.
        # `pop_immigration_rate` = Total per-population per-generation immigration rate.
        m = pop_immigration_rate / (n_pops - 1)
        migration_matrix = [ [
                0 if k == j else m
                for k in range(n_pops) ]
                for j in range(n_pops) ]
        msprime_simulate_args['migration_matrix'] = migration_matrix
    return msprime_simulate_args

# Print msprime parameters
def print_msp_params(msprime_simulate_args, log_file):
    # Print msprime options
    pop_conf = msprime_simulate_args['population_configurations']
    print(f'''\nmsprime demographic model options:
    Mutation rate:           {msprime_simulate_args['mutation_rate']:.6g}
    Number of populations:   {len(pop_conf)}''', file=log_file, flush=True)
    for i in range(len(pop_conf)):
        print(f'    Pop {i+1} Ne:                {pop_conf[i].initial_size}', file=log_file, flush=True)
        print(f'    Pop {i+1} sample size:       {pop_conf[i].sample_size//2}', file=log_file, flush=True)
    if len(pop_conf) > 1:
        print('    Migration matrix:',  file=log_file, flush=True)
        mig_mat = msprime_simulate_args['migration_matrix']
        for row in mig_mat:
            print('            ', row,  file=log_file, flush=True)

# Function to do msprime simulations for one chromosome
def sim_one_chromosome(msprime_simulate_args, chromosome, vcf_path, seed=None):
    assert isinstance(chromosome, Chromosome)
    assert chromosome.rec is not None and type(chromosome.rec) == float
    # Seed msprime, unless the user already did so in the msprime arguments
    if seed is not None and msprime_simulate_args.get('random_seed') is None:
        msprime_simulate_args = {
            **msprime_simulate_args,
            'random_seed' : derive_seed(seed, 'msprime', chromosome.id, n_bits=32) }
    simulation = msprime.simulate(
        **msprime_simulate_args,
        length = chromosome.len,
        recombination_rate = chromosome.rec)
    # Convert into the 1-based positions of the VCF
    vcf_positions = lambda positions: np.floor(positions).astype(int) + 1
    with gzip.open(vcf_path, 'wt') as vcf_file:
        simulation.write_vcf(vcf_file, 2, position_transform=vcf_positions)

# TODO: Update reporting here
def sim_all_chromosomes(msprime_simulate_args, genome_dict, out_dir, seed=None):
    assert os.path.isdir(out_dir)
    for chrom_name in sorted(genome_dict):
        print('    {}...'.format(chrom_name), flush=True)
        chromosome = genome_dict[chrom_name]
        vcf_path = '{}/{}.vcf.gz'.format(out_dir.rstrip('/'), chrom_name)
        sim_one_chromosome(msprime_simulate_args, chromosome, vcf_path, seed)
