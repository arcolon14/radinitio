'''
Main functions, which run all or several stages of the pipeline.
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

from .alleles import extract_rad_alleles
from .genome import load_genome
from .library import LibraryOptions
from .loci import extract_reference_rad_loci
from .mutations import MutationModel
from .pcr import PCRDups
from .population import get_population_options, print_msp_params, save_demography, sim_all_chromosomes, write_popmap
from .sequencing import sequence_library
from .utils import __version__, now, print_dependencies
from .variants import create_rad_pos_set_dict, filter_rad_variants, merge_vcf

#
# MAIN WRAPPER OPTIONS
# They run all or several parts of the pipeline.
# Are called by `__main__` and `radinitio` wrapper
#

# Main simulation wrapper - default in `__main__`
def simulate(
        out_dir,
        genome_fa,
        chromosomes,
        chrom_recomb_rates,
        msprime_simulate_args,
        library_opts = LibraryOptions(),
        mutation_opts = MutationModel(),
        pcr_opts = PCRDups(),
        min_seq_len = 0,
        seed = None):

    # Check variables and classes
    # PopulationOptions object, or a dictionary with the arguments of the old `msprime.simulate()`
    population_opts = get_population_options(msprime_simulate_args)
    assert isinstance(library_opts, LibraryOptions)
    assert isinstance(mutation_opts, MutationModel)
    assert isinstance(pcr_opts, PCRDups)

    # Create the output directory.
    assert os.path.exists(genome_fa)
    assert os.path.exists(out_dir)
    msprime_vcf_dir = '{}/msprime_vcfs'.format(out_dir)
    master_vcf_dir  = '{}/ref_loci_vars'.format(out_dir)
    rad_alleles_dir = '{}/rad_alleles'.format(out_dir)
    rad_reads_dir   = '{}/rad_reads'.format(out_dir)
    for d in [msprime_vcf_dir, master_vcf_dir, rad_alleles_dir, rad_reads_dir]:
        os.mkdir(d)

    if chromosomes is None:
        print('Target sequences not specified. Simulating over all sequences in the reference genome.', flush=True)
        if min_seq_len > 0:
            print(f'    Keeping sequences larger than {min_seq_len:,} bp.', flush=True)
    else:
        print(f'Simulating for {len(chromosomes):,} target sequences.', flush=True)
    print_msp_params(population_opts, sys.stdout)
    print(f'\n{mutation_opts}', flush=True)
    print(f'\n{library_opts}', flush=True)
    print(f'\n{pcr_opts}', flush=True)

    # Load the genome.
    genome_dict = load_genome(genome_fa, chromosomes, min_seq_len)
    if not len(genome_dict) > 0:
        print('No chromosomes/scaffolds loaded.')
        return

    # Assign the chromosome recombination rates.
    assert type(chrom_recomb_rates) in [dict, float]
    for c in genome_dict:
        if type(chrom_recomb_rates) == dict:
            assert c in chrom_recomb_rates
            genome_dict[c].rec = chrom_recomb_rates[c]
        else:
            genome_dict[c].rec = chrom_recomb_rates

    # Run msprime
    print('\nSimulating chromosomes with msprime...', flush=True)
    sim_all_chromosomes(population_opts, genome_dict, msprime_vcf_dir, seed, mutation_opts)
    # Write the population map.
    print('\nWriting the popmap.tsv...', flush=True)
    popmap_file = '{}/popmap.tsv'.format(out_dir)
    write_popmap(popmap_file, population_opts)
    # Save the demographic model.
    save_demography(population_opts, f'{out_dir}/demography.yaml')
    # Merge and process variants.
    print('\nMerging msprime VCFs and generating variants...', flush=True)
    merge_vcf(genome_dict, msprime_vcf_dir, master_vcf_dir, mutation_opts, seed)

    # Extract reference RAD loci and generate loci dictionary.
    ref_loci_dict = extract_reference_rad_loci(genome_dict, master_vcf_dir, library_opts)
    if not len(ref_loci_dict) > 0:
        print('No RAD loci retained.')
        return

    # Filter RAD variants
    # 1. Generate loci position set for filtering
    loci_pos_set = create_rad_pos_set_dict(ref_loci_dict)
    # 2. Filter
    print('\nFiltering RAD variants...', flush=True)
    rad_variants = filter_rad_variants(ref_loci_dict, loci_pos_set, master_vcf_dir, library_opts)
    # Extract RAD alleles
    print('\nExtracting RAD alleles...', flush=True)
    # Create log for dropped alleles
    allele_log = gzip.open('{}/dropped_alleles.tsv.gz'.format(rad_alleles_dir), 'wt')
    extract_rad_alleles(ref_loci_dict, rad_variants, popmap_file, rad_alleles_dir, library_opts, log_f=allele_log)
    # Print the distribution of PCR clone sizes.
    pcr_opts.print_seq_clone_dist(out_dir)
    # Sequence samples
    print('\nSequencing library...', flush=True)
    sequence_library(rad_reads_dir, popmap_file, rad_alleles_dir, library_opts, mutation_opts, pcr_opts, seed)


# Function to run RADinito variant generation and processing
# Starts with reference genome, msprime model params, and mutation options
# Produces msprime VCF, popmap, and processed genomic VCF
def make_population(
        out_dir,
        genome_fa,
        chromosomes,
        chrom_recomb_rates,
        msprime_simulate_args,
        mutation_opts = MutationModel(),
        min_seq_len = 0,
        seed = None):

    # Check variables and classes
    # PopulationOptions object, or a dictionary with the arguments of the old `msprime.simulate()`
    population_opts = get_population_options(msprime_simulate_args)
    assert isinstance(mutation_opts, MutationModel)

    # Create the output directory.
    assert os.path.exists(genome_fa)
    assert os.path.exists(out_dir)
    out_dir = out_dir.rstrip('/')
    msprime_vcf_dir = f'{out_dir}/msprime_vcfs'
    master_vcf_dir  = f'{out_dir}/ref_loci_vars'
    for d in [msprime_vcf_dir, master_vcf_dir]:
        os.mkdir(d)


    if chromosomes is None:
        print('Target sequences not specified. Simulating over all sequences in the reference genome.', flush=True)
        if min_seq_len > 0:
            print(f'    Keeping sequences larger than {min_seq_len:,} bp.', flush=True)
    else:
        print(f'Simulating for {len(chromosomes):,} target sequences.', flush=True)
    print_msp_params(population_opts, sys.stdout)
    print('\n{}'.format(mutation_opts), flush=True)

    # Load and check the genome
    genome_dict = load_genome(genome_fa, chromosomes, min_seq_len)
    if len(genome_dict) < 1:
        print('No chromosomes/scaffolds loaded.', flush=True)
        return

    # Assign the chromosome recombination rates.
    assert type(chrom_recomb_rates) in [dict, float]
    for c in genome_dict:
        if type(chrom_recomb_rates) == dict:
            assert c in chrom_recomb_rates
            genome_dict[c].rec = chrom_recomb_rates[c]
        else:
            genome_dict[c].rec = chrom_recomb_rates

    # Run msprime
    print('\nSimulating chromosomes with msprime...', flush=True)
    sim_all_chromosomes(population_opts, genome_dict, msprime_vcf_dir, seed, mutation_opts)
    # Write the population map.
    print('\nWriting the popmap.tsv...', flush=True)
    popmap_file = f'{out_dir}/popmap.tsv'
    write_popmap(popmap_file, population_opts)
    # Save the demographic model.
    save_demography(population_opts, f'{out_dir}/demography.yaml')
    # Merge and process variants.
    print('\nMerging msprime VCFs and generating variants...', flush=True)
    merge_vcf(genome_dict, msprime_vcf_dir, master_vcf_dir, mutation_opts, seed)


# Provide a breakdown of the number of RAD loci in the genome following library parameters
# Starts with a reference genome and library parameters
# Returns reference loci fasta and loci status breakdown
def tally_rad_loci(
        out_dir,
        genome_fa,
        chromosomes = None,
        library_opts = LibraryOptions(),
        min_seq_len = 0):

    # Check variables and classes
    assert isinstance(library_opts, LibraryOptions)

    # Create the output directory.
    assert os.path.exists(genome_fa)
    assert os.path.exists(out_dir)
    reference_dir  = f'{out_dir}/ref_loci_vars'
    if not os.path.exists(reference_dir):
        os.mkdir(reference_dir)

    # Open the log and report parameters.
    sys.stdout = open(f'{out_dir}/radinitio.log', "w")
    print(f'RADinitio version {__version__}', flush=True)
    print(f'radinitio.tally_rad_loci started on {now()}.\n', flush=True)
    print_dependencies()
    if chromosomes is None:
        print('Target sequences not specified. Simulating over all sequences in the reference genome.', flush=True)
        if min_seq_len > 0:
            print(f'    Keeping sequences larger than {min_seq_len:,} bp.', flush=True)
    else:
        print(f'Simulating for {len(chromosomes):,} target sequences.', flush=True)
    print(f'\n{library_opts}', flush=True)

    # Load and check the genome
    genome_dict = load_genome(genome_fa, chromosomes, min_seq_len)
    if len(genome_dict) > 0:
        # Extract reference RAD loci and generate loci dictionary.
        ref_loci_dict = extract_reference_rad_loci(genome_dict, reference_dir, library_opts)
    else:
        print('No chromosomes/scaffolds loaded.', flush=True)
    return

#
# Simulate library generation and sequencing
# Starts with the genome-wide VCF from msprime/merge_vcf and/or `make_population()`
# Returns reference loci, allele fasta, reads fasta
def make_library_seq(
        out_dir,
        genome_fa,
        chromosomes,
        make_pop_sim_dir,
        library_opts = LibraryOptions(),
        mutation_opts = MutationModel(),
        pcr_opts = PCRDups(),
        min_seq_len = 0,
        seed = None):

    # Check variables and classes
    assert isinstance(library_opts, LibraryOptions)
    assert isinstance(mutation_opts, MutationModel)
    assert isinstance(pcr_opts, PCRDups)
    make_pop_sim_dir = make_pop_sim_dir.rstrip('/')
    assert out_dir != make_pop_sim_dir

    # Check needed input/outputs
    assert os.path.exists(genome_fa)
    assert os.path.exists(out_dir)
    #   Check the `make_population` directory
    assert os.path.exists(make_pop_sim_dir)
    #   Check the genome-wide VCF
    genome_vcf_dir = f'{make_pop_sim_dir}/ref_loci_vars'
    assert os.path.exists(f'{genome_vcf_dir}/ri_master.vcf.gz')
    #   Check popmap
    popmap_file = f'{make_pop_sim_dir}/popmap.tsv'
    assert os.path.exists(popmap_file)

    # Create the output directory.
    ref_loci_dir = f'{out_dir}/ref_loci_vars'
    rad_alleles_dir = f'{out_dir}/rad_alleles'
    rad_reads_dir   = f'{out_dir}/rad_reads'
    for d in [ref_loci_dir, rad_alleles_dir, rad_reads_dir]:
        os.mkdir(d)

    if chromosomes is None:
        print('Target sequences not specified. Simulating over all sequences in the reference genome.', flush=True)
        if min_seq_len > 0:
            print(f'    Keeping sequences larger than {min_seq_len:,} bp.', flush=True)
    else:
        print(f'Simulating for {len(chromosomes):,} target sequences.', flush=True)
    print(f'\n{library_opts}', flush=True)
    print(f'\n{pcr_opts}', flush=True)

    # Load and check the genome
    genome_dict = load_genome(genome_fa, chromosomes, min_seq_len)
    if len(genome_dict) < 1:
        print('No chromosomes/scaffolds loaded.', flush=True)
        return

    # Extract reference RAD loci and generate loci dictionary.
    ref_loci_dict = extract_reference_rad_loci(genome_dict, ref_loci_dir, library_opts)
    if not len(ref_loci_dict) > 0:
        print('No RAD loci retained.')
        return

    # Filter RAD variants
    # 1. Generate loci position set for filtering
    loci_pos_set = create_rad_pos_set_dict(ref_loci_dict)
    # 2. Filter
    print('\nFiltering RAD variants...', flush=True)
    rad_variants = filter_rad_variants(ref_loci_dict, loci_pos_set, genome_vcf_dir, library_opts)
    # Extract RAD alleles
    print('\nExtracting RAD alleles...', flush=True)
    # Create log for dropped alleles
    allele_log = gzip.open('{}/dropped_alleles.tsv.gz'.format(rad_alleles_dir), 'wt')
    extract_rad_alleles(ref_loci_dict, rad_variants, popmap_file, rad_alleles_dir, library_opts, log_f=allele_log)
    # Print the distribution of PCR clone sizes.
    pcr_opts.print_seq_clone_dist(out_dir)
    # Sequence samples
    print('\nSequencing library...', flush=True)
    sequence_library(rad_reads_dir, popmap_file, rad_alleles_dir, library_opts, mutation_opts, pcr_opts, seed)
