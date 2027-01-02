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

from .alleles import extract_rad_alleles, report_dropped_alleles
from .genome import load_genome
from .library import LibraryOptions
from .loci import extract_reference_rad_loci
from .mutations import MutationModel
from .parallel import check_cpus
from .pcr import PCRDups
from .population import (
    PopulationOptions, get_population_options, print_msp_params, save_demography, sim_all_chromosomes, warn_about_population, write_popmap)
from .sam import write_sam_files
from .sequencing import sequence_library
from .variants import check_variants_genome, create_rad_pos_set_dict, filter_rad_variants, get_sample_indexes, merge_vcf
from .utils import GZIP_LEVEL

# The four stages of the pipeline are `simulate()`, `make_population()`, `make_library_seq()`, and
# `tally_rad_loci()`. The `radinitio` command runs one of them. The other functions are the steps
# that they have in common.

def print_target_sequences(chromosomes : list, min_seq_len : int) -> None:
    '''
    Report which sequences of the genome are used.
    Args:
        chromosomes : (list or None) IDs of the chromosomes, or None for all of them
        min_seq_len : (int) Minimum length of the sequences, in bp. Only reported if using all of them
    Returns:
        None
    '''
    if chromosomes is None:
        print('Target sequences not specified. Simulating over all sequences in the reference genome.', flush=True)
        if min_seq_len > 0:
            print(f'    Keeping sequences larger than {min_seq_len:,} bp.', flush=True)
    else:
        print(f'Simulating for {len(chromosomes):,} target sequences.', flush=True)

def set_recombination_rates(genome_dict : dict, chrom_recomb_rates) -> None:
    '''
    Set the recombination rate of each chromosome.
    Args:
        genome_dict :        (dict) Chromosome objects, by their ID. Modified by this function
        chrom_recomb_rates : (float or dict) Rate per base and generation, either the same for all the
                             chromosomes, or a dictionary with the rate of each one
    Returns:
        None
    '''
    assert isinstance(chrom_recomb_rates, (dict, float, int))
    for chrom in genome_dict:
        if type(chrom_recomb_rates) == dict:
            assert chrom in chrom_recomb_rates
            genome_dict[chrom].rec = chrom_recomb_rates[chrom]
        else:
            genome_dict[chrom].rec = chrom_recomb_rates

# Output directory with the variants of each chromosome, for each format
VARIANTS_DIR = 'msprime_variants'

def simulate_variants(
        out_dir : str,
        genome_dict : dict,
        population_opts : PopulationOptions,
        mutation_opts : MutationModel,
        seed : int,
        sim_out_fmt : str='trees',
        cpus : int=1) -> None:
    '''
    Simulate the variants of all the chromosomes, and save them with the population map and the
    demographic model.
    Args:
        out_dir :         (str) Path to the output directory. Its `msprime_variants` and
                          `ref_loci_vars` directories must exist
        genome_dict :     (dict) Chromosome objects, by their ID
        population_opts : (PopulationOptions) Options of the populations
        mutation_opts :   (MutationModel) Model for the mutations
        seed :            (int or None) Main seed of the run
        sim_out_fmt :     (str) Format of the variants of each chromosome: `trees` or `vcf`
        cpus :            (int) Number of processes to simulate the chromosomes
    Returns:
        None
    '''
    variants_dir = f'{out_dir}/{VARIANTS_DIR}'
    print('\nSimulating chromosomes with msprime...', flush=True)
    sim_all_chromosomes(population_opts, genome_dict, variants_dir, seed, mutation_opts, sim_out_fmt, cpus)
    print('\nWriting the popmap.tsv...', flush=True)
    write_popmap(f'{out_dir}/popmap.tsv', population_opts)
    save_demography(population_opts, f'{out_dir}/demography.yaml')
    print('\nMerging the variants of all the chromosomes...', flush=True)
    merge_vcf(genome_dict, variants_dir, f'{out_dir}/ref_loci_vars', mutation_opts, seed)

def simulate_library(
        out_dir : str,
        genome_dict : dict,
        genome_vcf_dir : str,
        popmap_file : str,
        library_opts : LibraryOptions,
        mutation_opts : MutationModel,
        pcr_opts : PCRDups,
        seed : int,
        read_sam : str=None,
        cpus : int=1) -> None:
    '''
    Extract the RAD loci and the alleles of each sample, and sequence them.
    Args:
        out_dir :        (str) Path to the output directory. Its `ref_loci_vars`, `rad_alleles`, and
                         `rad_reads` directories must exist
        genome_dict :    (dict) Chromosome objects, by their ID
        genome_vcf_dir : (str) Path to the directory with the merged VCF (`ri_master.vcf.gz`)
        popmap_file :    (str) Path to the population map
        library_opts :   (LibraryOptions) Library options
        mutation_opts :  (MutationModel) Model used to choose the PCR mutations
        pcr_opts :       (PCRDups) Model for the PCR duplicates and errors
        seed :           (int or None) Main seed of the run
        read_sam :       (str or None) Coordinates of the SAM files with the true alignments of the
                         reads: `genome`, `locus`, or `both`. None does not make them
        cpus :           (int) Number of processes for the alleles, the reads, and the SAM files
    Returns:
        None
    '''
    rad_alleles_dir = f'{out_dir}/rad_alleles'
    ref_loci_dict = extract_reference_rad_loci(genome_dict, f'{out_dir}/ref_loci_vars', library_opts)
    if not any(ref_loci_dict.values()):
        sys.exit('Error: No RAD loci were retained, so there is nothing to sequence. Check the enzymes, the insert sizes, and the length of the sequences.')
    print('\nFiltering RAD variants...', flush=True)
    loci_pos_set = create_rad_pos_set_dict(ref_loci_dict)
    rad_variants = filter_rad_variants(ref_loci_dict, loci_pos_set, genome_vcf_dir, genome_dict, library_opts)
    print('\nExtracting RAD alleles...', flush=True)
    # Closed by `extract_rad_alleles()`
    dropped_path = f'{rad_alleles_dir}/dropped_alleles.tsv.gz'
    allele_log = gzip.open(dropped_path, 'wt', compresslevel=GZIP_LEVEL)
    extract_rad_alleles(ref_loci_dict, rad_variants, popmap_file, f'{genome_vcf_dir}/ri_master.vcf.gz', rad_alleles_dir, library_opts, log_f=allele_log, cpus=cpus)
    report_dropped_alleles(dropped_path)
    pcr_opts.print_seq_clone_dist(out_dir)
    print('\nSequencing library...', flush=True)
    sequence_library(f'{out_dir}/rad_reads', popmap_file, rad_alleles_dir, library_opts, mutation_opts, pcr_opts, seed, cpus)
    if read_sam is not None:
        print('\nWriting the alignments of the reads...', flush=True)
        write_sam_files(f'{out_dir}/rad_alignments', read_sam, popmap_file, f'{out_dir}/rad_reads', rad_alleles_dir,
                        f'{out_dir}/ref_loci_vars/reference_rad_loci.fa.gz', { chrom.id : chrom.len for chrom in genome_dict.values() }, cpus)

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
        seed = None,
        sim_out_fmt = 'trees',
        read_sam = None,
        cpus = 1):
    '''
    Run the whole pipeline: simulate the variants of a population, and then prepare and sequence a
    RAD library. This is the default of the `radinitio` command (`--simulate-all`).
    Args:
        out_dir :               (str) Path to the output directory. It must exist, without the
                                directories of a previous run
        genome_fa :             (str) Path to the genome (FASTA, can be gzipped)
        chromosomes :           (list or None) IDs of the chromosomes, or None for all of them
        chrom_recomb_rates :    (float or dict) Recombination rate, see `set_recombination_rates()`
        msprime_simulate_args : (PopulationOptions or dict) Options of the populations, or the
                                arguments of the old `msprime.simulate()`
        library_opts :          (LibraryOptions) Library options
        mutation_opts :         (MutationModel) Model for the mutations
        pcr_opts :              (PCRDups) Model for the PCR duplicates and errors
        min_seq_len :           (int) Minimum length of the sequences, in bp
        seed :                  (int) Main seed of the run. If None, the results are not repeatable
        sim_out_fmt :           (str) Format of the simulated variants of each chromosome: `trees` (tree
                                sequences) or `vcf`
        read_sam :              (str or None) Also save the true alignments of the reads, in SAM format,
                                with the coordinates of the `genome`, the `locus`, or `both`
        cpus :                  (int) Number of processes. Each one has a different chromosome when simulating
                                the variants, and a different sample when making the alleles, the reads,
                                and the SAM files. The results are the same with any
                                number. With more than 1, scripts must run their code inside
                                `if __name__ == '__main__':`
    Returns:
        None
    '''
    population_opts = get_population_options(msprime_simulate_args)
    assert isinstance(library_opts, LibraryOptions)
    assert isinstance(mutation_opts, MutationModel)
    assert isinstance(pcr_opts, PCRDups)
    check_cpus(cpus)
    assert os.path.exists(genome_fa)
    assert os.path.exists(out_dir)

    print_target_sequences(chromosomes, min_seq_len)
    print_msp_params(population_opts, sys.stdout)
    warn_about_population(population_opts)
    print(f'\n{mutation_opts}', flush=True)
    print(f'\n{library_opts}', flush=True)
    print(f'\n{pcr_opts}', flush=True)

    genome_dict = load_genome(genome_fa, chromosomes, min_seq_len)
    set_recombination_rates(genome_dict, chrom_recomb_rates)
    # After the input files are checked, so that the run can be repeated if there is an error in them
    for name in [VARIANTS_DIR, 'ref_loci_vars', 'rad_alleles', 'rad_reads']:
        os.mkdir(f'{out_dir}/{name}')
    simulate_variants(out_dir, genome_dict, population_opts, mutation_opts, seed, sim_out_fmt, cpus)
    simulate_library(out_dir, genome_dict, f'{out_dir}/ref_loci_vars', f'{out_dir}/popmap.tsv',
                     library_opts, mutation_opts, pcr_opts, seed, read_sam, cpus)

def make_population(
        out_dir,
        genome_fa,
        chromosomes,
        chrom_recomb_rates,
        msprime_simulate_args,
        mutation_opts = MutationModel(),
        min_seq_len = 0,
        seed = None,
        sim_out_fmt = 'trees',
        cpus = 1):
    '''
    Run only the first part of the pipeline: simulate the variants of a population
    (`--make-population`). The output can be used in several runs of `make_library_seq()`.
    Args:
        Same as in `simulate()`
    Returns:
        None
    '''
    population_opts = get_population_options(msprime_simulate_args)
    assert isinstance(mutation_opts, MutationModel)
    check_cpus(cpus)
    assert os.path.exists(genome_fa)
    assert os.path.exists(out_dir)
    out_dir = out_dir.rstrip('/')

    print_target_sequences(chromosomes, min_seq_len)
    print_msp_params(population_opts, sys.stdout)
    warn_about_population(population_opts)
    print(f'\n{mutation_opts}', flush=True)

    genome_dict = load_genome(genome_fa, chromosomes, min_seq_len)
    set_recombination_rates(genome_dict, chrom_recomb_rates)
    # After the input files are checked, so that the run can be repeated if there is an error in them
    for name in [VARIANTS_DIR, 'ref_loci_vars']:
        os.mkdir(f'{out_dir}/{name}')
    simulate_variants(out_dir, genome_dict, population_opts, mutation_opts, seed, sim_out_fmt, cpus)

def tally_rad_loci(
        out_dir,
        genome_fa,
        chromosomes = None,
        library_opts = LibraryOptions(),
        min_seq_len = 0):
    '''
    Only find the RAD loci of the genome, and report the number with each status
    (`--tally-rad-loci`).
    Args:
        out_dir :      (str) Path to the output directory. It must exist
        genome_fa :    (str) Path to the genome (FASTA, can be gzipped)
        chromosomes :  (list or None) IDs of the chromosomes, or None for all of them
        library_opts : (LibraryOptions) Library options
        min_seq_len :  (int) Minimum length of the sequences, in bp
    Returns:
        None
    '''
    assert isinstance(library_opts, LibraryOptions)
    assert os.path.exists(genome_fa)
    assert os.path.exists(out_dir)

    print_target_sequences(chromosomes, min_seq_len)
    print(f'\n{library_opts}', flush=True)

    genome_dict = load_genome(genome_fa, chromosomes, min_seq_len)
    extract_reference_rad_loci(genome_dict, f'{out_dir}/ref_loci_vars', library_opts)

def make_library_seq(
        out_dir,
        genome_fa,
        chromosomes,
        make_pop_sim_dir,
        library_opts = LibraryOptions(),
        mutation_opts = MutationModel(),
        pcr_opts = PCRDups(),
        min_seq_len = 0,
        seed = None,
        read_sam = None,
        cpus = 1):
    '''
    Run only the second part of the pipeline: prepare and sequence a RAD library, with the variants
    of a previous run (`--make-library-seq`).
    Args:
        make_pop_sim_dir : (str) Path to the output directory of `make_population()` or
                           `simulate()`. It must be different from `out_dir`
        The others are the same as in `simulate()`
    Returns:
        None
    '''
    assert isinstance(library_opts, LibraryOptions)
    assert isinstance(mutation_opts, MutationModel)
    assert isinstance(pcr_opts, PCRDups)
    check_cpus(cpus)
    make_pop_sim_dir = make_pop_sim_dir.rstrip('/')
    assert out_dir != make_pop_sim_dir
    assert os.path.exists(genome_fa)
    assert os.path.exists(out_dir)
    # Check the files of the previous run
    assert os.path.exists(make_pop_sim_dir)
    genome_vcf_dir = f'{make_pop_sim_dir}/ref_loci_vars'
    assert os.path.exists(f'{genome_vcf_dir}/ri_master.vcf.gz')
    popmap_file = f'{make_pop_sim_dir}/popmap.tsv'
    assert os.path.exists(popmap_file)
    # Stop before loading the genome if there are errors in the samples
    get_sample_indexes(popmap_file, f'{genome_vcf_dir}/ri_master.vcf.gz')

    print_target_sequences(chromosomes, min_seq_len)
    print(f'\n{library_opts}', flush=True)
    print(f'\n{pcr_opts}', flush=True)

    genome_dict = load_genome(genome_fa, chromosomes, min_seq_len)
    check_variants_genome(f'{genome_vcf_dir}/ri_master.vcf.gz', genome_dict)
    # After the input files are checked, so that the run can be repeated if there is an error in them
    for name in ['ref_loci_vars', 'rad_alleles', 'rad_reads']:
        os.mkdir(f'{out_dir}/{name}')
    simulate_library(out_dir, genome_dict, genome_vcf_dir, popmap_file, library_opts, mutation_opts, pcr_opts, seed, read_sam, cpus)
