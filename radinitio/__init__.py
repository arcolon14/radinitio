import random, re, gzip, time, sys, argparse, os, multiprocessing
import numpy as np
from scipy.stats import poisson, binom
import msprime

def simulate(genome,
    msprime_args,
    indel_rate=0.01,
    pcr_opts=None):

    assert type(genome) == dict
    assert type(msprime_args) == dict
    pass

#
# function to load chromosome list into a set
# structure:      set('chrom1', 'chrom2', ... )
def chrom_set(chrom_list_path):
    chrom_s = set()
    for line in open(chrom_list_path, 'r'):
        chrom_s.add(line.strip('\n'))
    return chrom_s

#
# function to generate genome dictionary
# structure of this dictionary:     { chromosome_id : ATCGCAGGACTTACG... }
def load_genome(fasta_f, chrom_selection=None):
    assert chrom_selection is None or type(chrom_selection) == set
    # Create the empty dictionary
    genome_dict = dict()
    seq = []
    name = None
    for line in gzip.open(fasta_f, 'rt'):
        line = line.strip('\n')
        if line[0] == '>':
            if name is not None:
                # Only add sequence if there is no chromosome
                # selection or if chromosome is in the selection.
                if name in chrom_selection or chrom_selection is None:
                    genome_dict[name] = ''.join(seq)
            # Have the sequence ID be only the chromosome ID and not the whole fasta header
            name = line[1:].split()[0]
            # Clear old sequence when new name is seen
            seq = []
        else:
            seq.append(line.upper())
    if name in chrom_selection or chrom_selection is None:
        genome_dict[name] = ''.join(seq)
    return genome_dict
#
# Functions for individual msprime simulation
def msprime_sim(length, recombination_rate, mutation_rate, population_configurations, migration_matrix):
    simulation = msprime.simulate(
        length=length,
        recombination_rate=recombination_rate,
        mutation_rate=mutation_rate,
        population_configurations=population_configurations,
        migration_matrix=migration_matrix)
    return simulation

#
# Function to do msprime simulations for all chromosomes
def sim_chromosomes(out_dir, chrom_lengths, chrom_recombination_rates, msprime_simulate_args):
    out_dir = out_dir.rstrip('/')
    if not os.path.exists(out_dir):
        os.mkdir(out_dir)
    elif not os.path.isdir(out_dir) or not os.path.readable(out_dir):
        sys.exit('oops')
    for chrom in sorted(chrom_lengths.keys()):
        # Run msprime simulation.
        simulation = msprime_sim(
            length = chrom_lengths[chrom],
            recombination_rate = chrom_recombination_rates[chrom],
            **msprime_simulate_args)
        # Write simulation output as VCF
        o_vcf_path = '{}/{}.vcf.gz'.format(out_dir, chrom)
        with gzip.open(o_vcf_path, 'wt') as vcf_file:
            simulation.write_vcf(vcf_file, 2)


# def sim_chroms(...)
# def extract_loci(...)
# def sim_reads(...)
