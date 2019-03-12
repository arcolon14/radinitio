#!/usr/bin/env python3
import numpy as np
import msprime, sys, argparse, os
# This is for testing purposes
sys.path.insert(0, '/projects/catchenlab/angelgr2/radinitio_package/radinitio_repo/radinitio')
import radinitio as ri

program_name = os.path.basename(__file__)

#
# set command line variables:
p = argparse.ArgumentParser()
p.add_argument('-G', '--genome',          dest='geno')
p.add_argument('-L', '--chrom-list',      dest='clist')
p.add_argument('-V', '--msprime-vcf-dir', dest='vcfd')
p.add_argument('-P', '--msprime-vcf-dir', dest='msvd')
p.add_argument('-F', '--ref-loci-dir',    dest='refd')
p.add_argument('-A', '--rad-alleles-dir', dest='rald')
p.add_argument('-R', '--rad-reads-dir',   dest='rred')
p.add_argument('-r', '--res-enz',         dest='renz',               default=None)

p.add_argument('-t', '--n-threads',       dest='nthreads', type=int, default=1)

args = p.parse_args()

# Overwrite the help/usage behavior.
p.format_usage = lambda : '''\
{prog} --genome path --master-vcf path --outdir dir --reference path --enz str

Input/Output files:
    -g, --genome: path to reference genome (gzipped fasta file)
    -v, --master-vcf: path to master VCF with snps for all chromosomes (gzipped VCF)
    -o, --outdir: path to an output directory
    -r, --reference: path and basename for RAD reference files (fasta, VCF, distributions)

Library preparation/sequencing:
    -e, --enz: restriction enzyme (sbfI, pstI, ecoRI, bamHI, etc.)

'''.format(prog=program_name)
p.format_help = p.format_usage

for required in ['geno', 'vcfd', 'outd', 'ref', 'enz']:
    if args.__dict__[required] is None:
        print('Required argument \'{}\' is missing.\n'.format(required), file=sys.stderr)
        p.print_help()
        sys.exit(1)

chrom_list = open('./group.list').read().split()
chrom_list = chrom_list[:5]

# Generate genome dictionary and other genome variables
genome_dict = ri.load_genome('./test_genome.fa.gz', set(chrom_list))
# Length dictionary
length_dict = dict()
for chrom in chrom_list:
    length_dict[chrom] = len(genome_dict[chrom])
# Recomb dict
rec_dict = dict()
for chrom in chrom_list:
    rec_dict[chrom] = 3e-8

# Msprime variables
npops = 2
ne = 750
samples = 5
mig_r = 0.001
pops = []
for i in range(npops):
    pops.append(msprime.PopulationConfiguration(sample_size=samples*2, initial_size=ne, growth_rate=0.0))

m = mig_r / (4 * (npops - 1)) # per generation migration rate
mig_matrix = [ [ 0 if i == j else m
        for j in range(npops) ]
        for i in range(npops) ]

msprime_simulate_args = dict(
    mutation_rate=7e-8,
    population_configurations=pops,
    migration_matrix=mig_matrix)

length_dict = dict()
for chrom in chrom_list:
    length_dict[chrom] = len(genome_dict[chrom])

rec_dict = dict()
for chrom in chrom_list:
    rec_dict[chrom] = 3e-8

# Merge and process variants
muts_opts = ri.MutationModel(indel_prob = 0.1)

# set library options
library_opts = ri.LibraryOptions(coverage=10)

# pcr opts
pcr_opts = None

# set threads
threads = 1

# Path variables
msprime_vcf_dir = './msprime_vcfs'
popmap_file = './popmap.tsv'
ref_loci_dir = './ref_loci_vars'
master_vcf_dir = './ref_loci_vars'
rad_alleles_dir = './rad_alleles'
rad_reads_dir = './rad_reads'

# Main simulation wrapper
ri.simulate(genome_dict,
             length_dict,
             rec_dict,
             msprime_simulate_args,
             msprime_vcf_dir,
             popmap_file,
             ref_loci_dir,
             master_vcf_dir,
             rad_alleles_dir,
             rad_reads_dir,
             library_opts,
             muts_opts,
             pcr_opts,
             threads)