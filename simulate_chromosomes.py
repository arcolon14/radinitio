#!/usr/bin/python 

import msprime
import time, sys, optparse

#
# set command line variables:
#
p = optparse.OptionParser()
p.add_option('--chrom-id',  type='str', dest='chrom',   help='chromosome name/id')
p.add_option('--length',    type='int', dest='len',     help='length of chromosome in bp')
p.add_option('--outpath',   type='str', dest='out',     help='output directory')
p.add_option('--num-pops',  type='int', dest='npops',   help='number of populations')
p.add_option('--pop1-eff',  type='int', dest='ne1',     help='Ne population 1')
p.add_option('--pop2-eff',  type='int', dest='ne2',     help='Ne population 2')
p.add_option('--pop1-size', type='int', dest='n1',      help='Number of chromosomes sampled from population 1. Twice to the number of samples')
p.add_option('--pop2-size', type='int', dest='n2',      help='Number of chromosomes sampled from population 2. Twice to the number of samples.')
p.add_option('--recomb-r',  type='int', dest='recom_r', help='recombination rate per base per generation')
p.add_option('--mut-r',     type='int', dest='mut_r',   help='mutation rate per base per generation')
p.add_option('--migra-r',   type='int', dest='mig_r',   help='symmetric migration rate, ~4m (m = per generation migration rate).')

opts, args = p.parse_args()

starttime = time.time()
def elapsed():
    return round(time.time()-starttime, 2)

#
# create msprime objects for population information
#
pops_conf = [
msprime.PopulationConfiguration(                    # for population 1
    sample_size=opts.n1,                            # individual sequences (diploid) sampled from pop1.
    initial_size=opts.ne1,                          # if None, it is equal to Ne
    growth_rate=0.0),
                           
msprime.PopulationConfiguration(                    # for population 2
    sample_size=opts.n2,
    initial_size=opts.ne2,
    growth_rate=0.0)
    ]

#
# determine migration parameters
#
M = opts.mig_r                                          # symmetric migration rate for m = 0.002
d = opts.npops                                          # number of populations (demes)
m = M / (4 * (d - 1))                                   # per generation migration rate
matrix = [ [ 0 , m ] , 
           [ m , 0 ] ]

#  
# create msprime simulation object
#
simulation = msprime.simulate(
    Ne=(opts.ne1 + opts.ne2),
    length=opts.len,
    recombination_rate=opts.recom_r,
    mutation_rate=opts.mut_r,
    population_configurations=(pops_conf),
    migration_matrix=matrix)

#
# output simulation as a VCF
#
out_vcf = opts.out+'/'+opts.chrom+'-simulated_snps.vcf'
with open(out_vcf, 'w') as vcf_file:
    simulation.write_vcf( vcf_file, 2 )

#
# output and finish
#
print( elapsed(), '- Total Time:', opts.chrom)
sys.stdout.flush()
