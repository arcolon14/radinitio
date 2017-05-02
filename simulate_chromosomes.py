#!/usr/bin/env python3

import msprime, allel
import time, sys, optparse
import numpy as np
#
# set command line variables:
#
p = optparse.OptionParser()
p.add_option('-c', '--chrom-id',  type='str',   dest='chrom',     help='chromosome name/id')
p.add_option('-l', '--length',    type='int',   dest='len',       help='length of chromosome in bp')
p.add_option('-o', '--outpath',   type='str',   dest='out',       help='output directory')
p.add_option(      '--n-pops',    type='int',   dest='npops',     help='number of populations')
p.add_option(      '--eff-sizes', type='str',   dest='ne',        help='Integer (or comma-sep list of integers) giving populations Ne')
p.add_option(      '--n-samples', type='str',   dest='n_samples', help='Integer (or comma-sep list of integers) giving the number of samples per population')
p.add_option(      '--recomb-r',  type='float', dest='recom_r',   help='recombination rate per base per generation')
p.add_option(      '--mut-r',     type='float', dest='mut_r',     help='mutation rate per base per generation')
p.add_option(      '--mig-r',     type='float', dest='mig_r',     help='symmetric migration rate, ~4m (m = per generation migration rate).')

opts, args = p.parse_args()

ne_list = [int(float(ne)) for ne in opts.ne.split(',')]
if len(ne_list) == 1:
    ne_list = [ne_list[0] for i in range(opts.npops)]
elif len(ne_list) != opts.npops:
    print('Error: bad --eff-size parameter')
    sys.exit()

samples_list = [int(float(s)) for s in opts.n_samples.split(',')]
if len(samples_list) == 1:
    samples_list = [samples_list[0] for i in range(opts.npops)]
elif len(samples_list) != opts.npops:
    print('Error: bad --n-samples parameter')
    sys.exit()

    
starttime = time.time()
def elapsed():
    return round(time.time()-starttime, 2)

#
# create msprime objects for population information
#
pop_conf = []
for i in range(opts.npops):
    x = msprime.PopulationConfiguration( 
        sample_size=(samples_list[i] * 2), 
        initial_size=ne_list[i],
        growth_rate=0.0)
    pop_conf.append(x)
    	    				    	
size = 0
for n in ne_list:
    size += n

#
# determine migration parameters
#
M = opts.mig_r                                          # symmetric migration rate for m = 0.002
d = opts.npops                                          # number of populations (demes)
m = M / (4 * (d - 1))                                   # per generation migration rate
matrix = [ [ 0 if i == j else m 
         for j in range(opts.npops) ] 
         for i in range(opts.npops) ]

#  
# create msprime simulation object
#
sims = msprime.simulate(
    Ne=size,
    length=opts.len,
    recombination_rate=opts.recom_r,
    mutation_rate=opts.mut_r,
    population_configurations=(pop_conf),
    migration_matrix=matrix)

#
# output simulation as a VCF
#
out_vcf = opts.out+'/'+opts.chrom+'-simulated_snps.vcf'
with open(out_vcf, 'w') as vcf_file:
    sims.write_vcf( vcf_file, 2 )

#
# calculate pi with scikit-allel
#

# determine number of mutations
mut_n = sims.get_num_mutations()

# store genotypes in two-dimensional array for scikit-allel compatibility
shape = sims.get_num_mutations(), sims.get_sample_size()   #//2
genos = np.empty(shape, dtype="u1")
for variant in sims.variants():
    genos[variant.index] = variant.genotypes   #[:20]

# create an list containing positions variant sites
pos = np.empty(sims.get_num_mutations(), dtype='int')
for variant in sims.variants():
    pos[variant.index] = round(variant.position, 0)

# convert to a Allel haplotype object and make allele counts
haplo = allel.HaplotypeArray(genos)
all_c = haplo.count_alleles()

# calculate pi
pi = allel.stats.sequence_diversity(pos, all_c, start=1, stop=opts.len)
print(opts.chrom+' Pi: '+str(pi))

#
# output and finish
#
print( elapsed(), '- Total Time:', opts.chrom)
sys.stdout.flush()
