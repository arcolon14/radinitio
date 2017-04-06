#!/usr/bin/python 

import msprime
import time, sys, optparse

#
# set command line variables:
#
p = optparse.OptionParser()
p.add_option('-c', '--chromosome', dest='chrom')
p.add_option('-l', '--length', type='int', dest='len')
p.add_option('-o', '--outpath', dest='out')
opts, args = p.parse_args()

#
# population variables:
#
sample_s = 20                     # sample size of diploid sequence generated, PER POPULATION. Twice to the number of samples. 
eff_pop = 2.5e4                   # effective pop size of refernce population
recom_r = 2e-8                    # rate of recombination per base per generation
mut_r = 6.8e-8                    # mutation rate per base per generation
ploid = 2                         # determines ploidity, for diploid organism

starttime = time.time()
def elapsed():
    return round(time.time()-starttime, 2)

#
# create msprime objects for population information
#
pops_conf = [
msprime.PopulationConfiguration(                    # for population 1
    sample_size=sample_s,                           # individual sequences (diploid) sampled from pop1.
    initial_size=None,                              # if None, it is equal to Ne
    growth_rate=0.0),
                           
msprime.PopulationConfiguration(                    # for population 2
    sample_size=sample_s,
    initial_size=None,
    growth_rate=0.0)]

#
# determine migration parameters
#
M = 0.001                                               # symmetric migration rate
d = 2                                                   # number of populations (demes)
m = M / (4 * (d - 1))                                   # per generation migration rate
matrix = [ [ 0 , m ] , 
           [ m , 0 ] ]

#  
# create msprime simulation object
#
simulation = msprime.simulate(
    Ne=eff_pop,
    length=opts.len,
    recombination_rate=recom_r,
    mutation_rate=mut_r,
    population_configurations=(pops_conf),
    migration_matrix=matrix)

#
# output simulation as a VCF
#
out_vcf = opts.out+'/'+opts.chrom+'-simulated_snps.vcf'
with open(out_vcf, 'w') as vcf_file:
    simulation.write_vcf(vcf_file, ploid)

#
# output and finish
#
print( elapsed(), '- Total Time:', opts.chrom)
sys.stdout.flush()
