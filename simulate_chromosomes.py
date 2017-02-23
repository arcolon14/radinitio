#!/usr/bin/python 

import msprime
import time, sys

chroms = '/home/angelgr2/research/simulations_rad/chrom_size.tsv'
outdir = '/home/angelgr2/research/simulations_rad/simulated_vcfs/'

#
# variables:
#
sample_s = 40                     # sample size of diploid sequence generated. It is equal to twice the ammounf of samples
eff_pop = 2.5e4                   # effective pop size of refernce population
recom_r = 2e-8                    # rate of recombination per base per generation
mut_r = 6.8e-8                    # mutation rate per base per generation
ploid = 2                         # determines ploidity, for diploid organism
starttime = time.time()
def elapsed():
        return round(time.time()-starttime, 2)

print( elapsed(), '- Simulating Chromosomes...')
sys.stdout.flush()
    
#
# extract chrom info and simulate
#
for i, chrom in enumerate(open(chroms, 'r')):
    
    print( elapsed(), '- Simulating Chromosome :', i+1)
    sys.stdout.flush()
    
    items = chrom.strip('\n').split('\t')
    
    # create msprime simulation object
    simulation = msprime.simulate(
        sample_size=sample_s,
        Ne=eff_pop,
        length=int(items[1]),
        recombination_rate=recom_r,
        mutation_rate=mut_r)
    
    # output simulation as a VCF
    out_vcf = outdir+items[0]+'-simulated_snps.vcf'
    with open(out_vcf, 'w') as vcf_file:
        simulation.write_vcf(vcf_file, ploid)
        
print( elapsed(), '- Total Time')
sys.stdout.flush()

