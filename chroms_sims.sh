#! /bin/bash

#PBS -l walltime=18:00:00
#PBS -l nodes=1:ppn=12
#PBS -N all_chroms
#PBS -q catchenlab
#PBS -j oe

module load python/3

# variables
work=WORKING_DIRECTORY
geno=GENOME_DIRECTORY
out=$(date +$work/sims_%y-%m-%d_%H%M%S)

# msprime variables
pops=N_POPS
ne=EFF_SIZES
sams=N_SAMPLES
rec=REC
mut=MUT
mig=MIG
msp_args="--n-pops=$pops --eff-sizes=$ne --n-samples=$sams --recomb-r=$rec --mut-r=$mut --mig-r=$mig"

# merge_vcf variables
indelp=INDEL_PROB

# create output directory
mkdir $out

# for the desired Pi's
# pi~0.3% Ne~11k
# pi~1%   Ne~40k
# pi~3%   Ne~110k
# pi~5%   Ne~185k
# 0.2% mig = 8e-3

all_chroms_parallel.sh -o $out -r $geno -j ${PBS_NUM_PPN:-1} --indel-p=$indelp -- simulate_chromosomes.py "$msp_args" > $out/sims.log


# generate popmap
popmap.py --vcf $out/master.vcf.gz --n-samples $sams --n-pops $pops > $out/pop_map.tsv
