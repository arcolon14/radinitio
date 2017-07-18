#! /bin/bash

#PBS -l walltime=18:00:00
#PBS -l nodes=1:ppn=12
#PBS -N all_chroms
#PBS -q catchenlab
#PBS -j oe

module load python/3

# variables
work=/home/angelgr2/research/simulations_rad
scr=$work/scripts
geno=/projects/catchenlab/rochette/ensembl/gac/groupsXIX-XXI/Gasterosteus_aculeatus.BROADS1.dna.toplevel.groupsXIX-XXI.fa.gz
#geno=/projects/catchenlab/rochette/ensembl/gac/Gasterosteus_aculeatus.BROADS1.dna.toplevel.fa.gz
out=`date +$work/simulated_datasets/sims_%y-%m-%d_%H%M%S`

# msprime variables
pops=3
ne=2.5e4,5e3,7.5e2
sams=15,12,10
rec=3e-8
mut=7e-8
mig=4e-3
msp_args="--n-pops=$pops --eff-sizes=$ne --n-samples=$sams --recomb-r=$rec --mut-r=$mut --mig-r=$mig"

# merge_vcf variables
indelp=5e-6

# create output directory
mkdir $out

# for the desired Pi's
# pi~0.3% Ne~11k
# pi~1%   Ne~40k
# pi~3%   Ne~110k
# pi~5%   Ne~185k
# 0.2% mig = 8e-3

$scr/all_chroms_parallel.sh -o $out -r $geno -j ${PBS_NUM_PPN:-1} --indel-p=$indelp -- $scr/simulate_chromosomes.py "$msp_args" > $out/sims.log


# generate popmap
$scr/popmap.py --vcf $out/master.vcf.gz --n-samples $sams --n-pops $pops > $out/pop_map.tsv
