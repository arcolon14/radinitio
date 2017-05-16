#! /bin/bash

#PBS -l walltime=18:00:00
#PBS -l nodes=1:ppn=12
#PBS -N all_chroms
#PBS -q catchenlab
#PBS -j oe

# variables
work=/home/angelgr2/research/simulations_rad
scr=$work/scripts
geno=/projects/catchenlab/rochette/ensembl/gac/groupsXIX-XXI/Gasterosteus_aculeatus.BROADS1.dna.toplevel.groupsXIX-XXI.fa.gz
#geno=/projects/catchenlab/rochette/ensembl/gac/Gasterosteus_aculeatus.BROADS1.dna.toplevel.fa.gz
out=`date +$work/sims_%y-%m-%d_%H%M%S`

# merge_vcf variables
indel=1e-6


# create output directory
mkdir $out

# for the desired Pi's
# pi~0.3% Ne~11k
# pi~1%   Ne~40k
# pi~3%   Ne~110k
# pi~5%   Ne~185k

# 0.2% mig = 8e-3

$scr/all_chroms_parallel.sh ${PBS_NUM_PPN:-1} $out $scr/simulate_chromosomes.py $geno \
'--n-pops=2 --eff-sizes=1e4 --n-samples=10 --recomb-r=2e-8 --mut-r=7e-8 --mig-r=1e-3' \
$indel > $out/sims.log
