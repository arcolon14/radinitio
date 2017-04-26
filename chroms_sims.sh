#! /bin/bash

#PBS -l walltime=18:00:00
#PBS -l nodes=1:ppn=12
#PBS -N all_chroms
#PBS -q catchenlab
#PBS -j oe

# variables
work=/home/angelgr2/research/simulations_rad
scr=$work/scripts
geno=/projects/catchenlab/rochette/ensembl/gac/Gasterosteus_aculeatus.BROADS1.dna.toplevel.fa.gz
out=`date +$work/%y-%m-%d_sims`

# create output directory
mkdir $out

$scr/all_chroms_parallel.sh ${PBS_NUM_PPN:-1} $out $scr/simulate_chromosomes.py $geno \
'--n-pops=2 --eff-sizes=2e3,750 --n-samples=10,10 --recomb-r=2e-8 --mut-r=7e-8 --mig-r=1e-3' \
> $out/sims.log
