#! /bin/bash

#PBS -l walltime=18:00:00
#PBS -l nodes=1:ppn=12
#PBS -N rad_simulations
#PBS -q catchenlab
#PBS -j oe

module load python/3

#
# variables and paths
#

rad_vcf=rad_filt
cov=25
r_len=250
ins_m=700
ins_d=75
i_err=0.01
f_err=0.10

# working directory - directory to create output directories
work=/home/angelgr2/research/simulations_rad/17-04-25_sims

# path to the reference genome - this is a file
genome=/projects/catchenlab/rochette/ensembl/gac/groupsXIX-XXI/Gasterosteus_aculeatus.BROADS1.dna.toplevel.groupsXIX-XXI.fa.gz
#genome=/projects/catchenlab/rochette/ensembl/gac/Gasterosteus_aculeatus.BROADS1.dna.toplevel.fa.gz
#genome=/home/angelgr2/research/simulations_rad/test_genome.fa.gz

# master vcf (all snps) - this is a file
masvcf=$work/master.vcf.gz
#masvcf=/home/angelgr2/research/simulations_rad/test_snps.vcf.gz

# scripts - this is a directory
scripts=/home/angelgr2/research/simulations_rad/scripts

# create output directories
loci=$work/rad_loci
reads=$work/rad_reads

mkdir $loci $reads

#
# python scripts
#

echo Extract RAD loci - extract_rad_loci.py
# extract RAD loci from the reference genome and add corresponding mutations
$scripts/extract_rad_loci.py -g $genome -v $masvcf -o $loci/ -r $work/${rad_vcf}.vcf.gz

echo Extract RAD reads - extract_rad_reads.py
echo Coverage: ${cov}X
echo Read Lenght: ${r_len}bp
echo Mean Insert Size: ${ins_m}bp \(${ins_d}bp\)
echo Sequencing Error: ${i_err} - ${f_err}
# convert RAD loci into RAD reads by modifying shearing and introducing sequencing error
$scripts/extract_rad_reads.py -l $loci/ -o $reads/ -c $cov -r $r_len -m $ins_m -d $ins_d -i $i_err -f $f_err


