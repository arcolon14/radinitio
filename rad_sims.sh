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

# path to the reference genome - this is a file
GENOME=/home/angelgr2/research/simulations_rad/Gasterosteus_aculeatus.BROADS1.dna.toplevel.fa.gz
# individual simulated vcfs - this is a directory
INDVCF=/home/angelgr2/research/simulations_rad/simulated_vcfs/
# master vcf (all snps) - this is a file
MASVCF=/home/angelgr2/research/simulations_rad/master_vcf/master_snps.vcf.gz
# extracted RAD loci - this is a directory
LOCI=/home/angelgr2/research/simulations_rad/rad_loci/
# extracted RAD reads - this is a directory
READS=/home/angelgr2/research/simulations_rad/rad_reads/
# fastq fles - this is a directory
FASTQ=/home/angelgr2/research/simulations_rad/fastq_files/
# scripts - this is a directory
SCRIPTS=/home/angelgr2/research/simulations_rad/scripts/

#
# python scripts
#

# merge individual VCFs into a master VCF for the whole genome
python3 $SCRIPTS/merge_vcfs.py -g $GENOME -v $INDVCF -o $MASVCF

# extract RAD loci from the reference genome and add corresponding mutations
python3 $SCRIPTS/extract_rad_loci.py -g $GENOME -v $MASVCF -o $LOCI

# convert RAD loci into RAD reads by modifying shearing and read length
python3 $SCRIPTS/extract_rad_reads.py -l $LOCI -o $READS -s 20 -i 1000000 -r 250 -m 700 -d 75

# convert RAD reads into FASTQ files by introducing sequencing error and phred scores
python3 $SCRIPTS/generate_seq_error.py -r $READS -o $FASTQ -l 250

