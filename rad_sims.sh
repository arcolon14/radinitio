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

# path to the reference genome
GENOME=/home/angelgr2/research/simulations_rad/Gasterosteus_aculeatus.BROADS1.dna.toplevel.fa.gz
# individual simulated vcfs
INDVCF=/home/angelgr2/research/simulations_rad/simulated_vcfs
# master vcf - all snps
MASVCF=/home/angelgr2/research/simulations_rad/master_vcf
# extracted RAD loci
LOCI=/home/angelgr2/research/simulations_rad/rad_loci
# extracted RAD reads
READS=/home/angelgr2/research/simulations_rad/rad_reads
# fastq fles
FASTQ=/home/angelgr2/research/simulations_rad/fastq_files
# scripts
SCRIPTS=/home/angelgr2/research/simulations_rad/scripts

#
# python scripts
#

# merge individual VCFs into a master VCF for the whole genome
python3 $SCRIPTS/merge_vcfs.py -g $GENOME -v $INDVCF -o $MASVCF

gzip $MASVCF/master_snps.vcf

# extract RAD loci from the reference genome and add corresponding mutations
python3 $SCRIPTS/extract_rad_loci.py -g $GENOME -v $MASVCF -o $LOCI

gzip $LOCI/msp_*

# convert RAD loci into RAD reads by modifying shearing and read length
python3 $SCRIPTS/extract_rad_reads.py -l $LOCI -o $READS -s 20 -i 1000000 -r 250 -m 700 -d 75

gzip $READS/msp_*

# convert RAD reads into FASTQ files by introducing sequencing error and phred scores
python3 $SCRIPTS/generate_seq_error.py -r $READS -o $FASTQ -l 250

gzip $FASTQ/msp_*
