#! /bin/bash

#PBS -l walltime=18:00:00
#PBS -l nodes=1:ppn=16
#PBS -N stacks_denovo
#PBS -q catchenlab
#PBS -j oe

scripts=/projects/catchenlab/local/bin
samples=/home/angelgr2/research/simulations_rad/rad_reads
output=/home/angelgr2/research/simulations_rad/stacks_test/denovo_test
pops=/home/angelgr2/research/simulations_rad/stacks_test

module load gcc/4.9.2

$scripts/denovo_map.pl -b 1 -T 16 -S -o $output -O $pops/populations.tsv -m 3 -M 2 -n 0 \
-s $samples/msp_0-rad_reads.fa.gz \
-s $samples/msp_1-rad_reads.fa.gz \
-s $samples/msp_10-rad_reads.fa.gz \
-s $samples/msp_11-rad_reads.fa.gz \
-s $samples/msp_12-rad_reads.fa.gz \
-s $samples/msp_13-rad_reads.fa.gz \
-s $samples/msp_14-rad_reads.fa.gz \
-s $samples/msp_15-rad_reads.fa.gz \
-s $samples/msp_16-rad_reads.fa.gz \
-s $samples/msp_17-rad_reads.fa.gz \
-s $samples/msp_18-rad_reads.fa.gz \
-s $samples/msp_19-rad_reads.fa.gz \
-s $samples/msp_2-rad_reads.fa.gz \
-s $samples/msp_3-rad_reads.fa.gz \
-s $samples/msp_4-rad_reads.fa.gz \
-s $samples/msp_5-rad_reads.fa.gz \
-s $samples/msp_6-rad_reads.fa.gz \
-s $samples/msp_7-rad_reads.fa.gz \
-s $samples/msp_8-rad_reads.fa.gz \
-s $samples/msp_9-rad_reads.fa.gz
