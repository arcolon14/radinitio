#! /bin/bash

#PBS -l walltime=18:00:00
#PBS -l nodes=1:ppn=8
#PBS -N stacks_denovo
#PBS -q catchenlab
#PBS -j oe

work=/home/angelgr2/research/simulations_rad/17-04-28_sims

scripts=/projects/catchenlab/local/bin 
samples=$work/rad_reads
output=$work/denovo_loci
pops=$work/files_stacks

mkdir $output

module load gcc/4.9.2

$scripts/denovo_map.pl -b 1 -T 8 -S -o $output -O $pops/pop_map.tsv -M 5 -n 5 \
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


# make whitelist

grep -v "^#" $output/batch_1.sumstats.tsv | cut -f 2 | sort | uniq | shuf | head -n 2500 | sort -n > $output/w_2500
