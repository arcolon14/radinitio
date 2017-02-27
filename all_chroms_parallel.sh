#! /bin/bash

#PBS -l walltime=18:00:00
#PBS -l nodes=1:ppn=22
#PBS -N all_chromosomes_parallel
#PBS -q catchenlab
#PBS -j oe

module load python/3

INDIR=/home/angelgr2/research/simulations_rad/scripts
OUTDIR=/home/angelgr2/research/simulations_rad/simulated_vcfs

python3 $INDIR/simulate_chromosomes.py -c groupI -l 28185914 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupII -l 23295652 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupIII -l 16798506 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupIV -l 32632948 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupV -l 12251397 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupVI -l 17083675 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupVII -l 27937443 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupVIII -l 19368704 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupIX -l 20249479 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupX -l 15657440 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupXI -l 16706052 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupXII -l 18401067 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupXIII -l 20083130 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupXIV -l 15246461 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupXV -l 16198764 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupXVI -l 18115788 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupXVII -l 14603141 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupXVIII -l 16282716 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupXIX -l 20240660 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupXX -l 19732071 -o $OUTDIR/vcfs/ &

python3 $INDIR/simulate_chromosomes.py -c groupXXI -l 11717487 -o $OUTDIR/vcfs/ &

wait

