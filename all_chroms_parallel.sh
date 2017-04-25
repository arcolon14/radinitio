#! /bin/bash

#e.g.
# ./all_chroms_parallel.sh 3 out ./scripts/simulate_chromosomes.py '--n-pops=2 --eff-sizes=2e3,750 --n-samples=10 --recomb-r=2e-8 --mut-r=7e-8 --mig-r=1e-3'

genome_fa=/projects/catchenlab/rochette/ensembl/gac/Gasterosteus_aculeatus.BROADS1.dna.toplevel.fa.gz
#genome_fa=/projects/catchenlab/rochette/ensembl/gac/groupsXIX-XXI/Gasterosteus_aculeatus.BROADS1.dna.toplevel.groupsXIX-XXI.fa.gz

merge_vcfs_scr=/projects/catchenlab/angelgr2/simulations_rad/scripts/merge_vcfs.py

# Check python, sem & the genome index.
module unload python/3.4.0 gcc/4.9.2 &>/dev/null
module load python/3 || exit
python3 -c 'from msprime import check_numpy' || exit
command -v sem >/dev/null || { sem; exit; }
fai=${genome_fa/%.gz/}.fai
[[ -e $fai ]] || { echo "Can't find the reference genome index:"; ls $fai; exit; }
[[ -e $merge_vcfs_scr ]] || { ls $merge_vcfs_scr; exit; }

# Check arguments.
usage="\
Usage:
  $(basename $0) n_cpu out_dir /path/to/msprime_script.py \"--msp-opt=val [...]\"

The msprime script must support options -c and -l (chromosome name and length)
and -o (output path). The msprime options that should be passed are the rates;
the wrapper loops over chromosomes and creates output names automatically.
"
[[ $# -eq 4 ]] || { echo -n "$usage"; exit 13; }

n_cpu=$1
out_d=$2
msp_scr=$3
msp_args="$4"
[[ -e $msp_scr ]] || { ls $msp_scr; exit; }

# Run the simulations.
mkdir -p $out_d/msp_vcfs || exit
rm -f $out_d/msp_vcfs/*
echo "Running simulations..."
for chr in $(cut -f1,2 --output-delimiter=':' $fai | sort -t':' -k2,2n) ;do
    name=$(echo $chr | cut -d: -f1)
    len=$(echo $chr | cut -d: -f2)
    cmd="$msp_scr -c$name -l$len -o$out_d/msp_vcfs $msp_args"
    echo "$cmd"
    sem -j$n_cpu "$cmd"
done
sem --wait

# Merge the VCFs.
echo "Merging VCFs..."
cmd="$merge_vcfs_scr -g $genome_fa -v $out_d/msp_vcfs/ -o $out_d/master.vcf.gz"
echo "$cmd"
$cmd
