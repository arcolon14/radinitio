#!/bin/bash

usage="\
Usage:
  $(basename "$0") LOCI_VCF | ...

This script removes missing cutsites (dropout) variants, replaces the
genotypes of the affected individuals with their apparent value, and removes
variants that now appear fixed.
"


vcf="$1"
[[ $# -eq 1 ]] || { echo -n "$usage"; exit 1; }
[[ -e "$vcf" ]] || { ls "$vcf"; exit; }
[[ "$vcf" =~ \.vcf\.gz$ ]] || { echo "Error: Expected '*.vcf.gz'."; exit 1; }

zcat "$vcf" |
    # Remove missing cutsite variants.
    grep -vE '<DEL>' |
    # Replace '2|2' with '.' and 'a|2' or '2|a' with 'a|a'
    sed -r 's/(,|\t)\*//; s/\t2\|2/\t./g; s/\t2\|([01])/\t\1\|\1/g; s/\t([01])\|2\b/\t\1\|\1/g' |
    # Remove fixed variants.
    grep -E '^#|0\|1|1\|0|0\|0.+1\|1|1\|1.+0\|0'
