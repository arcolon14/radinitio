'''
Allele dropout at the read level.
'''
#
# Copyright 2023:
#     Julian Catchen <jcatchen@illinois.edu>
#     Angel G. Rivera-Colon <angelgr2@illinois.edu>
#
# This file is part of RADinitio.
#
# RADinitio is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# RADinitio is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with RADinitio. If not, see <http://www.gnu.org/licenses/>.
#

import gzip
import os

# Allele dropout at the level of the reads: alleles without enough coverage in a sample. The alleles
# dropped by variants in the cutsites are found in `extract_rad_alleles()` instead.
# These functions are not used for now.

class ri_read:
    '''
    Origin of a read, from its name.
    Attributes:
        name :   (str) Locus ID
        loc :    (str) Locus ID without the padding, e.g., `t98n` for `t098n`
        sam :    (str) Sample ID
        allele : (int) Index of the allele, 0 or 1
        clone :  (int) Number of the clone in the sample, from 1
    '''
    def __init__(self, locus_id, sample_id, allele_i, clone_id):
        self.name = locus_id
        self.loc = f't{int(locus_id[1:-1])}{locus_id[-1]}'
        self.sam = sample_id
        self.allele = int(allele_i) - 1
        self.clone = int(clone_id)
    def __str__(self):
        return f'{self.loc}\t{self.sam}\t{self.allele}\t{self.clone}'

def extract_sample_reads(sample : str, reads_dir : str) -> list:
    '''
    Find the origin of the reads of a sample, without PCR duplicates.
    Args:
        sample :    (str) Sample ID
        reads_dir : (str) Path to the directory with the reads, in FASTA format
    Returns:
        sample_reads : (list) One ri_read object per clone
    '''
    sample_reads = []
    # FIXME: Reads in FASTQ format are not supported
    with gzip.open(f'{reads_dir}/{sample}.1.fa.gz', 'rt') as reads:
        for line in reads:
            if not line.startswith('>'):
                continue
            # locus:sample:allele:cigar:clone:duplicate/read, e.g., >t098n:ri_pop1_01:a2:150M50N150M:4:1/1
            locus, sample_id, allele, _, clone, duplicate = line.strip('\n')[1:].split('/')[0].split(':')
            # Keep only the first read of each clone
            if int(duplicate) == 1:
                sample_reads.append(ri_read(locus, sample_id, allele[1], clone))
    return sample_reads

def extract_reads_all_samples(samples : list, reads_dir : str, ploidy : int=2) -> dict:
    '''
    Count the reads of each allele in all the samples, without PCR duplicates.
    Args:
        samples :   (list) Sample IDs
        reads_dir : (str) Path to the directory with the reads, in FASTA format
        ploidy :    (int) Number of alleles per locus
    Returns:
        allele_cov_dict : (dict) { locus ID : [ reads of allele 1 in each sample, reads of allele 2 ] }.
                          The IDs do not have padding. Loci without any reads are not included
    '''
    assert type(samples) == list
    assert os.path.exists(reads_dir)
    allele_cov_dict = {}
    for sample_i, sample in enumerate(samples):
        for read in extract_sample_reads(sample, reads_dir):
            if read.loc not in allele_cov_dict:
                allele_cov_dict[read.loc] = [ [0] * len(samples) for _ in range(ploidy) ]
            allele_cov_dict[read.loc][read.allele][sample_i] += 1
    return allele_cov_dict

def write_read_dropout_log(samples : list, reads_dir : str, out_dir : str, min_cov : int=3) -> None:
    '''
    Save the alleles without enough reads to `dropped_alleles_reads.tsv`. It has one row per locus
    and allele, and one column per sample, with 1 for the dropped alleles and 0 for the others.
    Args:
        samples :   (list) Sample IDs
        reads_dir : (str) Path to the directory with the reads, in FASTA format
        out_dir :   (str) Path to the output directory
        min_cov :   (int) Minimum number of reads to keep an allele, without PCR duplicates
    Returns:
        None
    '''
    assert type(samples) == list
    assert os.path.exists(reads_dir)
    assert os.path.exists(out_dir)
    assert type(min_cov) == int
    allele_cov_dict = extract_reads_all_samples(samples, reads_dir)
    with open(f'{out_dir}/dropped_alleles_reads.tsv', 'w') as out_f:
        out_f.write('\t'.join(['allele_id'] + samples) + '\n')
        # FIXME: Loci without any reads in all the samples are missing, instead of dropped
        for locus in sorted(allele_cov_dict):
            for allele_i, coverages in enumerate(allele_cov_dict[locus]):
                dropped = [ '1' if coverage < min_cov else '0' for coverage in coverages ]
                out_f.write('\t'.join([f'{locus}_a{allele_i+1}'] + dropped) + '\n')
