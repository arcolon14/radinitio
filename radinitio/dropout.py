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

#
# Function to calculate allele dropout at a read level
#
# Class to store the per-read information
class ri_read:
    def __init__(self, locus_id, sample_id, allele_i, clone_id):
        self.name   = locus_id
        self.loc    = 't{}{}'.format(int(locus_id[1:-1]), locus_id[-1])
        self.sam    = sample_id
        self.allele = int(allele_i) - 1
        self.clone  = int(clone_id)
    def __str__(self):
        return('{}\t{}\t{}\t{}'.format(self.loc, self.sam, self.allele, self.clone))

# Read fasta and extract values for a single sample
def extract_sample_reads(sample, reads_dir):
    # Output: sample read list
    sample_reads = list()
    # Open fasta
    sample_fa = '{}/{}.1.fa.gz'.format(reads_dir, sample)
    for line in gzip.open(sample_fa, 'rt'):
        if line[0] != '>':
            # Only process fasta headers
            continue
        # Remove unwanted characters from header (newline, `>`, read-pair id, etc)
        # >t098n:msp_0:a2:4:1/1
        # Structure of a radinitio read fasta header
        fields = line.strip('\n')[1:].split('/')[0]
        # Split into read elements
        fields = fields.split(':')
        if int(fields[4]) != 1:
            # Keep only the first read of each clone; aka remove PCR duplicates
            continue
        # store as ri_read class
        read = ri_read(fields[0], fields[1], fields[2][1], fields[3])
        sample_reads.append(read)
    return sample_reads

# Loop through samples and extract info for all reads
def extract_reads_all_samples(samples, reads_dir, ploidy=2):
    assert type(samples) == list
    assert os.path.exists(reads_dir)
    # Allele coverage dictionary
    allele_cov_dict = dict()
    # Parse all samples
    for sam_i, sample in enumerate(samples):
        # Extract sample reads
        sample_reads = extract_sample_reads(sample, reads_dir)
        # Loop over reads and add to dictionary
        for read in sample_reads:
            # Set default to allele coverage dictionary
            alleles_val = [ None for _ in range(ploidy) ]
            for i in range(ploidy):
                samples_allele = [ 0 for _ in range(len(samples)) ]
                alleles_val[i] = samples_allele
            allele_cov_dict.setdefault(read.loc, alleles_val)
            allele_cov_dict[read.loc][read.allele][sam_i] += 1
    # Return dictionary of per-sample allele coverage
    return allele_cov_dict

# After creating coverage dictionary, write into log
def write_read_dropout_log(samples, reads_dir, out_dir, min_cov=3):
    assert type(samples) == list
    assert os.path.exists(reads_dir)
    assert os.path.exists(out_dir)
    assert type(min_cov) == int
    # Generate the allele coverage dictionary
    allele_cov_dict = extract_reads_all_samples(samples, reads_dir)
    # Create output tsv file
    out_f = open('{}/dropped_alleles_reads.tsv'.format(out_dir), 'w')
    out_f.write('allele_id\t{}\n'.format('\t'.join(samples)))
    # Loop through dictionary and save output
    for locus in sorted(allele_cov_dict):
        this_loc = allele_cov_dict[locus]
        for a_i, allele in enumerate(this_loc):
            # Create new list to determine kept or loss alleles
            allele_tally = [ '0' for _ in range(len(allele)) ]
            for i, cov in enumerate(allele):
                if cov < min_cov:
                    allele_tally[i] = '1' # Means allele was dropped
            out_f.write('{}_a{}\t{}\n'.format(locus, a_i+1, '\t'.join(allele_tally)))
