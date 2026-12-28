'''
Reference genome and chromosome list.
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
import random
import re
import sys

import numpy as np

def parse_chrom_file(chrom_f : str) -> list:
    '''
    Parse the chromosome file
    Args:
        chrom_f : (str) Path to chromosome file
    Returns:
        chromosomes : (list) chromosme IDs
    '''
    if not os.path.exists(chrom_f):
        sys.exit(f'Error: chromosome file ({chrom_f}) not found!')
    chromosomes = list()
    with open(chrom_f) as fh:
        for line in fh:
            line = line.strip()
            # Skip comment lines
            if line.startswith('#'):
                continue
            # Skip empty lines
            if len(line) == 0:
                continue
            fields = re.split(', | |\t|;', line)
            # File must only contain a single line
            # TODO: Second column for recombination rate?
            if len(fields) > 1:
                sys.exit('Error: chromosomes file must contain a single column')
            chromosomes.append(fields[0])
    # Check for fasta headers
    check_brackets_in_chr_ids(chromosomes)
    return chromosomes

# function to load chromosome list into a set
# structure:      set('chrom1', 'chrom2', ... )
def chrom_set(chrom_list_path):
    chrom_s = set()
    found_bracket = False
    for line in open(chrom_list_path, 'r'):
        line = line.strip('\n')
        if line.startswith('>'):
            found_bracket = True
        chrom_s.add(line)
    return chrom_s

# Print a warning if the brackets from the
# fasta headers (>) are present in the IDs
def check_brackets_in_chr_ids(chromosomes: list) -> None:
    '''
    Check for the fasta header bracket (>) in a list
    of chromosome IDs
    Args:
        chromosomes : (list) list of chromosome IDs
    Returns:
        None'''
    found_bracket = False
    for chromosome in chromosomes:
        if chromosome.startswith('>'):
            found_bracket = True
    if found_bracket:
        print('    Warning: \'>\' found in the chromosome list.', flush=True)
        # TODO: @Gio: Color the warning characters?
        sys.stderr.write('Warning: \'>\' found in the chromosome list. Program will run assuming these are part of the sequence IDs.\n')

# Create a chromosome class
class Chromosome:
    def __init__(self, chrom_id, chrom_sequence):
        self.id = chrom_id
        self.seq = chrom_sequence
        self.len = len(self.seq)
        self.rec = None
    def __str__(self):
        return f'{self.id} : {self.len:,} bp : {self.rec}'

# function to generate genome dictionary
# structure of this dictionary:     { chromosome_id : chrom_object }
# TODO: how to handle other recombination rates; perhaps a tsv with chrom_id<tab>rec_rate that is matched with chrom id
#   @Nicolas 2019-05-06: See my comment at the Chrom class; it's too early to assign recombination rates.
def load_genome(fasta_f, chrom_selection=None, min_seq_len=0):
    '''
    Load a genome sequence in FASTA format.

    Args:
        fasta_f : (str) Path to genome FASTA (can be gzipped)
        chrom_selection : (list or None) IDs of target sequence IDs
        min_seq_len : (int) Minimum lenght of the sequences

    Returns:
        genome_dict : (dict) Dictionary of the selected genomic sequences
    '''
    print('\nLoading the genome...', flush=True)
    if chrom_selection is not None:
        chrom_selection = set(chrom_selection)
    genome_dict = dict()
    seqs_read = 0
    with gzip.open(fasta_f, 'rt') if fasta_f.endswith('.gz') else open(fasta_f) as f:
        name = None
        seq = list()
        for line in f:
            line = line.strip('\n')
            # Ignore empty lines
            if len(line) == 0:
                continue
            # Check if its ID or sequence
            if line.startswith('>'):
                seqs_read += 1
                if name is not None:
                    if chrom_selection is None or name in chrom_selection:
                        chrom_sequence = ''.join(seq)
                        if len(chrom_sequence) >= min_seq_len:
                            genome_dict[name] = Chromosome(name, chrom_sequence)
                name = line.lstrip('>').split()[0]
                seq = list()
            elif line[0] in ['#', '.']:
                # Ignore comment lines
                continue
            else:
                # if it is sequence
                seq.append(line.upper())
    if chrom_selection is None or name in chrom_selection:
        chrom_sequence = ''.join(seq)
        if len(chrom_sequence) >= min_seq_len:
            genome_dict[name] = Chromosome(name, chrom_sequence)
    # Report sequences loaded
    n_chrs = len(genome_dict)
    print(f'    Read {seqs_read:,} sequences from the input FASTA.', flush=True)
    print(f'    Loaded {n_chrs:,} chromosome/scaffold sequences.', flush=True)
    # Check for invalid characters in the genome
    check_invalid_chars_in_genome(genome_dict)
    # Return genome dictionary
    return genome_dict

# Function to go over chromosome dictionary and tally characters
# Will return error if they are non 'ACGTN' characters present
def check_invalid_chars_in_genome(genome_dict):
    assert type(genome_dict) == dict
    # list to house all possible ascii chars
    ascii_char_list = np.zeros(128, dtype=int)
    # loop over chrom dict
    for chrom in sorted(genome_dict):
        chromosome = genome_dict[chrom]
        assert isinstance(chromosome, Chromosome)
        for bp in chromosome.seq:
            index = ord(bp)
            ascii_char_list[index] += 1
    # Check the found characters
    found_chars = list()
    for i in range(len(ascii_char_list)):
        if ascii_char_list[i] != 0:
            found_chars.append(chr(i))
    found_chars = set(found_chars)
    # Check for equality
    if found_chars.issubset('ACGTN') is False:
        sys.exit('''ERROR: Genome contains non-canonical characters.
Only characters allowed in the sequence are \'A\', \'C\', \'G\', \'T\', and \'N\'.
Check the `radinitio.fix_genome_bases()` function for how to correct the FASTA sequence.''')

# Function to fix bases in reference genome
def fix_genome_bases(genome_dict, output_fa_path, line_width=60):
    # Check input classes
    assert type(genome_dict) == dict
    assert not os.path.exists(output_fa_path)
    # Set output genome fasta path
    if output_fa_path.endswith('.gz'):
        output_fa_path = output_fa_path.strip('.gz')
    out_fa = gzip.open(f'{output_fa_path}.gz', 'wt')
    # Allowed nucleotides
    allowed_nucleotides = {'A', 'C', 'G', 'T', 'N'}
    # Define dictionary of ambiguous nucleotides
    ambiguous_nucleotides = {
        'B' : ['C', 'G', 'T'],
        'D' : ['A', 'G', 'T'],
        'H' : ['A', 'C', 'T'],
        'K' : ['G', 'T'],
        'M' : ['A', 'C'],
        'R' : ['A', 'G'],
        'S' : ['G', 'C'],
        'U' : ['T'],
        'V' : ['A', 'C', 'G'],
        'W' : ['A', 'T'],
        'Y' : ['C', 'T'] }
    # Loop through genome dictionary
    for chrom in sorted(genome_dict):
        chromosome = genome_dict[chrom]
        # assert isinstance(chromosome, Chromosome)
        assert isinstance(chromosome, Chromosome)
        sequence_list = list(chromosome.seq)
        for i, nuc in enumerate(sequence_list):
            # Check the nucleotide
            if nuc in allowed_nucleotides:
                continue
            # If an ambiguous nucleotide
            elif nuc in ambiguous_nucleotides:
                sequence_list[i] = random.choice(ambiguous_nucleotides[nuc])
            # If any other thing
            else:
                sequence_list[i] = 'N'
        # Write output
        out_fa.write(f'>{chromosome.id}\n')
        # Wrap the sequence lines up to `line_width` characters
        seq_str = ''.join(sequence_list)
        start = None
        for start in range(0, len(seq_str), line_width):
            seq_line = seq_str[start:(start+line_width)]
            out_fa.write(f'{seq_line}\n')
