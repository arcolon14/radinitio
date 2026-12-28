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

class Chromosome:
    '''
    Sequence of a chromosome or scaffold of the reference genome.
    Attributes:
        id :  (str) Chromosome ID
        seq : (str) Sequence, in uppercase
        len : (int) Length of the sequence in bp
        rec : (float or None) Recombination rate, per base per generation. It is not set
              when loading the genome, but later by the pipeline.
    '''
    def __init__(self, chrom_id : str, chrom_sequence : str):
        self.id = chrom_id
        self.seq = chrom_sequence
        self.len = len(self.seq)
        self.rec = None
    def __str__(self):
        return f'{self.id} : {self.len:,} bp : {self.rec}'

def parse_chrom_file(chrom_f : str) -> list:
    '''
    Parse the list of chromosomes to simulate. The file has one ID per line. Empty
    lines and comments (#) are skipped. Exits if the file does not exist, or if it
    has more than one column.
    Args:
        chrom_f : (str) Path to the chromosome file
    Returns:
        chromosomes : (list) Chromosome IDs, in the order of the file
    '''
    if not os.path.exists(chrom_f):
        sys.exit(f'Error: chromosome file ({chrom_f}) not found!')
    chromosomes = list()
    with open(chrom_f) as fh:
        for line in fh:
            line = line.strip()
            # Skip empty lines and comments
            if len(line) == 0 or line.startswith('#'):
                continue
            # File must only contain a single column
            # TODO: Second column for recombination rate?
            fields = re.split(', | |\t|;', line)
            if len(fields) > 1:
                sys.exit('Error: chromosomes file must contain a single column')
            chromosomes.append(fields[0])
    # Check for fasta headers
    check_brackets_in_chr_ids(chromosomes)
    return chromosomes

def check_brackets_in_chr_ids(chromosomes : list) -> None:
    '''
    Print a warning if any chromosome ID starts with the bracket of the FASTA
    headers (>). The warning goes to both the log and the standard error.
    Args:
        chromosomes : (list) Chromosome IDs
    Returns:
        None
    '''
    if any( chromosome.startswith('>') for chromosome in chromosomes ):
        print('    Warning: \'>\' found in the chromosome list.', flush=True)
        sys.stderr.write('Warning: \'>\' found in the chromosome list. Program will run assuming these are part of the sequence IDs.\n')

def load_genome(fasta_f : str, chrom_selection : list=None, min_seq_len : int=0) -> dict:
    '''
    Load a genome sequence in FASTA format. Sequences are converted to uppercase, and
    their IDs are the first word of the header. Exits if the loaded sequences have
    characters other than A, C, G, T, and N.
    Args:
        fasta_f :         (str) Path to genome FASTA (can be gzipped)
        chrom_selection : (list or None) IDs of the sequences to load. None loads all of them
        min_seq_len :     (int) Minimum length of the sequences
    Returns:
        genome_dict : (dict) Selected sequences: { chromosome ID : Chromosome object }
    '''
    print('\nLoading the genome...', flush=True)
    if chrom_selection is not None:
        chrom_selection = set(chrom_selection)
    genome_dict = dict()
    # Add a sequence to the genome, if it passes the filters
    def add_sequence(name, seq):
        if chrom_selection is None or name in chrom_selection:
            chrom_sequence = ''.join(seq)
            if len(chrom_sequence) >= min_seq_len:
                genome_dict[name] = Chromosome(name, chrom_sequence)
    seqs_read = 0
    with gzip.open(fasta_f, 'rt') if fasta_f.endswith('.gz') else open(fasta_f) as f:
        name = None
        seq = list()
        for line in f:
            line = line.strip('\n')
            # Ignore empty lines
            if len(line) == 0:
                continue
            if line.startswith('>'):
                # A header is also the end of the previous sequence
                seqs_read += 1
                if name is not None:
                    add_sequence(name, seq)
                name = line.lstrip('>').split()[0]
                seq = list()
            elif line[0] in ['#', '.']:
                # Ignore comment lines
                continue
            else:
                seq.append(line.upper())
    # Add the last sequence
    add_sequence(name, seq)
    print(f'    Read {seqs_read:,} sequences from the input FASTA.', flush=True)
    print(f'    Loaded {len(genome_dict):,} chromosome/scaffold sequences.', flush=True)
    check_invalid_chars_in_genome(genome_dict)
    return genome_dict

def check_invalid_chars_in_genome(genome_dict : dict) -> None:
    '''
    Exit if the genome has characters other than A, C, G, T, and N.
    Args:
        genome_dict : (dict) Genome sequences, from `load_genome()`
    Returns:
        None
    '''
    assert type(genome_dict) == dict
    found_chars = set()
    for chromosome in genome_dict.values():
        assert isinstance(chromosome, Chromosome)
        found_chars.update(chromosome.seq)
    if not found_chars.issubset('ACGTN'):
        sys.exit('''ERROR: Genome contains non-canonical characters.
Only characters allowed in the sequence are 'A', 'C', 'G', 'T', and 'N'.
Check the `radinitio.fix_genome_bases()` function for how to correct the FASTA sequence.''')

def fix_genome_bases(genome_dict : dict, output_fa_path : str, line_width : int=60) -> None:
    '''
    Write a copy of the genome without ambiguous nucleotides. Each one is replaced, at
    random, by one of the bases that it represents (e.g., R by A or G). Any other
    character is replaced by N. Nothing in the package calls this function.
    Args:
        genome_dict :    (dict) Genome sequences: { chromosome ID : Chromosome object }
        output_fa_path : (str) Path to the output FASTA. It is always gzipped, and
                         `.gz` is added to the path if needed
        line_width :     (int) Length of the sequence lines in the output
    Returns:
        None
    '''
    assert type(genome_dict) == dict
    assert not os.path.exists(output_fa_path)
    # FIXME: This removes any `.`, `g`, and `z` at both ends of the path, not only the extension
    if output_fa_path.endswith('.gz'):
        output_fa_path = output_fa_path.strip('.gz')
    allowed_nucleotides = {'A', 'C', 'G', 'T', 'N'}
    # Bases represented by each ambiguous nucleotide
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
    with gzip.open(f'{output_fa_path}.gz', 'wt') as out_fa:
        for chrom in sorted(genome_dict):
            chromosome = genome_dict[chrom]
            assert isinstance(chromosome, Chromosome)
            sequence_list = list(chromosome.seq)
            for i, nuc in enumerate(sequence_list):
                if nuc in allowed_nucleotides:
                    continue
                elif nuc in ambiguous_nucleotides:
                    sequence_list[i] = random.choice(ambiguous_nucleotides[nuc])
                else:
                    sequence_list[i] = 'N'
            out_fa.write(f'>{chromosome.id}\n')
            # Wrap the sequence lines up to `line_width` characters
            seq_str = ''.join(sequence_list)
            for start in range(0, len(seq_str), line_width):
                out_fa.write(f'{seq_str[start:start+line_width]}\n')
