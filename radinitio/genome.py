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

from .utils import GZIP_LEVEL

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

def join_ids(ids : list, max_ids : int=5) -> str:
    '''
    Join the IDs for an error message.
    Args:
        ids :     (list) Sequence IDs
        max_ids : (int) Maximum number of IDs in the message
    Returns:
        text : (str) First IDs, and the number of those left out
    '''
    text = ', '.join(ids[:max_ids])
    if len(ids) > max_ids:
        text += f', and {len(ids) - max_ids:,} more'
    return text

def parse_chrom_file(chrom_f : str) -> list:
    '''
    Parse the list of chromosomes to simulate. The file has one ID per line. Empty
    lines and comments (#) are skipped. Exits if the file does not exist, has more
    than one column, has IDs that start with `>`, or does not have any IDs.
    Args:
        chrom_f : (str) Path to the chromosome file
    Returns:
        chromosomes : (list) Chromosome IDs, in the order of the file
    '''
    if not os.path.exists(chrom_f):
        sys.exit(f'Error: chromosome file ({chrom_f}) not found!')
    chromosomes = list()
    with open(chrom_f) as fh:
        for line_n, line in enumerate(fh, start=1):
            line = line.strip()
            # Skip empty lines and comments
            if len(line) == 0 or line.startswith('#'):
                continue
            # File must only contain a single column
            # TODO: Second column for recombination rate?
            fields = re.split(', | |\t|;', line)
            if len(fields) > 1:
                sys.exit(f"Error in the chromosome list ({chrom_f}): line {line_n} has more than one column: '{line}'. The list must have a single column, with one ID per line.")
            chromosomes.append(fields[0])
    if len(chromosomes) == 0:
        sys.exit(f'Error in the chromosome list ({chrom_f}): it does not have any IDs.')
    # Check for fasta headers
    check_brackets_in_chr_ids(chromosomes, chrom_f)
    return chromosomes

def check_brackets_in_chr_ids(chromosomes : list, chrom_f : str) -> None:
    '''
    Exit if any chromosome ID starts with the bracket of the FASTA headers (>). It is not
    part of the ID, so these never match the genome.
    Args:
        chromosomes : (list) Chromosome IDs
        chrom_f :     (str) Path to the chromosome file, for the message
    Returns:
        None
    '''
    wrong = [ chromosome for chromosome in chromosomes if chromosome.startswith('>') ]
    if len(wrong) > 0:
        sys.exit(f"Error in the chromosome list ({chrom_f}): the '>' of the FASTA headers is not part of the IDs, and must be removed: {join_ids(wrong)}")

def load_genome(fasta_f : str, chrom_selection : list=None, min_seq_len : int=0) -> dict:
    '''
    Load a genome sequence in FASTA format. Sequences are converted to uppercase, and
    their IDs are the first word of the header. Exits if:
      - The file is not a valid FASTA: no sequences, or headers without an ID
      - Any of the selected IDs are not in the genome, are repeated, or have a `/`
      - The selected sequences are empty, or have characters other than A, C, G, T, and N
      - None of the selected sequences have the minimum length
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
    fasta_error = f'Error in the genome FASTA ({fasta_f})'
    fasta_ids = dict()  # Number of sequences with each ID
    empty_ids = list()
    # Add a sequence to the genome, if it passes the filters
    def add_sequence(name, seq):
        if chrom_selection is None or name in chrom_selection:
            chrom_sequence = ''.join(seq)
            if len(chrom_sequence) == 0:
                empty_ids.append(name)
            elif len(chrom_sequence) >= min_seq_len:
                genome_dict[name] = Chromosome(name, chrom_sequence)
    with gzip.open(fasta_f, 'rt') if fasta_f.endswith('.gz') else open(fasta_f) as f:
        name = None
        seq = list()
        for line_n, line in enumerate(f, start=1):
            line = line.strip('\n')
            # Ignore empty lines
            if len(line) == 0:
                continue
            if line.startswith('>'):
                # A header is also the end of the previous sequence
                if name is not None:
                    add_sequence(name, seq)
                fields = line.lstrip('>').split()
                if len(fields) == 0:
                    sys.exit(f'{fasta_error}: the header in line {line_n:,} does not have an ID.')
                name = fields[0]
                fasta_ids[name] = fasta_ids.get(name, 0) + 1
                seq = list()
            elif line[0] in ['#', '.']:
                # Ignore comment lines
                continue
            elif name is None:
                sys.exit(f"{fasta_error}: line {line_n:,} is before the first header. Headers must start with '>'.")
            else:
                seq.append(line.upper())
    if name is None:
        sys.exit(f'{fasta_error}: it does not have any sequences.')
    # Add the last sequence
    add_sequence(name, seq)
    print(f'    Read {sum(fasta_ids.values()):,} sequences from the input FASTA.', flush=True)
    # Problems in the sequences that are not selected do not matter
    if chrom_selection is not None:
        missing = sorted( chrom for chrom in chrom_selection if chrom not in fasta_ids )
        if len(missing) > 0:
            message = f'Error in the chromosome list: {len(missing):,} of its {len(chrom_selection):,} IDs are not in the genome FASTA ({fasta_f}): {join_ids(missing)}'
            message += f'\n    The IDs must be the same as in the FASTA, which has: {join_ids(list(fasta_ids))}'
            if any( ',' in chrom for chrom in missing ):
                message += '\n    If a line has several IDs separated by commas, write one per line.'
            sys.exit(message)
    repeated = [ chrom for chrom, n in fasta_ids.items() if n > 1 and (chrom_selection is None or chrom in chrom_selection) ]
    if len(repeated) > 0:
        sys.exit(f'{fasta_error}: several sequences have the same ID, which is the first word of the header: {join_ids(repeated)}')
    # The IDs are the names of the files with the variants of each sequence
    slashes = [ chrom for chrom in fasta_ids if '/' in chrom and (chrom_selection is None or chrom in chrom_selection) ]
    if len(slashes) > 0:
        sys.exit(f"{fasta_error}: sequence IDs cannot have a '/', since they are used as file names: {join_ids(slashes)}\n"
                  '    Rename these sequences, or leave them out with a chromosome list (--chromosomes).')
    # Empty sequences are also under the minimum length, if there is one
    if len(empty_ids) > 0 and min_seq_len <= 0:
        sys.exit(f'{fasta_error}: these sequences are empty: {join_ids(empty_ids)}')
    if len(genome_dict) == 0:
        sys.exit(f'Error: None of the selected sequences of the genome FASTA ({fasta_f}) have the minimum length (--min-seq-len) of {min_seq_len:,} bp.')
    print(f'    Loaded {len(genome_dict):,} chromosome/scaffold sequences.', flush=True)
    check_invalid_chars_in_genome(genome_dict, fasta_f)
    return genome_dict

def check_invalid_chars_in_genome(genome_dict : dict, fasta_f : str) -> None:
    '''
    Exit if the genome has characters other than A, C, G, T, and N.
    Args:
        genome_dict : (dict) Genome sequences, from `load_genome()`
        fasta_f :     (str) Path to the genome FASTA, for the message
    Returns:
        None
    '''
    assert type(genome_dict) == dict
    invalid_chars = set()
    wrong = list()
    for chromosome in genome_dict.values():
        assert isinstance(chromosome, Chromosome)
        invalid = set(chromosome.seq) - set('ACGTN')
        if len(invalid) > 0:
            invalid_chars.update(invalid)
            wrong.append(chromosome.id)
    if len(wrong) > 0:
        characters = ' '.join( repr(character) for character in sorted(invalid_chars) )
        sys.exit(f'''Error in the genome FASTA ({fasta_f}): non-canonical characters in the sequences.
    Characters: {characters}
    Sequences: {join_ids(wrong)}
    Only 'A', 'C', 'G', 'T', and 'N' are allowed. Replace any other bases, e.g., with 'N', and remove any spaces.''')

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
    with gzip.open(f'{output_fa_path}.gz', 'wt', compresslevel=GZIP_LEVEL) as out_fa:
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
