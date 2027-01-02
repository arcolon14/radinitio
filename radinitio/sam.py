'''
True alignments of the reads, in SAM format.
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
import sys

from .cigar import split_cigar_str
from .genome import join_ids
from .parallel import run_tasks
from .population import read_popmap_samples
from .sequencing import read_sample_pairs
from .utils import __version__, make_out_dir, rev_comp

# Coordinates of the SAM files, and the value of `--read-sam` that makes both
SAM_COORDINATES = ('genome', 'locus')
SAM_FORMATS = (*SAM_COORDINATES, 'both')

# Bits of the SAM flag
PAIRED, PROPER_PAIR, REVERSE, MATE_REVERSE, FIRST, SECOND = 0x1, 0x2, 0x10, 0x20, 0x40, 0x80

# Mapping quality of all the reads, since their positions are known
MAPQ = 60

def read_loci_positions(path : str) -> dict:
    '''
    Read the positions of the loci in the genome, from `reference_rad_loci.fa.gz`.
    Args:
        path : (str) Path to the file
    Returns:
        positions : (dict) { locus ID : (chromosome, first position, last position) }. The positions are
                    1-based, in the positive strand of the chromosome
    '''
    positions = dict()
    with gzip.open(path, 'rt') as loci_fa:
        for line in loci_fa:
            if line.startswith('>'):
                locus_id, ref_pos = line[1:].rstrip('\n').split(' ref_pos=')
                # The chromosome ID can have a `:`
                chrom, span = ref_pos.rsplit(':', 1)
                start, end = span.split('-')
                positions[locus_id] = (chrom, int(start), int(end))
    return positions

def get_reference_length(cigar : str) -> int:
    '''
    Number of bases of the reference in an alignment.
    Args:
        cigar : (str) CIGAR
    Returns:
        length : (int) Sum of the `M`, `D`, and `N`
    '''
    return sum( int(operation[:-1]) for operation in split_cigar_str(cigar) if operation[-1] != 'I' )

def convert_to_genome(position : int, cigar : str, locus_start : int, locus_end : int, is_negative : bool) -> tuple:
    '''
    Convert an alignment from the coordinates of a locus to those of its chromosome.
    Args:
        position :    (int) First base in the locus (1-based)
        cigar :       (str) CIGAR, in the direction of the locus
        locus_start : (int) First position of the locus in the chromosome (1-based)
        locus_end :   (int) Last position of the locus in the chromosome (1-based)
        is_negative : (bool) Whether the locus is in the negative strand
    Returns:
        position : (int) First base in the chromosome (1-based)
        cigar :    (str) CIGAR, in the direction of the chromosome
    '''
    if not is_negative:
        return locus_start + position - 1, cigar
    # The last base in the locus is the first in the chromosome
    last = position + get_reference_length(cigar) - 1
    return locus_end - last + 1, ''.join(reversed(split_cigar_str(cigar)))

def format_sam_pair(
        name : str,
        sample : str,
        reference : str,
        alignments : list,
        sequences : list,
        qualities : list,
        reverse : tuple,
        insert_len : int) -> str:
    '''
    Format the two alignments of a read pair.
    Args:
        name :       (str) Name of the read pair, without `/1` or `/2`
        sample :     (str) Sample ID
        reference :  (str) ID of the chromosome or locus
        alignments : (list) Position and CIGAR of each read, in the direction of the reference
        sequences :  (list) Sequence of each read, as in the FASTA or FASTQ
        qualities :  (list) Qualities of each read, as in the FASTQ, or `*` if there are none
        reverse :    (tuple) Whether each read is in the reverse strand of the reference
        insert_len : (int) Exact size of the insert, in bp. The template length of the SAM (`TLEN`) is
                     different if there are indels, since it is in bases of the reference
    Returns:
        records : (str) Two lines of a SAM file
    '''
    starts = [ position for position, _ in alignments ]
    ends = [ position + get_reference_length(cigar) for position, cigar in alignments ]
    template_len = max(ends) - min(starts)
    clone = name.split(':')[4]
    records = []
    for i, (position, cigar) in enumerate(alignments):
        mate = 1 - i
        flag = PAIRED + PROPER_PAIR + (FIRST, SECOND)[i] + REVERSE * reverse[i] + MATE_REVERSE * reverse[mate]
        seq, quality = sequences[i], qualities[i]
        if reverse[i]:
            seq, quality = rev_comp(seq), quality[::-1]
        # It is negative in the read at the right, which is the one in the reverse strand
        length = -template_len if reverse[i] else template_len
        records.append('\t'.join([
            name, str(flag), reference, str(position), str(MAPQ), cigar, '=', str(starts[mate]), str(length), seq, quality,
            f'RG:Z:{sample}', f'MI:Z:{clone}', f'XI:i:{insert_len}']) + '\n')
    return ''.join(records)

def write_sample_sam(
        sample : str,
        out_path : str,
        coordinates : str,
        reads_dir : str,
        alleles_dir : str,
        loci_positions : dict,
        reference_lens : dict) -> None:
    '''
    Write the true alignments of the reads of a sample, in the same order as the reads.
    Args:
        sample :         (str) Sample ID
        out_path :       (str) Path to the output file (`.sam`), which is not compressed
        coordinates :    (str) `genome` or `locus`
        reads_dir :      (str) Path to the directory with the reads
        alleles_dir :    (str) Path to the directory with the alleles
        loci_positions : (dict) Positions of the loci in the genome, from `read_loci_positions()`
        reference_lens : (dict) Length of each reference sequence, i.e., the chromosomes or loci
    Returns:
        None
    '''
    with open(out_path, 'w') as sam:
        sam.write('@HD\tVN:1.6\tSO:unsorted\tGO:query\n')
        for reference, length in reference_lens.items():
            sam.write(f'@SQ\tSN:{reference}\tLN:{length}\n')
        sam.write(f'@RG\tID:{sample}\tSM:{sample}\n')
        sam.write(f'@PG\tID:radinitio\tPN:radinitio\tVN:{__version__}\n')
        for name, sequences, qualities, details in read_sample_pairs(sample, reads_dir, alleles_dir):
            locus_id = name.split(':', 1)[0]
            alignments = [details['read1'], details['read2']]
            reference, reverse = locus_id, (False, True)
            if locus_id not in loci_positions:
                sys.exit(f"Error: The locus '{locus_id}' of the reads of '{sample}' is not in the reference loci.")
            if coordinates == 'genome':
                reference, start, end = loci_positions[locus_id]
                is_negative = locus_id.endswith('n')
                alignments = [ convert_to_genome(*alignment, start, end, is_negative) for alignment in alignments ]
                reverse = (is_negative, not is_negative)
            sam.write(format_sam_pair(name, sample, reference, alignments, sequences, qualities, reverse, details['insert_len']))

def write_sam_in_coordinates(
        sample : str,
        coordinates : str,
        out_dir : str,
        reads_dir : str,
        alleles_dir : str,
        loci_positions : dict,
        reference_lens : dict) -> None:
    '''
    Write one of the files of `write_sam_files()`: one sample, in one type of coordinates.
    Args:
        out_dir :        (str) Path to the output directory, with one directory per type of coordinates
        reference_lens : (dict) Lengths of the references: { coordinates : { reference ID : length } }
        The others are the same as in `write_sample_sam()`
    Returns:
        None
    '''
    write_sample_sam(sample, f'{out_dir}/{coordinates}/{sample}.sam', coordinates, reads_dir, alleles_dir,
                     loci_positions, reference_lens[coordinates])

def write_sam_files(
        out_dir : str,
        sam_format : str,
        popmap_file : str,
        reads_dir : str,
        alleles_dir : str,
        loci_file : str,
        chrom_lens : dict=None,
        cpus : int=1) -> None:
    '''
    Write the true alignments of the reads of all the samples (`<sample>.sam`), from the output of
    a run. The files are in the `genome` and `locus` directories, depending on their coordinates.
    Args:
        out_dir :     (str) Path to the output directory. Created if it does not exist
        sam_format :  (str) Coordinates of the alignments: `genome`, `locus`, or `both`
        popmap_file : (str) Path to the population map
        reads_dir :   (str) Path to the directory with the reads (`rad_reads`)
        alleles_dir : (str) Path to the directory with the alleles (`rad_alleles`)
        loci_file :   (str) Path to the reference loci (`reference_rad_loci.fa.gz`)
        chrom_lens :  (dict) Length of each chromosome, in bp. Only needed for `genome` and `both`
        cpus :        (int) Number of processes, each one with a different sample
    Returns:
        None
    '''
    if sam_format not in SAM_FORMATS:
        sys.exit(f"Error: The SAM format '{sam_format}' must be one of: {', '.join(SAM_FORMATS)}")
    if sam_format != 'locus' and chrom_lens is None:
        sys.exit('Error: The lengths of the chromosomes are needed to make SAM files in the coordinates of the genome.')
    if not os.path.exists(loci_file):
        sys.exit(f"Error: The reference loci '{loci_file}' do not exist.")
    loci_positions = read_loci_positions(loci_file)
    if sam_format != 'locus':
        missing = sorted({ chrom for chrom, _, _ in loci_positions.values() } - set(chrom_lens))
        if len(missing) > 0:
            sys.exit(f'Error: The lengths of these chromosomes are needed to make the SAM files: {join_ids(missing)}')
    locus_lens = { locus_id : end - start + 1 for locus_id, (_, start, end) in loci_positions.items() }
    samples = read_popmap_samples(popmap_file)
    out_dir = out_dir.rstrip('/')
    tasks = []
    for coordinates in SAM_COORDINATES if sam_format == 'both' else [sam_format]:
        make_out_dir(f'{out_dir}/{coordinates}')
        tasks += [ dict(sample=sample, coordinates=coordinates) for sample in samples ]
    shared = dict(out_dir=out_dir, reads_dir=reads_dir, alleles_dir=alleles_dir, loci_positions=loci_positions,
                  reference_lens={'genome' : chrom_lens, 'locus' : locus_lens})
    run_tasks(write_sam_in_coordinates, tasks, shared, cpus)
