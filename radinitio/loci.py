'''
RAD loci in the reference genome.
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
import re
import sys

from .enzymes import RestrictionEnzyme
from .genome import Chromosome
from .library import LibraryOptions
from .utils import rev_comp

class RADTag:
    '''
    Candidate RAD locus: the coordinates of one side of a cutsite, without its sequence.
    Attributes:
        chrom :  (str) Chromosome ID
        cut :    (int) First position of the cutsite, for both directions
        sta :    (int) First position of the locus
        end :    (int) Last position of the locus (included)
        dir :    (str) Side of the cutsite: `positive` (after it) or `negative` (before it)
        type :   (str) Library type: sdrad or ddrad
        nocuts : (bool) In ddRAD, True if none of the second cutsites are in the insert size range
    All the positions are 0-based, in the positive strand of the chromosome.
    '''
    def __init__(self, chrom_id, cut_position, start_bp, end_bp, direction, lib_type, no_cuts=False):
        assert direction in ['positive', 'negative']
        assert lib_type in ['sdrad', 'ddrad']
        assert type(no_cuts) is bool
        self.chrom = chrom_id
        self.cut = cut_position
        self.sta = start_bp
        self.end = end_bp
        self.dir = direction
        self.type = lib_type
        self.nocuts = no_cuts
    def __str__(self):
        return f'{self.chrom}\t{self.cut}\t{self.dir}\t{self.sta}\t{self.end}'

class ReferenceRADLocus:
    '''
    RAD locus of the reference genome, including its sequence.
    Attributes:
        id :      (str) Locus ID. It ends in `p` (positive) or `n` (negative)
        chrom :   (str) Chromosome ID
        cut :     (int) First position of the cutsite, for both directions
        cut_len : (int) Length of the cutsite
        sta :     (int) First position of the locus
        end :     (int) Last position of the locus (included)
        seq :     (str) Sequence, starting from the cutsite. In negative loci, this is the
                  reverse complement of the chromosome
        type :    (str) Library type: sdrad or ddrad
        dir :     (str) `positive` or `negative`, from the ID
    All the positions are 0-based, in the positive strand of the chromosome.
    '''
    def __init__(self, locus_id, chromosome, cutsite_bp, start_bp, end_bp, sequence, loc_type='sdrad', cutsite_len=1):
        self.id = locus_id
        self.chrom = chromosome
        self.cut = cutsite_bp
        self.cut_len = cutsite_len
        self.sta = start_bp
        self.end = end_bp
        self.seq = sequence
        self.type = loc_type
        self.dir = {'p' : 'positive', 'n' : 'negative'}.get(locus_id[-1])
    def __str__(self):
        return f'{self.id}\t{self.chrom}\t{self.cut}\t{self.sta}\t{self.end}'

def double_digest(sequence : str, enzyme : RestrictionEnzyme, library_opts : LibraryOptions=LibraryOptions()) -> list:
    '''
    Find the second cutsites of a ddRAD locus that are within the insert size range.
    Args:
        sequence :     (str) Sequence of the locus, starting from the main cutsite
        enzyme :       (RestrictionEnzyme) Second (common cutter) enzyme
        library_opts : (LibraryOptions) Library options
    Returns:
        kept_cutsites : (list or None) Positions of the cutsites in the sequence. It is empty if
                        none are in the range, and None if there are no cutsites at all
    '''
    assert isinstance(enzyme, RestrictionEnzyme)
    assert isinstance(library_opts, LibraryOptions)
    raw_cuts = [ match.start() for match in re.finditer(enzyme.cutsite, sequence) ]
    if len(raw_cuts) == 0:
        return None
    # Cutsites with others before them are kept on purpose, to simulate incomplete digestions
    # TODO: Sample the first cutsite more often than the others
    return [ cut for cut in raw_cuts if library_opts.ins_min <= cut <= library_opts.ins_max ]

def def_rad_tag(
        chrom_sequence : str,
        chrom_id : str,
        cut_position : int,
        direction : str,
        library_opts : LibraryOptions=LibraryOptions()) -> RADTag:
    '''
    Find the coordinates of the RAD locus at one side of a cutsite. In sdRAD, the length is
    always the base length of the loci. In ddRAD, the locus ends in the last of the second
    cutsites that are within the insert size range.
    Args:
        chrom_sequence : (str) Sequence of the chromosome
        chrom_id :       (str) Chromosome ID
        cut_position :   (int) First position of the main cutsite (0-based)
        direction :      (str) `positive` or `negative`
        library_opts :   (LibraryOptions) Library options
    Returns:
        rad_tag : (RADTag or None) Coordinates of the locus. They can be outside of the
                  chromosome. In ddRAD, it is None if there are no second cutsites at all
    '''
    assert isinstance(library_opts, LibraryOptions)
    assert cut_position in range(0, len(chrom_sequence))
    assert direction in ['positive', 'negative']
    enz = library_opts.renz_1
    # Boundaries of the locus. It starts with the remainder of the cutsite.
    if direction == 'positive':
        start_bp = cut_position + (len(enz.cutsite) - len(enz.remainder))
        end_bp = start_bp + library_opts.base_len - 1
    else:
        end_bp = cut_position + len(enz.remainder) - 1
        start_bp = end_bp - library_opts.base_len + 1
    if library_opts.type == 'sdrad':
        return RADTag(chrom_id, cut_position, start_bp, end_bp, direction, library_opts.type)
    # In ddRAD, find the second cutsites
    seq = chrom_sequence[start_bp:end_bp+1]
    if direction == 'negative':
        seq = rev_comp(seq)
    enz_2 = library_opts.renz_2
    dd_cuts = double_digest(seq, enz_2, library_opts)
    if dd_cuts is None:
        return None
    if len(dd_cuts) == 0:
        # None of them are in the range. These loci are only counted, and are not kept.
        if direction == 'positive':
            end_bp = start_bp + library_opts.ins_max - 1
        else:
            # FIXME: This should be calculated from the end, i.e., end_bp - ins_max + 1
            start_bp = start_bp - library_opts.ins_max - 1
        return RADTag(chrom_id, cut_position, start_bp, end_bp, direction, library_opts.type, no_cuts=True)
    if direction == 'positive':
        end_bp = start_bp + max(dd_cuts) + len(enz_2.cutsite) - 1
    else:
        start_bp = end_bp - max(dd_cuts) - len(enz_2.cutsite) + 1
    return RADTag(chrom_id, cut_position, start_bp, end_bp, direction, library_opts.type)

def is_too_close(
        rad_tag : RADTag,
        cut_i : int,
        raw_cuts : list,
        chrom_sequence : str,
        library_opts : LibraryOptions) -> bool:
    '''
    Check if a locus is too close to the one that faces it, from the next (positive loci) or
    previous (negative loci) cutsite. The distance is measured between the starts of both loci.
    Args:
        rad_tag :        (RADTag) Coordinates of the locus
        cut_i :          (int) Index of its cutsite in the list
        raw_cuts :       (list) Positions of all the main cutsites in the chromosome
        chrom_sequence : (str) Sequence of the chromosome
        library_opts :   (LibraryOptions) Library options
    Returns:
        too_close : (bool) True if the distance is under the minimum. It is False if there are no
                    more cutsites, or if the other ddRAD locus does not have a second cutsite
    '''
    if rad_tag.dir == 'positive':
        if cut_i == len(raw_cuts) - 1:
            return False
        other = def_rad_tag(chrom_sequence, rad_tag.chrom, raw_cuts[cut_i+1], 'negative', library_opts)
    else:
        if cut_i == 0:
            return False
        other = def_rad_tag(chrom_sequence, rad_tag.chrom, raw_cuts[cut_i-1], 'positive', library_opts)
    if other is None:
        return False
    if rad_tag.dir == 'positive':
        distance = other.end - rad_tag.sta
        # FIXME: In sdRAD, this distance is 1 bp longer than when it is measured from the other locus
        if library_opts.type == 'sdrad':
            distance += 1
    else:
        distance = rad_tag.end - other.sta
    assert distance > 0
    return distance < library_opts.min_dist

def find_loci(
        chrom_name : str,
        chrom_sequence : str,
        locus_stat_dict : dict,
        library_opts : LibraryOptions=LibraryOptions(),
        log_f=None) -> tuple:
    '''
    Find the RAD loci of one chromosome. Each cutsite has two loci, one in each direction.
    The status of a locus is one of:
        kept :          Kept for the next steps
        rm_chrom_end :  Too close to one of the ends of the chromosome
        rm_no_dd_cuts : In ddRAD, none of the second cutsites are in the insert size range
        rm_too_close :  Too close to a locus of another cutsite
        rm_excess_Ns :  Too many Ns. This replaces any of the others
    In ddRAD, loci without any second cutsites are not counted.
    Args:
        chrom_name :      (str) Chromosome ID
        chrom_sequence :  (str) Sequence of the chromosome
        locus_stat_dict : (dict) Number of loci with each status, from the previous
                          chromosomes. The new loci are added to it
        library_opts :    (LibraryOptions) Library options
        log_f :           (file or None) Open file, for the status of each locus
    Returns:
        kept_tags :       (list) Loci that are kept, as RADTag objects
        locus_stat_dict : (dict) Same as the argument
    '''
    assert isinstance(library_opts, LibraryOptions)
    enz = library_opts.renz_1
    # FIXME: Does not find cutsites that overlap with each other, e.g., GCGCGC with HinP1I
    raw_cuts = [ match.start() for match in re.finditer(enz.cutsite, chrom_sequence) ]
    kept_tags = list()
    for i, cut in enumerate(raw_cuts):
        for direction in ['negative', 'positive']:
            rad_tag = def_rad_tag(chrom_sequence, chrom_name, cut, direction, library_opts)
            if rad_tag is None:
                continue
            status = 'kept'
            # Negative loci can start before the chromosome, and positive loci can end after it
            if direction == 'negative' and rad_tag.end < library_opts.base_len:
                status = 'rm_chrom_end'
            elif direction == 'positive' and rad_tag.end+1 >= len(chrom_sequence):
                status = 'rm_chrom_end'
            elif rad_tag.nocuts:
                status = 'rm_no_dd_cuts'
            elif is_too_close(rad_tag, i, raw_cuts, chrom_sequence, library_opts):
                status = 'rm_too_close'
            # Check if they have too many Ns
            tag_seq = chrom_sequence[ rad_tag.sta : rad_tag.end + 1 ]
            tag_len = library_opts.base_len if library_opts.type == 'sdrad' else len(tag_seq)
            if tag_seq.upper().count('N') > tag_len * library_opts.max_n_prop:
                status = 'rm_excess_Ns'
            if status == 'kept':
                kept_tags.append(rad_tag)
            if log_f is not None:
                log_f.write(f'{chrom_name}\t{cut}\t{direction[0:3]}\t{status}\n')
            locus_stat_dict[status] = locus_stat_dict.get(status, 0) + 1
    return kept_tags, locus_stat_dict

def report_locus_stats(locus_stat_dict : dict, out_dir : str='.', library_opts : LibraryOptions=LibraryOptions()) -> None:
    '''
    Print the number of loci with each status to the log.
    Args:
        locus_stat_dict : (dict) Number of loci with each status, from `find_loci()`
        out_dir :         (str) Path to the output directory, for the message
        library_opts :    (LibraryOptions) Library options
    Returns:
        None
    '''
    total = sum(locus_stat_dict.values())
    # Process as single or double digest
    if library_opts.type == 'sdrad':
        print(f'    Found a total of {total:,} {library_opts.renz_1.name} loci in the genome (use this number for coverage calculations).', flush=True)
    elif library_opts.type == 'ddrad':
        no_dd_cut = locus_stat_dict.get('rm_no_dd_cuts', 0)
        total = total - no_dd_cut
        print(f'    Found a total of {total:,} {library_opts.renz_1.name}-{library_opts.renz_2.name} loci (insert size range: {library_opts.ins_min}-{library_opts.ins_max}bp) in the genome (use this number for coverage calculations).', flush=True)
        # No dd cut
        if no_dd_cut > 0:
            print(f'    Note: an additional {no_dd_cut:,} loci were found outside the target insert size range.', flush=True)
    # Too close to the ends
    rm_chrom_end = locus_stat_dict.get('rm_chrom_end', 0)
    if rm_chrom_end > 0:
        print(f'    Removed {rm_chrom_end:,} loci ({rm_chrom_end/total:.1%}) too close to the ends of the reference sequences.', flush=True)
    # Excess Ns in sequence
    rm_excess_ns = locus_stat_dict.get('rm_excess_Ns', 0)
    if rm_excess_ns > 0:
        print(f'    Removed {rm_excess_ns:,} loci ({rm_excess_ns/total:.1%}) containing excess (>{library_opts.max_n_prop:.1%}) of Ns in sequence.')
    # Too close
    rm_too_close = locus_stat_dict.get('rm_too_close', 0)
    if rm_too_close > 0:
        print(f'    Removed {rm_too_close:,} loci ({rm_too_close/total:.1%}) in close proximity (<{library_opts.min_dist}bp) to another locus.', flush=True)
    # Kept
    kept = locus_stat_dict.get('kept', 0)
    print(f'    Retained {kept:,} loci ({kept/total:.1%}) for downstream analysis.', flush=True)
    # Summary
    print(f'\n    See `{out_dir}/reference_rad_loci.stats.gz` for a detailed description of the per-cutsite position and status.', flush=True)

def extract_reference_rad_loci(genome_dict : dict, out_dir : str, library_opts : LibraryOptions=LibraryOptions()) -> dict:
    '''
    Find the RAD loci of all the chromosomes, and extract their sequences. Writes two files:
    the sequences of the loci (`reference_rad_loci.fa.gz`), and the status of all the loci,
    including those that were not kept (`reference_rad_loci.stats.gz`).
    Args:
        genome_dict :  (dict) Genome sequences: { chromosome ID : Chromosome object }
        out_dir :      (str) Path to the output directory. It is created if it does not exist
        library_opts : (LibraryOptions) Library options
    Returns:
        loci_dict : (dict) Loci of each chromosome, as ReferenceRADLocus objects:
                    { chromosome 1 : { locus 1 : object, locus 2 : object },
                      chromosome 2 : { locus 3 : object, locus 4 : object } }
    '''
    print('\nExtracting RAD loci...', flush=True)
    assert type(genome_dict) == dict
    assert isinstance(library_opts, LibraryOptions)
    out_dir = out_dir.rstrip('/')
    if not os.path.exists(out_dir):
        os.mkdir(out_dir)
    elif not os.path.isdir(out_dir):
        sys.exit('oops')
    # Find the loci of all the chromosomes
    locus_stat_dict = dict()
    tag_dict = dict()
    with gzip.open(f'{out_dir}/reference_rad_loci.stats.gz', 'wt') as stats_log:
        stats_log.write('#chrom_id\tcut_pos\ttag_dir\tstatus\n')
        for chrom in sorted(genome_dict):
            chromosome = genome_dict[chrom]
            assert isinstance(chromosome, Chromosome)
            tag_dict[chrom], locus_stat_dict = find_loci(chrom, chromosome.seq, locus_stat_dict, library_opts, log_f=stats_log)
    # Extract their sequences. The number in the IDs is padded with zeroes.
    pad = len(str(locus_stat_dict['kept']))
    loc_num = -1
    loci_dict = dict()
    with gzip.open(f'{out_dir}/reference_rad_loci.fa.gz', 'wt') as fa_f:
        for chrom in sorted(genome_dict):
            chromosome = genome_dict[chrom]
            chrom_loci = dict()
            for tag in tag_dict[chrom]:
                loc_num += 1
                seq = chromosome.seq[ tag.sta : tag.end + 1 ]
                if tag.dir == 'negative':
                    seq = rev_comp(seq)
                # FIXME: Loci with any Ns are removed here, but they are reported as kept
                if 'N' in seq:
                    continue
                locus_id = f't{loc_num:0{pad}d}{tag.dir[0]}'
                chrom_loci[locus_id] = ReferenceRADLocus(
                    locus_id, chrom, tag.cut, tag.sta, tag.end, seq,
                    loc_type=library_opts.type, cutsite_len=len(library_opts.renz_1.cutsite))
                # The positions in the FASTA are 1-based
                fa_f.write(f'>{locus_id} ref_pos={chrom}:{tag.sta+1}-{tag.end+1}\n{seq}\n')
            loci_dict[chrom] = chrom_loci
    report_locus_stats(locus_stat_dict, out_dir, library_opts)
    return loci_dict

# FIXME: This function does not work. It calls `find_loci()` without one of its arguments, and counts the
# number of values that it returns (two) instead of the loci. Nothing in the package calls it.
def avg_num_reads(genome_dict : dict, library_opts : LibraryOptions=LibraryOptions(), ploidy : int=2) -> int:
    '''
    Estimate the number of reads needed for a genome, from its number of loci and the coverage.
    Args:
        genome_dict :  (dict) Genome sequences: { chromosome ID : Chromosome object }
        library_opts : (LibraryOptions) Library options
        ploidy :       (int) Not used
    Returns:
        n_reads : (int) Number of reads
    '''
    assert type(genome_dict) == dict
    assert isinstance(library_opts, LibraryOptions)
    assert library_opts.cov is not None
    tag_n = 0
    for chrom in sorted(genome_dict):
        chromosome = genome_dict[chrom]
        assert isinstance(chromosome, Chromosome)
        chrom_tags = find_loci(chrom, chromosome.seq, library_opts)
        tag_n += len(chrom_tags)
    return tag_n * library_opts.cov
