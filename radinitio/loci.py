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

# Base RADtag Class
# Class is just for quick tally of loci number
class RADTag:
    def __init__(self, chrom_id, cut_position, start_bp, end_bp, direction, lib_type, no_cuts=False):
        assert direction in ['positive', 'negative']
        assert lib_type in ['sdrad', 'ddrad']
        assert type(no_cuts) is bool
        self.id = id
        self.chrom = chrom_id
        self.cut = cut_position
        self.sta = start_bp
        self.end = end_bp
        self.dir = direction
        self.type = lib_type
        self.nocuts = no_cuts
    def __str__(self):
        return f'{self.chrom}\t{self.cut}\t{self.dir}\t{self.sta}\t{self.end}'

# Function to do second digest of the base locus
def double_digest(sequence, enzyme, library_opts=LibraryOptions()):
    '''
    Find the second restriction digest site for a sequence that has the main (5\') cutter.

    Args:
        sequence : (str) Sequence of the locus
        enzyme : (RestrictionEnzyme) common cutter enzyme
        library_opts : (LibraryOptions) configuration and options for the library

    Returns:
        kept_cutsites : (list) list of the indexes of the second cutsites in the sequence. Length 0 when none are found in range, (None) when none are found AT ALL.
'''
    # Check inputs
    assert isinstance(enzyme, RestrictionEnzyme)
    assert isinstance(library_opts, LibraryOptions)
    # Find all cutsites in base sequence
    raw_cuts = [ match.start() for match in re.finditer(enzyme.cutsite, sequence) ]
    # Return None when no cutsites are found AT ALL
    if len(raw_cuts) == 0:
        return None
    # Filter cutsites
    kept_cutsites = list()
    for cut in raw_cuts:
        if library_opts.ins_min <= cut <= library_opts.ins_max:
            kept_cutsites.append(cut)
    # Return the list of kept cutsites (empty when none in range)
    return kept_cutsites

# Function to find a base RADtag based on a sequence and a cut
def def_rad_tag(chrom_sequence, chrom_id, cut_position, direction, library_opts=LibraryOptions()):
    '''
    Find a base RAD-tag based on a sequence and enzyme cutsites

    Args:
        chrom_sequence : (str) reference sequence of a chromosome/scaffold
        chrom_id : (str) ID of the reference sequence
        cut_position : (int) position (index) of the main cutter in the sequence
        direction : (str) DNA strand orientation [positive, negative]
        library_opts : (LibraryOptions)

    Returns:
        rad_rag : RADTag object or None'''
    # Check class and types
    assert isinstance(library_opts, LibraryOptions)
    assert cut_position in range(0, len(chrom_sequence))
    assert direction in ['positive', 'negative']
    rad_tag = None
    start_bp = None
    end_bp = None
    # Process sdRAD tags
    if library_opts.type == 'sdrad':
        # Define cutsite boundaries
        enz = library_opts.renz_1
        cutsite_first = cut_position
        cutsite_last  = cutsite_first + len(enz.cutsite) - 1
        # process depending on direction
        if direction == 'positive':
            # Define boundaries for positive tag
            start_bp = cutsite_first + (len(enz.cutsite) - len(enz.remainder))
            end_bp = start_bp + library_opts.base_len - 1
            rad_tag = RADTag(chrom_id, cut_position, start_bp, end_bp, direction, library_opts.type)
        else:
            # Define boundaries for negative tag
            end_bp = cutsite_first + len(enz.remainder) - 1
            start_bp = end_bp - library_opts.base_len + 1
            rad_tag = RADTag(chrom_id, cut_position, start_bp, end_bp, direction, library_opts.type)
    # Process ddRAD tags
    elif library_opts.type == 'ddrad':
        # Define first cutsite boundaries
        enz = library_opts.renz_1
        cutsite_first = cut_position
        cutsite_last  = cutsite_first + len(enz.cutsite) - 1
        # ddRAD parameters
        enz_2 = library_opts.renz_2
        # process depending on direction
        if direction == 'positive':
            # Define boundaries for positive tag
            start_bp = cutsite_first + (len(enz.cutsite) - len(enz.remainder)) # for first
            end_bp = start_bp + library_opts.base_len - 1 # for last
            # get base sequence
            seq = chrom_sequence[start_bp:end_bp+1]
            # double digest
            dd_cuts = double_digest(seq, enz_2, library_opts)
            if dd_cuts is None:
                rag_tag = None
            elif len(dd_cuts) == 0:
                end_bp = start_bp + library_opts.ins_max-1
                rad_tag = RADTag(chrom_id, cut_position, start_bp, end_bp, direction, library_opts.type, no_cuts=True)
            else:
                # create new tag
                end_bp = start_bp + max(dd_cuts) + len(enz_2.cutsite) - 1
                rad_tag = RADTag(chrom_id, cut_position, start_bp, end_bp, direction, library_opts.type)
        # For negative loci
        else:
            # Define boundaries for negative tag
            end_bp = cutsite_first + len(enz.remainder) - 1 # rev last
            start_bp = end_bp - library_opts.base_len + 1   # rev fist
            # get base sequence
            seq = rev_comp(chrom_sequence[start_bp:end_bp+1])
            # double digest
            dd_cuts = double_digest(seq, enz_2, library_opts)
            if dd_cuts is None:
                rag_tag = None
            elif len(dd_cuts) == 0:
                start_bp = start_bp - library_opts.ins_max-1
                rad_tag = RADTag(chrom_id, cut_position, start_bp, end_bp, direction, library_opts.type, no_cuts=True)
            else:
                # create new tag
                start_bp = end_bp - max(dd_cuts) - len(enz_2.cutsite) + 1
                rad_tag = RADTag(chrom_id, cut_position, start_bp, end_bp, direction, library_opts.type)
    # return rad_tag
    return rad_tag

# Reference Locus Class
class ReferenceRADLocus:
    def __init__(self, locus_id, chromosome, cutsite_bp, start_bp, end_bp, sequence, loc_type='sdrad', cutsite_len=1):
        self.id = locus_id
        self.chrom = chromosome
        self.cut = cutsite_bp       # first position of the cutsite, for both directions
        self.cut_len = cutsite_len
        self.sta = start_bp
        self.end = end_bp
        self.seq = sequence
        self.type = loc_type
        self.dir = None
        if locus_id[-1] == 'p':
            self.dir = 'positive'
        elif locus_id[-1] == 'n':
            self.dir = 'negative'
    def __str__(self):
        return '{}\t{}\t{}\t{}\t{}'.format(self.id, self.chrom, self.cut, self.sta, self.end)

# Function to find RAD loci in a chromosome sequence.
# Returns a list containing all the tag coordinates for a given sequence
def find_loci(chrom_name, chrom_sequence, locus_stat_dict, library_opts=LibraryOptions(), log_f=None):
    '''
    Find RAD loci for a single chromosome/scaffold sequence

    Args:
        chrom_name : (str) chromosome/scaffold ID
        chrom_sequence : (str) chromosome/scaffold sequence
        locus_stat_dict : (dict) dictonary tallying the status of each locus
        library_opts : (LibraryOptions) library configuration and options

    Returns:
        kept_tags : (list) kept tags (in RADTag format)
        locus_stat_dict : (dict) updated tally dictionary
        '''
    # Check variables and classes
    assert isinstance(library_opts, LibraryOptions)
    enz = library_opts.renz_1
    raw_cuts = [ match.start() for match in re.finditer(enz.cutsite, chrom_sequence) ]
    # Filter cutsites - generate two tags per cutsite
    kept_tags = list()
    # Iterate over all the found cuts
    for i, cut in enumerate(raw_cuts):
        tag_dir = None
        rad_tag = None
        # For each cut, process both directions
        for direction in ['negative', 'positive']:
            # Cutsite status
            status = 'kept'
            tag_dir = direction
            # Get corresponding tag
            rad_tag = def_rad_tag(chrom_sequence, chrom_name, cut, tag_dir, library_opts)
            if rad_tag is None:
                # Skip None from the get go
                status = None
                continue
            else:
                assert isinstance(rad_tag, RADTag)

            # Process sdRAD loci
            if library_opts.type == 'sdrad':
                # Define cut boundaries
                cutsite_first = rad_tag.cut
                cutsite_last  = cutsite_first + len(enz.cutsite) - 1
                # First check if they are close to the chromosome ends
                if tag_dir == 'negative' and rad_tag.end < library_opts.base_len:
                    # Cutsite is close to the beginning, negative tag will start before 0
                    status = 'rm_chrom_end'
                elif tag_dir == 'positive' and rad_tag.end+1 >= len(chrom_sequence):
                    # Cutsite is close to the end, positive tag will go past the end of the sequence
                    status = 'rm_chrom_end'
                # Check if they are too close to nearest site
                # Positive tags can "hit" the next tag
                elif tag_dir == 'positive' and i < len(raw_cuts)-1:
                    next_cut = raw_cuts[i+1]
                    next_end = next_cut + len(enz.remainder)
                    assert next_end > rad_tag.sta
                    if (next_end-rad_tag.sta) < library_opts.min_dist:
                        status = 'rm_too_close'
                # The negative tags can "hit" the previous tag
                elif tag_dir == 'negative' and i > 0:
                    prev_cut = raw_cuts[i-1]
                    prev_sta = prev_cut+(len(enz.cutsite)-len(enz.remainder))
                    assert rad_tag.end > prev_sta
                    if (rad_tag.end-prev_sta) < library_opts.min_dist:
                        status = 'rm_too_close'
                # Check if they have too many Ns
                tag_seq = chrom_sequence[ rad_tag.sta : rad_tag.end + 1 ]
                tag_ns = tag_seq.upper().count('N')
                if tag_ns > (library_opts.base_len * library_opts.max_n_prop):
                    status = 'rm_excess_Ns'

            # Process ddRAD loci
            elif library_opts.type == 'ddrad':
                # Define cut boundaries
                cutsite_first = rad_tag.cut
                cutsite_last  = cutsite_first + len(enz.cutsite) - 1
                # First check if they are close to the chromosome ends
                if tag_dir == 'negative' and rad_tag.end < library_opts.base_len:
                    # Cutsite is close to the beginning, negative tag will start before 0
                    status = 'rm_chrom_end'
                elif tag_dir == 'positive' and rad_tag.end+1 >= len(chrom_sequence):
                    # Cutsite is close to the end, positive tag will go past the end of the sequence
                    status = 'rm_chrom_end'
                # Check if the locus has dd-cuts, but they're outside the range
                elif rad_tag.nocuts:
                    status = 'rm_no_dd_cuts'
                # Check if they are too close to nearest site
                # Positive tags can "hit" the next tag
                elif tag_dir == 'positive' and i < len(raw_cuts)-1:
                    # Define next cut
                    next_cut = raw_cuts[i+1]
                    next_neg_tag = def_rad_tag(chrom_sequence, chrom_name, next_cut, 'negative', library_opts)
                    # If None, previous tag is not a cutsite, so ignore
                    if next_neg_tag is not None:
                        assert next_neg_tag.end > rad_tag.sta, f'{next_neg_tag} - {rad_tag}'
                        if (next_neg_tag.end-rad_tag.sta) < library_opts.min_dist:
                            status = 'rm_too_close'
                # The negative tags can "hit" the previous tag
                elif tag_dir == 'negative' and i > 0:
                    # Re-define previous cut
                    prev_cut = raw_cuts[i-1]
                    next_pos_tag = def_rad_tag(chrom_sequence, chrom_name, prev_cut, 'positive', library_opts)
                    # If None, previous tag is not a cutsite, so ignore
                    if next_pos_tag is not None:
                        assert rad_tag.end > next_pos_tag.sta
                        if (rad_tag.end-next_pos_tag.sta) < library_opts.min_dist:
                            status = 'rm_too_close'
                # Check if they have too many Ns
                tag_seq = chrom_sequence[ rad_tag.sta : rad_tag.end + 1 ]
                tag_ns = tag_seq.upper().count('N')
                if tag_ns > (len(tag_seq) * library_opts.max_n_prop):
                    status = 'rm_excess_Ns'

            # Save the Tag if kept
            if status == 'kept':
                kept_tags.append(rad_tag)
            # Write into log file
            if log_f is not None and status is not None:
                # chrom_id cut_pos tag_dir status
                log_f.write(f'{chrom_name}\t{cut}\t{tag_dir[0:3]}\t{status}\n')
            # Increment tally
            locus_stat_dict.setdefault(status, 0)
            locus_stat_dict[status] += 1
            # print(rad_tag, status)
    # Return the good tags only and the current tally
    return kept_tags, locus_stat_dict

# Print the locus statistics distribution to the log
def report_locus_stats(locus_stat_dict, out_dir='.', library_opts=LibraryOptions):
    '''
    Print the tally of locus statistics to the raditinio.log
    Args:
        locus_stat_dict : (dict) Locus stats dictionary
        out_dir : (str) Path to output directory
        library_opts : (LibraryOptions) Library configuration
    Returns:
        None'''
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
    if rm_chrom_end> 0:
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
    p_kept = kept/total
    print(f'    Retained {kept:,} loci ({p_kept:.1%}) for downstream analysis.', flush=True)
    # Summary
    print(f'\n    See `{out_dir}/reference_rad_loci.stats.gz` for a detailed description of the per-cutsite position and status.', flush=True)
    return

# Extract reference RAD loci from reference genome
# Returns dictionary of all loci ID and positions
# Also writes reference RAD loci fasta and statistics file
def extract_reference_rad_loci(genome_dict, out_dir, library_opts=LibraryOptions()):
    '''
    Tally and process the reference RAD loci in a reference FASTA
    
    Args:
        genome_dict : (dict) Dictionary of the reference sequences
        out_dir : (str) path to output directory
        library_opts : (LibraryOptions) library configuration and options

    Returns:
        loci_dict : (dict) Dictionary of the reference RAD loci (as ReferenceRADLocus objects)
    '''
    print('\nExtracting RAD loci...', flush=True)
    # Check for class types and directories.
    assert type(genome_dict) == dict
    assert isinstance(library_opts, LibraryOptions)
    out_dir = out_dir.rstrip('/')
    if not os.path.exists(out_dir):
        os.mkdir(out_dir)
    elif not os.path.isdir(out_dir):
        sys.exit('oops')
    # Open output FASTA and stats file.
    enz = library_opts.renz_1
    fa_f = gzip.open(f'{out_dir}/reference_rad_loci.fa.gz', 'wt')
    stats_log = gzip.open(f'{out_dir}/reference_rad_loci.stats.gz', 'wt')
    stats_log.write('#chrom_id\tcut_pos\ttag_dir\tstatus\n')
    # Make the locus status dictionary
    locus_stat_dict = dict()
    # Tag ID information
    tag_dict = dict()
    loc_num = -1
    # Loop throught chromosomes
    for chrom in sorted(genome_dict):
        chromosome = genome_dict[chrom]
        assert isinstance(chromosome, Chromosome)
        # Find tags in that chromosome and increment tally
        chrom_tags, locus_stat_dict = find_loci(chrom, chromosome.seq, locus_stat_dict, library_opts, log_f=stats_log)
        tag_dict[chrom] = chrom_tags
    # Determine total number of kept tags.
    total_tags = locus_stat_dict['kept']
    # Create dictionary of all reference RAD loci
    loci_dict = dict()
    # Each locus is a ReferenceRADLocus() class object
    # loci_dict = { chrom1 : { loc1 : RefLoc1, loc2 : RefLoc2 },
    #               chrom2 : { loc3 : RefLoc3, loc4 : RefLoc4 } }
    # Loop throught chromosomes again, extract tags, and convert to Loci objects
    for chrom in sorted(genome_dict):
        chromosome = genome_dict[chrom]
        assert isinstance(chromosome, Chromosome)
        chrom_loci = dict()   # Loci in this chromosome.
        # Loop through tags and process
        for tag in tag_dict[chrom]:
            assert isinstance(tag, RADTag)
            loc_num += 1
            # Process positive tags
            if tag.dir == 'positive':
                seq = chromosome.seq[ tag.sta : tag.end + 1 ]
                l_id = 't{{:0{}d}}p'.format(len(str(total_tags))).format(loc_num)
                if 'N' not in seq:
                    # Save as a ReferenceLocus object in loci dictionary
                    this_locus = ReferenceRADLocus(l_id, chrom, tag.cut, tag.sta, tag.end, seq, loc_type=library_opts.type, cutsite_len=len(enz.cutsite))
                    chrom_loci[l_id] = this_locus
                    # Save as an entry in FASTA file
                    fa_f.write(f'>{this_locus.id} ref_pos={this_locus.chrom}:{(this_locus.sta+1)}-{(this_locus.end+1)}\n{this_locus.seq}\n')
            # Process negative tags
            else:
                seq = rev_comp(chromosome.seq[ tag.sta : tag.end + 1 ])
                l_id = 't{{:0{}d}}n'.format(len(str(total_tags))).format(loc_num)
                if 'N' not in seq:
                    # Save as a ReferenceLocus object in loci dictionary
                    this_locus = ReferenceRADLocus(l_id, chrom, tag.cut, tag.sta, tag.end, seq, loc_type=library_opts.type, cutsite_len=len(enz.cutsite))
                    chrom_loci[l_id] = this_locus
                    # Save as an entry in FASTA file
                    fa_f.write(f'>{this_locus.id} ref_pos={this_locus.chrom}:{(this_locus.sta+1)}-{(this_locus.end+1)}\n{this_locus.seq}\n')
        loci_dict[chrom] = chrom_loci
    # Pretty print the tally dictionary
    report_locus_stats(locus_stat_dict, out_dir, library_opts)
    return loci_dict

# Determine number of average reads from
# the number of loci and coverage
def avg_num_reads(genome_dict, library_opts=LibraryOptions(), ploidy=2):
    # Check variables and classes
    assert type(genome_dict) == dict
    assert isinstance(library_opts, LibraryOptions)
    assert library_opts.cov != None
    # Define enzyme
    enz = library_opts.renz_1
    # Number of Tags
    tag_n = 0
    # Iterate over genome dict
    for chrom in sorted(genome_dict):
        chromosome = genome_dict[chrom]
        assert isinstance(chromosome, Chromosome)
        # Find the kept tags in each chromosome
        chrom_tags = find_loci(chrom, chromosome.seq, library_opts)
        tag_n += len(chrom_tags)
    assert tag_n != None
    # Calculate number of reads, tags x coverage
    n_reads = tag_n * library_opts.cov
    return n_reads
