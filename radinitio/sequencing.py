'''
Sequencing of the library of each sample.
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
import sys

import numpy as np

from .alleles import load_sample_alleles
from .library import LibraryOptions
from .loci import double_digest
from .mutations import MutationModel
from .pcr import PCRDups
from .rng import seed_task
from .utils import rev_comp

#
# Determine number of desired reads to obtain a coverage
def target_reads(n_alleles, coverage):
    n_reads = (n_alleles // 2) * coverage
    return int(n_reads)

# sample and process a template molecule from all available alleles
def sample_a_template(alleles_list, library_opts=LibraryOptions()):
    # Check variables and classes
    assert type(alleles_list) == list
    assert isinstance(library_opts, LibraryOptions)
    allele = None
    insert_len = None
    # process templates for sdRAD
    if library_opts.type == 'sdrad':
        # Pick alleles
        allele = random.choice(alleles_list)
        insert_len = 0
        while not library_opts.rlen <= insert_len <= len(allele[1]):
            # sample insert length from insert distribution
            insert_len = library_opts.ins_len()
    # process template for ddRAD
    elif library_opts.type == 'ddrad':
        dd_cuts = None
        while dd_cuts is None:
            # Pick alleles
            allele = random.choice(alleles_list)
            # find all 'good' dd cutsites
            temp_dd_cuts = double_digest(allele[1], library_opts.renz_2, library_opts)
            # If no cuts are found at all, just sample new allele
            if temp_dd_cuts is None:
                dd_cuts = None
            elif len(temp_dd_cuts) > 0:
                dd_cuts = temp_dd_cuts
        # Once you find a "good" allele return one insert length
        insert_len = random.choice(dd_cuts) + len(library_opts.renz_2.remainder)
    # return: allele=(id, seq) , insert_len bp
    return allele, insert_len

# generate new name for a sampled template
def build_base_template_name(allele, insert_len, clone_i, library_opts=LibraryOptions()):
    # Check variables and classes
    assert isinstance(library_opts, LibraryOptions)
    # produce read name
    fields = allele[0].split(' ')
    # TODO: Process CIGAR
    assert fields[1].startswith('cig=')
    # cigar = fields[1][len('cig='):]
    # fw_read_cig = ''.join( extract_read_cigar(cigar, 0, (library_opts.rlen - library_opts.bar_len), allele[1]) )
    # rev_read_cig = ''.join( extract_read_cigar(cigar, (insert_len - (library_opts.rlen - library_opts.bar2_len) ), (library_opts.rlen - library_opts.bar2_len), allele[1])[::-1] )
    name = '{}:{}'.format(fields[0], clone_i + 1)
    return name

#
# Generate new sequence with a PCR mutation
def introduce_pcr_mutation(seq, insert_len, library_opts=LibraryOptions(), mutation_opts=MutationModel()):
    # Check variables and classes
    assert isinstance(library_opts, LibraryOptions)
    assert isinstance(mutation_opts, MutationModel)
    # Define forward and reverse read intervals within the sequence
    read_regions = list(range(0, library_opts.rlen)) + list(range((insert_len - library_opts.rlen), insert_len))
    # Choose a random position in sequence within the read regions
    pos = random.choice(read_regions)
    # Find alternative nucleotide for that position
    nuc = mutation_opts.random_mutation(seq[pos])
    return seq[:pos] + nuc + seq[pos+1:]

#
# Function to add sequencing errors to a sequence.
# `err_probs` as defined by LibraryOptions classs
def seq_error(seq, err_probs, mutation_opts=MutationModel()):
    # Check variables and classes
    assert isinstance(mutation_opts, MutationModel)
    # Make sure size of errors is the same as the read length
    assert len(err_probs[1]) == len(seq)
    lseq = list(seq)
    # Generate random integer list and compare agains err_probs
    rdm = np.random.randint(err_probs[0], size=len(seq))
    for i in range(len(seq)):
        if rdm[i] < err_probs[1][i]:
            lseq[i] = mutation_opts.random_mutation(lseq[i])
    return ''.join(lseq)

# function to generate template molecule (sheared allele sequence)
# Simulate sequencing process for a given read pair
def sequence_read_pair(allele, insert_len, library_opts=LibraryOptions()):
    # Check variables and classes
    assert isinstance(library_opts, LibraryOptions)
    fw_read = seq_error(allele[1][:library_opts.rlen], library_opts.err_probs)[:(library_opts.rlen - library_opts.bar_len)]
    rv_read = rev_comp(seq_error(allele[1][(insert_len - library_opts.rlen):insert_len], library_opts.err_probs))[:(library_opts.rlen - library_opts.bar2_len)]
    return fw_read, rv_read

#
# Extract reads from a sample
def sequence_sample(sample_n, out_dir, alleles_list, library_opts=LibraryOptions(), mutation_opts=MutationModel(), pcr_opts=PCRDups(), def_score=37, phred_offet=33):
    # Check classes
    assert isinstance(library_opts, LibraryOptions)
    assert isinstance(mutation_opts, MutationModel)
    assert isinstance(pcr_opts, PCRDups)
    # Determine the number of reads to generate
    n_sequenced_reads = target_reads(len(alleles_list), library_opts.cov)
    # Loop over target reads and sequence each iteration
    remaining_reads = n_sequenced_reads
    clone_i = 0
    # Process as FASTA
    if library_opts.out_fmt == 'fasta':
        # Open output files
        reads1_fa = gzip.open(f'{out_dir}/{sample_n}.1.fa.gz', 'wt')
        reads2_fa = gzip.open(f'{out_dir}/{sample_n}.2.fa.gz', 'wt')
        while remaining_reads > 0:
            # Sample random template to start a clone
            allele, insert_len = sample_a_template(alleles_list, library_opts)
            base_name = build_base_template_name(allele, insert_len, clone_i, library_opts)
            # Determine size of clone and number of reads with mutations
            clone_size, n_mut_reads = pcr_opts.determine_seq_clone_size_error()
            # iterate over clone size and process sequence into reads
            duplicate_i = 0
            # write sequences without error
            for i in range(clone_size - n_mut_reads):
                fw_read, rv_read = sequence_read_pair(allele, insert_len, library_opts)
                reads1_fa.write(f'>{base_name}:{duplicate_i+1}/1\n{fw_read}\n')
                reads2_fa.write(f'>{base_name}:{duplicate_i+1}/2\n{rv_read}\n')
                duplicate_i += 1
            # write sequences with PCR error
            if n_mut_reads > 0:
                mut_allele = (allele[0], introduce_pcr_mutation(allele[1], insert_len, library_opts, mutation_opts))
                for i in range(n_mut_reads):
                    fw_read, rv_read = sequence_read_pair(mut_allele, insert_len, library_opts)
                    reads1_fa.write(f'>{base_name}:{duplicate_i+1}/1\n{fw_read}\n')
                    reads2_fa.write(f'>{base_name}:{duplicate_i+1}/2\n{rv_read}\n')
                    duplicate_i += 1
            # Increate count of used clones
            clone_i += 1
            # Consume remaining reads
            remaining_reads -= clone_size
        reads1_fa.close()
        reads2_fa.close()
    elif library_opts.out_fmt == 'fastq':
        # Open output files
        reads1_fq = gzip.open(f'{out_dir}/{sample_n}.1.fq.gz', 'wt')
        reads2_fq = gzip.open(f'{out_dir}/{sample_n}.2.fq.gz', 'wt')
        # Determine fixed PHRED scores (same for all reads) based on a representative read pair
        score = chr(def_score+phred_offet)
        allele, insert_len = sample_a_template(alleles_list, library_opts)
        fw_read, rv_read = sequence_read_pair(allele, insert_len, library_opts)
        fw_phred = ''.join([ score for _ in range(len(fw_read))])
        rv_phred = ''.join([ score for _ in range(len(rv_read))])
        while remaining_reads > 0:
            # Sample random template to start a clone
            allele, insert_len = sample_a_template(alleles_list, library_opts)
            base_name = build_base_template_name(allele, insert_len, clone_i, library_opts)
            # Determine size of clone and number of reads with mutations
            clone_size, n_mut_reads = pcr_opts.determine_seq_clone_size_error()
            # iterate over clone size and process sequence into reads
            duplicate_i = 0
            # write sequences without error
            for i in range(clone_size - n_mut_reads):
                fw_read, rv_read = sequence_read_pair(allele, insert_len, library_opts)
                reads1_fq.write(f'@{base_name}:{duplicate_i+1}/1\n{fw_read}\n+\n{fw_phred}\n')
                reads2_fq.write(f'@{base_name}:{duplicate_i+1}/2\n{rv_read}\n+\n{rv_phred}\n')
                duplicate_i += 1
            # write sequences with PCR error
            if n_mut_reads > 0:
                mut_allele = (allele[0], introduce_pcr_mutation(allele[1], insert_len, library_opts, mutation_opts))
                for i in range(n_mut_reads):
                    fw_read, rv_read = sequence_read_pair(mut_allele, insert_len, library_opts)
                    reads1_fq.write(f'@{base_name}:{duplicate_i+1}/1\n{fw_read}\n+\n{fw_phred}\n')
                    reads2_fq.write(f'@{base_name}:{duplicate_i+1}/2\n{rv_read}\n+\n{rv_phred}\n')
                    duplicate_i += 1
            # Increate count of used clones
            clone_i += 1
            # Consume remaining reads
            remaining_reads -= clone_size
        reads1_fq.close()
        reads2_fq.close()


# Sequence library
# TODO: Update logs.
def sequence_library(out_dir, popmap_file, alleles_dir, library_opts=LibraryOptions(), mutation_opts=MutationModel(), pcr_opts=PCRDups(), seed=None):
    # Check variables and classes
    assert isinstance(library_opts, LibraryOptions)
    assert isinstance(mutation_opts, MutationModel)
    assert isinstance(pcr_opts, PCRDups)
    # Check output directory
    out_dir = out_dir.rstrip('/')
    if not os.path.exists(out_dir):
        os.mkdir(out_dir)
    elif not os.path.isdir(out_dir):
        sys.exit('oops')
    # Check alleles directory
    alleles_dir = alleles_dir.rstrip('/')
    if not os.path.isdir(alleles_dir):
        sys.exit('oops')
    # generate a sample list from popmap
    samples = []
    for sample in open(popmap_file, 'r'):
        samples.append(sample.strip('\n').split('\t')[0])
    # Iterate over samples
    for sample in samples:
        # Extract sample alleles
        alleles_list = load_sample_alleles(sample, alleles_dir, library_opts)
        # Sequence sample
        seed_task(seed, 'sequence_library', sample)
        sequence_sample(sample, out_dir, alleles_list, library_opts, mutation_opts, pcr_opts)
    # TODO parallelize
