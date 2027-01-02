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
from .cigar import build_template_cigar, get_template_details
from .library import LibraryOptions
from .loci import double_digest
from .mutations import MutationModel
from .parallel import run_tasks
from .pcr import PCRDups
from .population import read_popmap_samples
from .rng import seed_task
from .utils import GZIP_LEVEL, check_alleles_dir, make_out_dir, rev_comp, warn

def target_reads(n_alleles : int, coverage : float) -> int:
    '''
    Number of read pairs to sequence in a sample.
    Args:
        n_alleles : (int) Number of alleles, without the dropped ones. Each one is half a locus
        coverage :  (int or float) Mean number of read pairs per locus
    Returns:
        n_reads : (int) Number of read pairs
    '''
    return int(n_alleles * coverage / 2)

def sample_a_template(alleles_list : list, library_opts : LibraryOptions=LibraryOptions()) -> tuple:
    '''
    Choose a random template molecule: an allele, and the size of its insert. In sdRAD, the size
    comes from the insert size distribution. In ddRAD, it depends on the second cutsite, which is
    chosen among all those in the insert size range.
    Args:
        alleles_list : (list) Alleles of the sample, from `load_sample_alleles()`
        library_opts : (LibraryOptions) Library options
    Returns:
        allele :     (tuple) Header and sequence of the allele
        insert_len : (int) Size of the insert, in bp
    '''
    assert type(alleles_list) == list
    assert isinstance(library_opts, LibraryOptions)
    allele = None
    insert_len = None
    if library_opts.type == 'sdrad':
        allele = random.choice(alleles_list)
        insert_len = 0
        # FIXME: Never ends if the allele is shorter than the reads
        while not library_opts.rlen <= insert_len <= len(allele[1]):
            insert_len = library_opts.ins_len()
    elif library_opts.type == 'ddrad':
        dd_cuts = None
        # The result is None or empty if the allele has no second cutsites in the range
        while not dd_cuts:
            allele = random.choice(alleles_list)
            dd_cuts = double_digest(allele[1], library_opts.renz_2, library_opts)
        insert_len = random.choice(dd_cuts) + len(library_opts.renz_2.remainder)
    return allele, insert_len

def build_base_template_name(
        allele : tuple,
        insert_len : int,
        clone_i : int,
        library_opts : LibraryOptions=LibraryOptions()) -> str:
    '''
    Make the first part of the names of the reads of a clone, e.g., `t5n:ri_pop1_01:a2:150M50N150M:1`.
    It is the same in both reads.
    Args:
        allele :       (tuple) Header and sequence of the allele
        insert_len :   (int) Size of the insert, in bp
        clone_i :      (int) Index of the clone in the sample, from 0
        library_opts : (LibraryOptions) Library options, for the length of the reads
    Returns:
        name : (str) Locus, sample, allele, CIGAR of the template, and number of the clone (from 1).
               See `build_template_cigar()`
    '''
    assert isinstance(library_opts, LibraryOptions)
    name, cigar = allele[0].split(' cig=')
    template_cigar = build_template_cigar(cigar, insert_len, library_opts.fw_len, library_opts.rv_len)
    return f'{name}:{template_cigar}:{clone_i + 1}'

def introduce_pcr_mutation(
        seq : str,
        insert_len : int,
        library_opts : LibraryOptions=LibraryOptions(),
        mutation_opts : MutationModel=MutationModel()) -> str:
    '''
    Mutate a random base of a template molecule, in the parts sequenced by the reads. These do not
    include the bases lost to the barcodes.
    Args:
        seq :           (str) Sequence of the allele
        insert_len :    (int) Size of the insert, in bp
        library_opts :  (LibraryOptions) Library options, for the length of the reads
        mutation_opts : (MutationModel) Model used to choose the new base
    Returns:
        new_seq : (str) Sequence with the mutation
    '''
    assert isinstance(library_opts, LibraryOptions)
    assert isinstance(mutation_opts, MutationModel)
    # Positions of the forward and reverse reads
    read_regions = list(range(0, library_opts.fw_len)) + list(range((insert_len - library_opts.rv_len), insert_len))
    pos = random.choice(read_regions)
    return seq[:pos] + mutation_opts.random_mutation(seq[pos]) + seq[pos+1:]

def seq_error(seq : str, err_probs : tuple, mutation_opts : MutationModel=MutationModel()) -> str:
    '''
    Add sequencing errors to a sequence.
    Args:
        seq :           (str) Sequence, in the direction of the read
        err_probs :     (tuple) Maximum value, and error probability at each position of the
                        sequence, see `LibraryOptions`
        mutation_opts : (MutationModel) Model used to choose the new bases
    Returns:
        new_seq : (str) Sequence with errors
    '''
    assert isinstance(mutation_opts, MutationModel)
    max_value, probabilities = err_probs
    assert len(probabilities) == len(seq)
    # There is an error if a random integer is under the probability, which is also an integer
    errors = np.flatnonzero(np.random.randint(max_value, size=len(seq)) < probabilities)
    if len(errors) == 0:
        return seq
    lseq = list(seq)
    for i in errors:
        lseq[i] = mutation_opts.random_mutation(lseq[i])
    return ''.join(lseq)

def sequence_read_pair(allele : tuple, insert_len : int, library_opts : LibraryOptions=LibraryOptions()) -> tuple:
    '''
    Sequence both ends of a template molecule, with sequencing errors. Barcodes are at the start of
    the reads, but are not included, so the reads are shorter than the read length. The bases after
    a barcode have the error probabilities of their position in the whole read.
    Args:
        allele :       (tuple) Header and sequence of the allele
        insert_len :   (int) Size of the insert, in bp
        library_opts : (LibraryOptions) Library options
    Returns:
        fw_read : (str) Forward read, from the main cutsite
        rv_read : (str) Reverse read, from the other end of the insert. It is the reverse
                  complement of the allele
    '''
    assert isinstance(library_opts, LibraryOptions)
    max_value, probabilities = library_opts.err_probs
    fw_seq = allele[1][:library_opts.fw_len]
    # The errors depend on the direction of the read, so they are added after the reverse complement
    rv_seq = rev_comp(allele[1][insert_len - library_opts.rv_len:insert_len])
    fw_read = seq_error(fw_seq, (max_value, probabilities[library_opts.bar_len:]))
    rv_read = seq_error(rv_seq, (max_value, probabilities[library_opts.bar2_len:]))
    return fw_read, rv_read

def format_read(name : str, seq : str, out_fmt : str, score : str) -> str:
    '''
    Format a read for the output files.
    Args:
        name :    (str) Name of the read
        seq :     (str) Sequence
        out_fmt : (str) `fasta` or `fastq`
        score :   (str) Quality of all the bases, as one character. Only used in FASTQ
    Returns:
        record : (str) Lines of the read
    '''
    if out_fmt == 'fasta':
        return f'>{name}\n{seq}\n'
    return f'@{name}\n{seq}\n+\n{score * len(seq)}\n'

def sequence_sample(
        sample_n : str,
        out_dir : str,
        alleles_list : list,
        library_opts : LibraryOptions=LibraryOptions(),
        mutation_opts : MutationModel=MutationModel(),
        pcr_opts : PCRDups=PCRDups(),
        def_score : int=37,
        phred_offet : int=33) -> dict:
    '''
    Sequence the reads of a sample. Clones are added until reaching the number of reads for the
    coverage, so there can be more reads than expected if the last clone has several. All the reads
    with PCR errors of a clone have the same mutation.
    Saves two files, for the forward and reverse reads: `<sample>.1.fa.gz` and `<sample>.2.fa.gz`,
    or `.fq.gz` in FASTQ format.
    Args:
        sample_n :      (str) Sample ID
        out_dir :       (str) Path to the output directory
        alleles_list :  (list) Alleles of the sample, from `load_sample_alleles()`
        library_opts :  (LibraryOptions) Library options
        mutation_opts : (MutationModel) Model used to choose the PCR mutations
        pcr_opts :      (PCRDups) Model for the sizes and errors of the clones
        def_score :     (int) PHRED score of all the bases, for FASTQ
        phred_offet :   (int) Offset of the PHRED scores, for FASTQ
    Returns:
        counts : (dict) Number of `read_pairs`, of `duplicates` (read pairs after the first one of
                 each clone), and of read pairs with `pcr_errors`
    '''
    assert isinstance(library_opts, LibraryOptions)
    assert isinstance(mutation_opts, MutationModel)
    assert isinstance(pcr_opts, PCRDups)
    out_fmt = library_opts.out_fmt
    suffix = {'fasta' : 'fa', 'fastq' : 'fq'}[out_fmt]
    score = chr(def_score + phred_offet)
    remaining_reads = target_reads(len(alleles_list), library_opts.cov)
    clone_i = 0
    n_pairs, n_pcr_errors = 0, 0
    with gzip.open(f'{out_dir}/{sample_n}.1.{suffix}.gz', 'wt', compresslevel=GZIP_LEVEL) as reads1, \
         gzip.open(f'{out_dir}/{sample_n}.2.{suffix}.gz', 'wt', compresslevel=GZIP_LEVEL) as reads2:
        while remaining_reads > 0:
            # Each clone starts from a random template
            allele, insert_len = sample_a_template(alleles_list, library_opts)
            base_name = build_base_template_name(allele, insert_len, clone_i, library_opts)
            clone_size, n_mut_reads = pcr_opts.determine_seq_clone_size_error()
            # The first reads do not have PCR errors
            n_ok_reads = clone_size - n_mut_reads
            for duplicate_i in range(clone_size):
                if duplicate_i == n_ok_reads:
                    allele = (allele[0], introduce_pcr_mutation(allele[1], insert_len, library_opts, mutation_opts))
                fw_read, rv_read = sequence_read_pair(allele, insert_len, library_opts)
                name = f'{base_name}:{duplicate_i+1}'
                reads1.write(format_read(f'{name}/1', fw_read, out_fmt, score))
                reads2.write(format_read(f'{name}/2', rv_read, out_fmt, score))
            clone_i += 1
            remaining_reads -= clone_size
            n_pairs += clone_size
            n_pcr_errors += n_mut_reads
    return {'read_pairs' : n_pairs, 'duplicates' : n_pairs - clone_i, 'pcr_errors' : n_pcr_errors}

def load_and_sequence_sample(
        sample : str,
        out_dir : str,
        alleles_dir : str,
        library_opts : LibraryOptions,
        mutation_opts : MutationModel,
        pcr_opts : PCRDups,
        seed : int=None) -> dict:
    '''
    Sequence one sample of `sequence_library()`, with its own random seed.
    Args:
        sample : (str) Sample ID
        The others are the same as in `sequence_library()`
    Returns:
        counts : (dict) Number of reads, see `sequence_sample()`
    '''
    alleles_list = load_sample_alleles(sample, alleles_dir, library_opts)
    seed_task(seed, 'sequence_library', sample)
    return sequence_sample(sample, out_dir, alleles_list, library_opts, mutation_opts, pcr_opts)

def sequence_library(
        out_dir : str,
        popmap_file : str,
        alleles_dir : str,
        library_opts : LibraryOptions=LibraryOptions(),
        mutation_opts : MutationModel=MutationModel(),
        pcr_opts : PCRDups=PCRDups(),
        seed : int=None,
        cpus : int=1) -> None:
    '''
    Sequence the reads of all the samples, and print their number to the log.
    Args:
        out_dir :       (str) Path to the output directory. Created if it does not exist
        popmap_file :   (str) Path to the population map
        alleles_dir :   (str) Path to the directory with the alleles, from `extract_rad_alleles()`
        library_opts :  (LibraryOptions) Library options
        mutation_opts : (MutationModel) Model used to choose the PCR mutations
        pcr_opts :      (PCRDups) Model for the sizes and errors of the clones
        seed :          (int) Main seed of the run. If None, the random state is not changed
        cpus :          (int) Number of processes, each one with a different sample
    Returns:
        None
    '''
    assert isinstance(library_opts, LibraryOptions)
    assert isinstance(mutation_opts, MutationModel)
    assert isinstance(pcr_opts, PCRDups)
    out_dir = out_dir.rstrip('/')
    make_out_dir(out_dir)
    alleles_dir = alleles_dir.rstrip('/')
    check_alleles_dir(alleles_dir)
    tasks = [ dict(sample=sample) for sample in read_popmap_samples(popmap_file) ]
    shared = dict(out_dir=out_dir, alleles_dir=alleles_dir, library_opts=library_opts, mutation_opts=mutation_opts, pcr_opts=pcr_opts, seed=seed)
    counts = run_tasks(load_and_sequence_sample, tasks, shared, cpus)
    per_sample = [ count['read_pairs'] for count in counts ]
    total = sum(per_sample)
    def percent(field):
        number = sum( count[field] for count in counts )
        return f'{number:,} ({number / max(total, 1):.2%})'
    print(f'''    Sequenced {total:,} read pairs in {len(per_sample):,} samples.
        PCR duplicates: {percent('duplicates')}
        With PCR errors: {percent('pcr_errors')}
    The average sample has {np.mean(per_sample):,.1f} read pairs (range: {min(per_sample):,} - {max(per_sample):,}).''', flush=True)
    if 0 in per_sample:
        warn(f'{per_sample.count(0):,} samples do not have any reads.')

def read_sample_pairs(sample : str, reads_dir : str, alleles_dir : str):
    '''
    Read the pairs of a sample, and find the position of each read in its locus. It combines the
    CIGARs in the names of the reads and those of the alleles. Exits if the files are missing, or
    if they are not from the same simulation.
    Args:
        sample :      (str) Sample ID
        reads_dir :   (str) Path to the directory with the reads (`rad_reads`)
        alleles_dir : (str) Path to the directory with the alleles (`rad_alleles`)
    Yields:
        name :      (str) Name of the read pair, without `/1` or `/2`
        sequences : (list) Sequence of each read
        qualities : (list) Qualities of each read, or `*` in FASTA files
        details :   (dict) Insert size, gap, and the position and CIGAR of each read, see `get_template_details()`
    '''
    suffixes = [ suffix for suffix in ('fa', 'fq') if os.path.exists(f'{reads_dir}/{sample}.1.{suffix}.gz') ]
    if len(suffixes) != 1:
        sys.exit(f"Error: There must be one file with the forward reads of '{sample}' in {reads_dir}: {sample}.1.fa.gz or {sample}.1.fq.gz")
    if not os.path.exists(f'{alleles_dir}/{sample}.alleles.fa.gz'):
        sys.exit(f"Error: The alleles of '{sample}' are not in {alleles_dir}")
    cigars = dict( header.split(' cig=') for header, _ in load_sample_alleles(sample, alleles_dir) )
    lines_per_read = {'fa' : 2, 'fq' : 4}[suffixes[0]]
    with gzip.open(f'{reads_dir}/{sample}.1.{suffixes[0]}.gz', 'rt') as reads1, \
         gzip.open(f'{reads_dir}/{sample}.2.{suffixes[0]}.gz', 'rt') as reads2:
        lines = ( (line1.rstrip('\n'), line2.rstrip('\n')) for line1, line2 in zip(reads1, reads2) )
        # Each record has the lines of the two reads: names, sequences, and qualities (only in FASTQ)
        for record in zip(*[lines] * lines_per_read):
            name = record[0][0][1:].removesuffix('/1')
            sequences = list(record[1])
            qualities = list(record[3]) if lines_per_read == 4 else ['*', '*']
            fields = name.split(':')
            allele = ':'.join(fields[:3])
            if len(fields) != 6 or allele not in cigars:
                sys.exit(f"Error: The allele and CIGAR of the read '{name}' were not found. The reads and alleles must be from the same simulation, made with version 1.3.0 or higher.")
            yield name, sequences, qualities, get_template_details(fields[3], cigars[allele], *map(len, sequences))

def get_sample_templates(sample : str, reads_dir : str, alleles_dir : str):
    '''
    Find the exact insert size of each read pair of a sample, and the gap between the reads.
    Args:
        Same as in `read_sample_pairs()`
    Yields:
        name :    (str) Name of the read pair, without `/1` or `/2`
        details : (dict) Insert size, gap, and the position and CIGAR of each read, see `get_template_details()`
    '''
    for name, _, _, details in read_sample_pairs(sample, reads_dir, alleles_dir):
        yield name, details
