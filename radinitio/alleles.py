'''
Alleles of each sample at the RAD loci.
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

from .library import LibraryOptions
from .loci import double_digest
from .variants import RADVariant

# Function to create allele from template sequence
def create_allele(ref_locus_sequence, locus_variants, allele_i, sample_i, library_opts=LibraryOptions()):
    # Check classes
    assert isinstance(library_opts, LibraryOptions)
    # Convert reference sequence into list for indexing
    seq_list = list(ref_locus_sequence)
    # Create base CIGAR
    cigar = f'{library_opts.base_len}M'
    # Keep cutsite?
    discard = False
    # Iterate over the variants
    for variant in locus_variants:
        assert isinstance(variant, RADVariant)
        # TODO: set the CIGARs
        # Check the genotype
        genotype = variant.get_genotype(sample_i, allele_i)
        if genotype == 1:
            # Process variant cutsites
            if variant.cut_variant == True:
                discard = True
                # IMMEDIATELY drop allele if cutsite is mutated
                break
            # In instance variant is not within locus
            if variant.pos not in range(0, len(seq_list)):
                continue
            # Process all other variants
            # For substitutions
            if variant.type == 'substitution':
                seq_list[variant.pos] = variant.alt
            # For insertions
            elif variant.type == 'insertion':
                seq_list[variant.pos] = variant.alt
            # For deletions
            elif variant.type == 'deletion':
                for bp in range(len(variant.ref) - 1):
                    # in deletions, you delete the nucleotides AFTER the variant position
                    del_i = variant.pos + bp + 1
                    try:
                        seq_list[del_i] = ''
                    # Stop if the deletion goes beyond the base sequence
                    except IndexError:
                        # print(variant)
                        continue
    allele_seq = ''.join(seq_list)
    # Check forward cutsite
    enzyme = library_opts.renz_1
    if not discard:
        cut_1 = allele_seq[:len(enzyme.remainder)]
        if cut_1 != enzyme.remainder:
            discard = True
    # Check reverse cutsite if ddRAD
    if not discard and library_opts.type == 'ddrad':
        # Find all 'good' dd cutsites
        dd_cuts = double_digest(allele_seq, library_opts.renz_2, library_opts)
        if dd_cuts is None or len(dd_cuts) == 0:
            # Discard if no goood dd cutsites are found
            discard = True
    # Return new sequence string, new CIGAR (TODO), and status of allele
    return allele_seq, cigar, discard

# Function to extract alleles
# TODO: Update logs.
def extract_rad_alleles(loci_dict, rad_variants_dict, popmap_file, out_dir, library_opts=LibraryOptions(), ploidy = 2, log_f=None):
    # Check variables and classes
    assert type(loci_dict) == dict
    assert type(rad_variants_dict) == dict
    assert isinstance(library_opts, LibraryOptions)
    # Check output directory
    out_dir = out_dir.rstrip('/')
    if not os.path.exists(out_dir):
        os.mkdir(out_dir)
    elif not os.path.isdir(out_dir):
        sys.exit('oops')
    # generate a sample list from popmap
    samples = list()
    for sample in open(popmap_file, 'r'):
        samples.append(sample.strip('\n').split('\t')[0])

    # Structure to keep track of dropped alleles
    #   locus_id             allele_1                    allele_2
    # { locus_1 : ( [sample_1, ..., sample_n ], [sample_1, ..., sample_n ] ),
    #  ...
    #   locus_n : ( [sample_1, ..., sample_n ], [sample_1, ..., sample_n ] ) }
    allele_stat_dict = dict()
    # Only do this if log is wanted
    if log_f is not None:
        for chrom in sorted(loci_dict):
            for loc_id in sorted(loci_dict[chrom]):
                alleles = [ [] for _ in range(ploidy) ]
                for i in range(ploidy):
                    samples_allele = [ '0' for _ in range(len(samples)) ]
                    alleles[i] = samples_allele
                allele_stat_dict[loc_id] = alleles

    # Iterate over the samples
    # TODO: split this into smaller function for parallelization
    for sam_i, sample in enumerate(samples):
        # create an output file for the sample
        al_fasta = gzip.open(f'{out_dir}/{sample}.alleles.fa.gz', 'wt')
        # iterate over the loci dictionary
        for chrom in sorted(loci_dict):
            for loc_id in sorted(loci_dict[chrom]):
                # Set sequence and variant info for the current locus
                curr_locus = loci_dict[chrom][loc_id]
                locus_vars = rad_variants_dict.get(curr_locus.id, []) # In case there are loci with no variants
                # Iterate over the number of alleles
                for allele in range(ploidy):
                    # Check if cutsite needs to be discarded
                    discard = False
                    # Generate allele sequence
                    allele_seq, allele_cig, discard = create_allele(curr_locus.seq, locus_vars, allele, sam_i, library_opts)
                    # Remove allele if needed
                    if discard == True:
                        # Store discarded status in dictionary
                        if log_f is not None:
                            allele_stat_dict[loc_id][allele][sam_i] = '1'
                        continue
                    # Save sequences into output file
                    al_fasta.write(f'>{curr_locus.id}:{sample}:a{allele+1:d} cig={allele_cig}\n{allele_seq}\n')

    # Report dropped alleles
    if log_f is not None:
        log_f.write('locus\tallele\t{}\n'.format('\t'.join(samples)))
        for loc_id in sorted(allele_stat_dict):
            for a_i, allele in enumerate(allele_stat_dict[loc_id]):
                log_f.write('{}\ta{}\t{}\n'.format(loc_id, a_i+1, '\t'.join(allele)))
    log_f.close()
    al_fasta.close()

# Function to load the alleles of a single sample
def load_sample_alleles(sample_name, alleles_dir, library_opts=LibraryOptions()):
    # Check variables and classes
    assert isinstance(library_opts, LibraryOptions)
    # Check input directory
    alleles_dir = alleles_dir.rstrip('/')
    if not os.path.isdir(alleles_dir):
        sys.exit('oops')
    # Set library parameters
    #enz = library_opts.renz_1
    # Create allele list
    alleles_list = []
    header = None
    # Open file and read
    alleles_fa = f'{alleles_dir}/{sample_name}.alleles.fa.gz'
    for line in gzip.open(alleles_fa, 'rt'):
        if line.startswith('>'):
            header = line[1:-1]
        else:
            alleles_list.append( (header, line[:-1]) )
    return alleles_list
