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

from .library import LibraryOptions
from .loci import double_digest
from .utils import check_alleles_dir, make_out_dir
from .variants import RADVariant, get_sample_indexes, write_loci_vcf

# Reasons to drop an allele, as in `dropped_alleles.tsv.gz`. It is 0 if the allele is kept.
DROPPED_MAIN_CUTSITE = 1
DROPPED_SECOND_CUTSITE = 2

def create_allele(
        ref_locus_sequence : str,
        locus_variants : list,
        allele_i : int,
        sample_i : int,
        library_opts : LibraryOptions=LibraryOptions()) -> tuple:
    '''
    Make the sequence of an allele, by applying the variants that a sample carries to the sequence
    of the locus. The allele is dropped if it loses the main cutsite or, in ddRAD, if it does not
    have any second cutsites in the insert size range.
    Args:
        ref_locus_sequence : (str) Sequence of the locus, starting from the cutsite
        locus_variants :     (list) RADVariant objects of the locus, from `filter_rad_variants()`
        allele_i :           (int) Copy of the locus, 0 or 1
        sample_i :           (int) Index of the sample in the genotypes
        library_opts :       (LibraryOptions) Library options
    Returns:
        allele_seq : (str) Sequence of the allele. It is incomplete if a variant alters the main cutsite
        cigar :      (str) For now, the same in all the alleles (e.g., 1000M)
        dropped :    (int) 0 if the allele is kept, 1 if it loses the main cutsite, or 2 if it does not
                     have any second cutsites in the insert size range (only in ddRAD). If both, it is 1
    '''
    assert isinstance(library_opts, LibraryOptions)
    # One element per base. Insertions add bases to an element, and deletions make it empty.
    seq_list = list(ref_locus_sequence)
    # TODO: Set the CIGARs
    cigar = f'{library_opts.base_len}M'
    dropped = 0
    for variant in locus_variants:
        assert isinstance(variant, RADVariant)
        genotype = variant.get_genotype(sample_i, allele_i)
        if genotype == 0:
            continue
        # The allele is dropped, so the other variants do not matter
        if variant.cut_variants[genotype-1]:
            dropped = DROPPED_MAIN_CUTSITE
            break
        # Skip variants outside of the sequence
        if not 0 <= variant.pos < len(seq_list):
            continue
        if variant.type in ('substitution', 'insertion'):
            seq_list[variant.pos] = variant.alts[genotype-1]
        elif variant.type == 'deletion':
            # The deleted bases are those after the position of the variant. They can continue after the locus.
            for i in range(variant.pos + 1, min(variant.pos + len(variant.ref), len(seq_list))):
                seq_list[i] = ''
    allele_seq = ''.join(seq_list)
    # FIXME: New cutsites made by the variants of the allele do not shorten it
    if not allele_seq.startswith(library_opts.renz_1.remainder):
        dropped = DROPPED_MAIN_CUTSITE
    # Check the second cutsites. The result is None or empty if there are none.
    if not dropped and library_opts.type == 'ddrad':
        if not double_digest(allele_seq, library_opts.renz_2, library_opts):
            dropped = DROPPED_SECOND_CUTSITE
    return allele_seq, cigar, dropped

def extract_sample_alleles(
        loci_dict : dict,
        rad_variants_dict : dict,
        sample : str,
        sample_i : int,
        out_dir : str,
        library_opts : LibraryOptions=LibraryOptions(),
        ploidy : int=2) -> dict:
    '''
    Make the alleles of all the loci in one sample, and save them to `<sample>.alleles.fa.gz`.
    Args:
        loci_dict :         (dict) Loci from `extract_reference_rad_loci()`: { chromosome : { locus ID : ReferenceRADLocus } }
        rad_variants_dict : (dict) Variants of each locus, from `filter_rad_variants()`
        sample :            (str) Sample ID
        sample_i :          (int) Index of the sample in the genotypes
        out_dir :           (str) Path to the output directory
        library_opts :      (LibraryOptions) Library options
        ploidy :            (int) Number of alleles per locus
    Returns:
        dropped : (dict) Dropped alleles, and the reason: { (locus ID, allele index) : 1 or 2 }. See `create_allele()`
    '''
    dropped = dict()
    with gzip.open(f'{out_dir}/{sample}.alleles.fa.gz', 'wt') as al_fasta:
        for chrom in sorted(loci_dict):
            for loc_id in sorted(loci_dict[chrom]):
                locus = loci_dict[chrom][loc_id]
                variants = rad_variants_dict.get(locus.id, []) # Some loci have no variants
                for allele in range(ploidy):
                    allele_seq, cigar, reason = create_allele(locus.seq, variants, allele, sample_i, library_opts)
                    if reason:
                        dropped[(loc_id, allele)] = reason
                        continue
                    al_fasta.write(f'>{locus.id}:{sample}:a{allele+1:d} cig={cigar}\n{allele_seq}\n')
    return dropped

def extract_rad_alleles(
        loci_dict : dict,
        rad_variants_dict : dict,
        popmap_file : str,
        vcf_file : str,
        out_dir : str,
        library_opts : LibraryOptions=LibraryOptions(),
        ploidy : int=2,
        log_f=None) -> None:
    '''
    Make the alleles of all the samples, with one file per sample, and a VCF with the variants of
    the loci (`rad_loci.vcf.gz`). See `write_loci_vcf()`.
    Args:
        loci_dict :         (dict) Loci from `extract_reference_rad_loci()`: { chromosome : { locus ID : ReferenceRADLocus } }
        rad_variants_dict : (dict) Variants of each locus, from `filter_rad_variants()`
        popmap_file :       (str) Path to the population map, with the samples to extract
        vcf_file :          (str) Path to the merged VCF, used to find the genotypes of each sample by its name
        out_dir :           (str) Path to the output directory. Created if it does not exist
        library_opts :      (LibraryOptions) Library options
        ploidy :            (int) Number of alleles per locus. Only 2 is supported
        log_f :             (file or None) Open file, for the table of dropped alleles: one row per
                            locus and allele, and one column per sample, with 0 for the alleles
                            that are kept, and the reason for the others (1 or 2, see `create_allele()`).
                            It is closed at the end
    Returns:
        None
    '''
    assert type(loci_dict) == dict
    assert type(rad_variants_dict) == dict
    assert isinstance(library_opts, LibraryOptions)
    out_dir = out_dir.rstrip('/')
    make_out_dir(out_dir)
    sample_indexes = get_sample_indexes(popmap_file, vcf_file)
    # TODO: Run samples in parallel
    # TODO: Report the number of alleles, and of dropped alleles, to the log
    dropped = { sample : extract_sample_alleles(loci_dict, rad_variants_dict, sample, sample_i, out_dir, library_opts, ploidy)
                for sample, sample_i in sample_indexes.items() }
    write_loci_vcf(loci_dict, rad_variants_dict, sample_indexes, dropped, f'{out_dir}/rad_loci.vcf.gz')
    if log_f is None:
        return
    with log_f:
        log_f.write('\t'.join(['locus', 'allele', *sample_indexes]) + '\n')
        for loc_id in sorted( loc_id for loci in loci_dict.values() for loc_id in loci ):
            for allele in range(ploidy):
                status = [ str(sample_dropped.get((loc_id, allele), 0)) for sample_dropped in dropped.values() ]
                log_f.write('\t'.join([loc_id, f'a{allele+1}'] + status) + '\n')

def load_sample_alleles(sample_name : str, alleles_dir : str, library_opts : LibraryOptions=LibraryOptions()) -> list:
    '''
    Load the alleles of a sample, from the file made by `extract_rad_alleles()`.
    Args:
        sample_name :  (str) Sample ID
        alleles_dir :  (str) Path to the directory with the alleles
        library_opts : (LibraryOptions) Not used
    Returns:
        alleles_list : (list) One (header, sequence) per allele. The header does not include the `>`
    '''
    assert isinstance(library_opts, LibraryOptions)
    alleles_dir = alleles_dir.rstrip('/')
    check_alleles_dir(alleles_dir)
    alleles_list = []
    header = None
    with gzip.open(f'{alleles_dir}/{sample_name}.alleles.fa.gz', 'rt') as alleles_fa:
        for line in alleles_fa:
            if line.startswith('>'):
                header = line[1:-1]
            else:
                alleles_list.append((header, line[:-1]))
    return alleles_list
