'''
Merge the simulated variants and find those in RAD loci.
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

from .genome import Chromosome, join_ids
from .library import LibraryOptions
from .loci import ReferenceRADLocus
from .mutations import MutationModel
from .population import read_popmap_samples
from .rng import seed_task
from .utils import __version__, date, rev_comp

def rename_vcf_samples(header_line : str) -> str:
    '''
    Rename the samples of a simulated VCF, from `tsk_0` to `msp_0`. The numbers are padded with
    zeroes to the same length. The names must match those in the population map (`write_popmap`).
    Args:
        header_line : (str) Line of the VCF with the names of the columns (#CHROM)
    Returns:
        new_line : (str) Same line, with the new names
    '''
    fields = header_line.strip('\n').split('\t')
    # FIXME: Fails with VCFs from other programs, which have other sample names
    samples = [ field for field in fields if field.startswith(('msp', 'tsk')) ]
    columns = [ field for field in fields if not field.startswith(('msp', 'tsk')) ]
    # The last sample has the largest number
    width = len(samples[-1][4:])
    return '\t'.join(columns + [ f'msp_{i:0{width}d}' for i in range(len(samples)) ]) + '\n'

def merge_vcf(
        genome_dict : dict,
        msp_vcf_dir : str,
        out_dir : str,
        mutation_opts : MutationModel=MutationModel(),
        seed : int=None) -> None:
    '''
    Merge the VCFs of all the chromosomes into `ri_master.vcf.gz`. Removes the variants that:
        - overlap with a previous indel, i.e., inside a deletion or in the base after an indel
        - have three or more alleles
        - are at positions where the genome is not A, C, G, or T
    The simulated variants already have the alleles of the genome. In VCFs from other sources,
    the alleles are replaced if they do not match the genome.
    Args:
        genome_dict :   (dict) Chromosome objects, by their ID
        msp_vcf_dir :   (str) Path to the directory with one VCF per chromosome
        out_dir :       (str) Path to the output directory. Created if it does not exist
        mutation_opts : (MutationModel) Model used to replace alleles
        seed :          (int) Main seed of the run. If None, the random state is not changed
    Returns:
        None
    '''
    assert type(genome_dict) == dict
    assert isinstance(mutation_opts, MutationModel)
    msp_vcf_dir = msp_vcf_dir.rstrip('/')
    out_dir = out_dir.rstrip('/')
    if not os.path.exists(out_dir):
        os.mkdir(out_dir)
    elif not os.path.isdir(out_dir):
        sys.exit('oops')
    # Tally of the variants
    sites_seen = 0
    sites_kept = 0
    n_multiallelic = 0
    n_replaced = 0
    n_overlaps = 0
    n_indels = 0
    with gzip.open(f'{out_dir}/ri_master.vcf.gz', 'wt') as out_f:
        out_f.write(f'##fileformat=VCFv4.2\n##fileDate={date()}\n##source=RADinitio version {__version__} - radinitio.merge_vcf()\n##FILTER=<ID=PASS,Description="All filters passed">\n')
        for chrom in sorted(genome_dict):
            out_f.write(f'##contig=<ID={chrom},length={genome_dict[chrom].len}>\n')
        out_f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        for chr_i, chrom in enumerate(sorted(genome_dict)):
            assert isinstance(genome_dict[chrom], Chromosome)
            seed_task(seed, 'merge_vcf', chrom)
            seq = genome_dict[chrom].seq
            # Last position that overlaps with the previous indel
            overlap_end = -1
            with gzip.open(f'{msp_vcf_dir}/{chrom}.vcf.gz', 'rt') as msp_vcf:
                for line in msp_vcf:
                    if line.startswith('#'):
                        # The samples are the same in all the chromosomes
                        if line.startswith('#CHROM') and chr_i == 0:
                            out_f.write(rename_vcf_samples(line))
                        continue
                    sites_seen += 1
                    fields = line.strip('\n').split('\t')
                    pos = int(fields[1]) - 1 # 0-based
                    # FIXME: Variants after the end of the chromosome are ignored without a warning
                    if pos >= len(seq):
                        break
                    fields[0] = chrom
                    if pos <= overlap_end:
                        n_overlaps += 1
                        continue
                    # TODO: Keep the sites with three or more alleles. The rest of the code only supports two.
                    if ',' in fields[4]:
                        n_multiallelic += 1
                        continue
                    # If the alleles are not from this genome, determine new ones
                    if not (seq.startswith(fields[3], pos) and set(fields[4]) <= set('ACGT')):
                        fields[3], fields[4] = mutation_opts.mutate(pos, seq)
                        n_replaced += 1
                    if len(fields[3]) > 1 or len(fields[4]) > 1:
                        overlap_end = pos + len(fields[3])
                        n_indels += 1
                    # FIXME: These are not in the log
                    if fields[3] == 'N':
                        continue
                    sites_kept += 1
                    out_f.write('\t'.join(fields)+'\n')
    # Report to logs
    print(f'    Read {sites_seen:,} total variants across {len(genome_dict):,} simulated VCFs.', flush=True)
    print(f'    Kept {sites_kept:,} total variants in the merged VCF, including {n_indels:,} indels.', flush=True)
    if n_overlaps > 0:
        print(f'    Removed {n_overlaps:,} variants that overlapped with indels.', flush=True)
    if n_multiallelic > 0:
        print(f'    Removed {n_multiallelic:,} variants with three or more alleles.', flush=True)
    if n_replaced > 0:
        print(f'    Replaced the alleles of {n_replaced:,} variants that did not match the genome.', flush=True)

def create_rad_pos_set_dict(loci_dict : dict) -> dict:
    '''
    Find which loci are at each position of the genome. Includes the whole cutsite of each locus,
    which is longer than the part in its sequence, to find all the variants that alter it.
    Args:
        loci_dict : (dict) Loci from `extract_reference_rad_loci()`: { chromosome : { locus ID : ReferenceRADLocus } }
    Returns:
        pos_set_dict : (dict) { chromosome : { position : (locus ID, ...) } }. The positions are
                       0-based, and those without loci are not included
    '''
    pos_set_dict = dict()
    for chrom in sorted(loci_dict):
        chrom_positions = dict()
        for locus_id in sorted(loci_dict[chrom]):
            locus = loci_dict[chrom][locus_id]
            assert isinstance(locus, ReferenceRADLocus)
            # The cutsite is at the start of positive loci, but at the end of negative loci
            start = min(locus.sta, locus.cut)
            end = max(locus.end + 1, locus.cut + locus.cut_len)
            # Most positions have a single locus, so they share the same tuple to save memory
            this_locus = (locus_id,)
            for bp in range(start, end):
                chrom_positions[bp] = chrom_positions[bp] + this_locus if bp in chrom_positions else this_locus
        pos_set_dict[chrom] = chrom_positions
    return pos_set_dict

class RADVariant:
    '''
    Variant in a RAD locus, in the orientation of the locus.
    Attributes:
        loc :         (str) Locus ID
        pos :         (int) Position in the sequence of the locus (0-based). It can be outside of
                      the sequence, e.g., in the part of the cutsite that is not in the locus
        ref :         (str) Reference allele
        alt :         (str) Alternative allele
        geno :        (str) Genotypes, with two characters per sample: 0110 is 0|1 and 1|0
        type :        (str) `substitution`, `deletion`, or `insertion`
        cut_variant : (bool) True if the variant alters the main cutsite
    '''
    def __init__(self, locus_id, position_bp, ref_allele, alt_allele, genotypes, cut_var=False):
        self.loc = locus_id
        self.pos = position_bp
        self.ref = ref_allele
        self.alt = alt_allele
        self.geno = genotypes
        self.type = None
        if len(self.ref) == len(self.alt):
            self.type = 'substitution'
        elif len(self.ref) > 1:
            self.type = 'deletion'
        elif len(self.alt) > 1:
            self.type = 'insertion'
        self.cut_variant = cut_var
    def get_genotype(self, sample_i : int, allele_n : int) -> int:
        '''
        Allele of one of the two copies of a sample.
        Args:
            sample_i : (int) Index of the sample
            allele_n : (int) Copy, 0 or 1
        Returns:
            genotype : (int) 0 for the reference allele, or 1 for the alternative
        '''
        assert allele_n in [0, 1]
        genotype = int(self.geno[ (sample_i * 2) + allele_n ])
        assert genotype in [0, 1]
        return genotype
    def __str__(self):
        return f'{self.loc}\t{self.pos}\t{self.ref}\t{self.alt}\t{self.geno}\t{self.cut_variant}'

def variant_vcf_to_rad(
        rad_locus : ReferenceRADLocus,
        vcf_pos : int,
        vcf_ref : str,
        vcf_alt : str,
        vcf_genotype_str : str,
        library_opts : LibraryOptions=LibraryOptions()) -> RADVariant:
    '''
    Convert a variant from the chromosome to the coordinates and strand of a locus, and find if
    it alters the main cutsite.
    Args:
        rad_locus :        (ReferenceRADLocus) Locus with the variant
        vcf_pos :          (int) Position in the chromosome. 0-based, unlike in the VCF
        vcf_ref :          (str) Reference allele
        vcf_alt :          (str) Alternative allele
        vcf_genotype_str : (str) Genotypes, with two characters per sample
        library_opts :     (LibraryOptions) Library options
    Returns:
        variant : (RADVariant) Variant in the locus
    '''
    assert isinstance(rad_locus, ReferenceRADLocus)
    assert type(vcf_pos) == int
    if rad_locus.dir == 'positive':
        column = vcf_pos - rad_locus.sta
        ref_al = vcf_ref
        alt_al = vcf_alt
    elif len(vcf_ref) == len(vcf_alt):
        # FIXME: Wrong position if the alleles have several bases, since this is the first of them in the chromosome
        column = rad_locus.end - vcf_pos
        ref_al = rev_comp(vcf_ref)
        alt_al = rev_comp(vcf_alt)
    else:
        # Indels start with the base before the change. In the opposite strand,
        # this is the base that follows the change in the reference.
        column = rad_locus.end - (vcf_pos + len(vcf_ref))
        # Indels with this base outside the locus only matter if they alter the cutsite
        anchor = rad_locus.seq[column] if 0 <= column < len(rad_locus.seq) else 'N'
        ref_al = anchor + rev_comp(vcf_ref[1:])
        alt_al = anchor + rev_comp(vcf_alt[1:])
    # Find the variants that alter the main cutsite
    # FIXME: Some indels leave the same sequence in the cutsite, e.g., GAATTC[C>-]C, or a G inserted after the first G
    cut_sta = rad_locus.cut
    cut_end = cut_sta + len(library_opts.renz_1.cutsite)
    if len(vcf_ref) > len(vcf_alt):
        # Deletions, if any of the deleted bases are in the cutsite
        cut_var = vcf_pos + 1 < cut_end and vcf_pos + len(vcf_ref) > cut_sta
    elif len(vcf_ref) < len(vcf_alt):
        # Insertions, if they are between two bases of the cutsite
        cut_var = cut_sta <= vcf_pos < cut_end - 1
    else:
        # Substitutions
        cut_var = cut_sta <= vcf_pos < cut_end
    return RADVariant(rad_locus.id, column, ref_al, alt_al, vcf_genotype_str, cut_var=cut_var)

def get_sample_indexes(popmap_file : str, vcf_file : str) -> dict:
    '''
    Find the genotypes of the samples of a population map, using the sample names in the header
    of the VCF. Exits if any of them are not in the VCF.
    Args:
        popmap_file : (str) Path to the population map. It can have only some of the samples of the
                      VCF, in any order
        vcf_file :    (str) Path to the merged VCF (`ri_master.vcf.gz`)
    Returns:
        sample_indexes : (dict) { sample ID : index in the genotypes }, in the order of the population map
    '''
    vcf_samples = []
    with gzip.open(vcf_file, 'rt') as vcf:
        for line in vcf:
            if line.startswith('#CHROM'):
                vcf_samples = line.strip('\n').split('\t')[9:]
                break
            if not line.startswith('#'):
                break
    if len(vcf_samples) == 0:
        sys.exit(f'Error in the variants file ({vcf_file}): its header does not have any samples.')
    indexes = { sample : i for i, sample in enumerate(vcf_samples) }
    samples = read_popmap_samples(popmap_file)
    missing = [ sample for sample in samples if sample not in indexes ]
    if len(missing) > 0:
        sys.exit(f'Error in the population map ({popmap_file}): {len(missing)} of its {len(samples)} samples are not in the variants file ({vcf_file}): {join_ids(missing)}\n'
                 f'    Samples can be removed or reordered, but not renamed. The variants file has: {join_ids(vcf_samples)}')
    return { sample : indexes[sample] for sample in samples }

def filter_rad_variants(
        loci_dict : dict,
        pos_set_dict : dict,
        m_vcf_dir : str,
        library_opts : LibraryOptions=LibraryOptions()) -> dict:
    '''
    Find the variants in each locus, from the merged VCF (`ri_master.vcf.gz`). A variant can be in
    several loci, e.g., those that share a cutsite.
    Args:
        loci_dict :    (dict) Loci from `extract_reference_rad_loci()`: { chromosome : { locus ID : ReferenceRADLocus } }
        pos_set_dict : (dict) Loci at each position, from `create_rad_pos_set_dict()`
        m_vcf_dir :    (str) Path to the directory with the merged VCF
        library_opts : (LibraryOptions) Library options
    Returns:
        rad_variants_dict : (dict) { locus ID : [ RADVariant, ... ] }, in the order of the VCF.
                            Loci without variants are not included
    '''
    assert type(loci_dict) == dict
    assert type(pos_set_dict) == dict
    assert isinstance(library_opts, LibraryOptions)
    rad_variants_dict = dict()
    # TODO: Report the number of variants in the loci, and in their cutsites, to the log
    # TODO: Write a VCF of the RAD loci, including the dropped alleles
    # TODO: Run chromosomes in parallel?
    with gzip.open(f'{m_vcf_dir}/ri_master.vcf.gz', 'rt') as vcf:
        for line in vcf:
            if line.startswith('#'):
                continue
            fields = line.strip('\n').split('\t')
            chrom = fields[0]
            pos = int(fields[1]) - 1 # 0-based
            ref, alt = fields[3:5]
            if chrom not in pos_set_dict:
                continue
            # Find all the loci with any of the positions of the variant. Deletions have several.
            loci = set()
            for bp in range(pos, pos + len(ref)):
                loci.update(pos_set_dict[chrom].get(bp, ()))
            if len(loci) == 0:
                continue
            # FIXME: The REF is not compared with the genome, and only phased or unphased diploid genotypes are supported
            genotypes = ''.join( genotype[0] + genotype[2] for genotype in fields[9:] )
            for locus_id in sorted(loci):
                locus = loci_dict[chrom][locus_id]
                variant = variant_vcf_to_rad(locus, pos, ref, alt, genotypes, library_opts)
                rad_variants_dict.setdefault(locus.id, []).append(variant)
    return rad_variants_dict
