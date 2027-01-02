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
import re
import sys

import numpy as np
import tszip

from .genome import Chromosome, join_ids
from .library import LibraryOptions
from .loci import ReferenceRADLocus
from .mutations import MutationModel
from .population import read_popmap_samples
from .rng import seed_task
from .utils import GZIP_LEVEL, __version__, date, make_out_dir, rev_comp

def read_trees(path : str):
    '''
    Read the variants of a tree sequence file, made by `sim_one_chromosome()`, as in a VCF.
    Args:
        path : (str) Path to the file
    Yields:
        First, the names of the samples: (list). Then, for each variant, the columns of the VCF:
        (list) with the first nine, and the genotypes of all the samples in a single string
    '''
    # It also reads files that are not compressed
    tree_seq = tszip.load(path)
    names, nodes = [], []
    for individual in tree_seq.individuals():
        # The names are missing in files from other programs
        names.append((individual.metadata or {}).get('name') if isinstance(individual.metadata, dict) else None)
        if len(individual.nodes) != 2:
            sys.exit(f'Error in the simulated variants ({path}): the individuals must be diploid.')
        nodes.extend(individual.nodes)
    if len(names) == 0 or None in names:
        sys.exit(f'Error in the simulated variants ({path}): the individuals do not have a name in their metadata.')
    yield names
    # Text of the genotypes of a variant, e.g., 0|1<tab>0|0
    text = np.full(2 * len(nodes), ord('|'), dtype=np.uint8)
    text[3::4] = ord('\t')
    for variant in tree_seq.variants(samples=nodes):
        text[::2] = variant.genotypes + ord('0')
        ref, *alts = variant.alleles
        # The positions of the trees are 0-based
        yield ['', str(int(variant.site.position) + 1), str(variant.site.id), ref, ','.join(alts) or '.', '.', 'PASS', '.', 'GT', text[:-1].tobytes().decode()]

def read_vcf(path : str):
    '''
    Read the variants of a VCF.
    Args:
        path : (str) Path to the file (gzipped)
    Yields:
        Same as in `read_trees()`
    '''
    with gzip.open(path, 'rt') as vcf:
        for line in vcf:
            if line.startswith('#CHROM'):
                yield line.rstrip('\n').split('\t')[9:]
            elif not line.startswith('#'):
                # The genotypes are not split, since there can be many samples
                yield line.rstrip('\n').split('\t', 9)

def read_simulated_variants(variants_dir : str, chrom : str):
    '''
    Read the variants of a chromosome, from either a tree sequence (`.trees.tsz` or
    `.trees`) or a VCF (`.vcf.gz`). Exits if there is not exactly one file.
    Args:
        variants_dir : (str) Path to the directory with one file per chromosome
        chrom :        (str) Chromosome ID, which is the name of the file
    Returns:
        records : (iterator) Names of the samples, and then the variants. See `read_trees()`
    '''
    readers = {'trees.tsz' : read_trees, 'trees' : read_trees, 'vcf.gz' : read_vcf}
    found = [ suffix for suffix in readers if os.path.exists(f'{variants_dir}/{chrom}.{suffix}') ]
    if len(found) == 0:
        sys.exit(f"Error: The simulated variants of '{chrom}' are not in {variants_dir}. There must be a {chrom}.trees.tsz or {chrom}.vcf.gz file.")
    if len(found) > 1:
        sys.exit(f"Error: There are several files with the simulated variants of '{chrom}' in {variants_dir}: {', '.join(f'{chrom}.{suffix}' for suffix in found)}. Keep only one.")
    return readers[found[0]](f'{variants_dir}/{chrom}.{found[0]}')

def remove_unused_alleles(alts : list, genotypes : str) -> tuple:
    '''
    Remove the alternative alleles that no sample has, and number the others again. They come from
    sites with several mutations: after A > C > G, the samples can have only A and G.
    Args:
        alts :      (list) Alternative alleles
        genotypes : (str) Genotypes of all the samples in the VCF, e.g., 0|2<tab>0|0
    Returns:
        alts :      (list) Alternative alleles of the samples
        genotypes : (str) Genotypes with the new numbers, e.g., 0|1<tab>0|0
    '''
    samples = genotypes.split('\t')
    used = { sample[i] for sample in samples for i in (0, 2) }
    kept = [ n for n in range(1, len(alts) + 1) if str(n) in used ]
    if len(kept) == len(alts):
        return alts, genotypes
    numbers = { str(n) : str(i) for i, n in enumerate(kept, start=1) }
    samples = [ numbers.get(sample[0], sample[0]) + sample[1] + numbers.get(sample[2], sample[2]) + sample[3:] for sample in samples ]
    return [ alts[n-1] for n in kept ], '\t'.join(samples)

def merge_vcf(
        genome_dict : dict,
        msp_vcf_dir : str,
        out_dir : str,
        mutation_opts : MutationModel=MutationModel(),
        seed : int=None) -> None:
    '''
    Merge the simulated variants of all the chromosomes into `ri_master.vcf.gz`. They can be tree
    sequences or VCFs, with the same results. Removes the variants that:
        - overlap with a previous indel, i.e., inside a deletion or in the base after an indel
        - have three or more alleles, if they include indels or do not match the genome. This does
          not happen in the simulated variants, only in VCFs from other sources
        - are at positions where the genome is not A, C, G, or T
    Alternative alleles that no sample has are also removed.
    The simulated variants already have the alleles of the genome. In VCFs from other sources,
    the alleles are replaced if they do not match the genome.
    Args:
        genome_dict :   (dict) Chromosome objects, by their ID
        msp_vcf_dir :   (str) Path to the directory with one file per chromosome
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
    make_out_dir(out_dir)
    # Tally of the variants
    sites_seen = 0
    sites_kept = 0
    n_multiallelic = 0
    n_unsupported = 0
    n_replaced = 0
    n_overlaps = 0
    n_indels = 0
    with gzip.open(f'{out_dir}/ri_master.vcf.gz', 'wt', compresslevel=GZIP_LEVEL) as out_f:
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
            records = read_simulated_variants(msp_vcf_dir, chrom)
            samples = next(records)
            # The samples are the same in all the chromosomes
            if chr_i == 0:
                out_f.write('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT', *samples]) + '\n')
            for fields in records:
                sites_seen += 1
                pos = int(fields[1]) - 1 # 0-based
                # FIXME: Variants after the end of the chromosome are ignored without a warning
                if pos >= len(seq):
                    break
                fields[0] = chrom
                if pos <= overlap_end:
                    n_overlaps += 1
                    continue
                alts = fields[4].split(',')
                if len(alts) > 1:
                    alts, fields[9] = remove_unused_alleles(alts, fields[9])
                    fields[4] = ','.join(alts) or '.'
                matches = seq.startswith(fields[3], pos) and all( set(alt) <= set('ACGT') for alt in alts )
                if len(alts) > 1:
                    if not matches or any( len(allele) != 1 for allele in (fields[3], *alts) ):
                        n_unsupported += 1
                        continue
                    n_multiallelic += 1
                # If the alleles are not from this genome, determine new ones
                elif not matches:
                    fields[3], fields[4] = mutation_opts.mutate(pos, seq)
                    n_replaced += 1
                if len(alts) == 1 and (len(fields[3]) > 1 or len(fields[4]) > 1):
                    overlap_end = pos + len(fields[3])
                    n_indels += 1
                # FIXME: These are not in the log
                if fields[3] == 'N':
                    continue
                sites_kept += 1
                out_f.write('\t'.join(fields)+'\n')
    # Report to logs
    print(f'    Read {sites_seen:,} total variants across {len(genome_dict):,} chromosomes.', flush=True)
    print(f'    Kept {sites_kept:,} total variants in the merged VCF, including {n_indels:,} indels.', flush=True)
    if n_multiallelic > 0:
        print(f'    {n_multiallelic:,} of the kept variants have three or more alleles.', flush=True)
    if n_overlaps > 0:
        print(f'    Removed {n_overlaps:,} variants that overlapped with indels.', flush=True)
    if n_unsupported > 0:
        print(f'    Removed {n_unsupported:,} variants with three or more alleles that had indels, or did not match the genome.', flush=True)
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
        loc :          (str) Locus ID
        pos :          (int) Position in the sequence of the locus (0-based). It can be outside of
                       the sequence, e.g., in the part of the cutsite that is not in the locus
        ref :          (str) Reference allele
        alts :         (list) Alternative alleles. There can be several only in substitutions
        geno :         (str) Genotypes, with two characters per sample: 0120 is 0|1 and 2|0. 0 is the
                       reference allele, 1 is the first alternative allele, 2 is the second, etc.
        type :         (str) `substitution`, `deletion`, or `insertion`
        cut_variants : (list) For each alternative allele, True if it alters the main cutsite
        chrom_pos :    (int or None) Position in the chromosome (0-based), as in the merged VCF
        chrom_alleles : (list or None) Reference and alternative alleles, as in the merged VCF
    '''
    def __init__(self, locus_id : str, position_bp : int, ref_allele : str, alt_alleles : list, genotypes : str, cut_variants : list=None):
        assert type(alt_alleles) == list and len(alt_alleles) > 0
        assert len(alt_alleles) == 1 or { len(alt) for alt in alt_alleles } == {len(ref_allele)}, 'several alternative alleles are only supported in substitutions'
        self.loc = locus_id
        self.pos = position_bp
        self.ref = ref_allele
        self.alts = alt_alleles
        self.geno = genotypes
        self.type = None
        if len(self.ref) == len(self.alts[0]):
            self.type = 'substitution'
        elif len(self.ref) > 1:
            self.type = 'deletion'
        elif len(self.alts[0]) > 1:
            self.type = 'insertion'
        self.cut_variants = [False] * len(alt_alleles) if cut_variants is None else cut_variants
        assert len(self.cut_variants) == len(self.alts)
        # Set by `filter_rad_variants()`
        self.chrom_pos = None
        self.chrom_alleles = None
    def get_genotype(self, sample_i : int, allele_n : int) -> int:
        '''
        Allele of one of the two copies of a sample.
        Args:
            sample_i : (int) Index of the sample
            allele_n : (int) Copy, 0 or 1
        Returns:
            genotype : (int) 0 for the reference allele, 1 for the first alternative, etc.
        '''
        assert allele_n in [0, 1]
        genotype = int(self.geno[ (sample_i * 2) + allele_n ])
        assert genotype <= len(self.alts)
        return genotype
    def __str__(self):
        fields = (self.loc, self.pos, self.ref, ','.join(self.alts), self.geno, ','.join(map(str, self.cut_variants)))
        return '\t'.join(map(str, fields))

def is_in_cutsite(vcf_pos : int, vcf_ref : str, vcf_alt : str, cut_start : int, cut_end : int) -> bool:
    '''
    Find if a variant changes any of the bases of a cutsite, or adds bases between them.
    Args:
        vcf_pos :   (int) Position in the chromosome. 0-based, unlike in the VCF
        vcf_ref :   (str) Reference allele
        vcf_alt :   (str) Alternative allele
        cut_start : (int) First position of the cutsite
        cut_end :   (int) Position after the last one of the cutsite
    Returns:
        in_cutsite : (bool) True if the variant is in the cutsite
    '''
    if len(vcf_ref) > len(vcf_alt):
        # Deletions, if any of the deleted bases are in the cutsite
        return vcf_pos + 1 < cut_end and vcf_pos + len(vcf_ref) > cut_start
    if len(vcf_ref) < len(vcf_alt):
        # Insertions, if they are between two bases of the cutsite
        return cut_start <= vcf_pos < cut_end - 1
    # Substitutions
    return cut_start <= vcf_pos < cut_end

def move_indel_from_cutsite(
        rad_locus : ReferenceRADLocus,
        vcf_pos : int,
        vcf_ref : str,
        vcf_alt : str,
        chrom_seq : str,
        cutsite_len : int) -> tuple:
    '''
    Some indels in the cutsite leave its sequence intact, e.g., deleting the first of the two `C`
    in GAATTCC. They are the same as an indel next to the cutsite, such as deleting the second `C`.
    Move these indels, so that they are not counted as variants of the cutsite. The sequence of the
    chromosome with the variant does not change.
    Args:
        rad_locus :   (ReferenceRADLocus) Locus with the variant
        vcf_pos :     (int) Position in the chromosome. 0-based, unlike in the VCF
        vcf_ref :     (str) Reference allele
        vcf_alt :     (str) Alternative allele
        chrom_seq :   (str) Sequence of the chromosome
        cutsite_len : (int) Length of the cutsite
    Returns:
        vcf_pos, vcf_ref, vcf_alt : Equivalent indel outside of the cutsite, or the same variant if it
                                    is not in the cutsite, or if it alters it
    '''
    variant = (vcf_pos, vcf_ref, vcf_alt)
    cut_sta = rad_locus.cut
    cut_end = cut_sta + cutsite_len
    # Only for indels with a single base before the change
    if len(vcf_ref) == len(vcf_alt) or min(len(vcf_ref), len(vcf_alt)) != 1 or vcf_ref[0] != vcf_alt[0]:
        return variant
    if not is_in_cutsite(*variant, cut_sta, cut_end) or not chrom_seq.startswith(vcf_ref, vcf_pos):
        return variant
    change = len(vcf_alt) - len(vcf_ref)
    size = abs(change)
    # Sequence around the cutsite with the variant. Includes all the bases needed below.
    offset = max(0, min(vcf_pos, cut_sta) - size - 1)
    region_end = max(vcf_pos + len(vcf_ref), cut_end) + size
    mutated = chrom_seq[offset:vcf_pos] + vcf_alt + chrom_seq[vcf_pos + len(vcf_ref):region_end]
    cutsite = chrom_seq[cut_sta:cut_end]
    def indel_at(position):
        '''Indel with the same length, with its first changed base at this position.'''
        before = chrom_seq[position-1]
        if change < 0:
            return position - 1, chrom_seq[position-1:position+size], before
        return position - 1, before, before + mutated[position-offset:position-offset+size]
    # If the bases after the cutsite are the same, the indel can be before it
    position = cut_sta - size if change < 0 else cut_sta
    before = None
    if vcf_pos + len(vcf_ref) <= cut_end and position > 0 and mutated.startswith(cutsite, cut_sta + change - offset):
        before = indel_at(position)
    # If the bases before the cutsite are the same, the indel can be after it
    after = None
    if vcf_pos + 1 >= cut_sta and mutated.startswith(cutsite, cut_sta - offset):
        after = indel_at(cut_end)
    # If both are possible there are two cutsites. Each locus starts from the closest one, and does not change.
    if rad_locus.dir == 'positive':
        return before or after or variant
    return after or before or variant

def variant_vcf_to_rad(
        rad_locus : ReferenceRADLocus,
        vcf_pos : int,
        vcf_ref : str,
        vcf_alts : list,
        vcf_genotype_str : str,
        library_opts : LibraryOptions=LibraryOptions()) -> RADVariant:
    '''
    Convert a variant from the chromosome to the coordinates and strand of a locus, and find if
    it alters the main cutsite. Indels that leave the cutsite intact must be moved before, with
    `move_indel_from_cutsite()`.
    Args:
        rad_locus :        (ReferenceRADLocus) Locus with the variant
        vcf_pos :          (int) Position in the chromosome. 0-based, unlike in the VCF
        vcf_ref :          (str) Reference allele
        vcf_alts :         (list) Alternative alleles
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
        alt_als = list(vcf_alts)
    elif len(vcf_ref) == len(vcf_alts[0]):
        # FIXME: Wrong position if the alleles have several bases, since this is the first of them in the chromosome
        column = rad_locus.end - vcf_pos
        ref_al = rev_comp(vcf_ref)
        alt_als = [ rev_comp(alt) for alt in vcf_alts ]
    else:
        # Indels start with the base before the change. In the opposite strand,
        # this is the base that follows the change in the reference.
        column = rad_locus.end - (vcf_pos + len(vcf_ref))
        # Indels with this base outside the locus only matter if they alter the cutsite
        anchor = rad_locus.seq[column] if 0 <= column < len(rad_locus.seq) else 'N'
        ref_al = anchor + rev_comp(vcf_ref[1:])
        alt_als = [ anchor + rev_comp(alt[1:]) for alt in vcf_alts ]
    # Find the alleles that alter the main cutsite
    cut_end = rad_locus.cut + len(library_opts.renz_1.cutsite)
    cut_variants = [ is_in_cutsite(vcf_pos, vcf_ref, alt, rad_locus.cut, cut_end) for alt in vcf_alts ]
    return RADVariant(rad_locus.id, column, ref_al, alt_als, vcf_genotype_str, cut_variants)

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

def check_variants_genome(vcf_file : str, genome_dict : dict) -> None:
    '''
    Exit if the variants were simulated with a different genome, or without some of its chromosomes,
    by comparing the IDs and lengths in the header of the VCF. It can have other chromosomes. Files
    from other programs are not checked here, but `filter_rad_variants()` also compares the bases.
    Args:
        vcf_file :    (str) Path to the merged VCF (`ri_master.vcf.gz`)
        genome_dict : (dict) Chromosome objects, by their ID
    Returns:
        None
    '''
    lengths, from_radinitio = {}, False
    with gzip.open(vcf_file, 'rt') as vcf:
        for line in vcf:
            if not line.startswith('##'):
                break
            from_radinitio |= line.startswith('##source=RADinitio')
            contig = re.match(r'##contig=<ID=(.*),length=(\d+)>$', line)
            if contig:
                lengths[contig[1]] = int(contig[2])
    if not from_radinitio or len(lengths) == 0:
        return
    different = [ f'{chrom} ({lengths[chrom]:,} bp in the variants, and {genome_dict[chrom].len:,} bp in the genome)'
                  for chrom in sorted(genome_dict) if chrom in lengths and lengths[chrom] != genome_dict[chrom].len ]
    if len(different) > 0:
        sys.exit(f'Error: The variants ({vcf_file}) are from a different genome. The length of these sequences is not the same: {join_ids(different)}')
    missing = [ chrom for chrom in sorted(genome_dict) if chrom not in lengths ]
    if len(missing) > 0:
        sys.exit(f'Error: {len(missing):,} of the {len(genome_dict):,} selected sequences do not have simulated variants ({vcf_file}): {join_ids(missing)}\n'
                 f'    The variants file has: {join_ids(list(lengths))}\n'
                  '    Use the same genome as in the simulation, and select its sequences with --chromosomes or --min-seq-len.')

def filter_rad_variants(
        loci_dict : dict,
        pos_set_dict : dict,
        m_vcf_dir : str,
        genome_dict : dict,
        library_opts : LibraryOptions=LibraryOptions()) -> dict:
    '''
    Find the variants in each locus, from the merged VCF (`ri_master.vcf.gz`), and print their
    number to the log. A variant can be in several loci, e.g., those that share a cutsite.
    Args:
        loci_dict :    (dict) Loci from `extract_reference_rad_loci()`: { chromosome : { locus ID : ReferenceRADLocus } }
        pos_set_dict : (dict) Loci at each position, from `create_rad_pos_set_dict()`
        m_vcf_dir :    (str) Path to the directory with the merged VCF
        genome_dict :  (dict) Chromosome objects, by their ID
        library_opts : (LibraryOptions) Library options
    Returns:
        rad_variants_dict : (dict) { locus ID : [ RADVariant, ... ] }, in the order of the VCF.
                            Loci without variants are not included
    '''
    assert type(loci_dict) == dict
    assert type(pos_set_dict) == dict
    assert type(genome_dict) == dict
    assert isinstance(library_opts, LibraryOptions)
    rad_variants_dict = dict()
    # TODO: Run chromosomes in parallel?
    # Each variant is counted once, even if it is in several loci
    n_variants, n_in_loci, n_in_cutsites = 0, 0, 0
    with gzip.open(f'{m_vcf_dir}/ri_master.vcf.gz', 'rt') as vcf:
        for line in vcf:
            if line.startswith('#'):
                continue
            fields = line.strip('\n').split('\t')
            chrom = fields[0]
            pos = int(fields[1]) - 1 # 0-based
            ref, alts = fields[3], fields[4].split(',')
            if chrom not in pos_set_dict:
                continue
            n_variants += 1
            # Find all the loci with any of the positions of the variant. Deletions have several.
            loci = set()
            for bp in range(pos, pos + len(ref)):
                loci.update(pos_set_dict[chrom].get(bp, ()))
            if len(loci) == 0:
                continue
            if not genome_dict[chrom].seq.startswith(ref, pos):
                sys.exit(f'Error: The variants ({m_vcf_dir}/ri_master.vcf.gz) are from a different genome. In position {pos + 1:,} of {chrom}, their '
                         f'reference allele is {ref}, but the genome has {genome_dict[chrom].seq[pos:pos+len(ref)] or "no bases"}.')
            # FIXME: Only phased or unphased diploid genotypes are supported
            genotypes = ''.join( genotype[0] + genotype[2] for genotype in fields[9:] )
            in_cutsite = False
            for locus_id in sorted(loci):
                locus = loci_dict[chrom][locus_id]
                locus_pos, locus_ref, locus_alts = pos, ref, alts
                # Variants with several alternative alleles are always substitutions
                if len(alts) == 1:
                    locus_pos, locus_ref, alt = move_indel_from_cutsite(locus, pos, ref, alts[0], genome_dict[chrom].seq, len(library_opts.renz_1.cutsite))
                    locus_alts = [alt]
                variant = variant_vcf_to_rad(locus, locus_pos, locus_ref, locus_alts, genotypes, library_opts)
                variant.chrom_pos = pos
                variant.chrom_alleles = [ref, *alts]
                rad_variants_dict.setdefault(locus.id, []).append(variant)
                in_cutsite |= any(variant.cut_variants)
            n_in_loci += 1
            n_in_cutsites += in_cutsite
    n_loci = sum( len(loci) for loci in loci_dict.values() )
    mean = sum( len(variants) for variants in rad_variants_dict.values() ) / max(n_loci, 1)
    n_invariant = n_loci - len(rad_variants_dict)
    print(f'''    Found {n_in_loci:,} of the {n_variants:,} variants in the {n_loci:,} retained loci (mean of {mean:,.1f} per locus).
        In the main cutsite, where they drop alleles: {n_in_cutsites:,}
    Loci without variants: {n_invariant:,} ({n_invariant / max(n_loci, 1):.2%})''', flush=True)
    return rad_variants_dict

def write_loci_vcf(
        loci_dict : dict,
        rad_variants_dict : dict,
        sample_indexes : dict,
        dropped : dict,
        vcf_path : str) -> None:
    '''
    Write a VCF with the variants of the RAD loci. The chromosomes are the loci, so its reference is
    `reference_rad_loci.fa.gz`: the positions and alleles are in the orientation of each locus.
    Dropped alleles do not have reads, so their genotypes are missing (`.`). The INFO column has:
        ref_pos :     position in the genome, as in the merged VCF (`chromosome:position`)
        ref_alleles : reference and alternative alleles in the genome, as in the merged VCF
        cutsite :     only in the variants that alter the main cutsite. All the alleles with them
                      are dropped
    Part of the cutsite can be outside of the sequence of the locus, e.g., the G in G/AATTC. The
    variants in this part are not included, but the alleles that they drop are still missing in the
    other variants of the locus. Variants that none of the samples have are not included either.
    Args:
        loci_dict :         (dict) Loci from `extract_reference_rad_loci()`: { chromosome : { locus ID : ReferenceRADLocus } }
        rad_variants_dict : (dict) Variants of each locus, from `filter_rad_variants()`
        sample_indexes :    (dict) { sample ID : index in the genotypes }, from `get_sample_indexes()`
        dropped :           (dict) Dropped alleles of each sample: { sample ID : { (locus ID, allele index) : reason } }
        vcf_path :          (str) Path to the output file (gzipped)
    Returns:
        None
    '''
    loci = { locus_id : locus for chrom in loci_dict.values() for locus_id, locus in chrom.items() }
    # Find the columns with dropped alleles in each locus
    dropped_copies = dict()
    for sample_n, sample in enumerate(sample_indexes):
        for locus_id, allele in dropped[sample]:
            dropped_copies.setdefault(locus_id, []).append(2 * sample_n + allele)
    # Copies of the selected samples in the genotypes of the variants
    copies = np.array([ 2 * i + allele for i in sample_indexes.values() for allele in (0, 1) ])
    # Text of the genotypes, e.g., 0|1<tab>0|0
    text = np.full(2 * len(copies), ord('|'), dtype=np.uint8)
    text[3::4] = ord('\t')
    # Characters that are not allowed in the INFO column
    encode = str.maketrans({ char : f'%{ord(char):02X}' for char in '%;=, ' })
    with gzip.open(vcf_path, 'wt', compresslevel=GZIP_LEVEL) as vcf:
        vcf.write(f'''##fileformat=VCFv4.3
##fileDate={date()}
##source=RADinitio version {__version__} - radinitio.write_loci_vcf()
##reference=reference_rad_loci.fa.gz
##FILTER=<ID=PASS,Description="All filters passed">
##INFO=<ID=ref_pos,Number=1,Type=String,Description="Position of the variant in the reference genome, as in ri_master.vcf.gz">
##INFO=<ID=ref_alleles,Number=.,Type=String,Description="Reference and alternative alleles in the reference genome, as in ri_master.vcf.gz">
##INFO=<ID=cutsite,Number=0,Type=Flag,Description="The variant alters the main cutsite, so the alleles with it are dropped">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype. Dropped alleles are missing">
''')
        for locus_id in sorted(loci):
            vcf.write(f'##contig=<ID={locus_id},length={len(loci[locus_id].seq)}>\n')
        vcf.write('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT', *sample_indexes]) + '\n')
        for locus_id in sorted(loci):
            locus = loci[locus_id]
            records = []
            for variant in rad_variants_dict.get(locus_id, []):
                genotypes = np.frombuffer(variant.geno.encode(), dtype=np.uint8)[copies]
                if np.all(genotypes == ord('0')):
                    continue
                pos, ref, alts = variant.pos, variant.ref, ','.join(variant.alts)
                if not 0 <= pos < len(locus.seq):
                    continue
                # Deletions can continue after the end of the locus
                ref = ref[:len(locus.seq) - pos]
                if ref == alts:
                    continue
                info = f'ref_pos={locus.chrom.translate(encode)}:{variant.chrom_pos + 1};ref_alleles={",".join(variant.chrom_alleles)}'
                if any(variant.cut_variants):
                    info += ';cutsite'
                records.append((pos, variant.chrom_pos, ref, alts, info, genotypes))
            for pos, _, ref, alts, info, genotypes in sorted(records, key=lambda record: record[:2]):
                text[::2] = genotypes
                text[2 * np.array(dropped_copies.get(locus_id, []), dtype=int)] = ord('.')
                vcf.write(f'{locus_id}\t{pos + 1}\t.\t{ref}\t{alts}\t.\tPASS\t{info}\tGT\t{text[:-1].tobytes().decode()}\n')
