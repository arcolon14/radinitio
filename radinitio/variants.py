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

from .genome import Chromosome
from .library import LibraryOptions
from .loci import ReferenceRADLocus
from .mutations import MutationModel
from .rng import seed_task
from .utils import __version__, date, rev_comp

# Function to merge msprime VCFs into master VCF
#
def merge_vcf(genome_dict : dict,
              msp_vcf_dir : str,
              out_dir : str,
              mutation_opts : MutationModel=MutationModel(),
              seed : int=None ) -> None:
    '''
    Merge simulated VCFs, and remove the variants that overlap with indels.

    The simulated variants already have the alleles of the genome. In VCFs from
    other sources, the alleles are replaced if they do not match the genome.

    Args:
        genome_dict:   dictionary containing the genome sequence objects
        msp_vcf_dir:   path to the simulated VCFs directory
        out_dir:       path to output directory
        mutation_opts: a MutationModel class object
        seed:          main seed of the run (default = None)

    Returns:
        None
    '''
    # Check variables and classes
    assert type(genome_dict) == dict
    assert isinstance(mutation_opts, MutationModel)
    msp_vcf_dir = msp_vcf_dir.rstrip('/')
    out_dir = out_dir.rstrip('/')
    if not os.path.exists(out_dir):
        os.mkdir(out_dir)
    elif not os.path.isdir(out_dir):
        sys.exit('oops')
    # open output file
    out_f = gzip.open('{}/ri_master.vcf.gz'.format(out_dir), 'wt')
    # work on the vcf header
    out_f.write(f'##fileformat=VCFv4.2\n##fileDate={date()}\n##source=RADinitio version {__version__} - radinitio.merge_vcf()\n##FILTER=<ID=PASS,Description="All filters passed">\n')
    for chrom in sorted(genome_dict):
        out_f.write(f'##contig=<ID={chrom},length={genome_dict[chrom].len}>\n')
    out_f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    # Keep tally of sites seen and kept
    sites_seen = 0
    sites_kept = 0
    n_sim_vcfs = 0
    n_multiallelic = 0
    n_replaced = 0
    n_overlaps = 0
    n_indels = 0
    # Loop throught chromosomes
    for chr_i, chrom in enumerate(sorted(genome_dict)):
        assert isinstance(genome_dict[chrom], Chromosome)
        seed_task(seed, 'merge_vcf', chrom)
        # Extract working sequence
        seq = genome_dict[chrom].seq
        prev_pos = -1
        # Open msprime VCF
        n_sim_vcfs += 1
        for line in gzip.open(f'{msp_vcf_dir}/{chrom}.vcf.gz', 'rt'):
            # Extract vcf header
            msp = []
            iden = []
            # Process sample IDs
            if line.startswith('#'):
                if line.startswith('#CHROM') and chr_i == 0:
                    fields = line.strip('\n').split('\t')
                    for f in fields:
                        if f[0:3] in ('msp', 'tsk'):
                            msp.append(f)
                        else:
                            iden.append(f)
                    # Determine pad size based on the length of largest sample number
                    pad = '0{}d'.format(len(msp[-1][4:]))
                    for m in range(len(msp)):
                        iden.append('msp_' + str(format(m, pad)))
                    out_f.write('\t'.join(iden)+'\n')
                continue
            # Process Genotype lines
            sites_seen += 1
            fields = line.strip('\n').split('\t')
            pos = int(fields[1]) - 1 # 0-based position of the SNP in the reference sequence
            # In case any simulated positions are larger than the reference chromosome...
            if pos >= len(seq):
                break
            fields[0] = chrom # chromosome ID
            # Remove variants if they are overlapping with indel sizes
            if pos <= prev_pos:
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
            # If we are dealing with an indel, increase the prev_pos value.
            if len(fields[3]) > 1 or len(fields[4]) > 1:
                prev_pos = pos + len(fields[3])
                n_indels += 1
            # Remove Ns
            if fields[3] == 'N':
                continue
            # Write new VCF line
            sites_kept += 1
            out_f.write('\t'.join(fields)+'\n')
    out_f.close()
    # Report to logs
    print(f'    Read {sites_seen:,} total variants across {n_sim_vcfs:,} simulated VCFs.', flush=True)
    print(f'    Kept {sites_kept:,} total variants in the merged VCF, including {n_indels:,} indels.', flush=True)
    if n_overlaps > 0:
        print(f'    Removed {n_overlaps:,} variants that overlapped with indels.', flush=True)
    if n_multiallelic > 0:
        print(f'    Removed {n_multiallelic:,} variants with three or more alleles.', flush=True)
    if n_replaced > 0:
        print(f'    Replaced the alleles of {n_replaced:,} variants that did not match the genome.', flush=True)

# Function to create a RAD position set dictionary for variant filtering
# Input is the 'loci_dict' from 'extract_reference_rad_loci()'
def create_rad_pos_set_dict(loci_dict):
    # Create empty output dictionary
    pos_set_dict = dict()
    # iterate over chroms in loci_dict
    for chrom in sorted(loci_dict):
        curr_chrom_dict = dict()
        # Iterate over the chromosome's loci
        for locus in sorted(loci_dict[chrom]):
            curr_locus = loci_dict[chrom][locus]
            assert isinstance(curr_locus, ReferenceRADLocus)
            # Select data current locus
            # Keep information of the WHOLE cutsite so you can filter cut variants properly.
            # The cutsite is at the start of positive loci, but at the end of negative loci.
            l_sta = min(curr_locus.sta, curr_locus.cut)
            l_end = max(curr_locus.end + 1, curr_locus.cut + curr_locus.cut_len)
            # iterate over range in locus
            # Most positions have a single locus, so they share the same tuple to save memory
            this_locus = (locus,)
            for bp in range(l_sta, l_end):
                curr_chrom_dict[bp] = curr_chrom_dict[bp] + this_locus if bp in curr_chrom_dict else this_locus
        pos_set_dict[chrom] = curr_chrom_dict
    return pos_set_dict

# Set the RAD Variant class and related variables
# Structure: (locus_id, bp, A, T, 1101100010)
class RADVariant:
    def __init__(self, locus_id, position_bp, ref_allele, alt_allele, genotypes, cut_var=False):
        self.loc = locus_id
        self.pos  = position_bp # AKA column
        self.ref  = ref_allele
        self.alt  = alt_allele
        self.geno = genotypes
        # Set the different types of variants
        self.type = None
        if len(self.ref) == len(self.alt):
            self.type = 'substitution'
        elif len(self.ref) > 1:
            self.type = 'deletion'
        elif len(self.alt) > 1:
            self.type = 'insertion'
        # Check if variant cutsite; True or False
        self.cut_variant = cut_var
    # Function to extract specific genotype from 'geno' string
    def get_genotype(self, sample_i, allele_n):
        assert allele_n in [0, 1]
        genotype = int(self.geno[ (sample_i * 2) + allele_n ])
        assert genotype in [0, 1]
        return genotype
    def __str__(self):
        return '{}\t{}\t{}\t{}\t{}\t{}'.format(self.loc, self.pos, self.ref, self.alt, self.geno, self.cut_variant)

# Function to convert RAD variants from VCF line
def variant_vcf_to_rad(rad_locus, vcf_pos, vcf_ref, vcf_alt, vcf_genotype_str, library_opts=LibraryOptions()):
    # Check types and classes
    assert isinstance(rad_locus, ReferenceRADLocus)
    assert type(vcf_pos) == int
    column = None
    ref_al = vcf_ref
    alt_al = vcf_alt
    # Process negative (3' -> 5') locus
    if rad_locus.dir == 'negative':
        if len(vcf_ref) == len(vcf_alt):
            # convert bp to reverse col 5'->3'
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
    # Process positive loci
    elif rad_locus.dir == 'positive':
        # readjust from bp to col
        column = vcf_pos - rad_locus.sta
    # Find the variants that alter the cutsite (for both sd and ddRAD)
    cut_sta = rad_locus.cut
    cut_end = cut_sta + len(library_opts.renz_1.cutsite)
    if len(vcf_ref) > len(vcf_alt):
        # Deletions, if any of the deleted bases are in the cutsite
        cutvar = vcf_pos + 1 < cut_end and vcf_pos + len(vcf_ref) > cut_sta
    elif len(vcf_ref) < len(vcf_alt):
        # Insertions, if they are between two bases of the cutsite
        cutvar = cut_sta <= vcf_pos < cut_end - 1
    else:
        # Substitutions
        cutvar = cut_sta <= vcf_pos < cut_end
    # (locus_id, column, A, T, 01101001, False/True)
    variant = RADVariant(rad_locus.id, column, ref_al, alt_al, vcf_genotype_str, cut_var=cutvar)
    return variant

# Function to find and filter the RAD variants based on cutsite information
# TODO: Update logs.
def filter_rad_variants(loci_dict, pos_set_dict, m_vcf_dir, library_opts=LibraryOptions()):
    # Check variables and classes
    assert type(loci_dict) == dict
    assert type(pos_set_dict) == dict
    assert isinstance(library_opts, LibraryOptions)
    m_vcf_pdir = m_vcf_dir.rstrip('/')
    # create empty rad variant_dictonary
    # rad_variants_dict = { loc1 : [var1, var2, ...] , loc2 : [var1], loc3 : [] }
    rad_variants_dict = dict()
    # Open master VCF
    for line in gzip.open('{}/ri_master.vcf.gz'.format(m_vcf_dir), 'rt'):
        if line[0] == '#':
            # Skip comment and metadata lines
            continue
        else:
            fields = line.strip('\n').split('\t')
            chrom = fields[0]
            pos = int(fields[1]) - 1
            # Verify is variant is in RAD loci
            if chrom not in pos_set_dict:
                # Chrom in VCF not among the loci
                continue
            # Find all loci with any of the positions of the variant. Deletions have several.
            loci = set()
            for bp in range(pos, pos + len(fields[3])):
                loci.update(pos_set_dict[chrom].get(bp, ()))
            # If not among the RAD loci
            if len(loci) == 0:
                continue
            for locus in sorted(loci):
                curr_locus = loci_dict[chrom][locus]
                # Parse other VCF elements
                ref_a = fields[3]
                alt_a = fields[4]
                genotypes = []
                for i in range(9, len(fields)):
                    genotypes.append(fields[i][0])
                    genotypes.append(fields[i][2])
                genotypes = ''.join(genotypes)
                # Define variant from VCF line
                variant = variant_vcf_to_rad(curr_locus, pos, ref_a, alt_a, genotypes, library_opts)
                # add to variant dictionary
                rad_variants_dict.setdefault(curr_locus.id, []).append(variant)
            # TODO: produce RAD VCF including dropped alleles
            # TODO: parallelize per chromosome?
    return rad_variants_dict
