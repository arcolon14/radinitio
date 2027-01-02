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
import itertools
import sys

import numpy as np

from .cigar import build_cigar
from .genome import join_ids
from .library import LibraryOptions
from .loci import double_digest
from .parallel import run_tasks
from .utils import GZIP_LEVEL, check_alleles_dir, make_out_dir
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
        cigar :      (str) Alignment of the allele to the sequence of the locus, e.g., `300M2D698M`. Like
                     the sequence, it is incomplete if a variant alters the main cutsite
        dropped :    (int) 0 if the allele is kept, 1 if it loses the main cutsite, or 2 if it does not
                     have any second cutsites in the insert size range (only in ddRAD). If both, it is 1
    '''
    assert isinstance(library_opts, LibraryOptions)
    # One element per base. Insertions add bases to an element, and deletions make it empty.
    seq_list = list(ref_locus_sequence)
    indels = set() # Indexes of the elements with indels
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
            if variant.type == 'insertion':
                indels.add(variant.pos)
        elif variant.type == 'deletion':
            # The deleted bases are those after the position of the variant. They can continue after the locus.
            for i in range(variant.pos + 1, min(variant.pos + len(variant.ref), len(seq_list))):
                seq_list[i] = ''
                indels.add(i)
    allele_seq = ''.join(seq_list)
    # FIXME: New cutsites made by the variants of the allele do not shorten it
    if not allele_seq.startswith(library_opts.renz_1.remainder):
        dropped = DROPPED_MAIN_CUTSITE
    # Check the second cutsites. The result is None or empty if there are none.
    if not dropped and library_opts.type == 'ddrad':
        if not double_digest(allele_seq, library_opts.renz_2, library_opts):
            dropped = DROPPED_SECOND_CUTSITE
    return allele_seq, build_cigar(seq_list, indels), dropped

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
    with gzip.open(f'{out_dir}/{sample}.alleles.fa.gz', 'wt', compresslevel=GZIP_LEVEL) as al_fasta:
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
        log_f=None,
        cpus : int=1) -> None:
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
        cpus :              (int) Number of processes, each one with a different sample
    Returns:
        None
    '''
    assert type(loci_dict) == dict
    assert type(rad_variants_dict) == dict
    assert isinstance(library_opts, LibraryOptions)
    out_dir = out_dir.rstrip('/')
    make_out_dir(out_dir)
    sample_indexes = get_sample_indexes(popmap_file, vcf_file)
    tasks = [ dict(sample=sample, sample_i=sample_i) for sample, sample_i in sample_indexes.items() ]
    shared = dict(loci_dict=loci_dict, rad_variants_dict=rad_variants_dict, out_dir=out_dir, library_opts=library_opts, ploidy=ploidy)
    dropped = dict(zip(sample_indexes, run_tasks(extract_sample_alleles, tasks, shared, cpus)))
    write_loci_vcf(loci_dict, rad_variants_dict, sample_indexes, dropped, f'{out_dir}/rad_loci.vcf.gz')
    if log_f is None:
        return
    with log_f:
        log_f.write('\t'.join(['locus', 'allele', *sample_indexes]) + '\n')
        for loc_id in sorted( loc_id for loci in loci_dict.values() for loc_id in loci ):
            for allele in range(ploidy):
                status = [ str(sample_dropped.get((loc_id, allele), 0)) for sample_dropped in dropped.values() ]
                log_f.write('\t'.join([loc_id, f'a{allele+1}'] + status) + '\n')

def read_dropped_alleles(path : str):
    '''
    Read `dropped_alleles.tsv.gz`. Exits if it is another file.
    Args:
        path : (str) Path to the file
    Yields:
        First, the names of the samples: (list). Then, for each locus, its ID and the reasons: (array)
        with one row per allele and one column per sample. See `create_allele()`
    '''
    with gzip.open(path, 'rt') as table:
        header = table.readline().rstrip('\n').split('\t')
        if header[:2] != ['locus', 'allele']:
            sys.exit(f'Error: {path} is not a table of dropped alleles.')
        yield header[2:]
        rows = ( line.rstrip('\n').split('\t', 2) for line in table )
        for locus_id, alleles in itertools.groupby(rows, key=lambda row: row[0]):
            # The values have a single character, separated by tabs
            yield locus_id, np.array([ np.frombuffer(row[2].encode(), dtype=np.uint8)[::2] for row in alleles ]) - ord('0')

def summarize_dropped_alleles(path : str) -> tuple:
    '''
    Count the dropped alleles of each sample and of each locus, from `dropped_alleles.tsv.gz`.
    Args:
        path : (str) Path to the file
    Returns:
        samples : (dict) { sample ID : counts }, in the order of the file. The counts are:
            alleles :         number of alleles, including those that are dropped
            dropped :         number of dropped alleles
            main_cutsite :    dropped alleles that lost the main cutsite
            second_cutsite :  dropped alleles without a second cutsite in the insert size range
            loci_one_allele : loci with only one of the alleles, which look homozygous
            loci_missing :    loci without any alleles
        loci : (dict) { locus ID : counts }, in the order of the file. Same as above, but with the
               number of samples with one allele (`samples_one_allele`) or none (`samples_missing`)
    '''
    table = read_dropped_alleles(path)
    names = next(table)
    totals = np.zeros((5, len(names)), dtype=int)
    loci = dict()
    n_alleles = 0
    for locus_id, reasons in table:
        n_dropped = np.count_nonzero(reasons, axis=0)
        counts = np.array([
            n_dropped,
            np.count_nonzero(reasons == DROPPED_MAIN_CUTSITE, axis=0),
            np.count_nonzero(reasons == DROPPED_SECOND_CUTSITE, axis=0),
            (n_dropped > 0) & (n_dropped < len(reasons)),
            n_dropped == len(reasons)])
        totals += counts
        n_alleles += len(reasons)
        loci[locus_id] = dict(zip(
            ('alleles', 'dropped', 'main_cutsite', 'second_cutsite', 'samples_one_allele', 'samples_missing'),
            (reasons.size, *counts.sum(axis=1).tolist())))
    fields = ('alleles', 'dropped', 'main_cutsite', 'second_cutsite', 'loci_one_allele', 'loci_missing')
    samples = { name : dict(zip(fields, (n_alleles, *counts))) for name, counts in zip(names, totals.T.tolist()) }
    return samples, loci

def get_sample_dropped_alleles(path : str, sample : str) -> dict:
    '''
    Find which alleles of a sample are dropped, from `dropped_alleles.tsv.gz`. Exits if the sample
    is not in the file. See `summarize_dropped_alleles()` for the total numbers.
    Args:
        path :   (str) Path to the file
        sample : (str) Sample ID
    Returns:
        loci : (dict) Loci with any dropped alleles: { locus ID : { allele : status } }. The alleles are
               `a1` and `a2`, as in the files with their sequences. The status is `kept`,
               `main_cutsite`, or `second_cutsite`. The last two are the cutsite that was lost.
    '''
    table = read_dropped_alleles(path)
    names = next(table)
    if sample not in names:
        sys.exit(f"Error: The sample '{sample}' is not in {path}, which has: {join_ids(names)}")
    column = names.index(sample)
    status = {0 : 'kept', DROPPED_MAIN_CUTSITE : 'main_cutsite', DROPPED_SECOND_CUTSITE : 'second_cutsite'}
    return { locus_id : { f'a{i}' : status[int(reason)] for i, reason in enumerate(reasons[:,column], start=1) }
             for locus_id, reasons in table if np.any(reasons[:,column]) }

def report_dropped_alleles(path : str) -> None:
    '''
    Print a summary of the dropped alleles to the log. See `summarize_dropped_alleles()`.
    Args:
        path : (str) Path to `dropped_alleles.tsv.gz`
    Returns:
        None
    '''
    samples, loci = summarize_dropped_alleles(path)
    def total(field):
        return sum( counts[field] for counts in samples.values() )
    def percent(number, of):
        return f'{number:,} ({number / max(of, 1):.2%})'
    n_genotypes = len(samples) * len(loci)
    per_sample = [ counts['dropped'] for counts in samples.values() ]
    n_loci = sum( counts['dropped'] > 0 for counts in loci.values() )
    n_lost = sum( counts['dropped'] == counts['alleles'] for counts in loci.values() )
    print(f'''    Dropped {percent(total('dropped'), total('alleles'))} of the {total('alleles'):,} alleles:
        Without the main cutsite: {total('main_cutsite'):,}
        Without a second cutsite in the insert size range (ddRAD): {total('second_cutsite'):,}
    The average sample lost {np.mean(per_sample):,.1f} of its {total('alleles') // len(samples):,} alleles (range: {min(per_sample):,} - {max(per_sample):,}).
    Loci with dropped alleles: {percent(n_loci, len(loci))} of {len(loci):,}
        Dropped in all the samples: {n_lost:,}
    Genotypes (one sample in one locus) with dropped alleles:
        With one allele, which look homozygous: {percent(total('loci_one_allele'), n_genotypes)}
        Without any alleles, which are missing: {percent(total('loci_missing'), n_genotypes)}''', flush=True)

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
