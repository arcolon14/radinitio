'''
CIGAR strings of alleles and reads.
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

def build_cigar(bases : list, indels : set) -> str:
    '''
    Make the CIGAR of an allele, aligned to its reference locus. Substitutions are matches (`M`).
    Args:
        bases :  (list) Sequence of the allele, with one element per base of the reference locus. It
                 is empty if the base is deleted, or has several bases if there is an insertion after it
        indels : (set) Indexes of the elements that can have indels. All the others have one base
    Returns:
        cigar : (str) CIGAR, e.g., `300M2D698M`. `M` and `D` add up to the length of the locus
    '''
    operations = [] # Size and type of each operation
    def add(size, op_type):
        if size == 0:
            return
        if operations and operations[-1][1] == op_type:
            operations[-1][0] += size
        else:
            operations.append([size, op_type])
    previous = 0
    for i in sorted(indels):
        add(i - previous, 'M')
        if bases[i] == '':
            add(1, 'D')
        else:
            add(1, 'M')
            add(len(bases[i]) - 1, 'I')
        previous = i + 1
    add(len(bases) - previous, 'M')
    return ''.join( f'{size}{op_type}' for size, op_type in operations )

def split_cigar_str(cigar : str) -> list:
    '''
    Split a CIGAR into its operations.
    Args:
        cigar : (str) CIGAR, e.g., `100M2D50M`. Only M, I, D, and N are supported
    Returns:
        splitcig : (list) Operations, e.g., [`100M`, `2D`, `50M`]
    '''
    splitcig = []
    prev = 0
    for i, c in enumerate(cigar):
        if c in ('M', 'I', 'D', 'N'):
            splitcig.append(cigar[prev:i+1])
            prev = i + 1
    return splitcig

def extract_read_cigar(cigar : str, start : int, read_len : int) -> tuple:
    '''
    Find the position and CIGAR of a part of an allele, such as a read.
    Args:
        cigar :    (str) CIGAR of the allele, aligned to the reference locus
        start :    (int) First base of the read in the allele (0-based)
        read_len : (int) Length of the read
    Returns:
        position :   (int) First base of the reference locus that is aligned to the read (1-based). If the
                     read only has inserted bases, it is the one after them
        read_cigar : (str) CIGAR of the read, e.g., `100M2D50M`. It never starts or ends with a deletion
    '''
    end = start + read_len
    position = None
    read_cigar = []
    ref_i = allele_i = 0 # Bases of the reference and of the allele before the operation
    for operation in split_cigar_str(cigar):
        size, op_type = int(operation[:-1]), operation[-1]
        if allele_i >= end:
            break
        if op_type == 'D':
            # Only the deletions between two bases of the read
            if position is not None:
                read_cigar.append(operation)
            ref_i += size
            continue
        # Part of the operation that is in the read
        first, last = max(start, allele_i), min(end, allele_i + size)
        if first < last:
            if position is None:
                position = ref_i + 1 + (first - allele_i if op_type == 'M' else 0)
            read_cigar.append(f'{last - first}{op_type}')
        allele_i += size
        if op_type == 'M':
            ref_i += size
    assert allele_i >= end, 'The read goes past the end of the allele'
    return position, ''.join(read_cigar)

def build_template_cigar(cigar : str, insert_len : int, fw_len : int, rv_len : int) -> str:
    '''
    Make the CIGAR shared by the two reads of a template molecule, aligned to the reference locus from
    its first base. The bases of the locus between the reads are `N`. If the reads overlap, or there
    is nothing between them, it is the CIGAR of the whole template.
    Args:
        cigar :      (str) CIGAR of the allele, aligned to the reference locus
        insert_len : (int) Size of the insert, in bp
        fw_len :     (int) Length of the forward read, without the barcode
        rv_len :     (int) Length of the reverse read, without the barcode
    Returns:
        template_cigar : (str) CIGAR, e.g., `150M50N150M`. The forward read has the first `fw_len` bases
                         of its `M` and `I`, and the reverse read has the last `rv_len`. The size of `N` is
                         in the reference, so it includes any deletions, but not insertions
    '''
    rv_start = insert_len - rv_len
    if rv_start > fw_len:
        _, fw_cigar = extract_read_cigar(cigar, 0, fw_len)
        rv_position, rv_cigar = extract_read_cigar(cigar, rv_start, rv_len)
        fw_end = sum( int(operation[:-1]) for operation in split_cigar_str(fw_cigar) if operation[-1] in 'MD' )
        gap = rv_position - 1 - fw_end
        # It is 0 if all the bases between the reads are an insertion, which are not in the reference
        if gap > 0:
            return f'{fw_cigar}{gap}N{rv_cigar}'
    return extract_read_cigar(cigar, 0, insert_len)[1]

def get_template_details(template_cigar : str, allele_cigar : str, fw_len : int, rv_len : int) -> dict:
    '''
    Find the exact insert size of a template molecule, and the gap between its reads. They cannot be
    known from the CIGAR of the template if there are indels between the reads, since they are part of
    the `N`. They are in the CIGAR of the allele. The size is only wrong if the whole reverse read is
    inside an insertion, which needs an insertion longer than the read.
    Args:
        template_cigar : (str) CIGAR in the name of the reads, from `build_template_cigar()`
        allele_cigar :   (str) CIGAR of the allele of the reads, aligned to the reference locus
        fw_len :         (int) Length of the forward read, without the barcode
        rv_len :         (int) Length of the reverse read, without the barcode
    Returns:
        details : (dict) With these keys:
                  insert_len : (int) Size of the insert, in bp
                  gap :        (int) Bases of the insert that are not in the reads
                  gap_cigar :  (str) CIGAR of these bases. Empty if there are none
                  overlap :    (int) Bases of the insert that are in both reads
                  read1, read2 : (tuple) Position in the locus and CIGAR, see `extract_read_cigar()`
    '''
    operations = [ (int(operation[:-1]), operation[-1]) for operation in split_cigar_str(template_cigar) ]
    # Last base of the reference in the template, and any bases inserted after it
    ref_end = sum( size for size, op_type in operations if op_type != 'I' )
    insert_len = operations[-1][0] if operations[-1][1] == 'I' else 0
    # Bases of the allele until the last base of the reference
    ref_i = 0
    for operation in split_cigar_str(allele_cigar):
        if ref_i >= ref_end:
            break
        size, op_type = int(operation[:-1]), operation[-1]
        if op_type == 'M':
            insert_len += min(size, ref_end - ref_i)
        elif op_type == 'I':
            insert_len += size
        if op_type != 'I':
            ref_i += size
    gap = insert_len - fw_len - rv_len
    return {
        'insert_len' : insert_len,
        'gap' : max(gap, 0),
        'gap_cigar' : extract_read_cigar(allele_cigar, fw_len, gap)[1] if gap > 0 else '',
        'overlap' : max(-gap, 0),
        'read1' : extract_read_cigar(allele_cigar, 0, fw_len),
        'read2' : extract_read_cigar(allele_cigar, insert_len - rv_len, rv_len)}
