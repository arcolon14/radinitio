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

# The next functions are not used for now. They are kept to add the CIGARs of the reads.

def split_cigar_str(cigar : str) -> list:
    '''
    Split a CIGAR into its operations.
    Args:
        cigar : (str) CIGAR, e.g., `100M2D50M`. Only M, I, and D are supported
    Returns:
        splitcig : (list) Operations, e.g., [`100M`, `2D`, `50M`]
    '''
    splitcig = []
    prev = 0
    for i, c in enumerate(cigar):
        if c in ('M', 'I', 'D'):
            splitcig.append(cigar[prev:i+1])
            prev = i + 1
    return splitcig

def extract_read_cigar(cigar : str, start : int, read_len : int, allele_seq : str) -> list:
    '''
    Extract the CIGAR of a read from the CIGAR of its allele. The bases of the reference locus
    before and after the read are added as `H`. This is not standard: in SAM files, `H` is for the
    bases of the read that are not aligned.
    Args:
        cigar :      (str) CIGAR of the allele, aligned to the reference locus
        start :      (int) First position of the read in the allele (0-based)
        read_len :   (int) Length of the read
        allele_seq : (str) Sequence of the reference locus. Only its length is used, for the last `H`.
                     It is not the sequence of the allele, which has another length if there are indels
    Returns:
        read_cigar : (list) Operations of the read, e.g., [`20H`, `100M`, `2D`, `50M`, `828H`]
    '''
    read_cigar = []
    ref_len = len(allele_seq)
    ref_consumed = 0
    read_consumed = 0
    for op in split_cigar_str(cigar):
        op_type = op[-1]
        size = int(op[:-1])
        # Fast forward to the start of the read. `start` is converted to a position in the reference.
        if len(read_cigar) == 0:
            if op_type == 'M':
                if ref_consumed + size <= start:
                    ref_consumed += size
                    continue
                elif ref_consumed < start:
                    # The read starts inside this match
                    size -= start - ref_consumed
                    ref_consumed = start
            elif op_type == 'D':
                start += size
                ref_consumed += size
                continue
            elif op_type == 'I':
                start -= size
                if ref_consumed <= start:
                    continue
                # The read starts inside this insertion
                size = ref_consumed - start
            if ref_consumed > 0:
                read_cigar.append(f'{ref_consumed}H')
        # Add the operations of the read
        if op_type == 'M':
            consume = min(size, read_len - read_consumed)
            read_cigar.append(f'{consume}M')
            read_consumed += consume
            ref_consumed += consume
        elif op_type == 'D':
            read_cigar.append(op)
            ref_consumed += size
        elif op_type == 'I':
            consume = min(size, read_len - read_consumed)
            read_cigar.append(f'{consume}I')
            read_consumed += consume
        # Stop at the end of the read
        if read_consumed == read_len:
            if ref_consumed < ref_len:
                read_cigar.append(f'{ref_len - ref_consumed}H')
            break
        assert read_consumed < read_len
    return read_cigar
