'''
Mutation model for variants, PCR errors, and sequencing errors.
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

import math
import random
import sys

import msprime
import numpy as np

from .utils import check_option

# Kappa of each substitution model: how much more likely a transition (A<>G, C<>T) is than each transversion
substitution_kappas = {
    'equal' : 1.0,  # Equal probability across all states
    'ts'    : 2.0,  # Transitions are 2x more likely
    'tv'    : 0.5   # Transversions are 2x more likely
}

def get_substitution_matrix(kappa : float) -> list:
    '''
    Probability of each substitution for a given kappa.
    Args:
        kappa : (float) How much more likely a transition is than each transversion
    Returns:
        matrix : (list) Probabilities, from the base in the row to the one in the column.
                 Both are in the order A, C, G, and T
    '''
    ts = kappa / (kappa + 2)
    tv = 1 / (kappa + 2)
           # A    C    G    T
    return [[0.0, tv,  ts,  tv],   # A
            [tv,  0.0, tv,  ts],   # C
            [ts,  tv,  0.0, tv],   # G
            [tv,  ts,  tv,  0.0]]  # T

# Matrix of each substitution model
substitution_matrices = { name : get_substitution_matrix(kappa) for name, kappa in substitution_kappas.items() }

def default_indel_model() -> int:
    '''
    Sample a random indel size from a Poisson distribution with a mean of 1. Sizes of 0
    are discarded by `MutationModel`, so the mean size of the indels is about 1.6 bp.
    '''
    return np.random.poisson(lam=1)

class MutationModel:
    '''
    Model for the substitutions and indels of the simulated variants. It also provides the
    random mutations for PCR and sequencing errors, which do not depend on these options.
    Args:
        substitution_matrix : (str) Name of the substitution model: `equal`, `ts`, or `tv`
        indel_prob :          (float) Proportion of the mutations that are indels, from 0 to 0.25
        ins_del_ratio :       (float) Number of insertions for each deletion
        indel_model :         (function) Returns a random indel size, in bp. If it returns 0, it
                              is called again
        kappa :               (float or None) How much more likely a transition is than each
                              transversion. If set, it replaces `substitution_matrix`
    Attributes:
        subs :            (str) Name of the substitution model. It is `custom` if kappa is set
        kappa :           (float) Kappa of the substitution model
        sub_mat :         (list) Matrix of substitution probabilities
        indel_p :         (float) Proportion of the mutations that are indels
        ins_del_ratio :   (float) Number of insertions for each deletion
        indel_s :         (function) Returns a random indel size
        mutation_matrix : (list) Possible mutations of A, C, G, and T, and their probabilities.
                          The mutations are the other bases, `I` (insertion), and `D` (deletion).
                          Only used by `mutate()`
    '''
    def __init__(
            self,
            substitution_matrix = 'equal',
            indel_prob = 0.01,
            ins_del_ratio = 1.0,
            indel_model = default_indel_model,
            kappa = None ):
        check_option(substitution_matrix in substitution_matrices, f"Substitution model ({substitution_matrix}) must be one of: {', '.join(substitution_matrices)}.")
        check_option(0 <= indel_prob <= 0.25, f"Probability of indels ({indel_prob}) must be between 0 and 0.25.")
        check_option(0 <= ins_del_ratio < math.inf, f"Insertion/deletion ratio ({ins_del_ratio}) must be 0 or more.")
        self.indel_p = indel_prob
        self.ins_del_ratio = ins_del_ratio
        self.indel_s = indel_model
        self.subs = substitution_matrix
        self.kappa = substitution_kappas[substitution_matrix]
        if kappa is not None:
            check_option(0 < kappa < math.inf, f'Kappa ({kappa}) must be larger than 0.')
            self.subs = 'custom'
            self.kappa = float(kappa)
        self.sub_mat = get_substitution_matrix(self.kappa)
        # Probability of each type of mutation
        sub_p = 1 - self.indel_p
        del_p = self.indel_p / (1 + self.ins_del_ratio)
        ins_p = self.indel_p - del_p
        self.mutation_matrix = []
        for ref, probs in zip('ACGT', self.sub_mat):
            others = [ (alt, p * sub_p) for alt, p in zip('ACGT', probs) if alt != ref ]
            self.mutation_matrix.append(
                ([ alt for alt, _ in others ] + ['I', 'D'],
                 [ p for _, p in others ] + [ins_p, del_p]))
    def random_mutation(self, ref : str) -> str:
        '''
        Mutate a base into any of the other three, with the same probability. Used for
        PCR and sequencing errors.
        Args:
            ref : (str) Base to mutate
        Returns:
            alt : (str) New base. It is N if the original is not A, C, G, or T
        '''
        if ref in ('A', 'C', 'G', 'T'):
            return 'ACGT'.replace(ref, '')[np.random.randint(3)]
        if ref != 'N':
            # FIXME: @Angel 20190510: Should this be the right way of handing this?
            print('Mutating a non \'ACGT\', non-N nucleotide!', file=sys.stderr)
        return 'N'
    def mutate(self, variant_position : int, chrom_sequence : str) -> tuple:
        '''
        Choose the alleles of a variant, which can be a substitution or an indel. Only for
        variants from other sources, without the alleles of the genome.
        Args:
            variant_position : (int) Position in the chromosome (0-based)
            chrom_sequence :   (str) Sequence of the chromosome
        Returns:
            ref, alt : (str, str) Reference and alternative alleles. Both are N if the
                       position in the genome is not A, C, G, or T
        '''
        ref = chrom_sequence[variant_position]
        if ref not in ('A', 'C', 'G', 'T'):
            return 'N', 'N'
        mutations, probabilities = self.mutation_matrix['ACGT'.index(ref)]
        alt = np.random.choice(mutations, p=probabilities)
        if alt in ('I', 'D'):
            return self.indel(variant_position, chrom_sequence, alt)
        return ref, alt
    def substitution_model(self) -> msprime.MatrixMutationModel:
        '''
        Substitution model for `msprime`. All the bases have the same frequency. This is the
        same as `msprime.HKY()`, which fails with some values of kappa due to rounding errors.
        '''
        return msprime.MatrixMutationModel(
            alleles = ['A', 'C', 'G', 'T'],
            root_distribution = [1/4] * 4,
            transition_matrix = self.sub_mat)
    def choose_indel_type(self) -> str:
        '''Choose at random between an insertion (`I`) and a deletion (`D`).'''
        return 'D' if np.random.random() < 1 / (1 + self.ins_del_ratio) else 'I'
    def indel(self, variant_position : int, chrom_sequence : str, indel_type : str) -> tuple:
        '''
        Make an indel of random size. As in VCF files, the first base of both alleles is the
        one before the inserted or deleted sequence.
        Args:
            variant_position : (int) Position of the base before the indel (0-based)
            chrom_sequence :   (str) Sequence of the chromosome
            indel_type :       (str) `I` for an insertion, or `D` for a deletion
        Returns:
            ref, alt : (str, str) Reference and alternative alleles. For a deletion at the last
                       base of the chromosome, they are a random substitution instead
        '''
        ref = chrom_sequence[variant_position]
        # There is nothing to delete after the last base
        if indel_type == 'D' and variant_position == len(chrom_sequence) - 1:
            return ref, self.random_mutation(ref)
        size = 0
        while size == 0:
            size = self.indel_s()
        if indel_type == 'I':
            return ref, ref + ''.join( random.choice('ACGT') for _ in range(size) )
        # Deletions stop at the end of the chromosome
        return chrom_sequence[variant_position:variant_position + size + 1], ref
    def __str__(self):
        return f'''Mutation options:
    substitution model:      {self.subs}
    ts/tv kappa:             {self.kappa:.6g}
    indel probability:       {self.indel_p:.6g}
    insert/deletion ratio:   {self.ins_del_ratio:.6g}'''
