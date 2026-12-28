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

# Kappa of each substitution model: how much more likely a transition (A<>G, C<>T) is than each transversion
substitution_kappas = {
    'equal' : 1.0,  # Equal probability across all states
    'ts'    : 2.0,  # Transitions are 2x more likely
    'tv'    : 0.5   # Transversions are 2x more likely
}

# Probability of each substitution (from row to column, as ACGT) for a given kappa
def get_substitution_matrix(kappa):
    ts = kappa / (kappa + 2)
    tv = 1 / (kappa + 2)
           # A    C    G    T
    return [[0.0, tv,  ts,  tv],   # A
            [tv,  0.0, tv,  ts],   # C
            [ts,  tv,  0.0, tv],   # G
            [tv,  ts,  tv,  0.0]]  # T

# Substitution matrices
substitution_matrices = { name : get_substitution_matrix(kappa) for name, kappa in substitution_kappas.items() }

# Class defining substitution probabilities
class MutationModel:
    def __init__(
            self,
            substitution_matrix = 'equal',                 # Equal probability across all
            indel_prob = 0.01,                             # 1% indels
            ins_del_ratio = 1.0,                           # 1:1 insertions and deletions
            indel_model = lambda: np.random.poisson(lam=1),
            kappa = None ):                                # Replaces the substitution matrix, if set
        assert substitution_matrix in substitution_matrices.keys(), f"Subsitution matrices must be in ['equal', 'ts', 'tv']"
        assert 0.0 <= indel_prob <= 0.25, f"Probability of indels ({indel_prob}) must be between 0.0 and 0.25"
        assert 0.0 <= ins_del_ratio, f"Insertion/deletion ratio ({ins_del_ratio}) must be greater than 0."
        self.indel_p = indel_prob
        self.ins_del_ratio = ins_del_ratio
        sub_p = 1 - self.indel_p                           # prob of a substitution
        del_p = self.indel_p / (1 + self.ins_del_ratio)    # prob of a deletion
        ins_p = self.indel_p - del_p                       # prob of an insertion
        self.subs = substitution_matrix
        self.kappa = substitution_kappas[substitution_matrix]
        if kappa is not None:
            if not (math.isfinite(kappa) and kappa > 0):
                sys.exit(f'Error: Kappa ({kappa}) must be larger than 0.')
            self.subs = 'custom'
            self.kappa = float(kappa)
        self.sub_mat = get_substitution_matrix(self.kappa)
        m = self.sub_mat
        a, c, g, t = m[0], m[1], m[2], m[3]                # per nucleotide probs
        self.mutation_matrix = [
            (['C', 'G', 'T', 'I', 'D'],                    # for ref = A
                [a[1]*sub_p, a[2]*sub_p, a[3]*sub_p, ins_p, del_p]),
            (['A', 'G', 'T', 'I', 'D'],                    # for ref = C
                [c[0]*sub_p, c[2]*sub_p, c[3]*sub_p, ins_p, del_p]),
            (['A', 'C', 'T', 'I', 'D'],                    # for ref = G
                [g[0]*sub_p, g[1]*sub_p, g[3]*sub_p, ins_p, del_p]),
            (['A', 'C', 'G', 'I', 'D'],                    # for ref = T
                [t[0]*sub_p, t[1]*sub_p, t[2]*sub_p, ins_p, del_p]) ]
        self.indel_s = indel_model
    # Function to generate random mutations, like in PCR or sequencing error
    def random_mutation(self, ref):
        mutations_comb = {
            'A' : ['C','G','T'],
            'C' : ['A','G','T'],
            'G' : ['A','C','T'],
            'T' : ['A','C','G']}
        if ref in mutations_comb:
            return mutations_comb[ref][np.random.randint(3)]
        elif ref == 'N':
            return 'N'
        else:
            print('Mutating a non \'ACGT\', non-N nucleotide!', file=sys.stderr)  # FIXME: @Angel 20190510: Should this be the right way of handing this?
            return 'N'
    # Function to mutate reference allele for simulated variants
    # Only for variants from other sources, without the alleles of the genome
    def mutate(self, variant_position, chrom_sequence):
        nucleotides = ['A', 'C', 'G', 'T']
        ref = chrom_sequence[variant_position]
        alt = None
        if ref == nucleotides[0]:                     # for ref = A
            mut_pattern = self.mutation_matrix[0]
            alt = np.random.choice(mut_pattern[0], p = mut_pattern[1])
        elif ref == nucleotides[1]:                   # for ref = C
            mut_pattern = self.mutation_matrix[1]
            alt = np.random.choice(mut_pattern[0], p = mut_pattern[1])
        elif ref == nucleotides[2]:                   # for ref = G
            mut_pattern = self.mutation_matrix[2]
            alt = np.random.choice(mut_pattern[0], p = mut_pattern[1])
        elif ref == nucleotides[3]:                   # for ref = T
            mut_pattern = self.mutation_matrix[3]
            alt = np.random.choice(mut_pattern[0], p = mut_pattern[1])
        # else:
        #     assert False
        elif ref not in nucleotides:                  # for ref = N
            alt = 'N'
            return 'N','N'
        # Return values for substitutions
        if alt in nucleotides:
            assert ref != None or alt != None
            return ref, alt
        return self.indel(variant_position, chrom_sequence, alt)
    # Substitution model for msprime. All the bases have the same frequency.
    # This is the same as msprime.HKY(), which fails with some values of kappa due to rounding errors.
    def substitution_model(self):
        return msprime.MatrixMutationModel(
            alleles = ['A', 'C', 'G', 'T'],
            root_distribution = [1/4] * 4,
            transition_matrix = self.sub_mat)
    # Function to decide if a simulated variant is an indel. Returns 'I', 'D', or None
    def choose_indel(self):
        if np.random.random() >= self.indel_p:
            return None
        return 'D' if np.random.random() < 1 / (1 + self.ins_del_ratio) else 'I'
    # Function to make an insertion ('I') or deletion ('D') after a position. Returns the reference and alternative alleles
    def indel(self, variant_position, chrom_sequence, indel_type):
        ref = chrom_sequence[variant_position]
        # There is nothing to delete after the last bp. Change to random substitution. This is unlikely, but its an important fix to have.
        if indel_type == 'D' and variant_position == len(chrom_sequence) - 1:
            return ref, self.random_mutation(ref)
        # Determine size of the indel
        size = 0
        while size == 0:
            size = self.indel_s()
        if indel_type == 'I':
            return ref, ref + ''.join( random.choice('ACGT') for _ in range(size) )
        # The deletion can reach the end of the sequence
        return chrom_sequence[variant_position:variant_position + size + 1], ref
    # Function to print output to log
    def __str__(self):
        return f'''Mutation options:
    substution model:        {self.subs}
    ts/tv kappa:             {self.kappa:.6g}
    indel probability:       {self.indel_p:.6g}
    insert/deletion ratio:   {self.ins_del_ratio:.6g}'''
