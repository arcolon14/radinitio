import random, re, gzip, time, sys, argparse, os, multiprocessing
import numpy as np
from scipy.stats import poisson, binom
import msprime

def simulate(genome,
    msprime_args,
    indel_rate=0.01,
    pcr_opts=None):

    assert type(genome) == dict
    assert type(msprime_args) == dict
    pass

#
# function to reverse complete sequence. It finds complement and inverts the order
#
def rev_comp(seq):
    rev = []
    for nt in seq:
        if nt == 'A':
            rev.append('T')
        elif nt == 'C':
            rev.append('G')
        elif nt == 'G':
            rev.append('C')
        elif nt == 'T':
            rev.append('A')
        elif nt not in ['A', 'C', 'G', 'T']:
            rev.append('N')
    return ''.join(rev[::-1])

#
# function to load chromosome list into a set
# structure:      set('chrom1', 'chrom2', ... )
def chrom_set(chrom_listats_path):
    chrom_s = set()
    for line in open(chrom_listats_path, 'r'):
        chrom_s.add(line.strip('\n'))
    return chrom_s

#
# function to generate genome dictionary
# structure of this dictionary:     { chromosome_id : ATCGCAGGACTTACG... }
def load_genome(fasta_f, chrom_selection=None):
    assert chrom_selection is None or type(chrom_selection) == set
    # Create the empty dictionary
    genome_dict = dict()
    seq = []
    name = None
    for line in gzip.open(fasta_f, 'rt'):
        line = line.strip('\n')
        if line[0] == '>':
            if name is not None:
                # Only add sequence if there is no chromosome
                # selection or if chromosome is in the selection.
                if name in chrom_selection or chrom_selection is None:
                    genome_dict[name] = ''.join(seq)
            # Have the sequence ID be only the chromosome ID and not the whole fasta header
            name = line[1:].split()[0]
            # Clear old sequence when new name is seen
            seq = []
        else:
            seq.append(line.upper())
    if name in chrom_selection or chrom_selection is None:
        genome_dict[name] = ''.join(seq)
    return genome_dict
#
# Functions for individual msprime simulation
def msprime_sim(length, recombination_rate, mutation_rate, population_configurations, migration_matrix):
    simulation = msprime.simulate(
        length=length,
        recombination_rate=recombination_rate,
        mutation_rate=mutation_rate,
        population_configurations=population_configurations, # TO DO: generate popmap
        migration_matrix=migration_matrix)
    return simulation

#
# Function to do msprime simulations for all chromosomes
def sim_chromosomes(out_dir, chrom_lengths, chrom_recombination_rates, msprime_simulate_args):
    out_dir = out_dir.rstrip('/')
    if not os.path.exists(out_dir):
        os.mkdir(out_dir)
    elif not os.path.isdir(out_dir):# or not os.path.readable(out_dir):
        sys.exit('oops')
    for chrom in sorted(chrom_lengths.keys()):
        # Run msprime simulation.
        simulation = msprime_sim(
            length = chrom_lengths[chrom],
            recombination_rate = chrom_recombination_rates[chrom],
            **msprime_simulate_args)
        # Write simulation output as VCF
        o_vcf_path = '{}/{}.vcf.gz'.format(out_dir, chrom)
        with gzip.open(o_vcf_path, 'wt') as vcf_file:
            simulation.write_vcf(vcf_file, 2)
    # TO DO: parallelize

# Compatible enzymes
known_enzymes = { e[0].lower() : e for e in [
    ('EcoRI',   'G/AATTC'),
    ('SbfI',    'CC/TGCAGG'),
    ('PstI',    'C/TGCAG'),
    ('BamHI',   'G/GATCC'),
    ('HinDIII', 'A/AGCTT'),
    ('MspI',    'C/CGG'),
    ('MseI',    'T/TAA')
    ]}

#
# set the restriction enzyme class and related variables
class RestrictionEnzyme:
    def __init__(self, enzyme_name):
        e = known_enzymes[enzyme_name.lower()]
        self.name = e[0]
        self.cutsite = e[1].replace('/', '')
        remainder_length = max([ len(part) for part in e[1].split('/') ])
        self.remainder = self.cutsite[len(self.cutsite)-remainder_length:]
    def olap_len(self):
        return 2 * len(self.remainder) - len(self.cutsite)

#
# set the library options class and related variables
# class library_opts:
#     def __init__(self, library_type, renz_1, loci_overlap_bp,
#             renz_2=None, insert_min=None, insert_max=None, insert_mu=None, insert_sigma=None):
#         self.type = library_type            # library type (ddRAD, sdRAD)
#         self.renz_1 = renz_1                # name of first restriction enzyme
#         self.olap_bp = loci_overlap_bp
#         self.renz_2 = renz_2
#         self.ins_min = insert_min
#         self.ins_max = insert_max
#         self.ins_mu = insert_mu
#         self.ins_sig = insert_sigma
class LibraryOptions:
    def __init__(self, library_type='baird', renz_1='sbfI', insert_mu=350, insert_sigma=30, min_distance=500):
        self.type = library_type                    # library type (ddRAD, sdRAD (aka baird))
        self.renz_1 = RestrictionEnzyme(renz_1)     # name of first restriction enzyme
        self.ins_mu = insert_mu                     # insert size mean
        self.ins_sig = insert_sigma                 # insert size standard deviation
        self.min_dist = min_distance                # mininum inter-locus distance
        # TO DO: add proper assert statements for the classes

#
# Function to find RAD loci in a chromosome sequence.
# Returns a list containing all the cutsite positions for a given sequence
def find_loci(chrom_name, chrom_sequence, library_options=LibraryOptions(), log_f=None):
    enz = library_options.renz_1
    raw_cuts = [ match.start() for match in re.finditer(enz.cutsite, chrom_sequence) ]
    # Filter cutsites
    kept_cutsites = []
    for i, cut in enumerate(raw_cuts):
        # Define locus boundary variables
        cutsite_first = cut
        cutsite_last  = cutsite_first + len(enz.cutsite) - 1
        forward_first = cutsite_first + (len(enz.cutsite) - len(enz.remainder))
        forward_last  = forward_first + 1000 - 1
        reverse_last  = cutsite_first + len(enz.remainder) - 1
        reverse_first = reverse_last - 1000 + 1
        min_distance  = library_options.min_dist
        status = None
        # Check if the cutsite is good.
        if reverse_last + 1 <= 1000 or forward_last + 1 >= len(chrom_sequence):
            # too close to chromosome end
            status = 'rm_chrom_end'
        elif i > 0 and cutsite_first - raw_cuts[i-1] < min_distance - enz.olap_len():
            # too close to another cutsite
            status = 'rm_too_close'
        elif i < len(raw_cuts) - 1 and raw_cuts[i+1] - cutsite_first < min_distance - enz.olap_len():
            # too close to another cutsite
            status = 'rm_too_close'
        else:
            status = 'kept'
            kept_cutsites.append(cut)
        # Write into log file
        if log_f is not None:
            log_f.write('{}\t{}\t{}\t{}\n'.format(
                chrom_name,
                cutsite_first,
                cutsite_last,
                status))
    return kept_cutsites

#
# Extract reference RAD loci from reference genome
# Returns dictionary of all loci ID and positions
# Also writes reference RAD loci fasta and statistics file
def extract_reference_rad_loci(genome_dict, out_dir, library_options=LibraryOptions()):
    # Check for class types and directories.
    assert type(genome_dict) == dict
    out_dir = out_dir.rstrip('/')
    if not os.path.exists(out_dir):
        os.mkdir(out_dir)
    elif not os.path.isdir(out_dir): # or not os.path.readable(out_dir):
        sys.exit('oops')
    # Open output FASTA and stats file.
    enz = library_options.renz_1
    fa_f = gzip.open('{}/reference_rad_loci_{}.fa.gz'.format(out_dir, enz.name), 'wt')
    stats_log = gzip.open('{}/reference_rad_loci_{}.stats.gz'.format(out_dir, enz.name), 'wt')
    stats_log.write('#chrom_id\tcut_pos_start\tcut_pos_end\tcutsite_status\n')
    # Loci ID information
    cuts_dict = dict()
    loc_num = 0
    # Loop throught chromosomes
    for chrom in sorted(genome_dict.keys()):
        # Find cutsites in that chromosome.
        cuts_dict[chrom] = find_loci(chrom, genome_dict[chrom], library_options=LibraryOptions(), log_f=stats_log)
    # Determine total number of kept cutsites
    total_cuts = sum([ len(cuts_dict[chrom]) for chrom in genome_dict.keys() ])
    # Create dictionary of all reference RAD loci
    loci_dict = dict()
    # Loop throught chromosomes again and extract loci
    for chrom in sorted(genome_dict.keys()):
        chrom_loci = []   # Loci in this chromosomes.
        # Loop through cutsites and process
        for i, cut in enumerate(cuts_dict[chrom]):
            # Define locus boundary variables
            cutsite_first = cut
            cutsite_last  = cutsite_first + len(enz.cutsite) - 1
            forward_first = cutsite_first + (len(enz.cutsite) - len(enz.remainder))
            forward_last  = forward_first + 1000 - 1
            reverse_last  = cutsite_first + len(enz.remainder) - 1
            reverse_first = reverse_last - 1000 + 1
            # Write information for the reverse locus...
            # ...into the loci dictionary
            l_id = 't{{:0{}d}}n'.format(len(str(total_cuts))).format(loc_num)
            seq = rev_comp(genome_dict[chrom][ reverse_first : reverse_last + 1 ])
            this_locus = (l_id, cutsite_first, seq)
            chrom_loci.append(this_locus)
            # ...into a fasta file
            fa_f.write('>{} ref_pos={}:{}-{}\n{}\n'.format(
                l_id,
                chrom,
                reverse_first + 1,
                reverse_last + 1,
                seq
                ))
            # Write information for the forward locus...
            # ...into the loci dictionary
            l_id = 't{{:0{}d}}p'.format(len(str(total_cuts))).format(loc_num)
            seq = genome_dict[chrom][ forward_first : forward_last + 1 ]
            this_locus = (l_id, cutsite_first, seq)
            chrom_loci.append(this_locus)
            # ...into a fasta file
            fa_f.write('>{} ref_pos={}:{}-{}\n{}\n'.format(
                l_id,
                chrom,
                forward_first + 1,
                forward_last + 1,
                genome_dict[chrom][ forward_first : forward_last + 1 ]
                ))
            loc_num += 1
        loci_dict[chrom] = chrom_loci
    return loci_dict

# Default substitution matrix. Equal probabilities for all substitutions.
#                            A    C    G    T
def_substitution_matrix = [[0.0, 1/3, 1/3, 1/3], # A
                           [1/3, 0.0, 1/3, 1/3], # C
                           [1/3, 1/3, 0.0, 1/3], # G
                           [1/3, 1/3, 1/3, 0.0]] # T

# Class defining substitution probabilities
class MutationModel:
    def __init__(
            self,
            substitution_matrix = def_substitution_matrix,
            indel_prob = 0.01,                         # 1% indels
            ins_del_ratio = 1.0,                       # 1:1 insertions and deletions
            indel_model = lambda: numpy.poisson(...))
        sub_p = 1 - indel_prob                         # prob of a substitution
        del_p = indel_prob / (1 + ins_del_ratio)       # prob of a deletion
        ins_p = indel_prob - del_p                     # prob of an insertion
        m = substitution_matrix
        a, c, g, t = m[0], m[1], m[2], m[3]            # per nucleotide probs
        self.mutation_matrix = [
            (['C', 'G', 'T', 'I', 'D'],                # for ref = A
                [a[1]*sub_p, a[2]*sub_p, a[3]*sub_p, ins_p, del_p]),
            (['A', 'G', 'T', 'I', 'D'],                # for ref = C
                [c[1]*sub_p, c[2]*sub_p, c[3]*sub_p, ins_p, del_p]),
            (['A', 'C', 'T', 'I', 'D'],                # for ref = G
                [g[1]*sub_p, g[2]*sub_p, g[3]*sub_p, ins_p, del_p]),
            (['A', 'C', 'G', 'I', 'D'],                # for ref = T
                [t[1]*sub_p, t[2]*sub_p, t[3]*sub_p, ins_p, del_p])]
        self.indel_model = indel_model
    def mutate(self, ...):
        if nt == 'A':
            mut_pattern = self.mutation_matrix[0]
            random_choice(mut_pattern[0], mut_pattern[1])
            ...
        elif nt == 'C':
            ...
        elif nt == 'G':
            ...
        elif nt == 'T':
            ...
        else:
            assert nt in 'ACGT'



class SubstitutionProbs:
    def __init__(self, indel_p=0.01):
        i = indel_p    # Probability of an indel
        s = (1 - i)/3  # probability of a substitution
        self.alt_list = ['A', 'C', 'G', 'T', 'I', 'D', 'N']   # All possible alternative alleles
        self.A =        [0.0,  s,   s,   s,  i/2, i/2, 0.0]   # probabilities for the alternative alles to ref=A
        self.C =        [ s,  0.0,  s,   s,  i/1, i/2, 0.0]   # probs for ref = C
        self.G =        [ s,   s,  0.0,  s,  i/2, i/2, 0.0]   # probs for ref = G
        self.T =        [ s,   s,   s,  0.0, i/2, i/2, 0.0]   # probs for ref = T
        self.N =        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0]   # probs for ref =! ACGT
        # TO DO: allow for non-even substitution rates
    def alt_probs(self, ref):
        mut_probs = None
        if ref == 'A':
            mut_probs = self.A
        elif ref == 'C':
            mut_probs = self.C
        elif ref == 'G':
            mut_probs = self.G
        elif ref == 'T':
            mut_probs = self.T
        elif ref not in [ 'A', 'C', 'G', 'T' ]:
            mut_probs = self.N
        return mut_probs

#
# function to change nucleotides
#
def change_nuc(chrom_seq, position, subsitution_model=SubstitutionProbs()):
    ref = chrom_seq[position]
    mut_probs = subsitution_model.alt_probs(ref)
    alt = np.random.choice( subsitution_model.alt_list, p = mut_probs )
    # If regular substitution
    if alt in ['A' ,'C', 'G', 'T', 'N']:
        return ref, alt
    # If insertion
    elif alt == 'I':
        size = 0
        while size == 0:
            size = np.random.poisson(lam=1)
        insert = [ref]
        for i in range(size):
            n = random.choice('ACGT')
            insert.append(n)
        return ref, ''.join(insert)
    # If deletion
    elif alt == 'D':
        size = 0
        while size == 0:
            size = np.random.poisson(lam=1)
        d_end = pos+size+1
        if d_end <= len(seq):
            deletion = seq[pos:d_end]
            return deletion, ref
        else:
            deletion = seq[pos:len(seq)]
            return deletion, ref

# TO DO
# Function that from a locus "(id, cutsuite_pos, sequence)" can extract the start-stop position in the genome based on the enzyme
# Merge VCFs
# Extract Alleles



# def sim_chroms(...)
# def extract_loci(...)
# def sim_reads(...)
