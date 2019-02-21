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
def rev_comp(sequence):
    rev = []
    for nt in sequence.upper():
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
    # TODO: parallelize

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
        chrom_loci = []   # Loci in this chromosome.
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
            this_locus = (l_id, chrom, cutsite_first, seq)
            # TODO: turn this into a global list 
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
            indel_model = lambda: np.random.poisson(lam=1) ):
        sub_p = 1 - indel_prob                         # prob of a substitution
        del_p = indel_prob / (1 + ins_del_ratio)       # prob of a deletion
        ins_p = indel_prob - del_p                     # prob of an insertion
        m = substitution_matrix
        a, c, g, t = m[0], m[1], m[2], m[3]            # per nucleotide probs
        self.mutation_matrix = [
            (['C', 'G', 'T', 'I', 'D'],                # for ref = A
                [a[1]*sub_p, a[2]*sub_p, a[3]*sub_p, ins_p, del_p]),
            (['A', 'G', 'T', 'I', 'D'],                # for ref = C
                [c[0]*sub_p, c[2]*sub_p, c[3]*sub_p, ins_p, del_p]),
            (['A', 'C', 'T', 'I', 'D'],                # for ref = G
                [g[0]*sub_p, g[1]*sub_p, g[3]*sub_p, ins_p, del_p]),
            (['A', 'C', 'G', 'I', 'D'],                # for ref = T
                [t[0]*sub_p, t[1]*sub_p, t[2]*sub_p, ins_p, del_p]) ]
        self.indel_s = indel_model
    # Function to mutate reference allele
    def mutate(variant_position, chrom_sequence, self):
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
        # Check for indels in alternative alleles
        elif alt in ['I', 'D']:
            # If Insertion
            if alt == 'I':
                size = 0
                # Determine size of insertion
                while size == 0:
                    size = self.indel_s()
                insert = [ref]
                for i in range(size):
                    insert.append(random.choice('ACGT'))
                # Return return ref and insertion
                assert ''.join(insert) != None or len(''.join(insert)) >= 1
                return ref, ''.join(insert)
            # If Deletion
            elif alt == 'D':
                deletion = None
                # Determine size of deletion
                size = 0
                while size == 0:
                    size = self.indel_s()
                # Determine position where deletion ends in sequence
                del_end = variant_position + size + 1
                # What if the mutation is on the last bp? Change to random substitution. This is unlikely, but its an important fix to have.
                if variant_position == len(chrom_sequence)-1:
                    deletion = ref
                    while ref == deletion:
                        ref = random.choice(nucleotides)
                # For all other "normal" cases...
                if del_end <= len(chrom_sequence):
                    deletion = chrom_sequence[variant_position:del_end]
                else:
                    deletion = chrom_sequence[variant_position:len(chrom_sequence)]
                # Return deletion and ref
                return deletion, ref

#
# Function to merge msprime VCFs into master VCF
#
def merge_vcf(genome_dict,                       # Genome dictionary
              msp_vcf_dir,                       # Directory containing msprime VCFs
              out_dir,                           # Directory to save master VCF
              mutation_model=MutationModel() ):  # Mutation model class
    msp_vcf_dir = msp_vcf_dir.rstrip('/')
    out_dir = out_dir.rstrip('/')
    if not os.path.exists(out_dir):
        os.mkdir(out_dir)
    elif not os.path.isdir(out_dir):# or not os.path.readable(out_dir):
        sys.exit('oops')
    # open output file
    out_f = gzip.open('{}/ri_master.vcf.gz'.format(out_dir), 'wt')
    # work on the vcf header
    out_f.write('##fileformat=VCFv4.2\n##source=RADinitio - merge_vcf()\n##FILTER=<ID=PASS,Description="All filters passed">\n')
    for chrom in sorted(genome_dict.keys()):
        out_f.write('##contig=<ID={},length={}>\n'.format(chrom,len(genome_dict[chrom])))
    out_f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    # Loop throught chromosomes
    for chr_i, chrom in enumerate(sorted(genome_dict.keys())):
        # Extract working sequence
        seq = genome_dict[chrom]
        prev_pos = 0
        # Open msprime VCF
        for line in gzip.open('{}/{}.vcf.gz'.format(msp_vcf_dir, chrom), 'rt'):
            # Extract vcf header
            msp = []
            iden = []
            # Process sample IDs
            if line[0] == '#':
                if line[0:6] == '#CHROM' and chr_i == 0:
                    fields = line.strip('\n').split('\t')
                    for f in fields:
                        if f[0:3] == 'msp':
                            msp.append(f)
                        else:
                            iden.append(f)
                    # Determine pad size based on the length of largest sample number
                    pad = '0{}d'.format(len(msp[-1][4:]))
                    for m in range(len(msp)):
                        iden.append('msp_' + str(format(m, pad)))
                    out_f.write('\t'.join(iden)+'\n')
                continue
            # Process alleles
            fields = line.strip('\n').split('\t')
            pos = int(fields[1]) - 1 # 0-based position of the SNP in the reference sequence
            # In case any simulated positions are larger than the reference chromosome...
            if pos >= len(seq):
                break
            fields[0] = chrom # chromosome ID
            # Remove variants if they are overlapping with indel sizes
            if pos <= prev_pos:
                continue
            # determine the new sequences of the reference and alternative alleles
            fields[3], fields[4] = MutationModel.mutate(pos, seq, mutation_model)
            # If we are dealing with an indel, increase the prev_pos value.
            if len(fields[3]) > 1 or len(fields[4]) > 1:
                prev_pos = pos + len(fields[3])
            # Remove Ns
            if fields[3] == 'N':
                continue
            # Write new VCF line
            out_f.write('\t'.join(fields)+'\n')

#
# Set the Variant class and related variables
# Structure: (chrom1, 50125, A, T, 1101100010)
# TODO: change chrom to locus id
class Variant:
    def __init__(self, chromosome, position_bp, ref_allele, alt_allele, genotypes):
        self.chrom = chromosome
        self.pos  = position_bp
        self.ref  = ref_allele
        self.alt  = alt_allele
        self.geno = genotypes
        # Function to extract specific genotype from 'geno' string
        def get_genotype(self, sample_i, allele_n):
            assert allele_n in [0, 1]
            return int(self.geno[ (sample_i * 2) + allele_n ])


#
# Function to find and filter the RAD variants based on cutsite information
def filter_rad_variants(loci_dict, m_vcf_dir, library_opts=LibraryOptions()):
    m_vcf_pdir = m_vcf_pdir.rstrip('/')
    # TODO: record all loci positions from the loci dict/dict, define all the RAD positions
    # TODO: create dictionary for all the positions in the chromosome { chromomes : { position : [locus_id] } } Beware cutsites
    # TODO: ignore allele dropout
    # Open master VCF
    curr_chrom = None
    for line in gzip.open('{}/ri_master.vcf.gz'.format(m_vcf_pdir), 'rt'):
        if line[0] == '#':
            # Skip comment and metadata lines
            # TODO: some extra information might be extracted later
            continue
        else:
            fields = line.strip('\n').split('\t')
            chrom = fields[0]
            pos = int(fields[1]) - 1
            # if chrom not in dict or pos not in dict[chrom]
            #     continue
            # Extract locus ID and convert pos to RAD based
            # TODO: filter SNPs based on the cutsites (check above)
            genotypes = []
            for i in range(9, len(fields)):
                genotypes.append(fields[i][0])
                genotypes.append(fields[i][2])
            # (chrom, pos1, A, T, gt1gt2gt3gt4)
            # TODO: change chrom to locus id
            variant = Variant(chrom,
                              int(field[1]),
                              fields[3],
                              fields[4],
                              ''.join(genotypes))



















#
# Function to extract RAD loci
cut_i = 1000 - len(enz.remainder)
for sam_i, sam in enumerate(samples):
    print(elapsed(), '- Extracting Sample:', sam_i, flush=True)

    outpath = args.outd+sam+'.fa.gz'
    out = gzip.open(outpath, 'wt')

    loc_num = 0                       # Loci number (ID) continuous across all chromosomes
    for chrom in CHROMS:
        curr_snps = []                # List of current snps (in loci)
        csnps_index = 0               # Index of the current SNP in the list
        cuts = CUTS[chrom]            # Contains the list of cut sites for that chromosome
        seq = GENOME[chrom]           # Contains sequence for that chromosome
        variants = SNPS[chrom]        # Contains the list of variants for that chromosome

        for cuts_i, cut in enumerate(cuts):
            #
            # Define locus boundary variables
            #
            cutsite_first = cut
            cutsite_last  = cutsite_first + len(enz.cutsite) - 1
            forward_first = cutsite_first + (len(enz.cutsite) - len(enz.remainder))
            forward_last  = forward_first + 1000 - 1
            reverse_last  = cutsite_first + len(enz.remainder) - 1
            reverse_first = reverse_last - 1000 + 1

            # skip loci if the reference contains Ns
            if 'N' in seq[ reverse_first : forward_last + 1 ]:
                continue

            # remove SNPs from previous loci from list
            while len(curr_snps) > 0 and curr_snps[0][0] < reverse_first:
                curr_snps = curr_snps[1:]

            # go over new snps
            while csnps_index < len(variants) and variants[csnps_index][0] < reverse_first:
                csnps_index += 1
            while csnps_index < len(variants) and variants[csnps_index][0] < forward_last + 1:
                curr_snps.append(variants[csnps_index])
                csnps_index += 1

            #
            # If this is the first sample, write to the RAD-seq FASTA & VCF files.
            #
            if sam_i == 0:

                # Write the FASTA file.
                fa_f.write('>t{:05d}n ref_pos={}:{}-{}\n{}\n'.format(
                    loc_num,
                    chrom,
                    reverse_first + 1,
                    reverse_last + 1,
                    rev_comp(seq[ reverse_first : reverse_last + 1 ])
                    ))

                fa_f.write('>t{:05d}p ref_pos={}:{}-{}\n{}\n'.format(
                    loc_num,
                    chrom,
                    forward_first + 1,
                    forward_last + 1,
                    seq[ forward_first : forward_last + 1 ]
                    ))

                # Write the VCF file.
                # VCF format is:
                # CHROM  POS  ID  REF  ALT  QUAL  FILTER  INFO  FORMAT  sam_0  sam_1  sam_2  ...

                # Find variants that modify the cutsite, if any.
                cutsite_gts = None
                cutsite_variants = []
                for snp in curr_snps:
                    if snp[0] >= cutsite_first and snp[0] < cutsite_last + 1:
                        cutsite_variants.append(snp)
                    elif snp[0] < cutsite_first and snp[0] + len(snp[1]) > cutsite_first:
                        # deletion upstream of the cutsite
                        cutsite_variants.append(snp)
                if cutsite_variants:
                    cutsite_gts = ['0' for i in range(len(cutsite_variants[0][3]))]
                    for v in cutsite_variants:
                        for i, allele in enumerate(v[3]):
                            if allele != '0':
                                assert allele == '1'
                                cutsite_gts[i] = '1'
                    cutsite_gts = ''.join(cutsite_gts)

                # Negative-strand locus.
                if cutsite_gts:
                    # Write a <DEL> variant.
                    vout.write('t{loc:05d}n\t1\t.\t{ref}\t<DEL>\t.\tPASS\tref_pos={chr}:{pos}\tGT'.format(
                        loc = loc_num,
                        ref = seq[reverse_last],
                        chr = chrom,
                        pos = reverse_last + 1    # (This is actually the position of the locus.)
                        ))
                    for i, gt in enumerate(cutsite_gts):
                        if i % 2 == 0:
                            vout.write('\t{}|{}'.format(gt, cutsite_gts[i+1]))
                    vout.write('\n')

                for snp in curr_snps[::-1]:
                    if snp[0] >= cutsite_first or snp[0] + len(snp[1]) - 1 >= cutsite_first:
                        # This variant is in the positive locus or affects the cutsite; skip it.
                        continue

                    # Reverse complement ref & alt.
                    pos = snp[0]
                    ref = snp[1]
                    alt = snp[2]
                    if len(ref) > 1:
                        # deletion
                        assert len(alt) == 1
                        pos += len(ref)
                        ref = ref[1:] + seq[snp[0] + len(ref)]
                    elif len(alt) > 1:
                        # insertion
                        pos += 1
                        alt = alt[1:] + seq[snp[0] + 1]
                    ref = rev_comp(ref)
                    alt = rev_comp(alt)

                    # Add the 'downstream of deletion' i.e. 'dropout' allele (if the cutsite varies).
                    if cutsite_gts:
                        alt += ',*'

                    vout.write('t{loc:05d}n\t{col}\t.\t{ref}\t{alt}\t.\tPASS\tref_pos={chr}:{pos}\tGT'.format(
                        loc = loc_num,
                        col = reverse_last - pos + 1,
                        ref = ref,
                        alt = alt,
                        chr = chrom,
                        pos = pos + 1
                        ))
                    for i, gt in enumerate(snp[3]):
                        if i % 2 == 0:
                            if not cutsite_gts or cutsite_gts[i:i+2] == '00':
                                gt = '\t{}|{}'.format(gt,snp[3][i+1]) # N.B. len(snp[3]) should be even.
                            elif cutsite_gts[i:i+2] == '01':
                                gt = '\t{}|2'.format(gt)
                            elif cutsite_gts[i:i+2] == '10':
                                gt = '\t2|{}'.format(snp[3][i+1])
                            else:
                                assert cutsite_gts[i:i+2] == '11'
                                gt = '\t2|2'
                            vout.write(gt)
                    vout.write('\n')

                # Positive-strand locus.
                # Same as for the negative-strand locus, except the offsets are simpler.
                if cutsite_gts:
                    vout.write('t{loc:05d}p\t1\t.\t{ref}\t<DEL>\t.\tPASS\tref_pos={chr}:{pos}\tGT'.format(
                        loc = loc_num,
                        ref = seq[forward_first],
                        chr = chrom,
                        pos = forward_first + 1
                        ))
                    for i, gt in enumerate(cutsite_gts):
                        if i % 2 == 0:
                            vout.write('\t{}|{}'.format(gt, cutsite_gts[i+1]))
                    vout.write('\n')

                for snp in curr_snps:
                    if snp[0] < cutsite_last + 1:
                        continue

                    vout.write('t{loc:05d}p\t{col}\t.\t{ref}\t{alt}\t.\tPASS\tref_pos={chr}:{pos}\tGT'.format(
                        loc = loc_num,
                        col = snp[0] - forward_first + 1,
                        ref = snp[1],
                        alt = (snp[2] + ',*') if cutsite_gts else snp[2],
                        chr = chrom,
                        pos = snp[0] + 1
                        ))
                    for i, gt in enumerate(snp[3]):
                        if i % 2 == 0:
                            if not cutsite_gts or cutsite_gts[i:i+2] == '00':
                                gt = '\t{}|{}'.format(gt,snp[3][i+1]) # N.B. len(snp[3]) should be even.
                            elif cutsite_gts[i:i+2] == '01':
                                gt = '\t{}|2'.format(gt)
                            elif cutsite_gts[i:i+2] == '10':
                                gt = '\t2|{}'.format(snp[3][i+1])
                            else:
                                assert cutsite_gts[i:i+2] == '11'
                                gt = '\t2|2'
                            vout.write(gt)
                    vout.write('\n')

            #
            # Write both alleles.
            #
            for allele in [0, 1]:

                # create copy of the locus
                copy = list(seq[ reverse_first : forward_last + 1 ])
                cut_shift = 0             # cutsite position shift after indels

                ref_l = len(copy)         # length of reference sequence (for CIGAR purposes)
                mat_l = 0                 # last match position (for CIGAR purposes)
                cigar = []                # list containing the CIGAR operations

                for s_i, snp in enumerate(curr_snps):
                    geno = int(snp[3][ (sam_i * 2) + allele ])
                    pos = snp[0] - reverse_first
                    ref = snp[1]
                    alt = snp[2]
                    if geno == 1:

                        mat_s = pos + 1  # start match position (for CIGAR purposes)

                        if len(ref) == 1 and len(alt) == 1:
                            # substitution
                            copy[pos] = alt

                        elif len(ref) > 1:
                            # deletion
                            if pos < cut_i:
                                cut_shift -= len(ref) - 1
                            for r in range(len(ref) - 1):
                                d_i = pos + r + 1
                                if d_i < ref_l:
                                    copy[d_i] = ''

                            # For CIGAR
                            ind_l = len(ref) - 1
                            cigar.append('{:d}M'.format(mat_s - mat_l))
                            cigar.append('{:d}D'.format(ind_l))
                            mat_l = mat_s + ind_l

                        elif len(alt) > 1:
                            # insertion
                            copy[pos] = alt
                            if pos < cut_i:
                                cut_shift += len(alt) - 1

                            # For CIGAR
                            ind_l = len(alt) - 1
                            cigar.append('{:d}M'.format(mat_s - mat_l))
                            cigar.append('{:d}I'.format(ind_l))
                            mat_l = mat_s

                # fill the rest of the CIGAR
                if mat_l != ref_l:
                    cigar.append('{:d}M'.format(ref_l - mat_l))

                # remove allele if it has mutations in the cut site
                new = ''.join(copy)
                seq_cutsite = new[ cut_i + cut_shift : cut_i + cut_shift + len(enz.cutsite) ]
                if seq_cutsite != enz.cutsite:
                    continue

                # check CIGAR operations at the cutsite and create CIGAR for forward and reverse locus
                cig_f = []                      # cigar for forward locus
                cig_r = []                      # cigar for reverse locus
                cnt = 0
                split = False                   # check if cigar has been split
                discard = False                 # check if locus needs to be discarded
                for cig in cigar:
                    size = int(cig[:-1])
                    cig_operation = cig[-1]
                    # do not count size of indels
                    if cig_operation != 'I':
                        cnt += size
                    # if before the split (cutsite)
                    if cnt <= cut_i:
                        cig_r.append(cig)
                    # if after the split (cutsite)
                    elif cnt > cut_i:
                        # check the integrity of the cutsite
                        if split == False:
                            if cnt < (cut_i + 1 + 7):
                                # if the operation does not cover the whole cutsite
                                discard = True
                                break

                            if cig_operation != 'M':
                                # if the operation is not a match
                                discard = True
                                break

                            # if cutsite is intact, split CIGAR
                            cig_f.append('{:d}{}'.format(
                                ((cnt - cut_i) - (len(enz.cutsite) - len(enz.remainder)) ),
                                cig_operation))
                            cig_r.append('{:d}{}'.format(
                                (size - (cnt - cut_i) + len(enz.remainder) ),
                                cig_operation))
                            split = True
                        # add the other matches into the forward cigar
                        elif split == True:
                            cig_f.append(cig)

                if discard == True:
                    continue

                # split into forward and reverse locus
                f_locus = new[ cut_i + cut_shift + (len(enz.cutsite) - len(enz.remainder)) : ]
                r_locus = rev_comp(new[ : cut_i + cut_shift + len(enz.remainder) ])

                # print RAD loci with changed SNPs - forward locus
                out.write('>t{:05d}p:{}:a{:d} cig={}\n'.format(loc_num, sam, (allele + 1), ''.join(cig_f)))
                out.write('{}\n'.format(f_locus))

                # print RAD loci with changed SNPs - reverse locus
                out.write('>t{:05d}n:{}:a{:d} cig={}\n'.format(loc_num, sam, (allele + 1), ''.join(cig_r[::-1])))
                out.write('{}\n'.format(r_locus))

            loc_num += 1

# TO DO
# Function that from a locus "(id, cutsuite_pos, sequence)" can extract the start-stop position in the genome based on the enzyme
# Extract Alleles



# def sim_chroms(...)
# def extract_loci(...)
# def sim_reads(...)
