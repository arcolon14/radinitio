#! /usr/bin/env python3

import random, gzip, time, math, sys, optparse, os, multiprocessing
import numpy as np
from scipy.stats import poisson, binom

starttime = time.time()
def elapsed():
    return '{:.2f}'.format(time.time()-starttime)

# Reverse compliment a sequence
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
        else:
            rev.append('N')
    return ''.join(rev[::-1])

# Split CIGAR string into CIGAR list
def split_cigar (cigar):
    splitcig = []
    prev = 0
    for i, c in enumerate(cigar):
        if c in ('M', 'I', 'D'):
            splitcig.append(cigar[prev:i+1])
            prev=i+1
    return splitcig

#
# Extracts a read CIGAR from its locus CIGAR.
#
def extract_cigar(cigar, start, read_len):
    # Convert CIGAR from CIGAR string to CIGAR list
    cig_l = split_cigar(cigar)
    cig_n = []
    ref_consumed = 0
    read_consumed = 0

    for op in cig_l:
        type = op[-1]
        if not type in ('M','D','I'):
            raise Exception('MDI')
        size = int(op[:-1])

        # Fast forward to the read region.
        if len(cig_n) == 0:
            if type == 'M':
                if ref_consumed + size <= start:
                    ref_consumed += size
                    continue
                elif ref_consumed < start:
                    consume = start - ref_consumed
                    ref_consumed += consume
                    size -= consume
            if type == 'D':
                start += size
                ref_consumed += size
                continue
            elif type == 'I':
                start -= size
                if ref_consumed <= start:
                    continue
                else:
                    size = ref_consumed - start

            if ref_consumed > 0:
                cig_n.append('{}H'.format(ref_consumed))

        # Write the cigar operations within the reads.
        if type == 'M':
            consume = min(size, read_len - read_consumed)
            cig_n.append('{}M'.format(consume))
            read_consumed += consume
            ref_consumed += consume
        elif type == 'D':
            cig_n.append(op)
            ref_consumed += size
        elif type == 'I':
            consume = min(size, read_len - read_consumed)
            cig_n.append('{}I'.format(consume))
            read_consumed += consume

        # Break after the read.
        if read_consumed == read_len:
            if ref_consumed < 1000:
                cig_n.append('{}H'.format(1000 - ref_consumed))
            break
        else:
            assert read_consumed < read_len

    return cig_n

# Dictionary with mutation combinations
mutations_comb = {
    'A' : ['C','G','T'],
    'C' : ['A','G','T'],
    'G' : ['A','C','T'],
    'T' : ['A','C','G']}

#
# Function to add sequencing errors to a sequence.
# `err_probs` should be a `(big_int, [int_thresholds])`
#
def seq_error(seq, err_probs):
    assert len(err_probs[1]) == len(seq)
    lseq = list(seq)
    rdm = np.random.randint(err_probs[0], size=len(seq))
    for i in range(len(seq)):
        if rdm[i] < err_probs[1][i]:
            lseq[i] = mutations_comb[lseq[i]][np.random.randint(3)]
    return ''.join(lseq)

# sample and process a template molecule from all available alleles
def sample_a_template(alleles, ins_mean, ins_stdev, read_len):
    allele = random.choice(alleles)
    insert_len = 0
    while not read_len <= insert_len <= len(allele[1]):
        insert_len = int(np.random.normal(ins_mean, ins_stdev))
    return allele, insert_len

# generate new name for a sampled template
def build_base_template_name(allele, insert_len, read_len, clone_i):
    # produce read name
    fields = allele[0].split(' ')
    assert fields[1].startswith('cig=')
    cigar = fields[1][len('cig='):]
    fw_read_cig = ''.join( extract_cigar(cigar, 0, read_len) )
    rev_read_cig = ''.join( extract_cigar(cigar, (insert_len - read_len), read_len)[::-1] )
    name = '{}:cig1={}:cig2={}:{}'.format(fields[0], fw_read_cig, rev_read_cig, clone_i + 1)
    return name

# function to generate template molecule (sheared allele sequence)
# Simulate sequencing process for a given read pair
def sequence_read_pair(allele, insert_len, read_len, err_probs):
    fw_read = seq_error(allele[1][:read_len], err_probs)
    rev_read = rev_comp(seq_error(allele[1][(insert_len - read_len):insert_len], err_probs))
    return fw_read, rev_read

# Determine number of desired reads to obtain a coverage
def target_reads(n_alleles, coverage):
    n_reads = (n_alleles // 2) * coverage
    return int(n_reads)

# Determine number of per-clone PCR duplicates (size of clone)
def simulate_pcr(pcr_cycles):
    duplicates = 1
    #p = 0.5       # Probability of duplicating a read
    p = 0.0
    while not 0.0 < p < 1.0:
        p = np.random.normal(0.45, 0.2)    # Model from Best et al. 2015 (0.45, 0.2)
    for i in range(pcr_cycles):
        for x in range(duplicates):
            copy = np.random.binomial(1, p)
            duplicates += copy
    return duplicates

# Overall distribution of PCR duplicates
#  This will determine clone size and frequency (probability)
#  Structure: Cpn, where p is the frequency of a clone of size n
#     [ Cp0, Cp1, Cp2, Cp3, Cp4, ... ]
def get_library_clone_size_distribution(pcr_cycles, n_sims=1000):
    clone_histogram = {}
    for i in range(n_sims):
        clone_size = simulate_pcr(pcr_cycles)
        clone_histogram.setdefault(clone_size, 0)
        clone_histogram[clone_size] += 1
    max_size = max(clone_histogram.keys())
    for i in range(max_size+1):
        clone_histogram.setdefault(i, 0)
    clone_histogram = [ clone_histogram[i] / n_sims for i in range(max_size+1) ]
    return clone_histogram

# 
# Function to log convert the size clases of the amplified clone size distribution
# Converting the distribution will collapse size classes, decreasing the size of the distribution and improving efficiency
def log_convert_ampl_clone_dist(ampl_clone_size_distrib, base):
    # generate empy distribution of size x, where x is the log of the biggest clone in the original distribution
    log_ampl_clone_size_distrib = [ 0.0 for i in range(math.floor(math.log(len(ampl_clone_size_distrib), base))+1) ]
    for i, prob in enumerate(ampl_clone_size_distrib):
        if i > 0:
            log_i = math.floor(math.log(i, base))
            log_ampl_clone_size_distrib[log_i] += prob

    return log_ampl_clone_size_distrib

#
# Function to determine the clone sizes within a clone class
# log_i = is the log-transform of a clone size
def get_sizes_in_clone_class(log_i, base):
    assert log_i >= 0
    clones_in_class = []
    # ID of the clone class of interest
    class_id = math.ceil(np.power(base, log_i))
    # ID of next clone class - upper boundary
    next_class = math.ceil(np.power(base, log_i+1))
    # ID of previous clone class - lower boundary
    prev_class = math.ceil(np.power(base, log_i-1))
    # Iterate over the boundaries
    for i in range(prev_class, next_class+1):
        lg = math.floor(math.log(i, base))
        bi = math.ceil(np.power(base, lg))
        # check if clones are equal to our clone class id
        if bi == class_id:
            clones_in_class.append(i)
    # Return a list if all clone sizes in the class
    return clones_in_class

#
# Calculate number of starting templates
#
def total_molecules_per_sample(insert_bp, dna_ng, n_samples, frac_rad_molecules=0.001):
    # The fraction of "good" RAD molecules when amplifying library. 
    # Takes into account frequency of cuts, size selection, adapters, etc. 
    avog = 6.022e23
    nuc_w = 660
    total_molecules = (( dna_ng * avog ) / ( insert_bp * 1e9 * nuc_w)) * frac_rad_molecules
    return int(total_molecules//n_samples)

#
# Total number of amplified molecules obtaining during the PCR amplification process
#
def get_total_amplified_molecules(ampl_clone_size_distrib, n_templates, base):
    total_amplified_molecules = 0.0
    for log_i, prob in enumerate(ampl_clone_size_distrib):
        clone_size = math.ceil(np.power(base, log_i))
        total_amplified_molecules += clone_size * prob
    total_amplified_molecules *= n_templates
    return int(total_amplified_molecules)

#
# Calculate number of mutated nodes in PCR clone tree
#
def mutated_node_freq(n_nodes):
    # 0 and 1 can never have mutations
    if n_nodes <= 1:
        return 0
    else:
        # List storing the nodes count
        #   [no_mutations, mutations]
        nodes_cnt = [0, 0]
        # edges are the number of sucessful amplification reactions
        n_edges = n_nodes - 1
        # Mutations appear on a random edge
        edge_with_mut = np.random.randint(n_edges)
        nodes_cnt[1] = 1
        nodes_cnt[0] = edge_with_mut + 1
        # Determine if later reactions stem from mutated node
        while (nodes_cnt[1] + nodes_cnt[0]) < n_nodes:
            # Prob of new mutated node
            p = nodes_cnt[1] / (nodes_cnt[1] + nodes_cnt[0])
            # Prob of new non-mutated node
            q = 1 - p
            # Select if new node is mutated (1) or not (0)
            i = np.random.choice([1, 0], p=[p, q])
            nodes_cnt[i] += 1 

        # Return number of mutated nodes in the tree
        return nodes_cnt[1]

#
# Calculate the probability of obtaining no mutations in a given clone size
#
def prob_pcr_no_error(ampl_clone_size, read_len, pol_error):
    if ampl_clone_size <= 1:
        return 1.0
    else:
        p_no_err_read = (1 - pol_error) ** ((ampl_clone_size - 1) * (read_len * 2))
        return p_no_err_read

#
# Generate distribution of per clone probabilities of no error
#   Structure:  { clone_size0 : error_prob0, clone_size1 : error_prob1, ... }
#
def per_clone_no_error_prob_dist(read_len, largest_clone,  pol_error=4.4e-7):
    # pol_error default is the fidelity of Phusion HF Pol (per bp, per CPR cycle)
    per_clone_no_error = { i : prob_pcr_no_error(i, read_len, pol_error) for i in range(largest_clone+1) }
    # Return dictionary of clone sizes and their corresponding error probabilities
    return per_clone_no_error

#
# Generate distribution of per clone probabilities of no error
#   Structure:  { clone_size0 : error_prob0, clone_size1 : error_prob1, ... }
#
def per_clone_no_error_prob_log_dist(read_len, log_ampl_clone_size_distrib, base, pol_error=4.4e-7):
    # pol_error default is the fidelity of Phusion HF Pol (per bp, per CPR cycle)
    per_clone_no_error = {}
    for i in range(len(log_ampl_clone_size_distrib)):
        clone_size_class = math.ceil(np.power(base, i))
        per_clone_no_error[i] = prob_pcr_no_error(clone_size_class, read_len, pol_error)
    # Return dictionary of log of clone sizes classes and their corresponding error probabilities
    return per_clone_no_error

#
# Per clone size, generate a distribution of the frequency of nodes with mutation
#   Structure: { clone_size0 : [ p0 ],
#                clone_size1 : [ p0, p1 ], ...,
#                clone_sizen : [ p0, p1, p2, ..., pn ] }
#          n = largest_clone size. 
def generate_mut_node_distrib(largest_clone, max_iter):
    # largest clone is the max number of molecules possibly generated in a clone
    # Maximum number of iterations used to generate the distribution
    mut_node_dist = {}
    # Iterate over all clone sizes
    for clone_size in range(largest_clone+1):
        # Iterate and keep tally of the mutated nodes generated
        clone_error_dist = { i : 0 for i in range(clone_size + 1) }
        for i in range(max_iter):
            n_mut = mutated_node_freq(clone_size)
            clone_error_dist[n_mut] += 1
        # Convert tally to frequency list
        mut_freq = [ clone_error_dist[i]/max_iter for i in range(clone_size + 1) ]
        # Store in mut_node_dist dictionary
        mut_node_dist[clone_size] = mut_freq
    
    return mut_node_dist

#
# Per clone size, generate a distribution of the frequency of nodes with mutation
#   Structure: { clone_size0 : [ p0 ],
#                clone_size1 : [ p0, p1 ], ...,
#                clone_sizen : [ p0, p1, p2, ..., pn ] }
#          n = largest_clone size.
def generate_mut_node_log_distrib(log_ampl_clone_size_distrib, base, max_iter):
    # Empty dictionary to hold the error distributions for all clone size classes
    mut_node_dist = { log_i : None for log_i in range(len(log_ampl_clone_size_distrib))}
    # Iterate over the size classes
    for i in range(len(log_ampl_clone_size_distrib)):
        clone_size = math.ceil(np.power(base, i))
        # Iterate and keep tally of the mutated nodes generated
        clone_error_dist = { c : 0 for c in range(clone_size + 1) }
        for rx in range(max_iter):
            n_mut = mutated_node_freq(clone_size)
            clone_error_dist[n_mut] += 1
        # Convert tally to frequency list
        mut_freq = [ clone_error_dist[j]/max_iter for j in range(clone_size + 1) ]
        # Store in mut_node_dist dictionary
        mut_node_dist[i] = mut_freq

    return mut_node_dist

#
# New distribution containing the adjusted mutated molecule distribution
# Merges `per_clone_no_error_prob_log_dist` and `generate_mut_node_log_distrib`
#   Structure: { clone_size0 : [ p0 ],
#                clone_size1 : [ p0, p1 ], ...,
#                clone_sizen : [ p0, p1, p2, ..., pn ] }
#          n = largest_clone size class
def adjust_dist_of_ampl_errors(clone_no_error_prob, mut_node_dist):
    adj_error_dist = {}
    for clone_size in mut_node_dist:
        # Probabililty of no mutation, value for having 0 mutations in that clone
        prob_no_mut = clone_no_error_prob[clone_size]

        # new dist per clone, starts with values of mut_node_dist for that clone
        per_clone_adj = list()
        # Iterate over error sizes in that clone
        for i, freq in enumerate( mut_node_dist[clone_size]):
            # probability of having zero mutations in clone
            if i == 0:
                per_clone_adj.append(prob_no_mut)
            # Adjust probabilities for cases with errors
            else:
                per_clone_adj.append(freq * (1 - prob_no_mut))
        # Populate the new adjusted distribution
        adj_error_dist[clone_size] = per_clone_adj
    
    return adj_error_dist

#
# Generate a single distribution containing both PCR error and duplicates by
# applying the following formula:
# p(S=s^ES=r) = sum_a{ p(A=a) p(S=s|A=a) sum_e{ p(EA=e|A=a) p(ES=r|S=s^A=a^EA=e) }}
def generate_pcr_dups_error_distrib(ampl_clone_size_distrib, n_sequenced_reads, total_amplified_molecules, single_adj_error_distrib):
    seq_pcr_error_distrib = []
    # precompute the p(S=s|A=a)
    a_max = len(ampl_clone_size_distrib) - 1
    p_s_a = [None for a in range(a_max+1)]
    for a in range(1, a_max+1):
        p_s_a[a] = poisson.pmf(range(100), (n_sequenced_reads * a / total_amplified_molecules))
    p_s0 = None
    for s in range(100):
        seq_pcr_error_distrib.append([ None for r in range(s+1) ])
        # precompute the p(ES=r|S=s^A=a^EA=e)
        p_r_sae = [[None for e in range(a+1)] if a>0 else None for a in range(a_max+1)]
        for a in range(1, a_max+1):
            for e in range(a+1):
                p_r_sae[a][e] = binom.pmf(range(s+1), s, e/a)
        for r in range(s+1):
            p_sr = 0.0
            for a in range(1, a_max+1):
                sum_e = 0.0
                for e in range(a + 1):
                    p_e_a = single_adj_error_distrib[a][e]
                    sum_e += p_e_a * p_r_sae[a][e][r]
                p_sr += ampl_clone_size_distrib[a] * p_s_a[a][s] * sum_e
            if s == 0 :
                assert r == 0
                p_s0 = p_sr
                seq_pcr_error_distrib[0][0] = 0.0
            else:
                seq_pcr_error_distrib[s][r] = p_sr / (1 - p_s0)
        if s > 0 and sum(seq_pcr_error_distrib[s]) < 1e-3:
            break
    assert len(seq_pcr_error_distrib) > 1
    return seq_pcr_error_distrib

#
# Generate a single distribution containing both PCR error and duplicates by
# applying the following formula:
# p(S=s^ES=r) = sum_a{ p(A=a) p(S=s|A=a) sum_e{ p(EA=e|A=a) p(ES=r|S=s^A=a^EA=e) }}
def generate_pcr_dups_error_log_distrib(log_ampl_clone_size_distrib, n_sequenced_reads, total_amplified_molecules, single_adj_error_distrib, base):
    max_s = 100
    p_lim = 1e-6
    seq_pcr_error_distrib = []
    # precompute the p(S=s|A=a)
    a_classes = list(range(len(log_ampl_clone_size_distrib)))
    a_max = len(log_ampl_clone_size_distrib) - 1
    p_s_a = [None for log_a in a_classes]
    for log_a in a_classes:
        clone_class = math.ceil(np.power(base, log_a))
        p_s_a[log_a] = poisson.pmf(range(max_s), (n_sequenced_reads * clone_class / total_amplified_molecules))
    del clone_class    
    p_s0 = None
    for s in range(max_s):
        seq_pcr_error_distrib.append([ None for r in range(s+1) ])
        # precompute the p(ES=r|S=s^A=a^EA=e)
        # p_r_sae = [ [None for e in range(math.ceil(np.power(base, log_a)))] for log_a in a_classes ]
        p_r_sae = [ [None for e in range(math.ceil(np.power(base, log_a)))] if math.ceil(np.power(base, log_a))>0 else None for log_a in a_classes ]
        for log_a in a_classes:
            clone_class = math.ceil(np.power(base, log_a))
            for e in range(clone_class):
                p_r_sae[log_a][e] = binom.pmf(range(s+1), s, e/clone_class)
        # for P in p_r_sae:
            # print(P)
        del clone_class
        for r in range(s+1):
            p_sr = 0.0
            for log_a in a_classes:
                clone_class = math.ceil(np.power(base, log_a))
                sum_e = 0.0
                for e in range(clone_class):
                    p_e_a = single_adj_error_distrib[log_a][e]
                    sum_e += p_e_a * p_r_sae[log_a][e][r]
                p_sr += log_ampl_clone_size_distrib[log_a] * p_s_a[log_a][s] * sum_e
            if s == 0 :
                assert r == 0
                p_s0 = p_sr
                seq_pcr_error_distrib[0][0] = 0.0
            else:
                seq_pcr_error_distrib[s][r] = p_sr / (1 - p_s0)
        if s > 0 and sum(seq_pcr_error_distrib[s]) < p_lim:
            break
    assert len(seq_pcr_error_distrib) > 1
    return seq_pcr_error_distrib

#
# Sample from the merged sequencing clone size/error distribution and
# determine the properties of the sequenced clone
def determine_seq_clone_size_error(seq_clone_errors_freq, seq_clone_errors_vals):
    value_index = list(range(len(seq_clone_errors_vals)))
    seq_clone_index = np.random.choice(value_index, p=seq_clone_errors_freq)
    # First value is size of the clone
    clone_size = seq_clone_errors_vals[seq_clone_index][0]
    # Second value is number of mutated molecules in clone
    clone_error = seq_clone_errors_vals[seq_clone_index][1]
    return clone_size, clone_error

#
# Generate new sequence with a PCR mutation
#
def introduce_pcr_mutation(seq, rlen, insert_len):
    # Define forward and reverse read intervals within the sequence
    read_regions = list(range(0,rlen)) + list(range((insert_len - rlen), insert_len))
    # Choose a random position in sequence within the read regions
    pos = random.choice(read_regions)
    # Find alternative nucleotide for that position
    nuc = mutations_comb[seq[pos]][np.random.randint(3)]
    return seq[:pos] + nuc + seq[pos+1:]

#
# Iterate over a sample and simulate all reads
#
def process_sample(*args):
    if len(args) == 1:
        args = args[0]
    sample, opts, err_probs, seq_clone_errors_freq, seq_clone_errors_vals = args

    # Open output files.
    reads1_f = gzip.open('{}/{}.1.fa.gz'.format(opts.out_d, sample), 'wt')
    reads2_f = gzip.open('{}/{}.2.fa.gz'.format(opts.out_d, sample), 'wt')

    # Read in the loci.
    loci = [] # [ (header0, seq0), (header1, seq1), ... ]
    header = None
    for line in gzip.open('{}/{}.fa.gz'.format(opts.loci, sample), 'rt'):
        if line[0] == '>':
            header = line[1:-1]
        else:
            loci.append( ( header, line[:-1] ) )

    # Determine n_sequenced_reads for this sample
    n_sequenced_reads = target_reads(len(loci), opts.cov)

    # Loop through number or target reads and generate all reads
    remaining_reads = n_sequenced_reads
    clone_i = 0
    while remaining_reads > 0:
        # Sample a random template to start a clone
        allele, insert_len = sample_a_template(loci, opts.mean, opts.stdev, opts.rlen)
        base_name = build_base_template_name(allele, insert_len, opts.rlen, clone_i)
        # Determine size of clone and number of reads with mutations
        clone_size, n_mut_reads = determine_seq_clone_size_error(seq_clone_errors_freq, seq_clone_errors_vals)
        # iterate over clone size and process sequence into reads
        duplicate_i = 0
        # write sequences without error
        for i in range(clone_size - n_mut_reads):
            fw_read, rev_read = sequence_read_pair(allele, insert_len, opts.rlen, err_probs)
            reads1_f.write('>{}:{}/1\n{}\n'.format(base_name, duplicate_i+1, fw_read))
            reads2_f.write('>{}:{}/2\n{}\n'.format(base_name, duplicate_i+1, rev_read))
            duplicate_i += 1
        # write sequences with error
        if n_mut_reads > 0:
            mut_allele = (allele[0], introduce_pcr_mutation(allele[1], opts.rlen, insert_len))
            for i in range(n_mut_reads):
                fw_read, rev_read = sequence_read_pair(mut_allele, insert_len, opts.rlen, err_probs)
                reads1_f.write('>{}:{}/1\n{}\n'.format(base_name, duplicate_i+1, fw_read))
                reads2_f.write('>{}:{}/2\n{}\n'.format(base_name, duplicate_i+1, rev_read))
                duplicate_i += 1
        # Increate count of used clones
        clone_i += 1
        # Consume remaining reads
        remaining_reads -= clone_size

    #print('Sample \'{}\'...'.format(sample))
    #sys.stdout.flush()
    print('{} - Sample \'{}\': simulated {} read pairs'.format(elapsed(), sample, n_sequenced_reads))
    sys.stdout.flush()
    
#
# Main.
#
def main():

    # Parse command line options.
    p = optparse.OptionParser()
    p.add_option('-l', '--loci-dir',   type='str',   dest='loci',     help='output containing simulated RAD loci fasta')
    p.add_option('-o', '--out-dir',    type='str',   dest='out_d',    help='output directory')
    p.add_option('-c', '--coverage',   type='int',   dest='cov',      help='average per-locus coverage (X)')
    p.add_option('-r', '--read-len',   type='int',   dest='rlen',     help='read length (bp)')
    p.add_option('-m', '--ins-mean',   type='int',   dest='mean',     help='insert length mean (bp)')
    p.add_option('-d', '--ins-stdv',   type='int',   dest='stdev',    help='insert length standard deviation (bp)')
    p.add_option('-i', '--init-error', type='float', dest='ierr',     help='sequencing error rate at the beginning (5\') of reads', default=0.001)
    p.add_option('-f', '--fin-error',  type='float', dest='ferr',     help='sequencing error rate at the end (3\') of reads',       default=0.01)
    p.add_option('-p', '--pcr-cycles', type='int',   dest='pcr_c',    help='number of PCR cycles',                                  default=0)
    p.add_option('-n', '--ng-dna-tem', type='float', dest='dna_ng',   help='DNA template (ng) for PCR reaction',                    default=50.0)
    p.add_option('-t', '--n-threads',  type='int',   dest='nthreads', help='number of threads',                                     default=1)

    p.add_option('--outpath', type='str', dest='out_d') # (For backwards compatibility.)

    opts, args = p.parse_args()
    for required in ['loci', 'out_d', 'cov', 'rlen', 'mean', 'stdev']:
        if opts.__dict__[required] is None:
            print('Required argument \'{}\' is missing.'.format(required), file=sys.stderr)
            p.print_help()
            sys.exit(1)

    opts.loci = opts.loci.rstrip('/')
    opts.out_d = opts.out_d.rstrip('/')

    # Report parameters
    print(' '.join(sys.argv),
        ' ',
        'Extracting RAD Reads with parameters:',
        '  Coverage: {}X'.format(opts.cov),
        '  Read Length: {}bp'.format(opts.rlen),
        '  Insert Size: mean={}bp, sd={}bp'.format(opts.mean, opts.stdev),
        '  Sequencing Error: from {}% to {}%'.format(opts.ierr*100, opts.ferr*100),
        '  PCR cycles: {}'.format(opts.pcr_c),
        '  DNA template for PCR: {}ng'.format(opts.dna_ng),
        sep='\n')

    # Find samples.
    samples = []
    for f in os.listdir(opts.loci):
        if f[:3] == 'msp':
            i = f.find('.')
            samples.append(f[:i])
    samples.sort()
    print('\n{} - Found {} samples.'.format(elapsed(), len(samples)))
    sys.stdout.flush()

    # Determine average number of loci for sequence-level distributions
    # Calculate average number of loci using 3 random samples
    avg_n_alleles = []
    for i in np.random.randint(0, len(samples), 3):
        in_file = '{}/{}.fa.gz'.format(opts.loci, samples[i])
        with gzip.open(in_file) as one_sample:
            n_loci = len(one_sample.readlines()) // 2
            avg_n_alleles.append(n_loci)
    avg_n_alleles = int(np.average(avg_n_alleles))
    print('\n{} - Average number of alleles found per sample: {}'.format(elapsed(), avg_n_alleles))
    sys.stdout.flush()

    # 
    # Process-wide variables
    #

    # Create the array of sequencing error thresholds.
    big_int = 1e9
    err_probs = (
        big_int,
        np.array([
            int( (opts.ierr + (opts.ferr - opts.ierr) / (opts.rlen - 1) * i) * big_int) for i in range(opts.rlen)
            ], dtype=np.int64)
        )

    # Amplified PCR duplicate distribution:
    ampl_clone_size_distrib = get_library_clone_size_distribution(opts.pcr_c)
    print('\n{} - Generated amplified clone size distribution'.format(elapsed()))
    sys.stdout.flush()

    # Log convert amplified clone size distribution
    base = math.sqrt(2)
    log_ampl_clone_size_distrib = log_convert_ampl_clone_dist(ampl_clone_size_distrib, base)
    print('\n{} - Log converted amplified clone size distribution'.format(elapsed()))
    sys.stdout.flush()

    # PCR error distribution
    # clone_no_error_prob = per_clone_no_error_prob_dist(opts.rlen, len(ampl_clone_size_distrib)-1)
    # mut_node_dist = generate_mut_node_distrib(largest_clone=len(ampl_clone_size_distrib)-1, max_iter=100)

    # Log convert of PCR error distribution
    clone_no_error_log_prob = per_clone_no_error_prob_log_dist(opts.rlen, log_ampl_clone_size_distrib, base)
    mut_node_log_dist = generate_mut_node_log_distrib(log_ampl_clone_size_distrib, base, max_iter=100)
    print('\n{} - Generated amplified clone error distribution'.format(elapsed()))
    sys.stdout.flush()

    # Adjusted amplified PCR error distribution
    single_adj_error_distrib = adjust_dist_of_ampl_errors(clone_no_error_prob, mut_node_dist)
    print('\n{} - Merged amplified clone error distribution'.format(elapsed()))
    sys.stdout.flush()

    # Template molecules in PCR reaction
    n_templates = total_molecules_per_sample(opts.mean, opts.dna_ng, len(samples))

    # Amplified pool size in PCR reaction
    total_amplified_molecules = get_total_amplified_molecules(ampl_clone_size_distrib, n_templates, base)

    # Average number of sequenced reads across all samples
    n_sequenced_reads = target_reads(avg_n_alleles, opts.cov)

    # Generate a single distribution that convined probabilities of duplicates and error for PCR clones
    seq_pcr_error_distrib = generate_pcr_dups_error_log_distrib(ampl_clone_size_distrib,
        n_sequenced_reads, total_amplified_molecules, single_adj_error_distrib, base)
    print('\n{} - Generated sequenced single clone size+error distribution'.format(elapsed()))
    sys.stdout.flush()

    # Convert the matrix into two lists (one of values and one of probabilities)
    seq_clone_errors_freq = []
    seq_clone_errors_vals = []
    for s, probs in enumerate(seq_pcr_error_distrib):
        for r, p in enumerate(probs):
            seq_clone_errors_freq.append(p)
            seq_clone_errors_vals.append((s, r))
    # Adjust values so sum of probabilities equals 1
    #   This is product of truncating the distribution for really small values
    if np.sum(seq_clone_errors_freq) < 1:
        seq_clone_errors_vals.append((seq_clone_errors_vals[-1][0] + 1, 0))
        seq_clone_errors_freq.append(1 - np.sum(seq_clone_errors_freq))
    print('\n{} - Formatted final clone duplicate/error distribution'.format(elapsed()))
    sys.stdout.flush()

    # Write Sequenced clone size distribution to a file
    clone_dist = open('{}/sequenced_clone_distrib.tsv'.format(opts.out_d), 'w')
    clone_dist.write('clone_size\tn_errors\tprob\n')
    for i in range(len(seq_clone_errors_freq)):
        clone_dist.write('{}\t{}\t{:.6g}\n'.format(seq_clone_errors_vals[i][0],
            seq_clone_errors_vals[i][1],
            seq_clone_errors_freq[i]))

    # Process all samples.
    print('\n{} - Simulating reads...\n'.format(elapsed()))
    sys.stdout.flush()
    multiprocessing.Pool(opts.nthreads).map(
        process_sample,
        [(sample, opts, err_probs, seq_clone_errors_freq, seq_clone_errors_vals) for sample in samples],
        chunksize=1
        )

    print('\n{} - Done.'.format(elapsed()))
    sys.stdout.flush()

if __name__ == '__main__':
    main()
