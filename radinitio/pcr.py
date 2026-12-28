'''
PCR duplicates and PCR errors.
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
import sys

import decoratio
import numpy as np
from scipy.stats import binom, poisson

from .library import LibraryOptions
from .rng import seed_task

#
# PCR Model
#

#
# Function to determine the clone sizes within a clone class
# log_a = is the log-transform of a clone size
def get_sizes_in_clone_class(log_a, base):
    assert log_a >= 0
    clone_class = range(
        math.ceil(base ** log_a),
        math.ceil(base ** (log_a + 1)) )
    if not clone_class:
        return None
    return clone_class
def get_clone_class_representative_value(log_a, base):
    if get_sizes_in_clone_class(log_a, base) is None:
        return None
    return round(base ** (log_a + 0.5))

#
# Calculate number of starting templates
# def total_molecules_per_sample(insert_bp, dna_ng, n_samples, frac_rad_molecules=0.01):
#     # The fraction of "good" RAD molecules when amplifying library.
#     # Takes into account frequency of cuts, size selection, adapters, etc.
#     avog = 6.022e23
#     nuc_w = 660
#     total_molecules = (( dna_ng * avog ) / ( insert_bp * 1e9 * nuc_w)) * frac_rad_molecules
#     return int(total_molecules//n_samples)

#
# Calculate number of mutated nodes in PCR clone tree
# Returns an array with the results of `n_iter` independent trees
#
# The mutation appears in a random amplification reaction, when the clone has `n_ref` molecules without
# it. After that, each new molecule is copied from a random one in the clone, so the final number of
# mutated molecules follows a beta-binomial distribution (Polya urn). It is sampled directly, since the
# clones can have billions of molecules.
def mutated_node_freq(n_nodes, n_iter=1):
    # 0 and 1 can never have mutations
    assert n_nodes >= 2
    n_ref = np.random.randint(1, n_nodes, size=n_iter)
    p_mut = np.random.beta(1, n_ref)
    return 1 + np.random.binomial(n_nodes - n_ref - 1, p_mut)

#
# Calculate the probability of obtaining no mutations in a given clone size
def prob_pcr_no_error(ampl_clone_size, read_len, pol_error):
    if ampl_clone_size <= 1:
        return 1.0
    else:
        p_no_err_read = (1 - pol_error) ** ((ampl_clone_size - 1) * (read_len * 2))
        return p_no_err_read

#
# Generate distribution of per clone probabilities of no error
#   Structure:  [ error_prob0, error_prob1, ... ]
def per_clone_no_error_prob_log_dist(read_len, log_ampl_clone_size_distrib, base, pol_error=4.4e-7):
    # pol_error default is the fidelity of Phusion HF Pol (per bp, per CPR cycle)
    per_clone_no_error = [ None for log_a in range(len(log_ampl_clone_size_distrib)) ]
    for log_a in range(len(log_ampl_clone_size_distrib)):
        a = get_clone_class_representative_value(log_a, base)
        if a is None:
            continue
        per_clone_no_error[log_a] = prob_pcr_no_error(a, read_len, pol_error)
    # Return list of error probabilities for the corresponding clone sizes classes
    return per_clone_no_error

#
# Per clone size, generate a distribution of the frequency of nodes with mutation
# First dimension of the list is the clone size classes, starting at class size 2 (0 & 1 have no error)
# Each class has two arrays: the numbers of mutated molecules observed, and their frequencies
def generate_mut_node_log_distrib(log_ampl_clone_size_distrib, base, max_iter):
    # Empty list to hold the error distributions for all clone size classes
    mut_node_dist = [ None for log_a in range(len(log_ampl_clone_size_distrib)) ]
    # Iterate over the size classes
    for log_a in range(len(log_ampl_clone_size_distrib)):
        a = get_clone_class_representative_value(log_a, base)
        if a is None:
            continue
        if a < 2:
            continue
        # Keep tally of the mutated nodes generated
        n_mut, tally = np.unique(mutated_node_freq(a, max_iter), return_counts=True)
        mut_node_dist[log_a] = (n_mut, tally / max_iter)
    return mut_node_dist

#
# New distribution containing the adjusted mutated molecule distribution
# Merges `per_clone_no_error_prob_dist` and `generate_mut_node_distrib`
# First dimension of the list is the clone size classes
# Each class has two arrays: the numbers of mutated molecules (starting with 0), and their probabilities
def adjust_dist_of_ampl_errors(log_ampl_clone_size_distrib, read_len,
        base, max_iter=100, pol_error=4.4e-7):
    # Generate two base distributions
    clone_no_error_prob = per_clone_no_error_prob_log_dist(read_len, log_ampl_clone_size_distrib, base, pol_error)
    mut_node_dist = generate_mut_node_log_distrib(log_ampl_clone_size_distrib, base, max_iter)
    assert len(clone_no_error_prob) == len(mut_node_dist)
    adj_error_dist = [ None for log_a in range(len(clone_no_error_prob)) ]
    for log_a, prob_no_mut in enumerate(clone_no_error_prob):
        if prob_no_mut is None:
            continue
        if log_a == 0:
            # a==1; no mutations.
            adj_error_dist[0] = (np.array([0]), np.array([1.0]))
            continue
        n_mut, mut_freq = mut_node_dist[log_a]
        assert n_mut[0] > 0
        assert 1.0-1e-9 < sum(mut_freq) < 1.0+1e-9
        adj_error_dist[log_a] = (
            np.append(0, n_mut),
            np.append(prob_no_mut, mut_freq * (1 - prob_no_mut)))
    return adj_error_dist

def get_amplification_factor(ampl_clone_size_distrib, base):
    mean_ampl_factor = 0.0
    for log_a, prob in enumerate(ampl_clone_size_distrib):
        a = get_clone_class_representative_value(log_a, base)
        if a is None:
            assert prob == 0.0 or prob is None
            continue
        mean_ampl_factor += a * prob
    return mean_ampl_factor

#
# Generate a single distribution containing both PCR error and duplicates by
# applying the following formula:
# p(S=s^ES=r) = sum_a{ p(A=a) p(S=s|A=a) sum_e{ p(EA=e|A=a) p(ES=r|S=s^A=a^EA=e) }}
def generate_pcr_dups_error_log_distrib(
        log_ampl_clone_size_distrib,
        reads_to_templates_ratio,
        base,
        single_adj_error_distrib=None):
    max_s = 1000    # Max size of sequenced clones
    p_lim = 1e-6    # Truncate distribution for values smaller than this
    max_p_large = 0.01  # Max proportion of clones that can be larger than max_s
    seq_pcr_error_distrib = []
    #   Structure: [ [ p0 ],
    #                [ p0, p1 ], ...,
    #                [ p0, p1, p2, ..., pn ] ]
    # Half matrix containing probabilities of clone sizes and error
    # First dimension clone sizes
    # Second dimension errors in that clone size

    ampl_fac = get_amplification_factor(log_ampl_clone_size_distrib, base)
    reads_to_ampl_mols_ratio = reads_to_templates_ratio / ampl_fac

    # Define the amplifed clone size classes
    a_classes = range(len(log_ampl_clone_size_distrib))
    # precompute the p(S=s|A=a)
    p_s_a = [None for log_a in a_classes]
    for log_a in a_classes:
        a = get_clone_class_representative_value(log_a, base)
        if a is None:
            continue
        p_s_a[log_a] = poisson.pmf(range(max_s), (reads_to_ampl_mols_ratio * a))
    # For each size class and number of mutated molecules, define the size class, p(EA=e|A=a), and e/a
    err_class, err_prob, err_frac = [], [], []
    for log_a in a_classes:
        a = get_clone_class_representative_value(log_a, base)
        if a is None:
            continue
        if single_adj_error_distrib is None:
            n_mut, probs = np.array([0]), np.array([1.0])
        else:
            n_mut, probs = single_adj_error_distrib[log_a]
        err_class.append(np.full(len(n_mut), log_a))
        err_prob.append(probs)
        err_frac.append(n_mut / a)
    err_class, err_prob, err_frac = map(np.concatenate, (err_class, err_prob, err_frac))
    # Empty size classes can be `None`
    p_a = np.array([ 0.0 if p is None else p for p in log_ampl_clone_size_distrib ])
    # Stop if many of the sequenced clones are larger than the maximum size
    p_seq = 1 - sum( p * p_s[0] for p, p_s in zip(p_a, p_s_a) if p_s is not None )
    p_large = 1 - sum( p * sum(p_s) for p, p_s in zip(p_a, p_s_a) if p_s is not None )
    if p_large / p_seq > max_p_large:
        sys.exit(f'Error: The depth/complexity ratio ({reads_to_templates_ratio:g}) is too high for this PCR model. '
                 f'{p_large/p_seq:.1%} of the clones would have {max_s:,} or more reads.')
    p_s0 = None
    p_total = 0.0
    for s in range(max_s):
        # p(A=a) p(S=s|A=a) for each size class
        p_as = np.array([ 0.0 if p is None else p[s] for p in p_s_a ]) * p_a
        # Multiplied by p(EA=e|A=a). Skip the combinations with a negligible contribution.
        weights = p_as[err_class] * err_prob
        keep = weights > weights.max() * 1e-16
        # Add up over all `a` and `e`, multiplied by p(ES=r|S=s^A=a^EA=e)
        weights, fracs = weights[keep], err_frac[keep]
        p_sr = [ float(np.sum(weights * binom.pmf(r, s, fracs))) for r in range(s+1) ]
        if s == 0:
            p_s0 = p_sr[0]
            seq_pcr_error_distrib.append([ 0.0 ])
        else:
            seq_pcr_error_distrib.append([ p / (1 - p_s0) for p in p_sr ])
        p_total += sum(seq_pcr_error_distrib[s])
        if p_total > 0.99 and sum(seq_pcr_error_distrib[s]) < p_lim:
            # break when values are getting too small, but not before the peak of the distribution
            break
    assert len(seq_pcr_error_distrib) > 1
    # Return double matrix
    return seq_pcr_error_distrib

#
# Convert the sequenced clone/error matrix into two lists (one of values and one of probabilities)
# Values are (x, y), where x is a sequenced clone size, y is number of molecules with error in that sequenced clone
def get_seq_pcr_error_lists(seq_pcr_error_distrib):
    seq_clone_errors_freq = []
    seq_clone_errors_vals = []
    for s, probs in enumerate(seq_pcr_error_distrib):
        for r, p in enumerate(probs):
            seq_clone_errors_freq.append(p)
            seq_clone_errors_vals.append((s, r))
    # Adjust values so sum of probabilities equals 1
    #   This is product of truncating the distribution for really small values
    sum_p = np.sum(seq_clone_errors_freq)
    if sum_p < 1:
        seq_clone_errors_freq = [ seq_clone_errors_freq[i]/sum_p for i in range(len(seq_clone_errors_freq)) ]
    # Return lists of clone values and adjusted frecuency
    return seq_clone_errors_freq, seq_clone_errors_vals

#
# Convert distribution of clone sizes AND errors into clone sizes only
def get_duplicate_only_distrib(seq_clone_errors_freq, seq_clone_errors_vals):
    dup_distrib = {}
    # Iterate over the clone+error distribution and sum all frequencies for a given clone size
    for i in range(len(seq_clone_errors_freq)):
        clone_size = seq_clone_errors_vals[i][0]
        dup_distrib.setdefault(clone_size, 0)
        dup_distrib[clone_size] += seq_clone_errors_freq[i]
    dup_distrib = [ dup_distrib[clone_size] for clone_size in sorted(dup_distrib) ]
    # Return a list containing the per-sequenced clone size frequencies
    return dup_distrib

#
# From the distribution of sequenced clones, calculate the percentage of PCR duplicates
def calculate_perc_duplicates(dup_distrib):
    # duplicates = to 1 - (1 / sum_reads)
    # sum_reads = 1*p(S=1) + 2*p(S=2) + 3*p(S=3) + ...
    # 1 - sum_reads is the portion of reads that are kept
    sum_reads = 0.0
    for clone_size, prob in enumerate(dup_distrib):
        if clone_size == 0:
            continue
        # Do n*p(S=n), where n is the clone size
        sum_reads += (clone_size * prob)
    # Return 1 - kept_reads
    return 1 - (1 / sum_reads)

#
# Check the input parameters for the Decoratio PCR model
#
def check_input_pcrmodel_parameters(pcr_main_model=None, pcr_cycles=None,
                                    log_normal_sd=None,  log_normal_skew=None, 
                                    inheff_mean=None,    inheff_sd=None):
    '''
    Checks the input parameters for the PCR amplification to guarantee it is a valid decoratio amplification model

    Args:
        pcr_main_model : (str) Main decoratio amplification model, among lognormal, logskewnormal, inheff, inheffbeta
        pcr_cycles : (int) Number of PCR cycles
        log_normal_sd : (float) Stdev for lognormal and logknewnormal models
        log_normal_skew : (int, float) Skew value for logskewnormal model
        inheff_mean : (float) Mean amplification for inheff and inheffbeta
        inheff_sd : (float) Stdev amplification for inheff and inheffbeta

    Returns:
        model : (str) decoratio amplification model string or None
    '''
    model = None
    # Check the main model string
    if pcr_main_model is not None:
        pcr_main_model = pcr_main_model.lower()
        assert pcr_main_model in {'lognormal', 'logskewnormal', 'inheff', 'inheffbeta'}, f"Error: {pcr_main_model} is an invalid PCR model. Allowed models are: lognormal, logskewnormal, inheff, inheffbeta."
        model_str = pcr_main_model
        # Check parameters for the lognormal and logskewnormal
        if pcr_main_model in {'lognormal', 'logskewnormal'}:
            # Add the lognormal standard dev
            if log_normal_sd is not None:
                assert type(log_normal_sd) is float, f"Error: {log_normal_sd} is invalid lognormal stdev. Must be a float."
                assert log_normal_sd > 0.0, f"Error: {log_normal_sd} is invalid lognormal stdev. Must be > 0.0."
                model_str += f':{log_normal_sd}'
            # Add the skew
            if pcr_main_model == 'logskewnormal':
                if log_normal_skew is not None:
                    assert type(log_normal_skew) in {int, float}, f"Error: {log_normal_skew} is invalid lognormal skew. Value must be an int or float."
                    assert log_normal_sd is not None, f"Error: If providing a lognormal skew, lognormal stdev must also be specified."
                    model_str += f':{log_normal_skew}'
        # Check parameters for the inheff models
        elif pcr_main_model in {'inheff', 'inheffbeta'}:
            # Check PCR cycles
            if pcr_cycles is not None:
                assert type(pcr_cycles) is int, f"Error: {pcr_cycles} is invalid PCR cycle number. Value must be an integer."
                assert 1 <= pcr_cycles <= 50, f"Error: {pcr_cycles} is invalid number of PCR cycles. Value must be between 1-50."
                model_str += f':{pcr_cycles}'
            else:
                sys.exit("Error: If using inheff and inheffbeta models, PCR cycles must not be None")
            # Add the inheff mean
            if inheff_mean is not None:
                assert inheff_sd is not None, 'Error: If providing InhEff mean, InEff stdev must also be specified.'
                assert type(inheff_mean) is float, f"Error: {inheff_mean} is invalid InhEff mean. Value must be a float."
                assert 0.0 < inheff_mean < 1.0, f"Error: {inheff_mean} is invalid InhEff mean. Value must be greater than 0, smaller than 1."
                model_str += f':{inheff_mean}'
            # Add the inheff stdev
            if inheff_sd is not None:
                assert inheff_mean is not None, 'Error: If providing InhEff stdev, InEff mean must also be specified.'
                assert type(inheff_sd) is float, f"Error: {inheff_sd} is invalid InhEff stdev. Value must be a float."
                assert 0.0 < inheff_sd < 1.0, f"Error: {inheff_sd} is invalid InhEff stdev. Value must be greater than 0, smaller than 1."
                model_str += f':{inheff_sd}'
        model = model_str
    return model

#
# PCR duplicates class
class PCRDups:
    def __init__(self,
                 pcr_main_model=None,
                 pcr_cycles=None,
                 log_normal_sd=None,
                 log_normal_skew=None,
                 inheff_mean=None,
                 inheff_sd=None,
                 deco_ratio=0.1, # Depth-Complexity ratio, 1:10 reads to template (aka, good ratio)
                 base=(2**0.1),
                 max_iter=100,
                 pol_error=4.4e-7,
                 library_opts=LibraryOptions(),
                 seed=None):
        # Check classes
        assert isinstance(library_opts, LibraryOptions)
        # Check the DeCo Ratio
        assert type(deco_ratio) is float
        assert 1e-4 <= deco_ratio <= 1e4, f"Error: {deco_ratio} is an invalid Depth/Complexity ratio. Value must be between 1e-4 to 1e4 (for stability reasons)."
        # Check other paramters
        assert type(base) is float
        assert type(pol_error) is float
        assert 0 <= pol_error < 1, f"Error: {pol_error} is invalid value for PCR error rate. Must be: 0 <= value < 1."
        assert type(max_iter) is int
        assert 0 < max_iter <= 1e6
        # Check PCR model (will be checked again by decoratio)
        self.ampl_model = check_input_pcrmodel_parameters(pcr_main_model, pcr_cycles, log_normal_sd, log_normal_skew, inheff_mean, inheff_sd)
        self.pcr_cyc    = pcr_cycles
        self.ratio      = deco_ratio
        self.base       = base
        self.max_it     = max_iter
        self.pol_er     = pol_error
        # If no PCR cycles, return empty PCR clone distribution, otherwise generate distribution
        self.seq_clone_errors_freq = None
        self.seq_clone_errors_vals = None
        if self.ampl_model is None:
            # If PCR model is None, only the (1, 0) clone is possible
            self.seq_clone_errors_vals = [(0, 0), (1, 0)]
            self.seq_clone_errors_freq = [ 0.00,   1.00 ]
        else:
            # Some of the PCR models are simulated
            seed_task(seed, 'pcr_model')
            # Amplified PCR duplicate distribution:
            # Added for version 1.2.0 using the decoration amplification models
            try:
                ampl_model = decoratio.AmplModel.factory(self.ampl_model)
            except ValueError:
                sys.exit(f'ERROR: failed to parse model \'{ampl_model}\'')
            log_ampl_clone_size_distrib = ampl_model.get_ampl_cz_d(self.base)
            # Adjusted amplified PCR error distribution
            single_adj_error_distrib = adjust_dist_of_ampl_errors(log_ampl_clone_size_distrib, library_opts.rlen, self.base, self.max_it, self.pol_er)
            # Generate a single distribution that convined probabilities of duplicates and error for PCR clones
            seq_pcr_error_distrib = generate_pcr_dups_error_log_distrib(
                log_ampl_clone_size_distrib,
                self.ratio,
                self.base,
                single_adj_error_distrib)
            # Convert the matrix into two lists (one of values and one of probabilities)
            self.seq_clone_errors_freq, self.seq_clone_errors_vals = get_seq_pcr_error_lists(seq_pcr_error_distrib)
        # Convert into single list of clone sizes and calculate PCR duplicates
        dup_distrib = get_duplicate_only_distrib(self.seq_clone_errors_freq, self.seq_clone_errors_vals)
        self.perc_duplicates = calculate_perc_duplicates(dup_distrib)
    # Function to print PCR sequenced clone distribution
    def print_seq_clone_dist(self, out_dir):
        clone_dist = open('{}/sequenced_clone_distrib.tsv'.format(out_dir), 'w')
        clone_dist.write('clone_size\tn_errors\tclone_prob\n')
        for i in range(len(self.seq_clone_errors_vals)):
            clone_dist.write('{}\t{}\t{:.6g}\n'.format(self.seq_clone_errors_vals[i][0],
                self.seq_clone_errors_vals[i][1],
                self.seq_clone_errors_freq[i]))
    # Sample from the merged sequencing clone size/error distribution and
    # determine the properties of the sequenced clone
    def determine_seq_clone_size_error(self):
        value_index = list(range(len(self.seq_clone_errors_vals)))
        seq_clone_index = np.random.choice(value_index, p=self.seq_clone_errors_freq)
        # First value is size of the clone
        clone_size = self.seq_clone_errors_vals[seq_clone_index][0]
        # Second value is number of mutated molecules in clone
        clone_error = self.seq_clone_errors_vals[seq_clone_index][1]
        return clone_size, clone_error
    # Print class properties
    def __str__(self):
        if self.ampl_model is None:
            return f'''PCR model options:
    PCR amplification model: {self.ampl_model} (No PCR)
    PCR cycles:              {self.pcr_cyc}
    PCR duplicate rate:      {self.perc_duplicates:.2%}'''
        else:
            return f'''PCR model options:
    PCR amplification model: {self.ampl_model}
    PCR cycles:              {self.pcr_cyc}
    depth/complexity ratio:  {(self.ratio):0.6g}
    PCR duplicates rate:     {self.perc_duplicates:.3%}'''
