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

# The distributions of the amplified clone sizes are lists, with the probability of each size class.
# Classes have a constant width in a logarithmic scale: class `log_a` has the sizes from `base ** log_a`
# to `base ** (log_a + 1)`. Classes of small sizes can be empty, since sizes are integers. The
# probability of these is 0 or None.

def get_sizes_in_clone_class(log_a : int, base : float) -> range:
    '''
    Find the clone sizes in a size class.
    Args:
        log_a : (int) Index of the size class
        base :  (float) Base of the logarithm that defines the classes
    Returns:
        clone_class : (range or None) Clone sizes, or None if there are not any
    '''
    assert log_a >= 0
    clone_class = range(
        math.ceil(base ** log_a),
        math.ceil(base ** (log_a + 1)) )
    if not clone_class:
        return None
    return clone_class

def get_clone_class_representative_value(log_a : int, base : float) -> int:
    '''
    Find the clone size used for all the clones of a size class.
    Args:
        log_a : (int) Index of the size class
        base :  (float) Base of the logarithm that defines the classes
    Returns:
        size : (int or None) Clone size, or None if the class is empty
    '''
    if get_sizes_in_clone_class(log_a, base) is None:
        return None
    return round(base ** (log_a + 0.5))

def get_error_free_distribs(clone_sizes : set, mut_prob : float) -> dict:
    '''
    Distribution of the number of molecules without PCR errors in a clone.
    Each time a molecule is copied, the copy can get a new error, with probability `mut_prob`. The
    copies of a molecule with errors also have them. Thus, when a clone has `n` molecules, `u` of
    them without errors, the next molecule has no errors with probability (u / n) * (1 - mut_prob).
    Args:
        clone_sizes : (set) Clone sizes to calculate
        mut_prob :    (float) Probability of a new error in a copy
    Returns:
        distribs : (dict) Array of probabilities for each clone size: [ p(u=0), p(u=1), ..., p(u=n) ]
    '''
    max_size = max(clone_sizes)
    n_ok = np.arange(max_size + 1)
    # Start with a single molecule, without errors
    probs = np.zeros(max_size + 1)
    probs[1] = 1.0
    distribs = {}
    for n in range(1, max_size + 1):
        if n in clone_sizes:
            distribs[n] = probs[:n+1].copy()
        # Add the next molecule
        p_ok = probs * (n_ok / n) * (1 - mut_prob)
        probs = probs - p_ok
        probs[1:] += p_ok[:-1]
    return distribs

def group_mutated_molecules(n_mut : np.ndarray, probs : np.ndarray, n_groups : int) -> tuple:
    '''
    Merge similar numbers of mutated molecules into groups, to reduce the calculations done with
    them. The groups are narrow at both ends, where nearly none or nearly all molecules are mutated,
    and wider in the middle.
    Args:
        n_mut :    (array) Numbers of mutated molecules, in increasing order
        probs :    (array) Probability of each number
        n_groups : (int) Approximate number of groups
    Returns:
        group_means : (array) Mean number of mutated molecules in each group
        group_probs : (array) Total probability of each group
    '''
    if len(n_mut) <= n_groups:
        return n_mut, probs
    half = np.geomspace(1, len(n_mut) / 2, n_groups // 2).round().astype(int)
    starts = np.unique(np.concatenate(([0], half, len(n_mut) - half)))
    group_probs = np.add.reduceat(probs, starts)
    group_sums = np.add.reduceat(probs * n_mut, starts)
    keep = group_probs > 0
    return group_sums[keep] / group_probs[keep], group_probs[keep]

def get_ampl_error_distrib(
        log_ampl_clone_size_distrib : list,
        n_bases : int,
        base : float,
        pol_error : float=4.4e-7,
        n_groups : int=100) -> list:
    '''
    Distribution of the number of mutated molecules in the amplified clones of each size class.
    Args:
        log_ampl_clone_size_distrib : (list) Probability of each size class. Only its length is used
        n_bases :   (int) Number of bases of each molecule that are sequenced, in both reads.
                    Only errors in these bases are counted
        base :      (float) Base of the logarithm that defines the classes
        pol_error : (float) Probability of an error, per base and copy. The default is the
                    fidelity of the Phusion HF polymerase
        n_groups :  (int or None) Number of groups for the similar numbers of mutated molecules, or
                    None to keep all of them
    Returns:
        error_distrib : (list) For each size class, two arrays: the numbers of mutated molecules,
                        and their probabilities. None if the class is empty
    '''
    max_exact = 2000    # Max clone size for the exact calculation
    # Probability of an error in the reads each time a molecule is copied
    mut_prob = 1 - (1 - pol_error) ** n_bases
    sizes = [ get_clone_class_representative_value(log_a, base) for log_a in range(len(log_ampl_clone_size_distrib)) ]
    distribs = get_error_free_distribs({ min(a, max_exact) for a in sizes if a is not None }, mut_prob)
    error_distrib = []
    for a in sizes:
        if a is None:
            error_distrib.append(None)
            continue
        n = min(a, max_exact)
        # In larger clones, new errors are inherited by a very small fraction of the molecules. Thus, they
        # only change the mean fraction of molecules without errors, which is proportional to a^-mut_prob
        frac_ok = np.arange(n + 1) / n * (a / n) ** -mut_prob
        # Sort by increasing number of mutated molecules
        n_mut = (a * (1 - frac_ok))[::-1]
        probs = distribs[n][::-1]
        if n_groups is not None:
            n_mut, probs = group_mutated_molecules(n_mut, probs, n_groups)
        error_distrib.append((n_mut, probs))
    return error_distrib

def get_amplification_factor(ampl_clone_size_distrib : list, base : float) -> float:
    '''
    Calculate the mean size of the amplified clones.
    Args:
        ampl_clone_size_distrib : (list) Probability of each size class
        base :                    (float) Base of the logarithm that defines the classes
    Returns:
        mean_ampl_factor : (float) Mean number of molecules per template
    '''
    mean_ampl_factor = 0.0
    for log_a, prob in enumerate(ampl_clone_size_distrib):
        a = get_clone_class_representative_value(log_a, base)
        if a is None:
            assert prob == 0.0 or prob is None
            continue
        mean_ampl_factor += a * prob
    return mean_ampl_factor

def generate_pcr_dups_error_log_distrib(
        log_ampl_clone_size_distrib : list,
        reads_to_templates_ratio : float,
        base : float,
        ampl_error_distrib : list=None) -> list:
    '''
    Generate a single distribution of the sequenced clones, with both their size and their number
    of reads with PCR errors, using the following formula:
        p(S=s^ES=r) = sum_a{ p(A=a) p(S=s|A=a) sum_e{ p(EA=e|A=a) p(ES=r|S=s^A=a^EA=e) }}
    where:
        A :  size of the amplified clone
        EA : number of molecules with errors in the amplified clone
        S :  size of the sequenced clone, i.e., its number of reads
        ES : number of reads with errors in the sequenced clone
    The distribution ends at the size where the probabilities become negligible. Stops the program
    if more than 1% of the clones would be larger than the maximum size.
    Args:
        log_ampl_clone_size_distrib : (list) Probability of each size class of the amplified clones
        reads_to_templates_ratio :    (float) Depth/complexity ratio
        base :               (float) Base of the logarithm that defines the classes
        ampl_error_distrib : (list or None) Mutated molecules in each size class, from
                             `get_ampl_error_distrib()`. If None, there are no errors
    Returns:
        seq_pcr_error_distrib : (list) Probabilities for each clone size (first index) and number of
                                reads with errors (second index): [ [p0], [p0, p1], [p0, p1, p2], ... ].
                                Clones without any reads (size 0) have a probability of 0
    '''
    max_s = 1000    # Max size of sequenced clones
    p_lim = 1e-6    # Truncate distribution for values smaller than this
    max_p_large = 0.01  # Max proportion of clones that can be larger than max_s

    ampl_fac = get_amplification_factor(log_ampl_clone_size_distrib, base)
    reads_to_ampl_mols_ratio = reads_to_templates_ratio / ampl_fac

    # For each size class, precompute p(S=s|A=a). It is None in the empty classes.
    p_s_a = []
    # For each size class and number of mutated molecules, define the size class, p(EA=e|A=a), and e/a
    err_class, err_prob, err_frac = [], [], []
    for log_a in range(len(log_ampl_clone_size_distrib)):
        a = get_clone_class_representative_value(log_a, base)
        if a is None:
            p_s_a.append(None)
            continue
        p_s_a.append(poisson.pmf(range(max_s), (reads_to_ampl_mols_ratio * a)))
        if ampl_error_distrib is None:
            n_mut, probs = np.array([0]), np.array([1.0])
        else:
            n_mut, probs = ampl_error_distrib[log_a]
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
    seq_pcr_error_distrib = []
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
            continue
        # Only the clones with reads are sequenced
        seq_pcr_error_distrib.append([ p / (1 - p_s0) for p in p_sr ])
        p_size = sum(seq_pcr_error_distrib[s])
        p_total += p_size
        if p_total > 0.99 and p_size < p_lim:
            # break when values are getting too small, but not before the peak of the distribution
            break
    assert len(seq_pcr_error_distrib) > 1
    return seq_pcr_error_distrib

def get_seq_pcr_error_lists(seq_pcr_error_distrib : list) -> tuple:
    '''
    Convert the distribution of sequenced clones into two lists, to sample from them.
    Args:
        seq_pcr_error_distrib : (list) From `generate_pcr_dups_error_log_distrib()`
    Returns:
        seq_clone_errors_freq : (list) Probability of each kind of clone. They add up to 1
        seq_clone_errors_vals : (list) Kinds of clones: (number of reads, number of reads with errors)
    '''
    seq_clone_errors_freq = []
    seq_clone_errors_vals = []
    for s, probs in enumerate(seq_pcr_error_distrib):
        for r, p in enumerate(probs):
            seq_clone_errors_freq.append(p)
            seq_clone_errors_vals.append((s, r))
    # The sum can be under 1, since the distribution is truncated
    sum_p = np.sum(seq_clone_errors_freq)
    if sum_p < 1:
        seq_clone_errors_freq = [ p / sum_p for p in seq_clone_errors_freq ]
    return seq_clone_errors_freq, seq_clone_errors_vals

def get_duplicate_only_distrib(seq_clone_errors_freq : list, seq_clone_errors_vals : list) -> list:
    '''
    Convert the distribution of clone sizes and errors into one of clone sizes only.
    Args:
        seq_clone_errors_freq : (list) Probabilities, from `get_seq_pcr_error_lists()`
        seq_clone_errors_vals : (list) Kinds of clones, from `get_seq_pcr_error_lists()`
    Returns:
        dup_distrib : (list) Probability of each clone size, starting from 0
    '''
    dup_distrib = {}
    for p, (clone_size, _) in zip(seq_clone_errors_freq, seq_clone_errors_vals):
        dup_distrib[clone_size] = dup_distrib.get(clone_size, 0) + p
    return [ dup_distrib[clone_size] for clone_size in sorted(dup_distrib) ]

def calculate_perc_duplicates(dup_distrib : list) -> float:
    '''
    Calculate the expected proportion of PCR duplicates. Only one read of each clone is not a
    duplicate, so this is 1 - (1 / mean clone size).
    Args:
        dup_distrib : (list) Probability of each clone size, starting from 0
    Returns:
        duplicates : (float) Proportion of the reads that are duplicates, from 0 to 1
    '''
    mean_size = 0.0
    for clone_size, prob in enumerate(dup_distrib):
        mean_size += (clone_size * prob)
    return 1 - (1 / mean_size)

def check_input_pcrmodel_parameters(
        pcr_main_model : str=None,
        pcr_cycles : int=None,
        log_normal_sd : float=None,
        log_normal_skew : float=None,
        inheff_mean : float=None,
        inheff_sd : float=None) -> str:
    '''
    Check the options of the PCR amplification, and make the description of the model used by
    `decoratio`, e.g., `inheff:12:0.7:0.1`. Options of the other models are ignored.
    Args:
        pcr_main_model :  (str or None) Amplification model: lognormal, logskewnormal, inheff, or
                          inheffbeta. If None, there is no PCR
        pcr_cycles :      (int) Number of PCR cycles, for inheff and inheffbeta
        log_normal_sd :   (float) Standard deviation, for lognormal and logskewnormal
        log_normal_skew : (int or float) Skew, for logskewnormal
        inheff_mean :     (float) Mean amplification efficiency, for inheff and inheffbeta
        inheff_sd :       (float) Standard deviation of the efficiency, for inheff and inheffbeta
    Returns:
        model : (str or None) Description of the model, or None if there is no PCR
    '''
    # FIXME: The other PCR options are ignored without a warning, e.g., the number of cycles
    if pcr_main_model is None:
        return None
    pcr_main_model = pcr_main_model.lower()
    assert pcr_main_model in {'lognormal', 'logskewnormal', 'inheff', 'inheffbeta'}, f"Error: {pcr_main_model} is an invalid PCR model. Allowed models are: lognormal, logskewnormal, inheff, inheffbeta."
    model = pcr_main_model
    # Check parameters for the lognormal and logskewnormal
    if pcr_main_model in {'lognormal', 'logskewnormal'}:
        # FIXME: Without a standard deviation, decoratio fails later with an unclear error. Same for the skew, and for the mean in inheff.
        if log_normal_sd is not None:
            assert type(log_normal_sd) is float, f"Error: {log_normal_sd} is invalid lognormal stdev. Must be a float."
            assert log_normal_sd > 0.0, f"Error: {log_normal_sd} is invalid lognormal stdev. Must be > 0.0."
            model += f':{log_normal_sd}'
        if pcr_main_model == 'logskewnormal':
            if log_normal_skew is not None:
                assert type(log_normal_skew) in {int, float}, f"Error: {log_normal_skew} is invalid lognormal skew. Value must be an int or float."
                assert log_normal_sd is not None, "Error: If providing a lognormal skew, lognormal stdev must also be specified."
                model += f':{log_normal_skew}'
    # Check parameters for the inheff models
    elif pcr_main_model in {'inheff', 'inheffbeta'}:
        if pcr_cycles is not None:
            assert type(pcr_cycles) is int, f"Error: {pcr_cycles} is invalid PCR cycle number. Value must be an integer."
            assert 1 <= pcr_cycles <= 50, f"Error: {pcr_cycles} is invalid number of PCR cycles. Value must be between 1-50."
            model += f':{pcr_cycles}'
        else:
            sys.exit("Error: If using inheff and inheffbeta models, PCR cycles must not be None")
        if inheff_mean is not None:
            assert inheff_sd is not None, 'Error: If providing InhEff mean, InEff stdev must also be specified.'
            assert type(inheff_mean) is float, f"Error: {inheff_mean} is invalid InhEff mean. Value must be a float."
            assert 0.0 < inheff_mean < 1.0, f"Error: {inheff_mean} is invalid InhEff mean. Value must be greater than 0, smaller than 1."
            model += f':{inheff_mean}'
        if inheff_sd is not None:
            assert inheff_mean is not None, 'Error: If providing InhEff stdev, InEff mean must also be specified.'
            assert type(inheff_sd) is float, f"Error: {inheff_sd} is invalid InhEff stdev. Value must be a float."
            assert 0.0 < inheff_sd < 1.0, f"Error: {inheff_sd} is invalid InhEff stdev. Value must be greater than 0, smaller than 1."
            model += f':{inheff_sd}'
    return model

class PCRDups:
    '''
    Model of the PCR amplification, to simulate the number of reads of each template molecule (PCR
    duplicates), and those with PCR errors.
    Args:
        pcr_main_model, pcr_cycles, log_normal_sd, log_normal_skew, inheff_mean, inheff_sd :
                       Amplification model, see `check_input_pcrmodel_parameters()`
        deco_ratio :   (float) Depth/complexity ratio: number of reads per template molecule
        base :         (float) Base of the logarithm for the size classes of the amplified clones
        pol_error :    (float) Probability of a PCR error, per base and copy
        library_opts : (LibraryOptions) Library options, for the length of the reads
        seed :         (int) Main seed of the run. If None, the random state is not changed
    Attributes:
        ampl_model :      (str or None) Description of the amplification model. None without PCR
        pcr_cyc :         (int or None) Number of PCR cycles
        ratio :           (float) Depth/complexity ratio
        base :            (float) Base of the logarithm for the size classes
        pol_er :          (float) Probability of a PCR error
        perc_duplicates : (float) Expected proportion of PCR duplicates, from 0 to 1
        seq_clone_errors_freq : (list) Probability of each kind of sequenced clone
        seq_clone_errors_vals : (list) Kinds of clones: (number of reads, number of reads with errors)
    '''
    def __init__(self,
                 pcr_main_model=None,
                 pcr_cycles=None,
                 log_normal_sd=None,
                 log_normal_skew=None,
                 inheff_mean=None,
                 inheff_sd=None,
                 deco_ratio=0.1, # Depth-Complexity ratio, 1:10 reads to template (aka, good ratio)
                 base=(2**0.1),
                 pol_error=4.4e-7,
                 library_opts=LibraryOptions(),
                 seed=None):
        assert isinstance(library_opts, LibraryOptions)
        assert type(deco_ratio) is float
        assert 1e-4 <= deco_ratio <= 1e4, f"Error: {deco_ratio} is an invalid Depth/Complexity ratio. Value must be between 1e-4 to 1e4 (for stability reasons)."
        assert type(base) is float
        assert type(pol_error) is float
        assert 0 <= pol_error < 1, f"Error: {pol_error} is invalid value for PCR error rate. Must be: 0 <= value < 1."
        self.ampl_model = check_input_pcrmodel_parameters(pcr_main_model, pcr_cycles, log_normal_sd, log_normal_skew, inheff_mean, inheff_sd)
        self.pcr_cyc = pcr_cycles
        self.ratio = deco_ratio
        self.base = base
        self.pol_er = pol_error
        if self.ampl_model is None:
            # Without PCR, all the clones have one read without errors
            self.seq_clone_errors_vals = [(0, 0), (1, 0)]
            self.seq_clone_errors_freq = [ 0.00,   1.00 ]
        else:
            # Some of the PCR models are simulated
            seed_task(seed, 'pcr_model')
            try:
                ampl_model = decoratio.AmplModel.factory(self.ampl_model)
            except ValueError:
                sys.exit(f"ERROR: failed to parse model '{self.ampl_model}'")
            log_ampl_clone_size_distrib = ampl_model.get_ampl_cz_d(self.base)
            # Errors in the amplified clones
            ampl_error_distrib = get_ampl_error_distrib(log_ampl_clone_size_distrib, library_opts.fw_len + library_opts.rv_len, self.base, self.pol_er)
            # Sizes and errors of the sequenced clones
            seq_pcr_error_distrib = generate_pcr_dups_error_log_distrib(
                log_ampl_clone_size_distrib,
                self.ratio,
                self.base,
                ampl_error_distrib)
            self.seq_clone_errors_freq, self.seq_clone_errors_vals = get_seq_pcr_error_lists(seq_pcr_error_distrib)
        # Cumulative probabilities, to sample clones
        self._cumulative_freq = np.cumsum(self.seq_clone_errors_freq)
        self._cumulative_freq /= self._cumulative_freq[-1]
        dup_distrib = get_duplicate_only_distrib(self.seq_clone_errors_freq, self.seq_clone_errors_vals)
        self.perc_duplicates = calculate_perc_duplicates(dup_distrib)
    def print_seq_clone_dist(self, out_dir : str) -> None:
        '''
        Save the distribution of the sequenced clones to `sequenced_clone_distrib.tsv`.
        Args:
            out_dir : (str) Path to the output directory
        Returns:
            None
        '''
        with open(f'{out_dir}/sequenced_clone_distrib.tsv', 'w') as clone_dist:
            clone_dist.write('clone_size\tn_errors\tclone_prob\n')
            for (clone_size, n_errors), prob in zip(self.seq_clone_errors_vals, self.seq_clone_errors_freq):
                clone_dist.write(f'{clone_size}\t{n_errors}\t{prob:.6g}\n')
    def determine_seq_clone_size_error(self) -> tuple:
        '''
        Choose a random sequenced clone.
        Returns:
            clone_size :  (int) Number of reads of the clone
            clone_error : (int) Number of these reads with a PCR error
        '''
        # Same method and results as `np.random.choice()`, which calculates the cumulative probabilities each time
        clone_i = self._cumulative_freq.searchsorted(np.random.random_sample(), side='right')
        return self.seq_clone_errors_vals[clone_i]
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
