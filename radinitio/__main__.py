#
# Copyright 2019, Julian Catchen <jcatchen@illinois.edu>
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

import argparse
import math
import os
import secrets
import shlex
import sys

import radinitio as ri

PROG = sys.argv[0]
VERSION = ri.__version__

usage = f'''RADinitio version {VERSION}

radinitio --genome path --out-dir dir [pipeline-stage] [--chromosomes path] \
    [(demographic model options)] [(library options)] [(pcr options)] [(advanced options)]

Pipeline stages (these options are mutually exclusive):
    --simulate-all        Run all the RADinitio stages (simulate a population, make a library,
                          and sequence) (Default)
    --make-population     Simulate and process variants. Produces genome-wide VCF.
    --make-library-seq    Simulate and sequence a RAD library. Requires existing variants.
    --tally-rad-loci      Calculate the number of kept rad loci in the genome.

Input/Output files:
    -g, --genome:         Path to reference genome (fasta file, may be gzipped).  (Required)
    -o, --out-dir:        Path to an output directory where all files will be written.
                          It cannot have the results of a previous run.
                          (Required)

Input genome options
    -l, --chromosomes:    File containing the list of chromosomes (one per line) to simulate.
                          (default = None)
    -i, --min-seq-len:    Minimum length in bp required to load a sequence from the genome
                          fasta.  (default = 0)

Demographic model
    -s, --n-seq-indv:     Number of individuals sampled from each population.  (default = 10)
    --samples:            Number of individuals sampled from specific populations, e.g.,
                          'main=10,founder=5'. Replaces --n-seq-indv.  (default = None)
    --demography:         Demographic model: path to a file in demes format, or one of the
                          examples ({', '.join(ri.get_example_demographies())}).
                          (default = island)
    --copy-demographies:  Copy the example demographic models to this directory, and exit.
                          The files can be modified and used with --demography.

Island model (only for the default demographic model)
    -p, --n-pops:         Number of populations in the island model.  (default = 2)
    -n, --pop-eff-size:   Effective population size of simulated demes.  (default = 5000)

Library preparation/sequencing:
    -b, --library-type:   Library type (sdRAD or ddRAD).  (default = 'sdRAD')
    -e, --enz:            Restriction enzyme (SbfI, PstI, EcoRI, BamHI, etc.).
                          (default = 'SbfI')
    -d, --enz2:           Second restriction enzyme for double digest (MspI, MseI, AluI,
                          etc.).  (default = 'MspI')
    -m, --insert-mean:    Insert size mean in bp.  (default = 350)
    -t, --insert-stdev:   Insert size standard deviation in bp.  (default = 37)
    -j, --min-insert:     Minimum insert length in bp; overrides insert mean and stdev.
                          (default = None)
    -x, --max-insert:     Maximum insert length in bp; overrides insert mean and stdev.
                          (default = None)
    -v, --coverage:       Sequencing depth of coverage.  (default = 20)
    -r, --read-length:    Sequence read length in bp.  (default = 150)
    -f, --read-out-fmt:   Format for the output reads, FASTA or FASTQ.  (default = 'fasta')
    --read-sam:           Also save the true alignments of the reads, in SAM format, with the
                          coordinates of the genome ('genome'), the RAD loci ('locus'), or
                          one file for each ('both').  (default = None)

PCR model options
    -c, --pcr-model:      PCR amplification model from decoratio. Available models are
                          log-normal ('lognormal'), log-skew-normal ('logskewnormal'),
                          inherited efficiency ('inheff'), and inherited efficiency beta
                          ('inheffbeta').  (default = None)
                          If not selected, it is 'inheff' when there are PCR cycles.
    -y, --pcr-cycles:     Number of PCR cycles, for the 'inheff' and 'inheffbeta' models.
                          There is no PCR with 0 cycles, unless a log-normal model is
                          selected.  (default = 0)
    --pcr-deco-ratio:     Depth/complexity ratio.  (default = 0.1)
    --pcr-inheff-mean:    Mean amplification factor for inherited efficiency models.
                          (default = 0.7)
    --pcr-inheff-sd:      Stdev for the amplification factor in the inherited efficiency
                          models.  (default = 0.1)
    --pcr-lognormal-sd:   Stdev for log-normal and log-skew-normal models.  (default = 0.2)
    --pcr-lognormal-skew: Skew for log-skew-normal model.  (default = -1)

make-library-seq()-specific options:
    --make-pop-sim-dir:   Directory containing a previous radinitio.make_population
                          run. Cannot be the same as out-dir.

Additional options:
    --seed:               Seed for the random number generators, an integer of 0 or larger.
                          Runs with the same seed, inputs, and options produce the same
                          results. If not provided, a random seed is chosen and reported
                          in the log.  (default = None)
    --cpus:               Number of processes. Each one works on a different chromosome when
                          simulating the variants, and on a different sample when making the
                          alleles, the reads, and the SAM files. The results are the same with
                          any number, but the memory needed increases.  (default = 1)
    -V, --version:        Print program version.
    -h, --help:           Display this help message.


Advanced options (can be left default for the majority of cases):
    --genome-rec-rate:    MsprimeOptions: Average per-base per-generation recombination
                          rate for the whole genome.  (default = 3e-8)
    --genome-mut-rate:    MsprimeOptions: Average per-base per-generation mutation rate
                          for the whole genome.  (default = 7e-8)
    --pop-mig-rate:       MsprimeOptions: Total per-population per-generation immigration
                          rate, in the island model.  (default = 0.001)
    --pop-growth-rate:    MsprimeOptions: Population per-generation growth rate, in the
                          island model.  (default = 0.0)
    --lib-bar1-len:       LibraryOptions: Length of the forward-read barcode in bp.
                          (default = 5)
    --lib-bar2-len:       LibraryOptions: Length of the reverse-read barcode in bp.
                          (default = 0)
    --lib-5-error:        LibraryOptions: Frequency of errors at the 5' end of the
                          reads.  (default = 0.001)
    --lib-3-error:        LibraryOptions: Frequency of errors at the 3' end of the
                          reads.  (default = 0.01)
    --lib-min-dist:       LibraryOptions: Minimum distance between adjacent loci from
                          different cutsites in bp.  (default = 1000)
    --lib-base-len:       LibraryOptions: Base length for reference locus extraction in
                          bp.  (default = 1000)
    --lib-max-prop-n:     LibraryOptions: Maximum proportion of Ns that can be present
                          in the reference locus sequence.  (default = 0.1)
    --mut-indel-prob:     MutationModel: Probability of indels.  (default = 0.01)
    --mut-ins-del-ratio:  MutationModel: Ratio of insertions to deletions.  (default = 1.0)
    --mut-subs-model:     MutationModel: Substitution Model, equal probability (equal),
                          transitions (ts), or transversions (tv).  (default = equal)
    --mut-kappa:          MutationModel: How much more likely a transition is than each
                          transversion. Replaces --mut-subs-model, in which kappa is 1 (equal),
                          2 (ts), or 0.5 (tv).  (default = None)
    --sim-out-fmt:        Format of the simulated variants of each chromosome: tree sequences
                          (trees), which include the genealogies, or VCF.  (default = 'trees')
    --pcr-pol-error:      PCRDups: Probability of PCR errors.  (default = 4.4e-7)
'''

def seed_value(value : str) -> int:
    '''
    Convert the value of `--seed`, for argparse.
    Args:
        value : (str) Value in the command line
    Returns:
        seed : (int) Seed, 0 or larger. Other values are an error
    '''
    # isdecimal() also rejects signs and decimals
    if not value.isdecimal():
        raise argparse.ArgumentTypeError(f"'{value}' is not an integer of 0 or larger")
    return int(value)

class CopyDemographies(argparse.Action):
    '''Copy the example demographic models and exit, without checking the other options (like --version).'''
    def __call__(self, parser, namespace, values, option_string=None):
        for path in ri.copy_example_demographies(values):
            print(path)
        parser.exit()

# Options of the island model, and their default values
ISLAND_OPTIONS = { 'n_pops' : 2, 'pop_eff_size' : 5e3, 'pop_mig_rate' : 0.001, 'pop_growth_rate' : 0.0 }

# PCR models that use each option
PCR_MODELS = ('lognormal', 'logskewnormal', 'inheff', 'inheffbeta')
PCR_OPTIONS = {
    'pcr_cycles' :         ('inheff', 'inheffbeta'),
    'pcr_inheff_mean' :    ('inheff', 'inheffbeta'),
    'pcr_inheff_sd' :      ('inheff', 'inheffbeta'),
    'pcr_lognormal_sd' :   ('lognormal', 'logskewnormal'),
    'pcr_lognormal_skew' : ('logskewnormal',),
    'pcr_deco_ratio' :     PCR_MODELS,
    'pcr_pol_error' :      PCR_MODELS }

# Options that some of the stages do not use
POPULATION_OPTIONS = (
    *ISLAND_OPTIONS, 'n_seq_indv', 'samples', 'demography', 'genome_rec_rate', 'genome_mut_rate',
    'mut_indel_prob', 'mut_ins_del_ratio', 'mut_subs_model', 'mut_kappa',
    'sim_out_fmt')
LIBRARY_OPTIONS = (
    'library_type', 'enz', 'enz2', 'insert_mean', 'insert_stdev', 'min_insert', 'max_insert', 'coverage',
    'read_length', 'read_out_fmt', 'lib_bar1_len', 'lib_bar2_len', 'lib_5_error', 'lib_3_error',
    'lib_min_dist', 'lib_base_len', 'lib_max_prop_n')
UNUSED_OPTIONS = {
    'simulate' :         (),
    'make_population' :  (*LIBRARY_OPTIONS, 'read_sam', 'pcr_model', *PCR_OPTIONS),
    'make_library_seq' : POPULATION_OPTIONS,
    'tally_rad_loci' :   (*POPULATION_OPTIONS, 'read_sam', 'cpus', 'pcr_model', *PCR_OPTIONS) }

# Files and directories with the results of a run. The log is not one of them, since runs that stop
# due to an error in the options or the input files only have a log.
# `msprime_vcfs` is from versions before 1.3.0
RESULTS = ('msprime_variants', 'msprime_vcfs', 'ref_loci_vars', 'rad_alleles', 'rad_reads', 'rad_alignments', 'popmap.tsv', 'demography.yaml', 'sequenced_clone_distrib.tsv')

def option_name(dest : str) -> str:
    '''
    Name of an option in the command line.
    Args:
        dest : (str) Name in the code, e.g., `pcr_cycles`
    Returns:
        name : (str) Name in the command line, e.g., `--pcr-cycles`
    '''
    return f"--{dest.replace('_', '-')}"

def check_pcr_options(pcr_model : str, given : set) -> None:
    '''
    Exit if there are PCR options without a PCR model, or that the model does not use.
    Args:
        pcr_model : (str or None) PCR model
        given :     (set) Options in the command line
    Returns:
        None
    '''
    # The default model with PCR cycles, as in `PCRDups`
    if pcr_model is None and 'pcr_cycles' in given:
        pcr_model = ri.DEFAULT_PCR_MODEL
    for option, models in PCR_OPTIONS.items():
        if option not in given or pcr_model in models:
            continue
        if pcr_model is None:
            sys.exit(f'Error: {option_name(option)} is not used, since there is no PCR. Add PCR cycles with --pcr-cycles, or select a model with --pcr-model: {", ".join(models)}.')
        sys.exit(f'Error: {option_name(option)} does not apply to the {pcr_model} PCR model. It is used by: {", ".join(models)}.')

def check_population_dir(pop_dir : str, out_dir : str) -> None:
    '''
    Exit if the directory with the population, for `--make-library-seq`, is not valid.
    Args:
        pop_dir : (str or None) Path to the output directory of a previous run
        out_dir : (str) Path to the output directory of this run
    Returns:
        None
    '''
    if pop_dir is None:
        sys.exit('Error: --make-library-seq needs a population. Use --make-pop-sim-dir with the output directory of a --make-population run.')
    if not os.path.isdir(pop_dir):
        sys.exit(f"Error: '{pop_dir}': directory of the population (--make-pop-sim-dir) does not exist.")
    if os.path.realpath(pop_dir) == os.path.realpath(out_dir):
        sys.exit('Error: --out-dir and --make-pop-sim-dir must be different directories.')
    missing = [ name for name in ('popmap.tsv', 'ref_loci_vars/ri_master.vcf.gz') if not os.path.exists(f'{pop_dir}/{name}') ]
    if len(missing) > 0:
        sys.exit(f"Error: '{pop_dir}' (--make-pop-sim-dir) does not have a simulated population. Files not found: {', '.join(missing)}")

def check_previous_results(out_dir : str) -> None:
    '''
    Exit if the output directory has the results of a previous run, so that they are not replaced.
    Args:
        out_dir : (str) Path to the output directory
    Returns:
        None
    '''
    found = [ name for name in RESULTS if os.path.exists(f'{out_dir}/{name}') ]
    if len(found) > 0:
        sys.exit(f"Error: '{out_dir}' already has the results of a previous run, which will not be replaced: {', '.join(found)}\n"
                  '    Use a different output directory.')

def get_population_opts(args : argparse.Namespace) -> ri.PopulationOptions:
    '''
    Make the options of the populations, from an island model or from a demography file.
    Args:
        args : (Namespace) Command-line options, from `parse_args()`
    Returns:
        population_opts : (PopulationOptions) Options of the populations
    '''
    samples = None
    if args.samples is not None:
        samples = ri.parse_samples(args.samples)
    if args.demography != 'island':
        return ri.demography_model(
            args.demography,
            samples=samples,
            n_seq_indv=args.n_seq_indv,
            mutation_rate=args.genome_mut_rate)
    population_opts = ri.island_model(
        n_seq_indv=args.n_seq_indv,
        pop_eff_size=args.pop_eff_size,
        n_pops=args.n_pops,
        mutation_rate=args.genome_mut_rate,
        pop_immigration_rate=args.pop_mig_rate,
        growth_rate=args.pop_growth_rate)
    if samples is not None:
        population_opts = ri.PopulationOptions(
            population_opts.demography, samples, args.genome_mut_rate, name='island')
    return population_opts

def get_mutation_opts(args : argparse.Namespace) -> ri.MutationModel:
    '''
    Make the model for the mutations.
    Args:
        args : (Namespace) Command-line options, from `parse_args()`
    Returns:
        mutation_opts : (MutationModel) Model for the mutations
    '''
    return ri.MutationModel(
        substitution_matrix=args.mut_subs_model,
        indel_prob=args.mut_indel_prob,
        ins_del_ratio=args.mut_ins_del_ratio,
        kappa=args.mut_kappa)

def get_library_opts(args : argparse.Namespace) -> ri.LibraryOptions:
    '''
    Make the library options.
    Args:
        args : (Namespace) Command-line options, from `parse_args()`
    Returns:
        library_opts : (LibraryOptions) Library options
    '''
    return ri.LibraryOptions(
        library_type=args.library_type,
        renz_1=args.enz,
        renz_2=args.enz2,
        insert_mu=args.insert_mean,
        insert_sigma=args.insert_stdev,
        insert_min=args.min_insert,
        insert_max=args.max_insert,
        coverage=args.coverage,
        read_len=args.read_length,
        barcode_len=args.lib_bar1_len,
        barcode2_len=args.lib_bar2_len,
        ierr=args.lib_5_error,
        ferr=args.lib_3_error,
        min_distance=args.lib_min_dist,
        base_locus_length=args.lib_base_len,
        max_n_prop=args.lib_max_prop_n,
        output_format=args.read_out_fmt)

def get_pcr_opts(args : argparse.Namespace, library_opts : ri.LibraryOptions) -> ri.PCRDups:
    '''
    Make the model for the PCR duplicates and errors.
    Args:
        args :         (Namespace) Command-line options, from `parse_args()`
        library_opts : (LibraryOptions) Library options
    Returns:
        pcr_opts : (PCRDups) Model for the PCR duplicates and errors
    '''
    return ri.PCRDups(
        pcr_main_model=args.pcr_model,
        pcr_cycles=args.pcr_cycles,
        deco_ratio=args.pcr_deco_ratio,
        log_normal_sd=args.pcr_lognormal_sd,
        log_normal_skew=args.pcr_lognormal_skew,
        inheff_mean=args.pcr_inheff_mean,
        inheff_sd=args.pcr_inheff_sd,
        pol_error=args.pcr_pol_error,
        library_opts=library_opts,
        seed=args.seed)

def parse_args() -> argparse.Namespace:
    '''
    Read and check the command-line options. Stops the program if they are not valid.
    Returns:
        args : (Namespace) Command-line options, with their default values. It also has the name of
               the stage (`pipeline`), and the options that it does not use (`unused`)
    '''
    p = argparse.ArgumentParser(prog=PROG)
    s = p.add_mutually_exclusive_group() # For the different pipeline stages
    s.add_argument(      '--simulate-all',     action='store_true', default=True)
    s.add_argument(      '--make-population',  action='store_true')
    s.add_argument(      '--make-library-seq', action='store_true')
    s.add_argument(      '--tally-rad-loci',   action='store_true')
    p.add_argument('-g', '--genome',           required=True)
    p.add_argument('-o', '--out-dir',          required=True)
    p.add_argument('-l', '--chromosomes',      default=None)
    p.add_argument('-i', '--min-seq-len',      type=int, default=0)
    p.add_argument('-p', '--n-pops',           type=int, default=None)
    p.add_argument('-n', '--pop-eff-size',     type=float, default=None)
    p.add_argument('-s', '--n-seq-indv',       type=int, default=None)
    p.add_argument(      '--samples',          default=None)
    p.add_argument(      '--demography',       default='island')
    p.add_argument(      '--copy-demographies', action=CopyDemographies)
    p.add_argument('-b', '--library-type',     default='sdRAD', choices=['sdRAD', 'ddRAD', 'sdrad', 'ddrad'])
    p.add_argument('-e', '--enz',              default='SbfI')
    p.add_argument('-d', '--enz2',             default='MspI')
    p.add_argument('-m', '--insert-mean',      type=int, default=350)
    p.add_argument('-t', '--insert-stdev',     type=int, default=37)
    p.add_argument('-v', '--coverage',         type=int, default=20)
    p.add_argument('-r', '--read-length',      type=int, default=150)
    p.add_argument('-f', '--read-out-fmt',     type=str, default='fasta', choices=['fasta', 'fastq', 'FASTA', 'FASTQ'])
    p.add_argument(      '--read-sam',         type=str.lower, default=None, choices=ri.SAM_FORMATS)
    p.add_argument(      '--make-pop-sim-dir', default=None)
    p.add_argument(      '--seed',             type=seed_value, default=None)
    p.add_argument(      '--cpus',             type=int, default=1)
    p.add_argument('-V', '--version',          action='version', version=f'radinitio version {VERSION}\n')
    p.add_argument('-j', '--min-insert',       type=int, default=None)
    p.add_argument('-x', '--max-insert',       type=int, default=None)
    p.add_argument('-c', '--pcr-model',        default=None, choices=[None, 'lognormal', 'logskewnormal', 'inheff', 'inheffbeta'])
    p.add_argument('-y', '--pcr-cycles',       type=int, default=0)
    p.add_argument(      '--pcr-deco-ratio',   type=float, default=0.1)
    p.add_argument(      '--pcr-lognormal-sd', type=float, default=0.2)
    p.add_argument(      '--pcr-lognormal-skew', type=float, default=-1)
    p.add_argument(      '--pcr-inheff-mean',  type=float, default=0.7)
    p.add_argument(      '--pcr-inheff-sd',    type=float, default=0.1)
    p.add_argument(      '--pcr-pol-error',    type=float, default=4.4e-7)
    p.add_argument(      '--lib-bar1-len',     type=int, default=5)
    p.add_argument(      '--lib-bar2-len',     type=int, default=0)
    p.add_argument(      '--lib-5-error',      type=float, default=0.001)
    p.add_argument(      '--lib-3-error',      type=float, default=0.01)
    p.add_argument(      '--lib-min-dist',     type=int, default=1000)
    p.add_argument(      '--lib-base-len',     type=int, default=1000)
    p.add_argument(      '--lib-max-prop-n',   type=float, default=0.10)
    p.add_argument(      '--mut-indel-prob',   type=float, default=0.01)
    p.add_argument(      '--mut-ins-del-ratio',type=float, default=1.0)
    p.add_argument(      '--mut-subs-model',   type=str, default=None, choices=['equal', 'ts', 'tv'])
    p.add_argument(      '--mut-kappa',        type=float, default=None)
    p.add_argument(      '--sim-out-fmt',      type=str.lower, default='trees', choices=['trees', 'vcf'])
    p.add_argument(      '--genome-rec-rate',  type=float, default=3e-8)
    p.add_argument(      '--genome-mut-rate',  type=float, default=7e-8)
    p.add_argument(      '--pop-mig-rate',     type=float, default=None)
    p.add_argument(      '--pop-growth-rate',  type=float, default=None)

    # Use our own help message
    p.format_usage = lambda : usage
    p.format_help = p.format_usage

    args = p.parse_args()
    # Read them again without the default values, to know which ones are in the command line
    for action in p._actions:
        action.default = argparse.SUPPRESS
    given = set(vars(p.parse_args()))

    args.out_dir = args.out_dir.rstrip('/')
    args.pipeline = 'simulate'
    for pipeline in ('make_population', 'make_library_seq', 'tally_rad_loci'):
        if getattr(args, pipeline):
            args.pipeline = pipeline
    args.unused = [ option_name(option) for option in UNUSED_OPTIONS[args.pipeline] if option in given ]
    # The options of the island model do not apply to other models
    for option, default in ISLAND_OPTIONS.items():
        if getattr(args, option) is None:
            setattr(args, option, default)
        elif args.demography != 'island':
            sys.exit(f"Error: {option_name(option)} only applies to the island model. For other models, "
                      "set the parameters in the demography file.")
    if args.n_seq_indv is None:
        args.n_seq_indv = 10
    elif args.samples is not None:
        sys.exit('Error: --samples and --n-seq-indv cannot be used together.')
    if args.mut_subs_model is None:
        args.mut_subs_model = 'equal'
    elif args.mut_kappa is not None:
        sys.exit('Error: --mut-kappa and --mut-subs-model cannot be used together.')
    if args.mut_kappa is not None and not (math.isfinite(args.mut_kappa) and args.mut_kappa > 0):
        sys.exit(f'Error: --mut-kappa ({args.mut_kappa}) must be larger than 0.')
    if not 0 <= args.genome_rec_rate < 1:
        sys.exit(f'Error: --genome-rec-rate ({args.genome_rec_rate:g}) must be 0 or more, and smaller than 1.')
    if args.cpus < 1:
        sys.exit(f'Error: --cpus ({args.cpus}) must be 1 or more.')
    check_pcr_options(args.pcr_model, given)
    if not os.path.isfile(args.genome):
        sys.exit(f"Error: '{args.genome}' not found")
    if not os.path.isdir(args.out_dir):
        sys.exit(f"Error: '{args.out_dir}': output directory does not exist.")
    if args.pipeline == 'make_library_seq':
        check_population_dir(args.make_pop_sim_dir, args.out_dir)
    elif args.make_pop_sim_dir is not None:
        sys.exit('Error: --make-pop-sim-dir is only used with --make-library-seq.')
    check_previous_results(args.out_dir)
    if args.chromosomes is not None:
        if not os.path.exists(args.chromosomes):
            sys.exit(f"Error: '{args.chromosomes}' not found")
    if args.seed is None:
        args.seed = secrets.randbelow(2**32)
    return args

def main() -> None:
    '''
    Run the `radinitio` command: read the options, and run one of the stages of the pipeline. All
    that is printed goes to `radinitio.log`, in the output directory.
    Returns:
        None
    '''
    sys_stdout_bak = sys.stdout
    try:
        args = parse_args()
        pipeline = args.pipeline
        # This only replaces the log of a run that stopped before having any results
        sys.stdout = open(f'{args.out_dir}/radinitio.log', 'w')
        print(f'RADinitio version {VERSION}', flush=True)
        print(f'radinitio.{pipeline} started on {ri.now()}.\n', flush=True)
        print(f'Command: {shlex.join(["radinitio", *sys.argv[1:]])}\n', flush=True)
        if len(args.unused) > 0:
            message = f'Warning: --{pipeline.replace("_", "-")} does not use these options: {", ".join(args.unused)}'
            print(f'{message}\n', flush=True)
            print(message, file=sys.stderr)
        ri.print_dependencies()
        # Tallying loci does not use random numbers
        if pipeline != 'tally_rad_loci':
            print(f'Random seed: {args.seed}\n', flush=True)

        chromosomes = None
        if args.chromosomes is not None:
            chromosomes = ri.parse_chrom_file(args.chromosomes)
        mutation_opts = get_mutation_opts(args)
        library_opts = get_library_opts(args)
        # Options of all the stages
        options = dict(
            out_dir=args.out_dir,
            genome_fa=args.genome,
            chromosomes=chromosomes,
            min_seq_len=args.min_seq_len)

        # TODO: Read the recombination rate of each chromosome from a file, e.g., the list of chromosomes
        if pipeline == 'make_population':
            ri.make_population(
                chrom_recomb_rates=args.genome_rec_rate,
                sim_out_fmt=args.sim_out_fmt,
                msprime_simulate_args=get_population_opts(args),
                mutation_opts=mutation_opts,
                seed=args.seed,
                cpus=args.cpus,
                **options)
        elif pipeline == 'tally_rad_loci':
            ri.tally_rad_loci(library_opts=library_opts, **options)
        elif pipeline == 'make_library_seq':
            ri.make_library_seq(
                make_pop_sim_dir=args.make_pop_sim_dir,
                library_opts=library_opts,
                mutation_opts=mutation_opts,
                pcr_opts=get_pcr_opts(args, library_opts),
                seed=args.seed,
                read_sam=args.read_sam,
                cpus=args.cpus,
                **options)
        else:
            ri.simulate(
                chrom_recomb_rates=args.genome_rec_rate,
                sim_out_fmt=args.sim_out_fmt,
                msprime_simulate_args=get_population_opts(args),
                library_opts=library_opts,
                mutation_opts=mutation_opts,
                pcr_opts=get_pcr_opts(args, library_opts),
                seed=args.seed,
                read_sam=args.read_sam,
                cpus=args.cpus,
                **options)

        print(f'\nradinitio.{pipeline} completed on {ri.now()}.', flush=True)
    except SystemExit as error:
        # Errors go to the standard error. Add them to the log, if it is open.
        if isinstance(error.code, str) and sys.stdout is not sys_stdout_bak:
            print(f'\n{error.code}', flush=True)
        raise
    finally:
        if sys.stdout is not sys_stdout_bak:
            sys.stdout.close()
        sys.stdout = sys_stdout_bak

if __name__ == '__main__':
    main()
