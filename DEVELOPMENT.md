# RADinitio development notes

Working plan for version 1.3.0, developed on the `dev` branch. Update this file as work is completed or plans change.

**Status:** bugs 1 to 8 are fixed, and were released in version 1.2.5. The code has been split into modules (section 5). Bugs 9 to 11 are fixed on `dev`.

## Contents

1. [Roadmap](#1-roadmap)
2. [Known bugs](#2-known-bugs)
3. [Open questions](#3-open-questions)
4. [Tests](#4-tests)
5. [Refactor map](#5-refactor-map)
6. [Multiprocessing](#6-multiprocessing)
7. [CIGARs and code to recover from `old/`](#7-cigars-and-code-to-recover-from-old)
8. [`msprime` update](#8-msprime-update)
9. [Other TODOs](#9-other-todos)
10. [Working rules](#10-working-rules)

## 1. Roadmap

Done:

- [x] Move packaging to `pyproject.toml` and add an entry point for the `radinitio` command
- [x] Require Python 3.11 or higher
- [x] Add the `--seed` option
- [x] Write the first set of tests
- [x] Fix the known bugs (section 2)
- [x] Release the fixes as 1.2.5 (2026-12-27), and merge it into `dev`
- [x] Save baseline output from seeded runs of the corrected code
- [x] Refactor: split `__init__.py` into modules (section 5)
- [x] Fix the log-normal PCR models (bug 9), and the duplicate rate with high depth/complexity ratios (bug 10)
- [x] New model for PCR errors (bug 11)
- [x] Remove the unused functions that were deprecated or replaced (section 5)

Next, in this order:

- [ ] **Update the `msprime` code**, then save a new baseline, since the results will change
- [ ] Add CIGARs
- [ ] Add multiprocessing
- [ ] Run the tests automatically with GitHub Actions
- [ ] Release 1.3.0

The bugs come before the baseline so that wrong results are not saved as the reference. They come before the refactor so that the same fixes can be applied to the 1.2.x code.

## 2. Known bugs

Bugs 1 to 8 are in version 1.2.4, and are fixed in version 1.2.5. Bugs 9 to 11 are in all versions since 1.2.0, including 1.2.5. They are fixed on `dev`.

| # | Bug | Where | Test |
|---|---|---|---|
| 1 | [x] Variants inside negative-strand loci are ignored | `create_rad_pos_set_dict` | `test_variant_inside_locus` |
| 2 | [x] A cutsite variant is applied to only one of the two loci that share the cutsite | `filter_rad_variants` | `test_cutsite_substitution_drops_allele` |
| 3 | [x] Variants are always filtered using the SbfI cutsite, whatever the selected enzyme | `simulate`, `make_library_seq` | `test_make_library_seq_uses_selected_enzyme` |
| 4 | [x] ddRAD alleles that lose the second cutsite are not recorded as dropped | `create_allele` | `test_ddrad_second_cutsite_loss_drops_allele` |
| 5 | [x] The run crashes when a variant is simulated at position 0 of a sequence | `sim_one_chromosome` | `test_variant_at_position_zero` |
| 6 | [x] Indels are applied incorrectly in negative-strand loci (hidden by bug 1) | `variant_vcf_to_rad` | `test_variant_inside_locus` |
| 7 | [x] Some deletions that remove part of the cutsite do not drop the allele | `filter_rad_variants`, `variant_vcf_to_rad` | `test_deletion_over_cutsite_edge_drops_allele` |
| 8 | [x] The `ts` substitution model favors C>G instead of C>T | `substitution_matrices` | `test_substitution_probabilities` |
| 9 | [x] The `lognormal` and `logskewnormal` PCR models never finish in practice | `mutated_node_freq`, `generate_mut_node_log_distrib` | `test_models_with_large_clones` |
| 10 | [x] With a high depth/complexity ratio, the PCR duplicate rate is reported as 0% | `generate_pcr_dups_error_log_distrib` | `test_duplicate_rate_with_high_ratio` |
| 11 | [x] PCR errors are underestimated in large clones | `mutated_node_freq`, `adjust_dist_of_ampl_errors` | `test_errors_increase_with_cycles` |

Notes:

- **Bug 1** leaves about half of the loci without variation. It dates from April 2019 (commit `504ef4b`), and the same code is in the releases checked: 1.0.0, 1.1.0, 1.1.1, 1.2.0, and 1.2.3. In 1.2.4 output, 0 of 78 negative sdRAD loci had any variation, although the VCF had 973 variants inside them.
- **Bug 4** happens because the check is in an `elif`, so it only runs on alleles that were already discarded.
- **Bug 5** affected 0.7% of sequences with the default population options (42 of 6,000). This is about 16% of runs with 24 sequences, and nearly all runs with 1,000. The error comes from the VCF output of recent `tskit` versions. Positions are now written starting from 1, which is what `merge_vcf` already assumed.
- **Bug 6** was fixed using the position logic from `old/extract_rad_loci.py`: an indel is moved to the base after it before reversing it.
- **Bug 8** is in the C row of the matrix, `[1/4, 0, 1/2, 1/4]`, and is now `[1/4, 0, 1/4, 1/2]`. It only affected runs with `--mut-subs-model ts`.
- **Bug 9** affected these models with the default options. Their clones have up to 1 billion molecules, and each molecule was simulated one at a time, 100 times per clone size (estimated at 39 days). They now take 0.1 s, and `inheff` with 12 cycles went from 25 s to 1.4 s.
  - The method described here was later replaced by the new model for PCR errors (bug 11).
  - The number of mutated molecules was sampled directly from a beta-binomial distribution. It matches the old code and the exact distribution: in a clone of `n` molecules with one mutation, `m` have it with probability `n / ((n-1) m (m+1))`.
  - The error distributions only store the values observed, instead of one value per molecule. The resulting clone and error probabilities are the same as before, to within rounding.
  - The random numbers changed, so the baseline of the PCR runs was updated. The other runs did not change.
- **Bug 10** happened because the clone size distribution was cut at the first size with a probability below 1e-6. With a high ratio, that was already the case for clones of size 1, before the peak of the distribution. For `lognormal` with default options, a ratio of 20 gave 95% duplicates (correct), but 25 gave 0%. It is now only cut after the peak, and 25 gives 96%.
  - Clones are limited to 1,000 reads. Runs now stop with an error if more than 1% of the clones would be larger. For `lognormal` this happens somewhere between a ratio of 500 and 1,000, and for `inheff` with 12 cycles, between 100 and 300.
  - High ratios are slow to set up: about 5 s for 100 and 50 s for 500 (`lognormal`), with the new model for PCR errors.
- **Bug 11** happened because each clone could have only one mutation. This worked for small clones, but large ones should have many. See the new model below.

### Model for PCR errors (bug 11)

**Status:** implemented on `dev` in `get_ampl_error_distrib` (`pcr.py`).

**Problem.** The previous model gave each clone either no mutation or exactly one, and then counted how many molecules inherited it. A clone of 1 million molecules should have around 130 mutations with the default options. With only one, nearly all of its molecules were free of errors, so PCR errors became rarer with more cycles.

**Model.** Every time a molecule is copied, the copy can get a new mutation, with probability `mu = 1 - (1 - pol_error) ^ (2 * read_length)`. This is the probability used before, applied to each copy instead of once per clone. A copy of a mutated molecule is also mutated.

**Method.** Follow the number of molecules without errors, `u`, as the clone grows. In a clone of `n` molecules, the next one has no errors with probability `(u / n) * (1 - mu)`.

1. Up to 2,000 molecules, calculate the exact probability of each value of `u`, one molecule at a time.
2. In larger clones, take the distribution at 2,000 molecules, and reduce the fraction without errors using its exact average, which is close to `n ^ -mu`. New mutations in a clone of this size are inherited by very few molecules, so they only change the average.
3. Merge similar numbers of mutated molecules into about 100 groups, each with the total probability and the mean of its values. The groups are narrow at both ends (nearly no or nearly all molecules mutated), and wider in the middle.
4. Calculate the probabilities of the sequenced clones as before.

This does not use random numbers, so the `max_iter` option of `PCRDups` was removed.

**Checks.**

- The results match simulations of every copy, in clones of 100 to 20,000 molecules, with error rates up to 230 times the default.
- With groups, the mean error rate is the same as without them. With the default error rate, the probabilities of having 0, 1, 2, etc. mutated reads in a clone are within 1%, for clones of up to 30 reads. The first version of the groups was only narrow at the lower end, and was off by 20% or more for rare results.

**Time.** The model is calculated once per run. Compared with the previous code, it takes the same time at a ratio of 0.1 (0.1 s for `lognormal`, and 1.3 s for `inheff` with 12 cycles). At a ratio of 10, `inheff` takes 1.9 s instead of 1.5 s, and at a ratio of 100, `lognormal` takes 4.7 s instead of 1.9 s.

**Effect.** Proportion of reads with a PCR error, with the default options (2x150 bp reads, ratio of 0.1, `pol_error` of 4.4e-7):

| Model | Mean clone size | Before | New model |
|---|---|---|---|
| `inheff`, 4 cycles | 9 | 0.025% | 0.025% |
| `inheff`, 8 cycles | 77 | 0.053% | 0.054% |
| `inheff`, 12 cycles | 721 | 0.078% | 0.085% |
| `inheff`, 16 cycles | 7,100 | 0.057% | 0.117% |
| `inheff`, 20 cycles | 74,000 | 0.013% | 0.151% |
| `lognormal` | 1.1 million | 0.001% | 0.178% |
| `logskewnormal` | 0.8 million | 0.002% | 0.175% |

Results barely change up to 12 cycles. PCR duplicate rates do not change.

**Limitations.** These are the same as before:

- All the mutated reads of a clone share one mutation. With the default error rate this is a good approximation: two mutated reads in the same clone most often inherited the same one. It would be less accurate with error rates far above the default.
- Clones grow one molecule at a time, instead of in cycles, as in the current code. This gives somewhat more copies per molecule than real cycles: for `inheff`, error rates are about 15% too high with 4 cycles, and 40% with 20. It could be corrected for the `inheff` models, but the log-normal models do not define a number of cycles.

- [ ] TODO, later: correct the number of copies for the `inheff` models, using their number of cycles

## 3. Open questions

- [ ] **Several variants at one position.** `merge_vcf` can write two records for the same position, e.g., `A>C` twice. This was the case for 214 positions out of 35,137 variants in a 3 Mb test with default options. An allele that carries both has no single correct sequence. The cause is that the old `msprime` function places mutations between bases, and they are rounded to the same base in the VCF. The `msprime` update solves this (section 8). Version 1.2.5 still has this problem.
- [ ] **Published results.** Do bugs 1 to 4 affect results that were already published or shared?
- [ ] **Unused functions.** Which of those listed in section 5 are used in outside scripts?

### Decisions

- **Sites with three or more alleles** will be kept (Angel, 2026-12-27). RADinitio must support them as part of the `msprime` update (section 8).

## 4. Tests

Create an environment with the minimum Python version. `conda` or `mamba` can be used instead of `micromamba`:

```sh
micromamba create -n radinitio-dev -c conda-forge python=3.11 pip
micromamba activate radinitio-dev
python3 -m pip install -e ".[dev]"
```

Run the tests from the repository:

```sh
pytest
```

`test_baseline.py` compares the output of 14 small seeded runs with the checksums in `tests/baseline.json`. They depend on the package versions, and were made with Python 3.11, `msprime` 1.4.4, `numpy` 2.4.6, `scipy` 1.17.1, `tskit` 1.0.3, and `decoratio` 1.0.5, on macOS (arm64). With other versions, these tests are skipped. **Check that they are not skipped during the refactor.** When results are expected to change, save a new baseline and commit it with the change:

```sh
pytest tests/test_baseline.py --update-baseline
```

Tests should use the public names, such as `radinitio.create_allele`, so that they keep working when the code moves to other modules.

First set:

- [x] `test_alleles.py`: alleles made from known variants, on both strands
- [x] `test_mutations.py`: probabilities of each substitution model
- [x] `test_pcr.py`: PCR errors match simulated clones, clone probabilities match a direct calculation, all models finish, and duplicate rates are correct with high ratios
- [x] `test_pipeline.py`: every allele can be rebuilt from the genome, VCF, and genotypes
- [x] `test_pipeline.py`: reference alleles match the genome, and the dropped allele log matches the alleles

Before the refactor:

- [x] `test_seed.py`: same seed, same output, including with the seed from the log
- [x] `test_seed.py`: a full run matches `--make-population` followed by `--make-library-seq`
- [x] `test_baseline.py`: checksums of the baseline output, with fixed package versions

With each module:

- [ ] Genome: chromosome lists, gzipped FASTA, minimum length, invalid characters
- [x] Loci: limits of the ddRAD insert range
- [ ] Loci: known cutsites, loci too close together, near sequence ends, or with too many Ns
- [ ] Reads: match their allele when the error rate is 0, and read 2 is reverse-complemented
- [ ] Options: invalid settings are rejected
- [x] Seeds: derived seeds do not change, and differ between tasks
- [ ] All pipeline stages: sdRAD and ddRAD, FASTA and FASTQ, with and without PCR duplicates
- [ ] A genome without cutsites ends with a clear message
- [ ] Read counts match the requested coverage

Statistical checks (slower):

- [ ] Insert sizes, sequencing errors, and mutation types match the requested values
- [ ] PCR duplicates match the rate reported in the log
- [ ] Positive and negative loci have similar diversity

Later:

- [ ] Results are identical with 1 and 4 CPUs
- [ ] GitHub Actions: fast tests on each push, on Linux and macOS; all tests every week

## 5. Refactor map

`__init__.py` only re-exports the public names, so `radinitio.simulate()` and existing scripts keep working. `__main__.py` stays as the command line. Each module only imports from those above it.

| Done | Module | Contents |
|---|---|---|
| [x] | `utils.py` | `__version__`, `now`, `date`, `print_dependencies`, `rev_comp` |
| [x] | `rng.py` | `derive_seed`, `seed_task` |
| [x] | `enzymes.py` | `known_enzymes`, `known_enz_names`, `known_enz_set`, `RestrictionEnzyme` |
| [x] | `library.py` | `LibraryOptions` |
| [x] | `genome.py` | `Chromosome`, `load_genome`, `check_invalid_chars_in_genome`, `parse_chrom_file`, `check_brackets_in_chr_ids`, `fix_genome_bases` |
| [x] | `population.py` | `simple_msp_island_model`, `print_msp_params`, `sim_one_chromosome`, `sim_all_chromosomes`, `write_popmap` |
| [x] | `mutations.py` | `substitution_matrices`, `MutationModel` |
| [x] | `loci.py` | `RADTag`, `ReferenceRADLocus`, `double_digest`, `def_rad_tag`, `find_loci`, `report_locus_stats`, `extract_reference_rad_loci`, `avg_num_reads` |
| [x] | `variants.py` | `RADVariant`, `merge_vcf`, `create_rad_pos_set_dict`, `variant_vcf_to_rad`, `filter_rad_variants` |
| [x] | `cigar.py` | `split_cigar_str`, `extract_read_cigar`, and later the new code to build CIGARs (section 7) |
| [x] | `alleles.py` | `create_allele`, `extract_rad_alleles`, `load_sample_alleles` |
| [x] | `pcr.py` | `PCRDups` and its clone size and error functions |
| [x] | `sequencing.py` | `target_reads`, `sample_a_template`, `build_base_template_name`, `introduce_pcr_mutation`, `seq_error`, `sequence_read_pair`, `sequence_sample`, `sequence_library` |
| [x] | `pipeline.py` | `simulate`, `make_population`, `tally_rad_loci`, `make_library_seq` |
| [x] | `dropout.py` | `ri_read`, `extract_sample_reads`, `extract_reads_all_samples`, `write_read_dropout_log` (unused, see below) |

Unused functions, which nothing in the package calls:

- [x] Removed `simulate_pcr_inherited_efficiency`, `get_library_clone_size_distribution`, and `log_convert_ampl_clone_dist` (deprecated in 1.2.0), `chrom_set` (replaced by `parse_chrom_file`), and the standalone `determine_seq_clone_size_error` (`PCRDups` has its own)
- [ ] TODO: keep or remove `avg_num_reads` (now in `loci.py`), `fix_genome_bases` (now in `genome.py`; the error for invalid characters in the genome tells users to run it), and the read dropout group (`ri_read`, `extract_sample_reads`, `extract_reads_all_samples`, `write_read_dropout_log`, now in `dropout.py`)
  - `fix_genome_bases` needs a genome loaded with `load_genome`, but `load_genome` stops when it finds the characters that `fix_genome_bases` would replace. If we keep it, it needs a way to load those genomes.

## 6. Multiprocessing

Time per step, in a 46-second run (6 Mb genome, EcoRI, 8 samples, 10x coverage):

| Step | Time | Split by |
|---|---|---|
| `sequence_library` | 67% | sample |
| `extract_rad_alleles` | 23% | sample |
| All others | 10% | not needed yet |

- [ ] Time a larger, more realistic genome before starting
- [ ] Replace the lambdas in `LibraryOptions` (`ins_len`) and `MutationModel` (`indel_model`) with methods, since they cannot be sent to other processes
- [ ] Open the log in one place; `tally_rad_loci` opens it again and replaces `sys.stdout`
- [ ] Split the per-sample part of `extract_rad_alleles` into its own function
- [ ] Add an option for the number of CPUs
- [x] Give each chromosome and sample its own seed, so results do not depend on the number of CPUs

## 7. CIGARs and code to recover from `old/`

CIGARs were removed from the read names in May 2019 (commit `1cb6f28`). `create_allele` now writes the same CIGAR for all alleles, e.g., `1000M`.

- [ ] Build the CIGAR of each allele, based on `old/extract_rad_loci.py` (lines 503-549). That code fails when a deletion goes past the end of the locus.
- [ ] Use the current `extract_read_cigar` for the reads, with the length of the **reference** locus. It was correct in 40,000 random cases. The commented-out code uses the allele length, which gives the wrong final clip.
- [ ] Write the CIGARs in the allele FASTA headers (`cig=`), and leave the read names unchanged
- [ ] Test by rebuilding reads from the reference and their CIGAR

Other code worth recovering:

- [x] Position logic for negative-strand indels, from `extract_rad_loci.py` (bug 6)
- [ ] SAM output with the true position of each read, from `radsims-fa2sam`. The leading and trailing `H` values count reference bases, so they must be converted to standard SAM. It also needs mate information and support for chromosome names with `.` or `-`.
- [ ] Per-locus VCF with the true genotypes, including dropped alleles, from `extract_rad_loci.py`
- [ ] Number of template molecules from ng of DNA, from `total_molecules_per_sample` in `extract_rad_reads.py`
- [ ] Label loci with a cutsite missing in all samples (`rm_fixed_absence`), from `extract_rad_loci.py`
- [ ] Delete `old/` once everything useful is recovered; it stays in the Git history

## 8. `msprime` update

RADinitio works with current `msprime` versions, but calls `simulate()`, its deprecated 0.x function. The replacements are `sim_ancestry()` for the genealogies and `sim_mutations()` for the mutations.

### Findings

Tested with `msprime` 1.4.5:

| Topic | Result |
|---|---|
| Equivalence | Number of sites, diversity, and Fst match the old function (400 replicates of 20 kb, default model) |
| Speed | Similar: 1.7 s and 1.8 s for 9 Mb |
| Variants at the same position | Solved: mutations are placed on whole bases, with one record per position |
| Sites with three alleles | 110 of 34,741 sites with default options. They will be kept, but RADinitio only supports two alleles for now. |
| Sites without variation in the samples | 10 of 34,741 sites; these must be removed |
| REF from the genome | Possible, see below |
| Substitution models | `JC69` matches `equal`, and `HKY(kappa=0.5)` matches `tv`. `HKY(kappa=2)` matches the corrected `ts` (bug 8). `GTR`, `F84`, and custom matrices are also available. |
| Regions with Ns | A `RateMap` with a mutation rate of 0 leaves them without variants |
| Indels | No built-in model, see below |
| Position 0 | Still an error when writing the VCF, so bug 5 must be fixed either way |

**REF from the genome.** By default, `msprime` picks the ancestral base at random. It keeps bases that are already in the tree sequence, so the genome bases can be added first:

1. Run `sim_mutations()` once to get the mutated positions.
2. Add those positions to the original tree sequence, with the genome base as the ancestral state.
3. Run `sim_mutations()` again with the same seed.

All sites then had the genome base as REF, for both `JC69` and `HKY`. This relies on both runs choosing the same positions, so the code must check it. Adding every position of the genome also works without that assumption, but needs more memory: 128 MB for 5 Mb.

**Indels.** `msprime` does not simulate their length or sequence, so RADinitio must still do that and handle overlaps. Proposal: simulate them in a second `sim_mutations()` run over the same genealogy, with rate = mutation rate x indel probability. In a 3 Mb test, this gave 377 indels (1.1%, 1% requested), and only one shared a position with a substitution.

### Tasks

- [ ] Replace `simulate()` with `sim_ancestry()` and `sim_mutations()`
- [ ] Replace the island model with `Demography.island_model()`
- [ ] Keep accepting the old `msprime_simulate_args` in the Python functions. `Demography.from_old_style()` converts the populations, but the sample sizes must be passed separately.
- [ ] Accept any `Demography` object in the Python functions, e.g., for population splits
- [ ] Take REF from the genome, and use the `msprime` substitution models
- [ ] Set the mutation rate to 0 in regions with Ns
- [ ] Simulate indels in a separate run
- [ ] Support sites with three or more alleles:
  - [ ] `merge_vcf`: write all the alternative alleles in the `ALT` column
  - [ ] `filter_rad_variants`: read genotypes with any allele number, not only `0` and `1`
  - [ ] `RADVariant`: store a list of alternative alleles. `get_genotype` only accepts `0` and `1`.
  - [ ] `variant_vcf_to_rad`: convert all the alleles in negative loci, and find those that alter the cutsite
  - [ ] `create_allele`: use the alternative allele given by the genotype
  - [ ] Test alleles with two different variants at the same position
- [ ] Remove sites without variation in the samples
- [ ] Use separate seeds for the genealogy, substitutions, and indels
- [ ] Set the minimum `msprime` version in `pyproject.toml`
- [ ] Simplify `merge_vcf`, which will no longer choose the alleles of substitutions
- [ ] Test that diversity and Fst match the old results

Possible later additions: recombination maps, and demographic models from `demes` files.

## 9. Other TODOs

From comments in the code:

- [ ] Read per-chromosome recombination rates from a file
- [ ] Allow new enzymes to be added
- [ ] Improve the log messages of each step

Documentation and release:

- [ ] Tell users about the bugs fixed in 1.2.5: GitHub release and Stacks mailing list
- [ ] Update the Catchen Lab website and manual, which predate version 1.2.0
- [ ] Update the installation section of the README
- [x] Add the logo to the README (`docs/images/radinitio_logo.png`)
- [ ] Before releasing 1.3.0, change both logo links in the README to their full GitHub addresses (`https://raw.githubusercontent.com/arcolon14/radinitio/main/docs/images/radinitio_logo.png`). PyPI does not show images with relative paths.
- [x] Logo for dark mode (`docs/images/radinitio_logo_dark.png`), and remove `image.png`, an older copy that nothing used
- [ ] Publish on Bioconda

## 10. Working rules

- Nothing is pushed without Angel's review and approval.
- Each bug fix comes with a test that fails without it.
- Refactoring commits only move code. Changes in behavior go in separate commits.
- User-facing changes are added to both `ChangeLog` and the changelog in `README.md`.
- The version number is only set in `pyproject.toml`.
