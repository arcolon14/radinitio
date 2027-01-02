# RADinitio development notes

Working plan for version 1.3.0, developed on the `dev` branch. Update this file as work is completed or plans change.

**Status (2027-01-02):** the code has been split into modules (section 5), and all of them have been reviewed (section 11). Bugs 1 to 8 were fixed in version 1.2.5, and bugs 9 to 13 are fixed on `dev`. The `msprime` update is also done (section 8).

**Next:** the main problems found in the review are fixed (section 11, groups 1 to 5 and 7), and the README was checked against the code (2027-01-02). Next is running the tests with GitHub Actions. The weights for the incomplete digestion (group 6) need to be discussed first.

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
11. [Code review](#11-code-review)

## 1. Roadmap

Done:

- [x] Move packaging to `pyproject.toml` and add an entry point for the `radinitio` command
- [x] Require Python 3.11 or higher
- [x] Add the `--seed` option
- [x] Write the first set of tests
- [x] Fix bugs 1 to 8 (section 2)
- [x] Release the fixes as 1.2.5 (2026-12-27), and merge it into `dev`
- [x] Save baseline output from seeded runs of the corrected code
- [x] Refactor: split `__init__.py` into modules (section 5)
- [x] Fix the log-normal PCR models (bug 9), and the duplicate rate with high depth/complexity ratios (bug 10)
- [x] New model for PCR errors (bug 11)
- [x] Check the parameters of the island model (bug 12), and add example demographies
- [x] Remove the unused functions that were deprecated or replaced (section 5)
- [x] Update the `msprime` code: new functions, custom demographies, alleles from the genome, `--mut-kappa`, and separate indels (section 8, steps 1 to 3 and 5)
- [x] Review the code, one module at a time (section 11)

Next, in this order:

- [x] Fix the problems found in the review, in the order of section 11. Only group 6, which needs to be discussed, and minor items are left.
- [x] Add CIGARs to the alleles and reads (section 7)
- [x] Optional SAM output for the reads (section 7)
- [x] Add multiprocessing (`--cpus`), for the chromosomes and the samples (section 6)
- [ ] Run the tests automatically with GitHub Actions
- [ ] Release 1.3.0

Not scheduled yet:

- [ ] New enzymes and protocols, in this order (section 9): ambiguous cutsites, custom enzymes, and other RADseq protocols. To decide: before or after 1.3.0.

## 2. Known bugs

Bugs 1 to 8 are in version 1.2.4, and are fixed in version 1.2.5. Bugs 9 to 11 are in all versions since 1.2.0, including 1.2.5. Bugs 12 and 13 are also in 1.2.5. Bugs 9 to 13 are fixed on `dev`.

The "Where" column has the names of the functions when each bug was found. Some have since been replaced.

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
| 12 | [x] Runs never finish with no migration between populations, or with a negative growth rate | `simple_msp_island_model` | `test_wrong_island_model_parameters` |
| 13 | [x] The sequencing errors of read 2 are reversed: more frequent at the start of the read | `sequence_read_pair` | `test_errors_along_reads` |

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
- **Bug 12** happened with `--pop-mig-rate 0` and more than one population, or with a negative `--pop-growth-rate`, also in 1.2.5. The samples may never reach a common ancestor, and `msprime` kept running without any message (stopped after 25 s for 100 kb, which normally takes less than 1 s). The new `msprime` functions do not detect it either. These parameters now stop the run with an error, as do other values that are not valid, such as a population size of 0. Very low migration rates (down to 1e-6) work. Custom demographies have their own check, `check_demography`.
- **Bug 13** does not change the total number of errors, only their position in read 2. Details in section 11, `sequencing.py`.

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
- Clones grow one molecule at a time, instead of in cycles, as in the previous model. This gives somewhat more copies per molecule than real cycles: for `inheff`, error rates are about 15% too high with 4 cycles, and 40% with 20. It could be corrected for the `inheff` models, but the log-normal models do not define a number of cycles.

- [ ] TODO, later: correct the number of copies for the `inheff` models, using their number of cycles

## 3. Open questions

- [x] **Several variants at one position.** `merge_vcf` can write two records for the same position, e.g., `A>C` twice. This was the case for 214 positions out of 35,137 variants in a 3 Mb test with default options. An allele that carries both has no single correct sequence. The cause is that the old `msprime` function places mutations between bases, and they are rounded to the same base in the VCF. Solved on `dev` with the new `msprime` functions. Version 1.2.5 still has this problem.
- [ ] **Published results.** Do bugs 1 to 4 affect results that were already published or shared?
- [ ] **Unused functions.** Which of those listed in section 5 are used in outside scripts?

### Decisions

- **Sites with three or more alleles** are kept (Angel, 2026-12-27), since step 4 of the `msprime` update (section 8).
- **Incomplete digestion in ddRAD** is intended: loci with an earlier second cutsite are kept (Angel, 2026-12-27). Giving more weight to the first cutsite is still to be discussed (section 9).
- **Loci with some Ns** are kept and simulated, up to the proportion in `--lib-max-prop-n` (Angel, 2027-01-01). Their Ns are also in the alleles and the reads.
- **PHRED scores** are fixed at 37 on purpose (Angel, 2026-12-27). Modelling them is a low priority (section 11).
- Other decisions on the `msprime` update are in section 8.

### Waiting for an answer from Angel

- [x] Order of the fixes (section 11, Priorities)
- [x] Sample names for custom populations, and for the default ones (section 9)
- [ ] Should `--min-insert` and `--max-insert` be limits in sdRAD? (section 11, `library.py`)
- [ ] Digestion efficiency in ddRAD (section 9)
- [ ] Unused functions and arguments to keep or remove: `avg_num_reads`, `fix_genome_bases`, the read dropout group (section 5), `RestrictionEnzyme.olap_len`, `ploidy` in `extract_rad_alleles`, and `library_opts` in `load_sample_alleles` (section 11)
- [ ] Are VCFs from other programs supported? (section 11, `variants.py`)
- [ ] New enzymes and protocols: before or after 1.3.0, and is "3b-RAD" the same as 3RAD? (section 9)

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

`test_baseline.py` compares the output of 14 small seeded runs with the checksums in `tests/baseline.json`. They depend on the package versions, and were made with Python 3.11, `msprime` 1.4.4, `numpy` 2.4.6, `scipy` 1.17.1, `tskit` 1.0.3, and `decoratio` 1.0.5, on macOS (arm64). With other versions, these tests are skipped. **Check that they are not skipped**, especially in changes that should not alter the results. There are 566 tests in total (2027-01-02). When results are expected to change, save a new baseline and commit it with the change:

```sh
pytest tests/test_baseline.py --update-baseline
```

Tests should use the public names, such as `radinitio.create_allele`, so that they keep working when the code moves to other modules.

First set:

- [x] `test_alleles.py`: alleles made from known variants, on both strands, and files of each sample
- [x] `test_mutations.py`: probabilities of each substitution model, and random mutations
- [x] `test_pcr.py`: PCR errors match simulated clones, clone probabilities match a direct calculation, all models finish, duplicate rates are correct with high ratios, and options that are not valid
- [x] `test_population.py`: parameters of the island model, conversion of the old `msprime` arguments, simulated sites, and diversity and Fst of the example demographies
- [x] `test_simulated_variants.py`: alleles from the genome, regions with Ns, substitution models, and indels
- [x] `test_demography.py`: custom models and samples, models that never finish, and the command-line options
- [x] `test_pipeline.py`: every allele and its CIGAR can be rebuilt from the genome, VCF, and genotypes
- [x] `test_pipeline.py`: reference alleles match the genome, and the dropped allele log matches the alleles

Before the refactor:

- [x] `test_seed.py`: same seed, same output, including with the seed from the log
- [x] `test_seed.py`: a full run matches `--make-population` followed by `--make-library-seq`
- [x] `test_baseline.py`: checksums of the baseline output, with fixed package versions

With each module:

- [x] `test_loci.py`: coordinates, sequences, and status of the loci, in sdRAD and ddRAD
- [x] `test_library.py`: insert sizes, sequencing errors, and options that are not valid
- [x] `test_enzymes.py`: cutsites and remainders of the enzymes, reverse complement, and other functions of `utils.py`
- [x] `test_variants.py`: sample names, merging chromosomes, and variants in the coordinates of the loci
- [x] `test_genome.py`: chromosome lists, gzipped FASTA, minimum length, invalid characters
- [x] Loci: limits of the ddRAD insert range
- [x] Loci: known cutsites, loci too close together, near sequence ends, or with too many Ns
- [x] `test_cigar.py`, `test_dropout.py`: CIGARs of alleles, random reads, and templates, and dropout at the level of the reads
- [x] `test_sam.py`: every base of the alignments matches the genome, loci, and VCF, both coordinates agree, and flags, mates, and tags
- [x] `test_parallel.py`: same files and log with any number of processes, errors in a process, processes that are killed, and runs without a seed
- [x] `test_command.py`: the help and README have all the options, with their default values, options that are not valid, and the output of each stage
- [x] `test_sequencing.py`: reads match their allele when the error rate is 0, read 2 is reverse-complemented, sequencing errors along both reads, with and without barcodes, PCR mutations, clones, and samples with few alleles
- [x] Options: settings that are not valid are rejected (library, mutation, demographic, PCR, and command-line options)
- [x] Seeds: derived seeds do not change, and differ between tasks
- [ ] Full runs with all combinations of sdRAD and ddRAD, FASTA and FASTQ, with and without PCR duplicates. The baseline covers each option, but not all combinations, e.g., ddRAD with FASTQ or PCR duplicates.
- [x] A genome without cutsites ends with a clear message (`test_command.py`)
- [x] Sequencing errors increase along both reads (bug 13)
- [x] Read counts match the requested coverage (`test_sequencing.py`)

Statistical checks (slower):

- [x] Insert sizes (`test_library.py`), and mutation types (`test_mutations.py`, `test_simulated_variants.py`), match the requested values
- [x] PCR duplicates match the rate reported in the log
- [ ] Positive and negative loci have similar diversity

Later:

- [x] Results are identical with 1 and 4 CPUs (`test_parallel.py`)
- [ ] GitHub Actions: fast tests on each push, on Linux and macOS; all tests every week

## 5. Refactor map

`__init__.py` only re-exports the public names, so `radinitio.simulate()` and existing scripts keep working. `__main__.py` stays as the command line. Each module only imports from those above it.

| Done | Module | Contents |
|---|---|---|
| [x] | `utils.py` | `__version__`, `now`, `date`, `check_option`, `make_out_dir`, `warn`, `open_text`, `check_alleles_dir`, `print_dependencies`, `rev_comp` |
| [x] | `rng.py` | `derive_seed`, `seed_task` |
| [x] | `enzymes.py` | `known_enzymes`, `known_enz_names`, `known_enz_set`, `RestrictionEnzyme` |
| [x] | `library.py` | `LibraryOptions` |
| [x] | `genome.py` | `Chromosome`, `load_genome`, `check_invalid_chars_in_genome`, `parse_chrom_file`, `check_brackets_in_chr_ids`, `join_ids`, `fix_genome_bases` |
| [x] | `demography.py` | `load_demography`, `check_demography`, `get_reachable_populations`, `parse_samples`, `get_present_populations`, `get_example_demographies`, `copy_example_demographies` |
| [x] | `mutations.py` | `substitution_kappas`, `substitution_matrices`, `get_substitution_matrix`, `default_indel_model`, `MutationModel` |
| [x] | `population.py` | `PopulationOptions`, `island_model`, `demography_model`, `save_demography`, `PopulationDiversity`, `sim_chromosome_diversity`, `simple_msp_island_model`, `get_population_options`, `print_msp_params`, `warn_about_population`, `remove_invariant_sites`, `get_mutation_rate_map`, `sim_substitutions`, `add_indels`, `add_names_to_trees`, `sim_one_chromosome`, `sim_all_chromosomes`, `write_popmap`, `read_popmap_samples`, `get_population_names`, `check_population_names`, `check_island_model_parameters` |
| [x] | `loci.py` | `RADTag`, `ReferenceRADLocus`, `double_digest`, `def_rad_tag`, `is_too_close`, `find_loci`, `report_locus_stats`, `extract_reference_rad_loci`, `avg_num_reads` |
| [x] | `variants.py` | `RADVariant`, `read_trees`, `read_vcf`, `read_simulated_variants`, `remove_unused_alleles`, `merge_vcf`, `create_rad_pos_set_dict`, `is_in_cutsite`, `move_indel_from_cutsite`, `variant_vcf_to_rad`, `get_sample_indexes`, `check_variants_genome`, `filter_rad_variants`, `write_loci_vcf` |
| [x] | `cigar.py` | `build_cigar`, `split_cigar_str`, `extract_read_cigar`, `build_template_cigar`, `get_template_details` (section 7) |
| [x] | `alleles.py` | `create_allele`, `extract_sample_alleles`, `extract_rad_alleles`, `read_dropped_alleles`, `summarize_dropped_alleles`, `get_sample_dropped_alleles`, `report_dropped_alleles`, `load_sample_alleles` |
| [x] | `pcr.py` | `PCRDups` and its clone size and error functions |
| [x] | `sequencing.py` | `target_reads`, `sample_a_template`, `build_base_template_name`, `introduce_pcr_mutation`, `seq_error`, `sequence_read_pair`, `format_read`, `sequence_sample`, `load_and_sequence_sample`, `sequence_library`, `read_sample_pairs`, `get_sample_templates` |
| [x] | `sam.py` | `read_loci_positions`, `get_reference_length`, `convert_to_genome`, `format_sam_pair`, `write_sample_sam`, `write_sam_in_coordinates`, `write_sam_files` |
| [x] | `parallel.py` | `check_cpus`, `run_tasks` (section 6) |
| [x] | `pipeline.py` | `simulate`, `make_population`, `tally_rad_loci`, `make_library_seq`, and their common steps: `print_target_sequences`, `set_recombination_rates`, `simulate_variants`, `simulate_library` |
| [x] | `dropout.py` | `ri_read`, `extract_sample_reads`, `extract_reads_all_samples`, `write_read_dropout_log` (unused, see below) |

Unused functions, which nothing in the package calls:

- [x] Removed `simulate_pcr_inherited_efficiency`, `get_library_clone_size_distribution`, and `log_convert_ampl_clone_dist` (deprecated in 1.2.0), `chrom_set` (replaced by `parse_chrom_file`), and the standalone `determine_seq_clone_size_error` (`PCRDups` has its own)
- [ ] TODO: keep or remove `avg_num_reads` (now in `loci.py`), `fix_genome_bases` (now in `genome.py`), and the read dropout group (`ri_read`, `extract_sample_reads`, `extract_reads_all_samples`, `write_read_dropout_log`, now in `dropout.py`)
  - `fix_genome_bases` needs a genome loaded with `load_genome`, but `load_genome` stops when it finds the characters that `fix_genome_bases` would replace. If we keep it, it needs a way to load those genomes.

## 6. Multiprocessing

Time per step (2027-01-02, Apple M2 Pro, one process), before and after the faster compression. Genome of 16 Mb in 4 chromosomes, EcoRI (6,091 loci), 10 samples, 8x coverage, FASTA reads, and `--read-sam locus`:

| Step | Before | Now | Split by |
|---|---|---|---|
| `sequence_library` | 36.1 s | 17.8 s | sample |
| `sim_all_chromosomes` | 15.6 s | 16.1 s | chromosome |
| `write_sam_files` | 8.5 s | 8.4 s | sample |
| `extract_rad_alleles` | 37.9 s | 3.5 s | sample |
| `merge_vcf` | 2.6 s | 2.5 s | not needed yet |
| `extract_reference_rad_loci` | 3.4 s | 0.2 s | not needed yet |
| **Total** | 105.6 s | 50.0 s | |

Compression of each type of file, with `zlib` 1.3.2. Level 3 is not faster than 4.

| File | Level 9 | Level 6 | Level 4 (current) |
|---|---|---|---|
| Alleles of a sample | 3.57 s, 1.99 MB | 1.03 s, 2.04 MB | 0.13 s, 2.10 MB |
| Reads 1 of a sample | 2.88 s, 2.51 MB | 1.06 s, 2.61 MB | 0.14 s, 2.81 MB |
| `ri_master.vcf.gz` | 1.37 s, 1.52 MB | 0.20 s, 1.59 MB | 0.08 s, 1.85 MB |
| Reference loci | 3.32 s, 1.86 MB | 0.94 s, 1.90 MB | 0.11 s, 1.99 MB |

Speed of a prototype, with the same output files in all the cases:

| Step | 1 process | 4 processes | 8 processes |
|---|---|---|---|
| Alleles (8 samples, level 9) | 29.7 s | 7.8 s | 4.6 s |
| Reads (8 samples, 3x coverage) | 11.1 s | 2.9 s | 1.8 s |
| SAM (8 samples) | 6.7 s | 1.8 s | 1.1 s |
| Chromosomes (4 of 4 Mb) | 17.1 s | 5.8 s | - |

### Plan

The three commits are done:

- [x] **Commit 1, compression.** All the compressed files use `GZIP_LEVEL`, which is now 4 instead of 6. **Decision:** the same level in all of them, without choosing one for each type of file. The contents of the files do not change.
- [x] **Commit 2, samples in parallel** (2027-01-02). `run_tasks` (`parallel.py`) runs a function for each task, and returns the results in order. It is used in `extract_rad_alleles`, `sequence_library`, and `write_sam_files`, with the `--cpus` option (`cpus` in Python).
- [x] **Commit 3, chromosomes in parallel** (2027-01-02). In `sim_all_chromosomes`. `sim_chromosome_diversity` returns the diversity of each chromosome, instead of the tree sequence, and they are added in the order of the IDs. The log reports each chromosome when it is done, in a fixed order.

Design:

- With one process (the default), nothing is started, and the code runs as now.
- Only the standard library: `concurrent.futures.ProcessPoolExecutor`, with the `spawn` method in all the systems. With `multiprocessing.Pool`, a run can hang if a process stops with `sys.exit()` or is killed, e.g., due to its memory. With `fork`, which is not safe with threads, the processes would also start with the same random state when there is no seed.
- Each step starts its own processes, and closes them when all its samples are done, before the next step. This frees their memory, and takes about 1.5 seconds per step, mostly to import the dependencies (`decoratio` imports `scipy.stats` and `matplotlib`).
- The arguments shared by all the tasks, such as the loci and their variants, are saved to a temporary file, which each process reads once. Do not use `initargs` for them: starting a process waits until it has read its arguments, so with 14 MB they started one by one, 1.5 seconds apart.
- Threads are not an option, since the global random generators are shared by all the threads of a process.
- The results do not depend on the number of processes, since each sample and chromosome has its own seed (`seed_task`)
- Only the main process writes to the log. The others return what they have to report.
- Errors (`SystemExit`) in a process are sent to the main one, which cancels the tasks that have not started
- The longest chromosomes start first, since the total time is at least that of the longest one
- Each process only receives the sequence of its chromosome. The genome is not one of the shared arguments, since every process would load it.
- Memory: each process has a copy of the loci and their variants for the alleles (14 MB in this run, before it is loaded). The chromosomes need the most: 340 MB for 4 Mb, and 570 MB for 12 Mb, with 10 samples. Large genomes may need fewer processes for the chromosomes than for the samples.
- Python scripts that use several processes need `if __name__ == '__main__':`. This has to be in the README.

Decisions (Angel, 2027-01-02):

- Standard library only
- All the samples finish one step before the next one starts
- Start and close the processes in each step
- The option is `--cpus`, and the default is 1

- The chromosomes use the same number as the samples. The README explains the memory, and how to use a different number in each part with `--make-population` and `--make-library-seq`.

Time of `make_library_seq` with the genome above, with the same output files in both cases:

| Step | 1 process | 4 processes |
|---|---|---|
| `extract_rad_alleles` | 3.4 s | 3.9 s |
| `sequence_library` | 16.9 s | 6.8 s |
| `write_sam_files` | 8.2 s | 4.1 s |
| **Total** | 30.1 s | 16.5 s |

Simulation of the 4 chromosomes of 4 Mb (`sim_all_chromosomes`), with the same variants in all the cases. The memory is the maximum of all the processes together:

| | 1 process | 2 processes | 4 processes |
|---|---|---|---|
| Time | 17.1 s | 9.7 s | 5.9 s |
| Memory | 380 MB | 895 MB | 1,510 MB |

The alleles of this run are too fast to gain from it: 0.3 seconds per sample, and the start takes longer. The gain is larger with more samples, loci, or coverage.

Done:

- [x] Replace the lambdas in `LibraryOptions` (`ins_len`) and `MutationModel` (`indel_model`) with functions, since they cannot be sent to other processes. All the options can be sent, including `PCRDups` and `PopulationOptions`.
- [x] Split the per-sample part of `extract_rad_alleles` into its own function (`extract_sample_alleles`)
- [x] Give each chromosome and sample its own seed

## 7. CIGARs and code to recover from `old/`

CIGARs were removed from the read names in May 2019 (commit `1cb6f28`). Until version 1.3.0, `create_allele` wrote the same CIGAR for all the alleles, e.g., `1000M`.

- [x] Build the CIGAR of each allele (`build_cigar`). It uses the same list of bases as the sequence of the allele, so they always agree. The code in `old/extract_rad_loci.py` (lines 503-549) made them separately, and failed when a deletion went past the end of the locus.
- [x] Write the CIGARs in the allele FASTA headers (`cig=`)
- [x] Write one CIGAR in the names of the reads (`build_template_cigar`), before the number of the clone. The names go from general to specific: locus, sample, allele, template, clone, and duplicate. **Decision:** both reads share the CIGAR, since programs such as aligners need the same name in both, and it has an `N` for the bases of the locus between them. The position is not included, since the template always starts at the cutsite.
- [x] The `N` hides the indels between the reads, so `get_template_details` and `get_sample_templates` find the exact insert size and gap, from the CIGAR of the allele. They are only in Python.
- [x] `extract_read_cigar` returns the position in the locus and a standard CIGAR, instead of the `H` clips
- [x] Test by placing every base of the reads in the reference locus with the CIGAR, and comparing the mismatches with the VCF
- [x] Optional SAM files with the true alignments of the reads (`--read-sam`, `sam.py`), without the limitations of the shared CIGAR. **Decisions:**
  - Two coordinates: the genome, to compare with aligned reads, and the locus, with positions from the cutsite. Off by default, and the reads are always written.
  - Made from the files with the reads and alleles, so they do not change the results of a seed, and can be made after a run
  - Plain text SAM, without compression, so that users can compress them with `samtools`. They are written in Python. `pysam` is not a dependency for now, so there is no BAM output.
  - PCR duplicates are not marked in the flag. The clone is in the `MI` tag.
- [x] Compared with `bwa mem` (2027-01-01, 22,660 reads with 10% indels): same chromosome and strand in all the reads, and same position in 99.8%. The mate information is the same as in `samtools fixmate`.

Other code worth recovering:

- [x] Position logic for negative-strand indels, from `extract_rad_loci.py` (bug 6)
- [x] SAM output with the true position of each read, from `radsims-fa2sam` (now `sam.py`, see above)
- [x] Per-locus VCF, including dropped alleles (section 9), from `extract_rad_loci.py`
- [ ] Number of template molecules from ng of DNA, from `total_molecules_per_sample` in `extract_rad_reads.py`. The copy in `pcr.py` was removed, so this is the only one.
- [ ] Label loci with a cutsite missing in all samples (`rm_fixed_absence`), from `extract_rad_loci.py`
- [ ] Delete `old/` once everything useful is recovered; it stays in the Git history

## 8. `msprime` update

RADinitio used `simulate()`, the deprecated 0.x function of `msprime`. It now uses `sim_ancestry()` for the genealogies and `sim_mutations()` for the mutations. The findings below are from before the update, and explain the plan.

### Findings

Tested with `msprime` 1.4.5:

| Topic | Result |
|---|---|
| Equivalence | Number of sites, diversity, and Fst match the old function (400 replicates of 20 kb, default model) |
| Speed | Similar: 1.7 s and 1.8 s for 9 Mb |
| Variants at the same position | Solved: mutations are placed on whole bases, with one record per position |
| Sites with three alleles | 110 of 34,741 sites with default options. They are kept (step 4). |
| Sites without variation in the samples | 10 of 34,741 sites; these must be removed |
| REF from the genome | Possible, see below |
| Substitution models | `JC69` matches `equal`, and `HKY(kappa=0.5)` matches `tv`. `HKY(kappa=2)` matches the corrected `ts` (bug 8). `GTR`, `F84`, and custom matrices are also available. |
| Regions with Ns | A `RateMap` with a mutation rate of 0 leaves them without variants |
| Indels | No built-in model, see below |
| Position 0 | Still an error when writing the VCF, so the fix of bug 5 is still needed |

**REF from the genome.** By default, `msprime` picks the ancestral base at random. It keeps bases that are already in the tree sequence, so the genome bases can be added first:

1. Run `sim_mutations()` once to get the mutated positions.
2. Add those positions to the original tree sequence, with the genome base as the ancestral state.
3. Run `sim_mutations()` again with the same seed.

All sites then had the genome base as REF, for both `JC69` and `HKY`. This relies on both runs choosing the same positions, so the code must check it. Adding every position of the genome also works without that assumption, but needs more memory: 128 MB for 5 Mb.

**Indels.** `msprime` does not simulate their length or sequence, so RADinitio must still do that and handle overlaps. Proposal: simulate them in a second `sim_mutations()` run over the same genealogy, with rate = mutation rate x indel probability. In a 3 Mb test, this gave 377 indels (1.1%, 1% requested), and only one shared a position with a substitution.

### Findings on demographies

Tested with `msprime` 1.4.4. Before the update, all populations had the same size, growth rate, and number of samples, and exchanged migrants at the same rate. Anything else needed a Python script.

| Topic | Result |
|---|---|
| Custom models | `demes` files work. They are a standard text format to describe demographies: population sizes, splits, bottlenecks, admixture, and migration. `demes` is already installed with `msprime`. |
| Example | The `founder` example: a small population founded from a large one, with a bottleneck and one-way migration. Simulated diversity (0.0055 and 0.0012) and Fst (0.52) were close to the theory (0.0056, 0.0011, and 0.53). |
| Current options | `Demography.island_model()` gives exactly the same model |
| Time units | Models in years are converted to generations |
| Ancestral populations | Can be sampled by mistake: the samples are then from the past. Only populations that exist in the present should be sampled by default. |
| Models that never finish | Not detected by `msprime` (bug 12). A check of the oldest part of the model identified them, and accepted all the valid models tested. |
| Expected diversity | `msprime` can calculate it before the run, but it took 25 s for the example. The diversity and Fst of the simulated genealogies take about 1 s for 20 Mb. |

**Large chromosomes.** The time increases faster than the length, and with the population size. `msprime` has an approximation (`SMCK`) that ignores some rare recombination events. Simulation time of the genealogies, for 20 individuals:

| Model | Length | Current method | `SMCK` |
|---|---|---|---|
| Default options | 5 Mb | 0.8 s | - |
| Default options | 20 Mb | 10 s | 2.4 s |
| Default options | 60 Mb | not tested | 9.5 s |
| `founder` example | 20 Mb | 33 s | 2.3 s |

Diversity was the same (within 1%) in these single runs. This needs more replicates, and a check of the correlation between nearby variants, before recommending it.

### Plan

**Status:** approved (Angel, 2026-12-27). Steps 1 to 3 and 5 are done. Step 4 is postponed.

The steps are separate commits, each one tested. All of them change the simulated variants for a given seed, so the baseline is updated in each step.

**Step 1. New functions, same model** (done)

- [x] `PopulationOptions` class: demography, samples per population, and mutation rate
- [x] Replace `simulate()` with `sim_ancestry()` and `sim_mutations()`, and the island model with `Demography.island_model()`
- [x] Keep accepting the old `msprime_simulate_args` in the Python functions. `get_population_options()` converts them, including past events. `simple_msp_island_model()` still returns the old arguments, for existing scripts, and `radinitio` uses the new `island_model()`.
- [x] Use separate seeds for the genealogy and mutations. Indels have their own (step 5).
- [x] Set the minimum `msprime` version: 1.3.4. Versions 1.3.0 and 1.3.3 failed to import in a new Python 3.11 environment.
- [x] Remove sites without variation in the samples
- [x] Test that diversity and Fst match the old function. With 1,050 replicates of 40 kb in a model with growth, the mean diversity was 0.00354 with both.

In this step, mutations still used alleles 0 and 1, and `merge_vcf` chose the nucleotides. Step 3 replaced this.

**Step 2. Demographies** (done)

- [x] Example `demes` files in `radinitio/demographies/`, with comments on how to modify them: `island`, `split`, `bottleneck`, `stepping_stone`, and `founder`. They are installed with the package.
- [x] Check the parameters of the island model (bug 12)
- [x] `--demography`: the name of an example (e.g., `split`) or the path to a `demes` file. The default is `island`, which is the same as the previous default model.
- [x] `--n-pops`, `--pop-eff-size`, `--pop-mig-rate`, and `--pop-growth-rate` modify the island model, with the same defaults as before. Stop with an error if they are used with another demography.
- [x] `--copy-demographies`: copy the example files to a directory, since it is hard to find them in an installed package
- [x] `--samples main=10,founder=5`: number of individuals per population, for `demes` files and for the island model. Without it, `--n-seq-indv` applies to every population that exists in the present.
- [x] Use the population names of the file in `popmap.tsv`. The island model uses `pop1`, `pop2`, etc.
- [x] Stop with a clear message if a custom demography can never finish, or if a population does not exist
- [x] Report the diversity of each population, and Fst, in the log
- [x] Save the model in the output directory as a `demes` file, so that the run can be repeated or edited
- [x] Accept any `msprime.Demography` in the Python functions, with `PopulationOptions`
- [x] Add a README section on demographies
- [x] Test the diversity and Fst of the example files

The check for models that never finish follows the populations that the ancestors of the samples can reach, through splits, admixture, mass migration, and migration rates. In the oldest period, they must all end in one connected group. Simulated variants, alleles, and reads did not change in this step.

Limitation: `demography.yaml` is not saved for models with growth in their oldest period, such as the island model with `--pop-growth-rate`, since `demes` files cannot describe them.

**Step 3. Alleles from the genome** (done)

- [x] Take REF from the genome, and use the `msprime` substitution models. Keep the names `equal`, `ts`, and `tv`.
- [x] Set the mutation rate to 0 in regions with Ns, and leave them out of the reported diversity
- [x] Simplify `merge_vcf`, which no longer chooses the alleles of substitutions
- [x] Test the REF bases, regions with Ns, substitution probabilities, and indels
- [x] `--mut-kappa`: any transition bias, with the `HKY` model. `equal`, `ts`, and `tv` are now kappas of 1, 2, and 0.5.

`sim_substitutions` (`population.py`) runs `sim_mutations()` twice, as described above, and stops if the positions are different. The substitution model is the same as `HKY` with equal base frequencies, or `JC69` when kappa is 1. It uses its own matrix, since `msprime.HKY()` fails with some values of kappa due to rounding errors. For 20 Mb, adding the mutations takes 0.65 s, instead of 0.26 s.

`merge_vcf` still chooses the alleles if they do not match the genome, for VCFs made by users with other programs.

**Step 4. Sites with three or more alleles** (done, 2027-01-01)

- [x] Leave out alleles that no sample has (`remove_unused_alleles`). After A > C > G, the samples can have only A and G.
- [x] `merge_vcf`: write all the alternative alleles in the `ALT` column
- [x] `RADVariant`: store a list of alternative alleles (`alts`), and if each of them alters the cutsite (`cut_variants`). `get_genotype` returns the number of the allele.
- [x] `filter_rad_variants` and `variant_vcf_to_rad`: convert all the alleles in negative loci
- [x] `create_allele`: use the alternative allele given by the genotype
- [x] Test the genotypes against the tree sequence, and the alleles against the genome in both strands

The simulated sites with three or more alleles are always substitutions, since indels are simulated separately. In VCFs from other programs, those with indels, or that do not match the genome, are still removed and reported.

`RADVariant` has one object per site, instead of one per alternative allele, to be able to write a VCF of the loci (section 9).

Checked with two genomes of 1.5 Mb and a mutation rate of 7e-7: 10,808 sites were added to 280,565, and the others did not change. Of these, 9,390 have three or more alleles in the samples, and 1,418 only have two. All the alleles that changed are in loci with added sites. With the default rate, 0.4% of the sites have three alleles for 20 individuals, and 0.6% for 200.

**Step 5. Indels** (done)

- [x] Simulate indels in a separate run over the same genealogy, with their own seed
- [x] Decide what to do when an indel overlaps other variants: keep the current rule. `merge_vcf` removes the variants inside a deletion, or in the base after an indel, and reports their number.
- [x] Test the proportion of indels, their genotypes, and the overlaps

`add_indels` (`population.py`) simulates which samples have each indel, and `MutationModel.indel` chooses the length and sequence. `--genome-mut-rate` is still the total rate: indels use `--mut-indel-prob` of it, and substitutions the rest. If both are at the same position, the indel is kept, since they are less common: 23 of 242,164 variants in 20 Mb. This took 0.4 s.

VCFs made with other programs can now include their own indels, if the alleles match the genome. For variants that do not match it, `merge_vcf` still chooses new alleles, including indels.

**Tree sequences as the default output** (done)

- [x] Save the simulated variants of each chromosome as tree sequences, with the sample names and the chromosome ID
- [x] `--sim-out-fmt vcf`: save VCFs instead
- [x] Use a single directory for both formats, `msprime_variants/`
- [x] Compress the tree sequences with `tszip` (`chr1.trees.tsz`). `tszip.load()` opens them, and also files that are not compressed.
- [x] `read_simulated_variants` finds the format of each chromosome, and stops if there are several files, so `merge_vcf` works with both
- [x] Test that the other results are the same with both formats

The reasons are that tree sequences keep the genealogies, and have sites with any number of alleles, which helps with step 4. The downstream code still reads `ri_master.vcf.gz`.

File sizes in MB, with the default model:

| Simulation | VCF, uncompressed | VCF, gzipped | Trees | Trees, gzipped | Trees, `tszip` |
|---|---|---|---|---|---|
| 10 Mb, 20 individuals | 13.3 | 1.4 | 11.5 | 4.0 | 2.9 |
| 20 Mb, 20 individuals | - | 2.8 | 23.3 | 8.1 | 6.0 |
| 10 Mb, 200 individuals | - | 7.1 | 18.8 | 6.7 | 4.9 |
| 1 Mb, 2,000 individuals | 195.8 | 7.3 | 3.1 | 1.0 | 0.8 |

Compressed trees are larger than gzipped VCFs with few samples, smaller with about 200, and much smaller with thousands.

`tszip` was chosen over gzip (Angel, 2027-01-01). It is the standard tool for these files, which are about 25% smaller, and its reader opens them directly. It is slower, and adds seven packages to the installation.

`tszip` fills short columns up to the chunk size, 8 million values by default. RADinitio uses chunks of 65,536 values (`chunk_size`, which needs `tszip` 0.3.0). The files have about the same size. For 20 Mb and 20 individuals, writing took 5 s instead of 16 s, and the peak memory was 417 MB instead of 839 MB. For a 10 kb sequence, it took 0.1 s instead of 1.7 s, which matters in genomes with many small scaffolds.

**Later**

- [ ] Option to use the `SMCK` approximation for large chromosomes, after more tests
- [ ] Base frequencies, and other substitution models (`GTR`)
- [ ] Recombination maps, and recombination rates for each chromosome, read from a file (e.g., a second column in the list of chromosomes)

### Decisions on the `msprime` update

Angel, 2026-12-27:

- Custom demographies use `demes` files, and several examples are provided for users to modify.
- The island model and its options are still the default. The default model is one of the example files.
- Parameters that would never finish stop the run with an error.
- `SMCK` will be an option, not the default.
- `--mut-kappa` sets the transition bias. The `--mut-subs-model` options stay, and `equal` is still the default.
- Variants that overlap with indels are still removed.
- Tree sequences are the default output of the simulations, and VCFs are an option (2027-01-01).
- Sites with three or more alleles are kept.

## 9. Other TODOs

Requested by Angel:

- [x] **New sample names** (2027-01-01): `ri_<population>_<number>`, e.g., `ri_pop1_01` or `ri_founder_01`
  - The numbers start from 1 in each population, and are padded to the length of the largest one. The default populations are `pop1`, `pop2`, etc.
  - Names of sampled populations can only have ASCII letters and numbers, and up to 20 characters, so the sample names always have three fields separated by `_`. Names that only differ in case are rejected, since macOS would use the same files for both. Checked in `check_population_names` (`population.py`).
  - `PopulationOptions.get_sample_names` is the only function that makes the names. They are saved in the tree sequences (or VCFs) of each chromosome, and `merge_vcf` copies them, so `rename_vcf_samples` was removed.
  - The random seed of each sample depends on its name, so the reads of a given seed changed. Variants and genotypes did not.
- [x] **VCF of the RAD loci** (2027-01-01): `rad_alleles/rad_loci.vcf.gz`, with the variants in each locus and the dropped alleles. `extract_rad_alleles` writes it with the alleles, using `write_loci_vcf` (`variants.py`).
  - The locus is the chromosome, as in the old `extract_rad_loci.py`. `INFO` has the position and alleles in the genome, and a `cutsite` label.
  - Dropped alleles are missing (`.`), instead of `*` and a `<DEL>` row as in the old format (Angel). The VCF specification (4.2 to 4.5) does not mention allele dropout: `*` is for alleles missing due to an overlapping deletion, `<DEL>` is a structural deletion, and `.` is used when a call cannot be made.
  - Variants in the part of the cutsite outside of the locus sequence are not included (Angel). The alleles that they drop are still missing in the other variants.
  - Tested by making all the alleles again from this VCF and the sequences of the loci
  - `dropped_alleles.tsv.gz` is kept (Angel). It has all the dropped alleles, including those in loci without any variants in the VCF, e.g., if the only one is in the part of the cutsite outside of the locus. It also has the reason: `1` for the main cutsite, and `2` for the second.
  - `summarize_dropped_alleles` counts the dropped alleles of each sample and each locus from this file, including how many genotypes have only one allele, which look homozygous, or none. `get_sample_dropped_alleles` gives the dropped alleles of one sample. The log has a summary.

- [ ] **Incomplete digestion in ddRAD** (2026-12-27, to discuss). Loci with an earlier second cutsite are kept on purpose, since real datasets have fragments from incomplete digestions. The first cutsite should be sampled more often than the others.
  - Now, `sample_a_template` (`sequencing.py`) chooses any of the cutsites in the insert size range with the same probability. Cutsites before the range are ignored, so these loci have the same coverage as those without them.
  - Possible model: each cutsite is cut with a probability `e` (digestion efficiency). A fragment ends at the first cutsite with probability `e`, at the second with `e(1-e)`, and at the number `k` with `e(1-e)^(k-1)`. The count includes the cutsites before the range, which make fragments that are too short.
  - With this model, loci with earlier cutsites have a lower coverage. With `e = 1`, the digestion is complete, and they have no reads.
  - To decide: the default value of `e`, its command-line option, if the loci should differ in coverage or only in the choice of cutsite, and if the main cutsite can also be missed

- [ ] **Enzymes with ambiguous cutsites** (2026-12-27): IUPAC codes such as `R`, `Y`, `W`, or `N`, e.g., ApeKI (`G/CWGC`). All the enzymes available now only have `A`, `C`, `G`, and `T`. Only the cutsite is ambiguous: the genome must still have only `A`, `C`, `G`, `T`, and `N`.
  - Use a single function to check if a sequence matches a cutsite, and use it in all the steps below. An `N` in the genome is an unknown base, so it should not match any code.
  - Finding cutsites: `find_loci` and `double_digest` (`loci.py`) search for the exact sequence. Convert the codes to a pattern, e.g., `GC[AT]GC`, that also finds cutsites that overlap.
  - Cutsites that overlap: do this at the same time, following the plan in section 11, `loci.py`. Group them as a single cutsite, and drop an allele only if it loses all of them.
  - Both strands: the code assumes that the cutsite is its own reverse complement, so it only searches one strand. For the others, search for both.
  - Mutations: `variant_vcf_to_rad` (`variants.py`) drops the allele with any substitution in the cutsite. With `GCWGC`, an `A` to `T` at the `W` keeps the cutsite, but an `A` to `G` does not. Apply the variants to the cutsite, and check if the result still matches. The indels that leave the cutsite intact are already moved outside of it by `move_indel_from_cutsite`, which compares the exact sequence of the cutsite.
  - Alleles that keep the cutsite must have their variant in the reads, since it is now real variation inside the remainder
  - `create_allele` (`alleles.py`) checks that the allele starts with the exact remainder. Use the same function.
  - `rev_comp` (`utils.py`) changes all codes other than `A`, `C`, `G`, and `T` to `N`. The cutsites need the complement of each code, e.g., `R` to `Y`.
  - Tests: cutsites for each code, both strands, variants that keep or lose the cutsite, and the same results as now for the current enzymes
- [ ] **Custom enzymes** (2026-12-27), with an option and examples for users. `RestrictionEnzyme` only accepts the enzymes in `known_enzymes`.
  - Possible design: a YAML file, given with a new option (e.g., `--enzyme-file`), and then used by name in `--enz` and `--enz2`:

    ```yaml
    enzymes:
      - name: ApeKI
        cutsite: G/CWGC
    ```

  - Provide an example file, and an option to copy it, as with `--copy-demographies`
  - Documentation (requested again by Angel, 2027-01-02): how to add and use a custom enzyme, with example YAML files, and the list of available enzymes. In the README, and later in Read the Docs.
  - Check the file: one `/` in each cutsite, valid codes, and repeated names. Decide if users can replace an available enzyme.
  - The `/` is the position of the cut in the 5' to 3' strand, as in the pages of the manufacturers, e.g., `CCTGCA/GG` for SbfI. The current list already uses it (2027-01-01).
  - Write the cutsite of the enzyme in the log, and save the file with the output, to be able to repeat a run
  - Reading YAML needs a package: `demes` already installs `ruamel.yaml`, but it should be added to `pyproject.toml` if it is used directly
  - This can be done before the ambiguous cutsites, if the codes are rejected until then
- [ ] **Other RADseq protocols** (2026-12-27), e.g., 2b-RAD and 3b-RAD. This needs the ambiguous cutsites, and changes in the library options and the definition of the loci.
  - 2b-RAD uses type IIB enzymes, which cut at both sides of their cutsite and make short fragments of a fixed length: 33 bp with BsaXI, and 36 bp with AlfI and BcgI. The cutsites have Ns inside, e.g., `GCANNNNNNTGC` for AlfI, and some are not their own reverse complement, e.g., `ACNNNNNCTCC` for BsaXI. Check the cutsites and cut positions with the manufacturer.
    - Loci: one for each cutsite, with the cutsite in the middle, instead of two that start at it. The `/` notation needs two cuts, outside the cutsite.
    - Library: no insert size, and reads that can be longer than the fragment. `LibraryOptions` now requires inserts longer than the reads.
    - Alleles: a mutation in the fixed bases of the cutsite drops the allele, but one in the Ns or in the flanks is normal variation. The start of the allele is no longer the cutsite.
    - Indels change the sequence between the cuts, but not the length of the fragment
  - 3b-RAD: confirm with Angel if this is 3RAD (Bayona-Vásquez et al. 2019, <https://peerj.com/articles/7724>). It is similar to ddRAD, with a third enzyme that cuts the adapter dimers. The loci may be the same as in ddRAD, except for those that the third enzyme also cuts.
  - Design: `library_type` is now checked in several modules. Consider one class for each protocol, with its options, how it finds its loci, how it checks the cutsites of an allele, and how it makes a fragment. Move sdRAD and ddRAD first, without changing their results, and then add the new protocols.
  - Update the README, the options, and the tests, and add baseline runs for each protocol

From comments in the code:

- [x] Improve the log messages of each step: number of variants in the loci and in their cutsites, alleles, dropped alleles, and reads. They are counted in `filter_rad_variants` and `sequence_sample`, without reading the files again.

Documentation and release:

- [ ] Tell users about the bugs fixed in 1.2.5: GitHub release and Stacks mailing list
- [ ] Update the Catchen Lab website and manual, which predate version 1.2.0
- [ ] Update the installation section of the README
- [ ] Write the "Demographic models" section of the README, which is a placeholder with TODOs (Angel): parameters of each example, when to use it, how to modify it, and the expected diversity and Fst. Finish it before releasing 1.3.0, since PyPI also shows the README.
- [x] Add the logo to the README (`docs/images/radinitio_logo.png`)
- [ ] Before releasing 1.3.0, change both logo links in the README to their full GitHub addresses (`https://raw.githubusercontent.com/arcolon14/radinitio/main/docs/images/radinitio_logo.png`). PyPI does not show images with relative paths.
- [x] Logo for dark mode (`docs/images/radinitio_logo_dark.png`), and remove `image.png`, an older copy that nothing used
- [ ] Publish on Bioconda
- [ ] **Read the Docs** (Angel, 2027-01-02, for later): set up a documentation page. It could have the long sections of the README (examples, outputs, demographic models, and custom enzymes), and the Python functions, made from their docstrings. To decide: if it replaces the manual in the Catchen Lab website.

Plots (Angel, 2027-01-02, for later):

- [ ] **Demographic models:** a plot of each example, for the "Demographic models" section of the README. `demesdraw` makes them from `demes` files. It would only be needed to make the images, not as a dependency of RADinitio.
- [ ] ***In silico* digestions**, with `matplotlib` (Angel). It is now only installed through `decoratio`, so add it to `pyproject.toml`, the log, and the README when the first plot is added.
  - Density of loci along each chromosome, in windows of 100 kbp (to confirm; it could be an option)
  - Distances between adjacent loci: average, and distribution. Measure them between cutsites, since the two loci of a cutsite are next to each other.
  - Estimated coverage: to define
  - To decide: if `--tally-rad-loci` always makes the plots, or only with an option or a Python function, and if they use all the loci or only those retained

Other outputs (Angel, 2027-01-02, for later):

- [ ] **BED file with the coordinates of the loci**, to view them in a genome browser or use them with `bedtools`. It can replace or complement `reference_rad_loci.stats.gz`.
  - Proposal: complement it. The BED would have the chromosome, start, end, locus ID, and strand of the retained loci, and the stats file would still have the status of all of them, including those removed.
  - The span of each locus is an estimate. In sdRAD, it goes from the cutsite to the mean insert size (or the mean plus two standard deviations, to decide). In ddRAD, it can end at the second cutsite, which is known. If there are several in the size range, decide which one to use.
  - BED positions start from 0 and do not include the end, unlike those in the other files. Test them against the sequences in `reference_rad_loci.fa.gz`.

## 10. Working rules

- Nothing is pushed without Angel's review and approval.
- Each bug fix comes with a test that fails without it.
- Refactoring commits only move code. Changes in behavior go in separate commits.
- Changes that should not alter the results are compared with the previous code, and the baseline must not change. When the results are expected to change, the new baseline is in the same commit.
- This file is updated with each change.
- User-facing changes are added to both `ChangeLog` and the changelog in `README.md`.
- The version number is only set in `pyproject.toml`.

## 11. Code review

**Status:** finished (2026-12-27). Every function was reviewed, one module at a time, without changing the results: unused variables and repeated code were removed, and missing documentation was added. Problems that need a change in behavior are listed below, to be fixed in separate commits.

Every function and class has a docstring with a description, its arguments, and what it returns.

| Done | Module |
|---|---|
| [x] | `genome.py` |
| [x] | `utils.py`, `rng.py`, `enzymes.py` |
| [x] | `library.py` |
| [x] | `mutations.py` |
| [x] | `demography.py`, `population.py` |
| [x] | `loci.py` |
| [x] | `variants.py` |
| [x] | `alleles.py` |
| [x] | `pcr.py` |
| [x] | `sequencing.py` |
| [x] | `pipeline.py`, `__main__.py` |
| [x] | `cigar.py`, `dropout.py` (unused for now) |

### Priorities

Proposed order for the fixes below. Each group is one commit. Groups 1 to 5 and 7 are done.

Before 1.3.0, since the results are wrong or information is lost without an error:

1. [x] Reads (`sequencing.py`): errors of read 2 (bug 13), barcodes, unused FASTQ read pair, samples with few alleles, and compression level
2. [x] Samples (`alleles.py`, `variants.py`, `population.py`): find the genotypes by name, with the new sample names (section 9)
3. [x] Loci (`loci.py`): loci with Ns, no kept loci, ddRAD loci near the start of a chromosome, and the insert size range. Overlapping cutsites will be done with the ambiguous ones (section 9).
4. [x] Input genome (`genome.py`): missing or repeated chromosomes, empty sequences, and `chr1,chr2`
5. [x] Command line and log: do not erase the log of a previous run, ignored PCR options, add the command to the log, clear errors for options that are not valid, and typos

If there is time, or in a later version:

6. [ ] Weights for the incomplete digestion in ddRAD (section 9). Discuss first.
7. [x] Remaining small fixes: cutsite indels, enzyme names, `oops` messages, variants from another genome, genomes with the wrong extension, paths of `fix_genome_bases`, default PCR models, and warnings. The headers of the VCFs of each chromosome are left as is. The items below that are still open are minor.
8. [ ] Decide if VCFs from other programs are supported

Low priority: PHRED scores, and `dropout.py`.

Groups 1 to 3 change the results of a given seed, so they need a new baseline.

### Future fixes: `genome.py`

All were confirmed by running the code.

Wrong or missing results without an error:

- [x] `load_genome`: IDs in the chromosome list that are not in the genome are ignored. A typo removes a chromosome from the simulation without a warning.
- [x] `load_genome`: if two sequences have the same ID, only the last one is kept
- [x] `load_genome`: an empty file, or one without headers, loads a sequence with `None` as its ID
- [x] `parse_chrom_file`: `chr1,chr2` (without a space) is accepted as a single ID, while `chr1, chr2` is an error. It is still accepted, since some assemblies have commas in their IDs, but it is now an error if it is not in the genome. The message suggests writing one ID per line.
- [x] `fix_genome_bases`: a path that ends in `.gz` can lose other characters: `zebra.fa.gz` is written to `ebra.fa.gz`, and `./genome.fa.gz` becomes `/genome.fa.gz`, in the root directory. Use `removesuffix()`. Done.
- [x] `fix_genome_bases`: replaces an existing file without a warning, if the path is given without `.gz` Now it stops.

Unclear errors:

- [x] `load_genome`: sequences without any bases are loaded, and `msprime` then fails with `Position values not strictly increasing`
- [x] `load_genome`: a header without an ID fails with `IndexError`
- [x] `check_invalid_chars_in_genome`: report the characters found and their sequences. A space at the end of a line is also an error, and the message does not make this clear.
- [x] `check_invalid_chars_in_genome`: the message suggests `fix_genome_bases`, which cannot load these genomes (section 5). It now suggests replacing the bases with `N`.
- [x] `load_genome`: a gzipped file without `.gz` in its name, or the opposite, fails with an unclear error (`UnicodeDecodeError` or `BadGzipFile`) `open_text` finds gzipped files from their first two bytes.

All of these errors say which file is wrong, the FASTA or the chromosome list, and are also written to the log. Problems in sequences that are not selected are ignored.

### Future fixes: `utils.py`, `rng.py`, `enzymes.py`

- [x] `print_dependencies`: add the versions of `tskit` and `demes`, and of Python
- [ ] `derive_seed`: accept `numpy` integers as seeds. Now, `np.int64(3)` fails with `Seed (3) must be an integer >= 0`.
- [x] `known_enzymes`: the correct name is `HindIII`, not `HinDIII`. It only changes the name in the log, since the names are not case sensitive.
- [x] `known_enzymes`: the log shows the wrong cut position for enzymes with a 3' overhang, e.g., `CC/TGCAGG` for SbfI, which cuts `CCTGCA/GG`. The loci and reads are correct.
- [ ] Add the list of available enzymes to the README (with the custom enzymes, section 9). It is only shown in the error for an unknown enzyme.
- [ ] Decide: `RestrictionEnzyme.olap_len` is not used. Keep or remove?

### Future fixes: `library.py`

- [x] In sdRAD libraries, the insert size range (mean -/+ 2 standard deviations) is checked but not used. This rejects valid options: a mean of 200 bp with reads of 150 bp stops with `Minimum insert size (126) must be greater than read length`.
- [x] A coverage of 0 or less is accepted. The run finishes without errors, and without any reads.
- [x] A read length of 1 fails with `ZeroDivisionError`
- [x] The error for a long second barcode shows the length of the first one
- [x] No message if the standard deviation of the insert size is 0 or less. Typo in the message for the 3' error (`but be higher`).
- [ ] Sequencing error rates under 1e-6 are rounded down to 0
- [ ] Decide: should `--min-insert` and `--max-insert` limit the insert sizes in sdRAD? Now, they are only used to calculate the mean and standard deviation, so some inserts are outside this range.

### Future fixes: `mutations.py`

- [ ] `MutationModel.random_mutation`: decide what to do with bases other than `A`, `C`, `G`, and `T` (comment in the code from 2019)
- [x] Typos: `substution model` in the log, and `Subsitution matrices` in an error
- [ ] Deletions next to a region with Ns can include some of them, e.g., REF `GTNN` and ALT `G`
- [x] The message for a wrong insertion/deletion ratio says that it must be greater than 0, but 0 is valid (only deletions)

### Future fixes: `demography.py`, `population.py`

- [x] Chromosome IDs with a `/` fail with `FileNotFoundError`, since the ID is the name of the VCF
- [x] The VCFs of each chromosome (`--sim-out-fmt vcf`) have `1` as the ID of the chromosome, and a length that is 1 bp too long. Left as is: both come from the `write_vcf()` function of `tskit`. `ri_master.vcf.gz` is correct.
- [ ] The diversity in the log includes the variants that `merge_vcf` removes because they overlap with indels
- [x] Very high mutation rates can take too long, without a message. In Python, a rate of 2 for 2 kb did not finish in 20 s. The command line only rejects rates of 1 or more. Add a warning, or a lower limit. Now there is a warning above 1e-4 (`warn_about_population`).
- [x] Add a warning if there are more sampled individuals than the population size
- [ ] No message when an old `msprime.simulate()` model has an odd number of sequences, or when the recombination rate is an integer, such as `0`. `PopulationOptions` accepts decimals as the number of individuals.

### Future fixes: `loci.py`

Wrong results without an error:

- [ ] **ddRAD loci with an earlier second cutsite are kept.** `double_digest` accepts any second cutsite in the insert size range, even if there is another one closer to the main cutsite. In a complete digestion, the fragment ends at the first one, so these loci would be too short to be sequenced. In a random genome of 20 Mb, this was the case for 67% of the kept EcoRI-MspI loci (2,277 of 3,408), and 73% with SbfI-MspI. This is intended, to simulate incomplete digestions (Angel, 2026-12-27). To improve: give more weight to the first cutsite (section 9).
- [x] **Loci with any Ns are removed, but reported as kept.** `find_loci` allows up to 10% of Ns (`--lib-max-prop-n`), but `extract_reference_rad_loci` then removes all the loci with at least one. The number of retained loci in the log and in `reference_rad_loci.stats.gz` is too high, and `--lib-max-prop-n` does not change which loci are simulated. Now, loci with Ns up to this proportion are kept and simulated. The IDs of the loci no longer skip numbers.
- [x] ddRAD loci near the start of a chromosome are lost: those in the negative strand within 1 kb of the start are never kept, even if they fit, and some are not counted. At the other end, loci that fit are kept.
- [x] The insert size range of ddRAD was applied to the position of the second cutsite, but the inserts also include its remainder. This is the case for all the enzymes. The difference is the length of the remainder: 3 bp for MspI (`CGG`) and MseI, 2 bp for AluI, 4 bp for NlaIII, and up to 6 bp for SbfI.
  - With MspI and the default range (276-424 bp), the inserts had 279-427 bp
  - Fixed in `double_digest`, which compares `cut + len(remainder)` with the range. This is the insert size that `sample_a_template` uses.
  - Effect: in a random genome of 8 Mb (EcoRI-MspI), 18 of the 1,404 kept loci were lost, and 16 others gained. It changes the results of a given seed.
- [ ] Cutsites that overlap each other are not found, e.g., the second `GCGC` in `GCGCGC`. Nine of the available enzymes can have them, always with 2 bp in common: HinP1I, AseI, BspDI, ClaI, EcoT22I, NheI, NotI, NsiI, and SphI. In a random genome of 5 Mb, this was 5.5% of the cutsites of HinP1I, 0.2% for ClaI, and none for NotI.
  - In a real digestion, a molecule can only be cut at one of them, since the cut separates the bases of the other. They should count as a single cutsite, with two loci.
  - A simple search for all of them keeps the same number of loci, since the loci between both cutsites are too close. But it counts four loci instead of two, so the total for the coverage calculations is too high: 38,932 instead of 36,780 for HinP1I.
  - The real problem is with the variants: if one removes the first cutsite, the allele is dropped, although the enzyme can still cut the second one
  - **Postponed** (Angel, 2027-01-01): to be done along with the ambiguous cutsites (section 9), which change the same code and will make overlaps more common. Plan:
    1. One function to find the cutsites, including those that overlap, for `find_loci` and `double_digest`
    2. Group the cutsites that overlap, including longer chains (`GCGCGCGC`). Each group has two loci, and the coordinates of its first cutsite, as now.
    3. Drop an allele only if its variants remove all the cutsites of the group
    4. In `double_digest`, each group counts once, so it is not sampled more often
    5. Tests: groups of two and three cutsites, in both strands, variants that remove one or all of them, and the same results as now for cutsites that do not overlap
  - Simplification: if the first cutsite is lost, the locus would start 2 bp away. Keep the same start.
- [ ] `avg_num_reads` never worked: it counts two loci in each chromosome, or fails. Remove it, or fix it.

Errors:

- [x] `extract_reference_rad_loci` fails with `KeyError: 'kept'` if no loci are kept, e.g., in a genome without cutsites, or if all are too close to the ends. Now `--tally-rad-loci` reports 0 loci, and the library stages stop with an error.

Small differences, only in the reported status:

- [x] sdRAD loci that end exactly at the end of the chromosome are removed, although they fit
- [ ] With two cutsites at a distance of just the minimum, only one of the two sdRAD loci is removed. The distance is measured in two ways, with a difference of 1 bp.
- [x] Too many Ns replaces any other reason to remove a locus
- [x] The start of negative ddRAD loci without cutsites in the range is wrong. It is only used to count Ns.
- [x] The error if the output directory is a file says `oops`

### Future fixes: `variants.py`

With the simulated variants:

- [x] Some indels in the cutsite leave the same sequence, but the allele is dropped, e.g., deleting the first of the two `C` in `GAATTCC`. This was the case for 10% of the deletions and 12% of the insertions counted as cutsite variants, with EcoRI and SbfI.
  - `move_indel_from_cutsite` replaces them with the same indel outside of the cutsite. The sequence of the chromosome is the same, so the alleles of both loci are correct. Tested with all the small indels around the cutsite, compared with digesting the mutated sequence.
  - Simplification: each variant is checked by itself. An allele is still kept if it has one of these indels and also a substitution that, with the indel, alters the cutsite. This should be very rare.
- [ ] `merge_vcf`: variants after the end of the chromosome, or at an N, are removed without being reported in the log

With VCFs from other programs, or edited files. Decide if these should be supported:

- [x] `rename_vcf_samples` fails with `IndexError` if the samples are not named `tsk_` or `msp_`
- [ ] Genotypes other than `0|1` and `0/1` fail in `create_allele` with unclear errors: missing (`.|.`), haploid, or with other alleles
- [x] `filter_rad_variants` does not check that the REF matches the genome, so `--make-library-seq` accepts the variants of a different genome Now `check_variants_genome` compares the IDs and lengths of the sequences with the header of the VCF, before making the loci, and `filter_rad_variants` compares the REF of the variants in the loci. The lengths are only checked in files made by RADinitio (1.2.5 already had them), since other programs, such as `tskit`, can write them with a difference of 1 bp.
- [ ] Variants that change several bases (`AC` to `GT`, or `ACG` to `TT`) are counted as indels, and are not applied correctly to the alleles
- [ ] Alleles in lowercase are replaced with random ones. Symbolic alleles, such as `<DEL>`, are also replaced.
- [ ] Two variants at the same position are both kept

Other:

- [x] `merge_vcf` cannot create an output directory inside another one that does not exist. If it is a file, the error says `oops`.

### Future fixes: `alleles.py`

Wrong results without an error:

- [x] **Genotypes are assigned by the order of the samples in `popmap.tsv`, not by their names.** If this file is edited before `--make-library-seq`, e.g., to reorder or remove samples, the remaining ones silently get the genotypes of other samples. Read the names from the header of the VCF instead.
- [ ] New main cutsites made by the variants of an allele are ignored. The enzyme would cut the allele there, so the locus would be shorter, and there would be two new loci.
- [x] If a sample is repeated in `popmap.tsv`, only the alleles of the last one are kept

Unclear errors:

- [x] A blank line in `popmap.tsv`, or more samples than in the VCF, fails with `IndexError`
- [x] The error if the output directory is a file says `oops`

To decide:

- [ ] `extract_rad_alleles`: remove the `ploidy` argument? Only 2 is supported.
- [ ] `load_sample_alleles`: remove the `library_opts` argument? It is not used.

### Future fixes: `pcr.py`

- [x] **PCR options are ignored without a warning if there is no `--pcr-model`.** With only `--pcr-cycles 12`, there is no PCR, although the log says `PCR cycles: 12`. Stop with an error, or choose a default model.
  - `--pcr-cycles` by itself selects the `inheff` model. The default is 0 cycles, without PCR (Angel, 2027-01-02). Selecting `inheff` or `inheffbeta` without cycles is still an error, to not run without PCR by mistake. To compare numbers of cycles that include 0, do not select a model.
- [x] Options of the other models are also ignored, e.g., the number of cycles with `lognormal`. The log still reports the cycles.
- [x] In Python, `PCRDups` without the standard deviation (`lognormal`), the skew (`logskewnormal`), or the mean and standard deviation (`inheff`) fails with an unclear `TypeError`. The command line has default values for them: use the same here. Done.
- [x] In Python, integers are not accepted for the ratio, or for the standard deviations
- [x] Typo in two error messages: `InEff`, instead of `InhEff`

### Future fixes: `sequencing.py`

Wrong results without an error:

- [x] **The sequencing errors of read 2 are reversed (bug 13).** They are added before the reverse complement, so they are more frequent at the start of the read, instead of at the end. With `--lib-5-error 0.001` and `--lib-3-error 0.2`, the first 20 bases of read 1 have 1.4% of errors, and those of read 2 have 19%. This is also in 1.2.5. Add the errors after the reverse complement, and a test for the error rate of both reads.
- [x] Barcodes are at the start of the reads, but the bases are removed from the end. The first base after a barcode should have the error rate of its position in the read, and the last base that of the 3' end.
- [x] Samples with a single allele have no reads. The coverage counts pairs of alleles, so an odd number is rounded down. Now, each allele has half of the coverage of a locus.
- [x] PCR mutations could be in the bases lost to the barcodes, so they were not in the reads: 5 of 300 positions with the default options. Now they are only in the sequenced bases, and the probability of an error only counts these bases (`n_bases` in `get_ampl_error_distrib`, and `fw_len` and `rv_len` in `LibraryOptions`).

Errors:

- [x] In FASTQ format, a sample without any alleles fails with `IndexError`. In FASTA, its files are empty.
- [ ] In sdRAD, an allele shorter than the read length makes `sample_a_template` run forever. This needs a very large deletion, which the default indel model does not make.
- [x] The error if a directory is not valid says `oops`

Improvements:

- [x] FASTQ: remove the read pair that is sequenced and not used. This changes the reads of a given seed.
- [ ] Low priority: model the PHRED scores in FASTQ. All the bases have a fixed quality of 37 on purpose, since modelling the errors in more detail was tried before and was very slow (Angel, 2026-12-27). To explore: scores that only depend on the position in the read, from its error rate. They are the same for all reads, so they only need to be calculated once.
- [x] Use a lower compression level for the reads. Compression takes most of the time of this step: with level 6 instead of 9, it takes a third of the time, and the files are 7% larger.

### Future fixes: `pipeline.py`, `__main__.py`

- [x] **A new run in the same directory erases the log of the previous one**, including its random seed, and then fails with `FileExistsError`. Check the output directory before opening the log. This is also the case if `--make-library-seq` is given the directory of the population as its output.
- [x] Runs that do not simulate anything, e.g., if none of the chromosomes are found, end as `completed`, without an error
- [x] `--make-library-seq` ignores the options of the population, such as `--n-pops`, without a warning
- [x] `tally_rad_loci` opens the log by itself. From Python, everything printed afterwards also goes to the log.
- [x] `--pcr-cycles`, `--min-insert`, and `--max-insert` fail with a `ValueError` if they are not integers. Use `type=int`.
- [x] A wrong `--make-pop-sim-dir` fails with an empty `AssertionError`
- [x] In Python, the recombination rate cannot be an integer (0)
- [x] Typo: `raditio version` in the help
- [x] Add the command to the log, to be able to repeat a run

### Future fixes: `dropout.py`

Low priority, since it is not used. It will be reviewed again when it is.

- [ ] `write_read_dropout_log`: loci without any reads in all the samples are missing from the file, instead of reported as dropped
- [ ] `write_read_dropout_log`: the locus IDs do not have padding (`t98n`), so they do not match those in `dropped_alleles.tsv.gz` (`t098n`)
- [ ] `extract_sample_reads`: FASTQ files are not supported

### Future fixes: all modules

- [x] Options that are not valid stop with an `AssertionError` and a traceback. Use the same clear errors as in the demographic options.
