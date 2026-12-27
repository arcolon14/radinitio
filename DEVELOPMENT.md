# RADinitio development notes

Working plan for version 1.3.0, developed on the `dev` branch. Update this file as work is completed or plans change.

**Status:** the first set of tests is written. The known bugs are not fixed yet, so some tests fail as expected.

## Contents

1. [Roadmap](#1-roadmap)
2. [Known bugs](#2-known-bugs)
3. [Open questions](#3-open-questions)
4. [Tests](#4-tests)
5. [Refactor map](#5-refactor-map)
6. [Multiprocessing](#6-multiprocessing)
7. [CIGARs and code to recover from `old/`](#7-cigars-and-code-to-recover-from-old)
8. [Other TODOs](#8-other-todos)
9. [Working rules](#9-working-rules)

## 1. Roadmap

Done:

- [x] Move packaging to `pyproject.toml` and add an entry point for the `radinitio` command
- [x] Require Python 3.11 or higher
- [x] Add the `--seed` option
- [x] Write the first set of tests

Next, in this order:

- [ ] **Fix the known bugs** until all tests pass
- [ ] Decide whether to release the fixes as 1.2.5
- [ ] **Save baseline output** from seeded runs of the corrected code
- [ ] **Refactor**: move one module at a time, and compare with the baseline after each move
- [ ] Remove unused code
- [ ] Add CIGARs
- [ ] Add multiprocessing
- [ ] Run the tests automatically with GitHub Actions
- [ ] Release 1.3.0

The bugs come before the baseline so that wrong results are not saved as the reference. They come before the refactor so that the same fixes can be applied to the 1.2.x code.

## 2. Known bugs

All of these are in version 1.2.4.

| # | Bug | Where | Test |
|---|---|---|---|
| 1 | [ ] Variants inside negative-strand loci are ignored | `create_rad_pos_set_dict` | `test_variant_inside_locus` |
| 2 | [ ] A cutsite variant is applied to only one of the two loci that share the cutsite | `filter_rad_variants` | `test_cutsite_substitution_drops_allele` |
| 3 | [ ] Variants are always filtered using the SbfI cutsite, whatever the selected enzyme | `simulate`, `make_library_seq` | `test_make_library_seq_uses_selected_enzyme` |
| 4 | [ ] ddRAD alleles that lose the second cutsite are not recorded as dropped | `create_allele` | `test_ddrad_second_cutsite_loss_drops_allele` |
| 5 | [ ] The run crashes when a variant is simulated at position 0 of a sequence | `sim_one_chromosome` | `test_variant_at_position_zero` |
| 6 | [ ] Indels are applied incorrectly in negative-strand loci (hidden by bug 1) | `variant_vcf_to_rad` | `test_variant_inside_locus` |
| 7 | [ ] Some deletions that remove part of the cutsite do not drop the allele | `filter_rad_variants`, `variant_vcf_to_rad` | `test_deletion_over_cutsite_edge_drops_allele` |

Notes:

- **Bug 1** leaves about half of the loci without variation. It dates from April 2019 (commit `504ef4b`), and the same code is in the releases checked: 1.0.0, 1.1.0, 1.1.1, 1.2.0, and 1.2.3. In 1.2.4 output, 0 of 78 negative sdRAD loci had any variation, although the VCF had 973 variants inside them.
- **Bug 4** happens because the check is in an `elif`, so it only runs on alleles that were already discarded.
- **Bug 5** affected 0.7% of sequences with the default population options (42 of 6,000). This is about 16% of runs with 24 sequences, and nearly all runs with 1,000. The error comes from the VCF output of recent `tskit` versions. Positions should be written starting from 1, which is what `merge_vcf` already assumes.
- **Bug 6** needs the position logic from `old/extract_rad_loci.py`: move an indel to the base after it before reversing it.

## 3. Open questions

- [ ] **Several variants at one position.** `merge_vcf` can write two records for the same position, e.g., `A>C` twice. This was the case for 214 positions out of 35,137 variants in a 3 Mb test with default options. An allele that carries both has no single correct sequence. Options: keep only the first record, or make the site multiallelic.
- [ ] **Published results.** Do bugs 1 to 4 affect results that were already published or shared?
- [ ] **Release of the fixes.** Release them as 1.2.5 from `main`, or wait for 1.3.0?
- [ ] **Unused functions.** Which of those listed in section 5 are used in outside scripts?

## 4. Tests

To install the test tools and run the tests:

```sh
python3 -m pip install -e ".[dev]"
pytest
```

Tests should use the public names, such as `radinitio.create_allele`, so that they keep working when the code moves to other modules.

First set:

- [x] `test_alleles.py`: alleles made from known variants, on both strands
- [x] `test_pipeline.py`: every allele can be rebuilt from the genome, VCF, and genotypes
- [x] `test_pipeline.py`: reference alleles match the genome, and the dropped allele log matches the alleles

Before the refactor:

- [ ] Same seed, same output
- [ ] A full run matches `--make-population` followed by `--make-library-seq`
- [ ] Checksums of the baseline output, with fixed `numpy` and `msprime` versions

With each module:

- [ ] Genome: chromosome lists, gzipped FASTA, minimum length, invalid characters
- [ ] Loci: known cutsites, loci too close together, near sequence ends, or with too many Ns
- [ ] Reads: match their allele when the error rate is 0, and read 2 is reverse-complemented
- [ ] Options: invalid settings are rejected
- [ ] Seeds: derived seeds do not change, and differ between tasks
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

`__init__.py` will only re-export the public names, so `radinitio.simulate()` and existing scripts keep working. `__main__.py` stays as the command line. Each module only imports from those above it.

| Done | Module | Contents |
|---|---|---|
| [ ] | `utils.py` | `__version__`, `now`, `date`, `print_dependencies`, `rev_comp` |
| [ ] | `rng.py` | `derive_seed`, `seed_task` |
| [ ] | `enzymes.py` | `known_enzymes`, `known_enz_names`, `known_enz_set`, `RestrictionEnzyme` |
| [ ] | `library.py` | `LibraryOptions` |
| [ ] | `genome.py` | `Chromosome`, `load_genome`, `check_invalid_chars_in_genome`, `parse_chrom_file`, `check_brackets_in_chr_ids`, `fix_genome_bases` |
| [ ] | `population.py` | `simple_msp_island_model`, `print_msp_params`, `sim_one_chromosome`, `sim_all_chromosomes`, `write_popmap` |
| [ ] | `mutations.py` | `substitution_matrices`, `MutationModel` |
| [ ] | `loci.py` | `RADTag`, `ReferenceRADLocus`, `double_digest`, `def_rad_tag`, `find_loci`, `report_locus_stats`, `extract_reference_rad_loci` |
| [ ] | `variants.py` | `RADVariant`, `merge_vcf`, `create_rad_pos_set_dict`, `variant_vcf_to_rad`, `filter_rad_variants` |
| [ ] | `cigar.py` | `split_cigar_str`, `extract_read_cigar`, and new code to build CIGARs |
| [ ] | `alleles.py` | `create_allele`, `extract_rad_alleles`, `load_sample_alleles` |
| [ ] | `pcr.py` | `PCRDups` and its clone size and error functions |
| [ ] | `sequencing.py` | `target_reads`, `sample_a_template`, `build_base_template_name`, `introduce_pcr_mutation`, `seq_error`, `sequence_read_pair`, `sequence_sample`, `sequence_library` |
| [ ] | `pipeline.py` | `simulate`, `make_population`, `tally_rad_loci`, `make_library_seq` |

Nothing in the package calls these functions:

- [ ] Remove: `simulate_pcr_inherited_efficiency`, `get_library_clone_size_distribution`, and `log_convert_ampl_clone_dist` (deprecated in 1.2.0), `chrom_set`, and the standalone `determine_seq_clone_size_error`
- [ ] Decide: `avg_num_reads`, `fix_genome_bases`, and the read dropout group (`ri_read`, `extract_sample_reads`, `extract_reads_all_samples`, `write_read_dropout_log`), which could go in `dropout.py`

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

- [ ] Position logic for negative-strand indels, from `extract_rad_loci.py` (needed for bug 6)
- [ ] SAM output with the true position of each read, from `radsims-fa2sam`. The leading and trailing `H` values count reference bases, so they must be converted to standard SAM. It also needs mate information and support for chromosome names with `.` or `-`.
- [ ] Per-locus VCF with the true genotypes, including dropped alleles, from `extract_rad_loci.py`
- [ ] Number of template molecules from ng of DNA, from `total_molecules_per_sample` in `extract_rad_reads.py`
- [ ] Label loci with a cutsite missing in all samples (`rm_fixed_absence`), from `extract_rad_loci.py`
- [ ] Delete `old/` once everything useful is recovered; it stays in the Git history

## 8. Other TODOs

From comments in the code:

- [ ] Upgrade to the `msprime` 1.x functions
- [ ] Read per-chromosome recombination rates from a file
- [ ] Allow new enzymes to be added
- [ ] Improve the log messages of each step

Documentation and release:

- [ ] Update the Catchen Lab website and manual, which predate version 1.2.0
- [ ] Update the installation section of the README
- [ ] Publish on Bioconda

## 9. Working rules

- Nothing is pushed without Angel's review and approval.
- Each bug fix comes with a test that fails without it.
- Refactoring commits only move code. Changes in behavior go in separate commits.
- User-facing changes are added to both `ChangeLog` and the changelog in `README.md`.
- The version number is only set in `pyproject.toml`.
