'''
RADinitio: simulation of RADseq data.

The code is in the modules of this package. The names below are imported here so
they can be used directly, e.g., `radinitio.simulate()`.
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

from .utils import __version__, now, date, make_out_dir, warn, open_text, check_alleles_dir, print_dependencies, rev_comp
from .rng import derive_seed, seed_task
from .parallel import check_cpus, run_tasks
from .enzymes import known_enzymes, known_enz_names, known_enz_set, RestrictionEnzyme
from .library import LibraryOptions
from .genome import (
    Chromosome, load_genome, check_invalid_chars_in_genome, parse_chrom_file,
    check_brackets_in_chr_ids, join_ids, fix_genome_bases)
from .demography import (
    get_example_demographies, copy_example_demographies, load_demography,
    get_present_populations, parse_samples, get_reachable_populations, check_demography)
from .population import (
    PopulationOptions, get_population_names, check_island_model_parameters,
    island_model, demography_model, simple_msp_island_model, get_population_options,
    check_population_names, write_popmap, read_popmap_samples, save_demography, print_msp_params, warn_about_population, remove_invariant_sites,
    get_mutation_rate_map, sim_substitutions, add_indels, add_names_to_trees, sim_one_chromosome, PopulationDiversity, sim_chromosome_diversity, sim_all_chromosomes)
from .mutations import substitution_kappas, substitution_matrices, get_substitution_matrix, default_indel_model, MutationModel
from .loci import (
    RADTag, ReferenceRADLocus, double_digest, def_rad_tag, is_too_close, find_loci,
    report_locus_stats, extract_reference_rad_loci, avg_num_reads)
from .variants import (
    RADVariant, read_trees, read_vcf, read_simulated_variants, remove_unused_alleles, merge_vcf, create_rad_pos_set_dict, is_in_cutsite, move_indel_from_cutsite, variant_vcf_to_rad,
    get_sample_indexes, check_variants_genome, filter_rad_variants, write_loci_vcf)
from .cigar import build_cigar, split_cigar_str, extract_read_cigar, build_template_cigar, get_template_details
from .alleles import (
    create_allele, extract_sample_alleles, extract_rad_alleles, read_dropped_alleles, summarize_dropped_alleles,
    get_sample_dropped_alleles, report_dropped_alleles, load_sample_alleles)
from .pcr import (
    get_sizes_in_clone_class, get_clone_class_representative_value,
    get_error_free_distribs, group_mutated_molecules, get_ampl_error_distrib,
    get_amplification_factor, generate_pcr_dups_error_log_distrib,
    get_seq_pcr_error_lists, get_duplicate_only_distrib, calculate_perc_duplicates,
    DEFAULT_PCR_MODEL, check_input_pcrmodel_parameters, PCRDups)
from .sequencing import (
    read_sample_pairs, get_sample_templates, target_reads, sample_a_template, build_base_template_name,
    introduce_pcr_mutation, seq_error, sequence_read_pair, format_read, sequence_sample,
    load_and_sequence_sample, sequence_library)
from .sam import (
    SAM_FORMATS, read_loci_positions, get_reference_length, convert_to_genome, format_sam_pair, write_sample_sam, write_sam_in_coordinates, write_sam_files)
from .pipeline import (
    print_target_sequences, set_recombination_rates, simulate_variants, simulate_library,
    simulate, make_population, tally_rad_loci, make_library_seq)
from .dropout import (
    ri_read, extract_sample_reads, extract_reads_all_samples, write_read_dropout_log)
