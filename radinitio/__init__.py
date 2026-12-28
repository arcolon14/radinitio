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

from .utils import __version__, now, date, print_dependencies, rev_comp
from .rng import derive_seed, seed_task
from .enzymes import known_enzymes, known_enz_names, known_enz_set, RestrictionEnzyme
from .library import LibraryOptions
from .genome import (
    Chromosome, load_genome, check_invalid_chars_in_genome, parse_chrom_file,
    chrom_set, check_brackets_in_chr_ids, fix_genome_bases)
from .population import (
    simple_msp_island_model, print_msp_params, sim_one_chromosome,
    sim_all_chromosomes, write_popmap)
from .mutations import substitution_matrices, MutationModel
from .loci import (
    RADTag, ReferenceRADLocus, double_digest, def_rad_tag, find_loci,
    report_locus_stats, extract_reference_rad_loci, avg_num_reads)
from .variants import (
    RADVariant, merge_vcf, create_rad_pos_set_dict, variant_vcf_to_rad,
    filter_rad_variants)
from .cigar import split_cigar_str, extract_read_cigar
from .alleles import create_allele, extract_rad_alleles, load_sample_alleles
from .pcr import (
    simulate_pcr_inherited_efficiency, get_library_clone_size_distribution,
    log_convert_ampl_clone_dist, get_sizes_in_clone_class,
    get_clone_class_representative_value, mutated_node_freq, prob_pcr_no_error,
    per_clone_no_error_prob_log_dist, generate_mut_node_log_distrib,
    adjust_dist_of_ampl_errors, get_amplification_factor,
    generate_pcr_dups_error_log_distrib, get_seq_pcr_error_lists,
    get_duplicate_only_distrib, calculate_perc_duplicates,
    determine_seq_clone_size_error, check_input_pcrmodel_parameters, PCRDups)
from .sequencing import (
    target_reads, sample_a_template, build_base_template_name,
    introduce_pcr_mutation, seq_error, sequence_read_pair, sequence_sample,
    sequence_library)
from .pipeline import simulate, make_population, tally_rad_loci, make_library_seq
from .dropout import (
    ri_read, extract_sample_reads, extract_reads_all_samples, write_read_dropout_log)
