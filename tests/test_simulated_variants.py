'''
Simulated variants: alleles from the genome, Ns, substitution models, and indels.
'''
import gzip

import msprime
import numpy as np
import pytest

import radinitio as ri
from helpers import random_sequence


def genealogy(length, seed=1):
    options = ri.island_model(n_seq_indv=5)
    return msprime.sim_ancestry(options.samples, demography=options.demography, sequence_length=length,
                                recombination_rate=3e-8, random_seed=seed)


def read_vcf(path):
    with gzip.open(path, 'rt') as vcf:
        return [ line.rstrip('\n').split('\t') for line in vcf if not line.startswith('#') ]


def write_vcf(path, records):
    '''VCF of one chromosome with one sample. Records are (position, REF, ALT).'''
    with gzip.open(path, 'wt') as vcf:
        vcf.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttsk_0\n')
        for position, ref, alt in records:
            vcf.write(f'chr1\t{position}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t0|1\n')


def merge(tmp_path, seq, records, **options):
    write_vcf(tmp_path / 'chr1.vcf.gz', records)
    ri.merge_vcf({'chr1' : ri.Chromosome('chr1', seq)}, str(tmp_path), str(tmp_path / 'merged'), ri.MutationModel(**options), seed=1)
    return [ (int(r[1]), r[3], r[4]) for r in read_vcf(tmp_path / 'merged/ri_master.vcf.gz') ]


def test_ancestral_bases_and_ns():
    '''Ns at the start, middle, and end. The rest of the sequence has the same mutation rate.'''
    known = 'N' * 5000 + random_sequence(20000, seed=1) + 'N' * 10000 + random_sequence(20000, seed=2) + 'N' * 5000
    ts = ri.sim_substitutions(genealogy(len(known)), known, 1e-6, seed=1)
    positions = ts.sites_position.astype(int)
    assert len(positions) > 500
    assert all( site.ancestral_state == known[int(site.position)] != 'N' for site in ts.sites() )
    # Number of mutations expected from the length of the genealogies. Its sd is the square root.
    expected = 1e-6 * sum( tree.total_branch_length * sum( known[i] != 'N' for i in range(int(tree.interval.left), int(tree.interval.right)) )
                           for tree in ts.trees() )
    assert abs(ts.num_mutations - expected) < 5 * expected ** 0.5


def test_sequence_without_known_bases():
    ts = ri.sim_substitutions(genealogy(1000), 'N' * 1000, 1e-4, seed=1)
    assert ts.num_sites == 0
    diversity = ri.PopulationDiversity(ri.island_model(n_seq_indv=5))
    diversity.add(ts, 0)
    assert 'nan' in str(diversity)


def test_diversity_ignores_ns():
    '''Adding Ns does not change the diversity.'''
    population_opts = ri.island_model(n_seq_indv=5)
    ts = ri.sim_substitutions(genealogy(10000), random_sequence(5000, seed=1) + 'N' * 5000, 1e-6, seed=1)
    diversity = ri.PopulationDiversity(population_opts)
    diversity.add(ts, 5000)
    samples = ts.samples(population=0)
    assert diversity.diversity()['pop1'] == pytest.approx(ts.diversity(samples, windows=[0, 5000, 10000])[0])


@pytest.mark.parametrize('name', ['equal', 'ts', 'tv', 4])
def test_substitution_model(name):
    '''The simulated substitutions have the probabilities of the model, and are the same as in msprime.'''
    model = ri.MutationModel(kappa=name) if name == 4 else ri.MutationModel(substitution_matrix=name)
    seq = random_sequence(200_000, seed=3)
    ts = ri.sim_substitutions(genealogy(len(seq)), seq, 2e-6, model, seed=1)
    counts = np.zeros((4, 4))
    for mutation in ts.mutations():
        site = ts.site(mutation.site)
        if len(site.mutations) == 1:
            counts['ACGT'.index(site.ancestral_state), 'ACGT'.index(mutation.derived_state)] += 1
    n = counts.sum(axis=1, keepdims=True)
    assert n.min() > 500
    expected = np.array(model.sub_mat)
    assert np.all(np.abs(counts / n - expected) < 5 * np.sqrt(expected * (1 - expected) / n) + 1e-9)
    same = {'equal' : msprime.JC69(), 'ts' : msprime.HKY(kappa=2), 'tv' : msprime.HKY(kappa=0.5), 4 : msprime.HKY(kappa=4)}[name]
    assert model.substitution_model().transition_matrix == pytest.approx(same.transition_matrix)


def test_merge_keeps_simulated_alleles(tmp_path):
    records = [(1, 'A', 'G'), (3, 'G', 'C'), (4, 'T', 'A')]
    assert merge(tmp_path, 'ACGT', records, indel_prob=0) == records


def test_merge_replaces_other_alleles(tmp_path, capsys):
    '''VCFs from other sources can have other alleles, such as 0 and 1.'''
    records = merge(tmp_path, 'ACGTN', [(1, '0', '1'), (2, 'G', 'T'), (4, 'T', 'A'), (5, '0', '1')], indel_prob=0)
    assert [ r[:2] for r in records ] == [(1, 'A'), (2, 'C'), (4, 'T')]
    assert all( alt in 'ACGT' and alt != ref for _, ref, alt in records )
    assert records[2] == (4, 'T', 'A')
    assert 'Replaced the alleles of 3 variants' in capsys.readouterr().out


def test_remove_unused_alleles():
    assert ri.remove_unused_alleles(['C', 'G'], '0|2\t1|0') == (['C', 'G'], '0|2\t1|0')
    assert ri.remove_unused_alleles(['C', 'G'], '0|2\t2|0') == (['G'], '0|1\t1|0')
    assert ri.remove_unused_alleles(['C', 'G', 'T'], '0/3:9\t.|2') == (['G', 'T'], '0/2:9\t.|1')
    # No sample has the reference allele
    assert ri.remove_unused_alleles(['C', 'G'], '1|2\t2|2') == (['C', 'G'], '1|2\t2|2')


def test_merge_keeps_multiallelic_sites(tmp_path, capsys):
    '''
    The merged VCF has the same alleles as the tree sequence, in every copy of every site, and
    only the alleles of the samples.
    '''
    seq = random_sequence(100_000, seed=4)
    ts, _ = simulate_variants(tmp_path, seq, 5e-6, indel_prob=0)
    ri.merge_vcf({'chr1' : ri.Chromosome('chr1', seq)}, str(tmp_path), str(tmp_path / 'merged'), seed=1)
    records = read_vcf(tmp_path / 'merged/ri_master.vcf.gz')
    assert len(records) == ts.num_sites
    n_alleles, n_unused = [], 0
    for record, variant in zip(records, ts.variants()):
        alleles = [record[3], *record[4].split(',')]
        copies = [ alleles[int(genotype[i])] for genotype in record[9:] for i in (0, 2) ]
        assert copies == [ variant.alleles[genotype] for genotype in variant.genotypes ]
        assert alleles[0] == seq[int(record[1])-1] and set(alleles[1:]) == set(copies) - {alleles[0]}
        n_alleles.append(len(alleles))
        n_unused += len(alleles) < len(variant.alleles)
    assert n_alleles.count(3) > 100 and n_alleles.count(4) > 0 and n_unused > 10
    assert f'{n_alleles.count(3) + n_alleles.count(4):,} of the kept variants have three or more alleles' in capsys.readouterr().out


def test_merge_of_multiallelic_sites_from_other_sources(tmp_path, capsys):
    '''The only genotype is 0|1, so the second alternative allele is always removed.'''
    assert merge(tmp_path, 'ACGT', [(1, 'A', 'G,T'), (2, 'C', 'T')], indel_prob=0) == [(1, 'A', 'G'), (2, 'C', 'T')]
    with gzip.open(tmp_path / 'chr1.vcf.gz', 'wt') as vcf:
        vcf.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tone\n')
        for position, ref, alts in ((1, 'A', 'C,G'), (2, 'C', 'CT,G'), (3, 'A', 'C,T'), (4, 'T', 'A,*')):
            vcf.write(f'1\t{position}\t.\t{ref}\t{alts}\t.\tPASS\t.\tGT\t2|1\n')
    ri.merge_vcf({'chr1' : ri.Chromosome('chr1', 'ACGT')}, str(tmp_path), str(tmp_path / 'merged'))
    assert [ record[3:5] for record in read_vcf(tmp_path / 'merged/ri_master.vcf.gz') ] == [['A', 'C,G']]
    assert 'Removed 3 variants with three or more alleles that had indels, or did not match' in capsys.readouterr().out


def test_merge_removes_overlaps_with_indels(tmp_path, capsys):
    '''Inside a deletion, or in the base after an indel.'''
    #        12345678901234
    seq = 'ACGTACGTACGTAC'
    kept = [(1, 'A', 'G'), (2, 'CGT', 'C'), (6, 'C', 'CTT'), (8, 'T', 'A')]
    removed = [(3, 'G', 'A'), (5, 'A', 'C'), (7, 'G', 'T')]
    assert merge(tmp_path, seq, sorted(kept + removed)) == kept
    log = capsys.readouterr().out
    assert 'Kept 4 total variants in the merged VCF, including 2 indels' in log
    assert 'Removed 3 variants that overlapped with indels' in log


def simulate_variants(tmp_path, seq, rate, seed=1, **options):
    chromosome = ri.Chromosome('chr1', seq)
    chromosome.rec = 3e-8
    ts = ri.sim_one_chromosome(ri.island_model(n_seq_indv=5, mutation_rate=rate), chromosome,
                               tmp_path / 'chr1.vcf.gz', seed, ri.MutationModel(**options))
    return ts, read_vcf(tmp_path / 'chr1.vcf.gz')


def test_simulated_indels(tmp_path):
    '''
    Proportion of insertions and deletions, alleles, and genotypes. With higher mutation rates,
    there are more indels than expected, since they replace substitutions at the same position.
    '''
    seq = random_sequence(150_000, seed=4) + 'N' * 10_000 + random_sequence(150_000, seed=5)
    ts, records = simulate_variants(tmp_path, seq, 1e-7, indel_prob=0.2, ins_del_ratio=3)
    positions = [ int(r[1]) for r in records ]
    assert positions == sorted(set(positions))
    assert all( seq[int(r[1])-1] != 'N' and seq.startswith(r[3], int(r[1])-1) for r in records )
    insertions = [ r for r in records if ',' not in r[4] and len(r[4]) > 1 ]
    deletions = [ r for r in records if len(r[3]) > 1 ]
    n = len(records)
    assert n > 3000
    # Five standard deviations
    assert insertions and len(insertions) / n == pytest.approx(0.15, abs=5 * (0.15 * 0.85 / n) ** 0.5)
    assert deletions and len(deletions) / n == pytest.approx(0.05, abs=5 * (0.05 * 0.95 / n) ** 0.5)
    for r in insertions + deletions:
        assert min(len(r[3]), len(r[4])) == 1 and r[3][0] == r[4][0]
        genotypes = ''.join(r[9:]).replace('|', '')
        assert set(genotypes) == {'0', '1'}


def test_indels_follow_the_genealogy():
    '''Without recombination, the samples with an indel are the descendants of a branch.'''
    options = ri.island_model(n_seq_indv=5)
    seq = random_sequence(5000, seed=6)
    trees = msprime.sim_ancestry(options.samples, demography=options.demography, sequence_length=5000, random_seed=1)
    ts = ri.add_indels(ri.sim_substitutions(trees, seq, 1e-6, seed=1), seq, 1e-6, seed=2)
    tree = ts.first()
    clades = { frozenset(tree.samples(node)) for node in tree.nodes() }
    indels = [ site for site in ts.sites() if len(site.mutations) == 1
               and (len(site.ancestral_state) > 1 or len(site.mutations[0].derived_state) > 1) ]
    assert len(indels) > 50
    for site in indels:
        genotypes = ts.genotype_matrix()[site.id]
        assert frozenset(np.flatnonzero(genotypes)) in clades


def test_several_mutations_in_the_same_indel():
    '''With this mutation rate, some indels revert to the genome allele. Genotypes still match msprime.'''
    seq = random_sequence(300, seed=7)
    trees = genealogy(300)
    ts = ri.add_indels(trees, seq, 5e-5, seed=3)
    expected = msprime.sim_mutations(trees, rate=ri.get_mutation_rate_map(seq, 5e-5), model=msprime.BinaryMutationModel(), random_seed=3)
    assert max( len(site.mutations) for site in ts.sites() ) > 1
    for variant, other in zip(ts.variants(), expected.variants(), strict=True):
        assert [ variant.alleles[g] == variant.site.ancestral_state for g in variant.genotypes ] \
            == [ other.alleles[g] == '0' for g in other.genotypes ]


def test_indel_and_substitution_at_the_same_position():
    '''Only the indel is kept.'''
    seq = random_sequence(300, seed=8)
    substitutions = ri.sim_substitutions(genealogy(300), seq, 5e-5, seed=1)
    both = ri.add_indels(substitutions, seq, 5e-5, seed=2)
    only_indels = ri.add_indels(genealogy(300), seq, 5e-5, seed=2)
    shared = set(substitutions.sites_position) & set(only_indels.sites_position)
    assert shared
    assert set(both.sites_position) == set(substitutions.sites_position) | set(only_indels.sites_position)
    lengths = { site.position : len(site.ancestral_state) + max( len(m.derived_state) for m in site.mutations ) for site in both.sites() }
    # In the last base, a deletion becomes a substitution
    assert all( lengths[position] > 2 for position in shared if position < 299 )


def test_no_indels(tmp_path):
    ts, records = simulate_variants(tmp_path, random_sequence(20_000, seed=9), 1e-6, indel_prob=0)
    assert records and all( len(r[3]) == 1 and len(r[4].replace(',', '')) <= 3 for r in records )


def test_indels_are_repeatable(tmp_path):
    first, second, other = ( simulate_variants(tmp_path, random_sequence(20_000, seed=9), 1e-6, seed, indel_prob=0.2)[1] for seed in (1, 1, 2) )
    assert first == second != other


def test_indels_at_the_end_of_the_sequence():
    model = ri.MutationModel(indel_model=lambda: 5)
    assert model.indel(1, 'ACGT', 'D') == ('CGT', 'C')
    ref, alt = model.indel(3, 'ACGT', 'D')
    assert ref == 'T' and alt in 'ACG'
    ref, alt = model.indel(3, 'ACGT', 'I')
    assert ref == 'T' and alt[0] == 'T' and len(alt) == 6
