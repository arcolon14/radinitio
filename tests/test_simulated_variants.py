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
    assert diversity.diversity()['pop0'] == pytest.approx(ts.diversity(samples, windows=[0, 5000, 10000])[0])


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


def test_merge_removes_multiallelic_sites(tmp_path, capsys):
    '''For now. RADinitio will support them later.'''
    assert merge(tmp_path, 'ACGT', [(1, 'A', 'G,T'), (2, 'C', 'T')], indel_prob=0) == [(2, 'C', 'T')]
    assert 'Removed 1 variants with three or more alleles' in capsys.readouterr().out


def test_indel_proportions(tmp_path):
    seq = random_sequence(200_000, seed=4)
    # Separated, so that deletions do not overlap other variants
    records = [ (i, seq[i-1], 'A' if seq[i-1] != 'A' else 'C') for i in range(1, len(seq), 20) ]
    merged = merge(tmp_path, seq, records, indel_prob=0.2, ins_del_ratio=3)
    assert len(merged) == len(records)
    assert all( seq[pos-1:].startswith(ref) for pos, ref, _ in merged )
    insertions = sum( len(alt) > 1 for _, _, alt in merged )
    deletions = sum( len(ref) > 1 for _, ref, _ in merged )
    assert insertions / len(merged) == pytest.approx(0.15, abs=0.02)
    assert deletions / len(merged) == pytest.approx(0.05, abs=0.012)


def test_indels_at_the_end_of_the_sequence():
    model = ri.MutationModel(indel_model=lambda: 5)
    assert model.indel(1, 'ACGT', 'D') == ('CGT', 'C')
    ref, alt = model.indel(3, 'ACGT', 'D')
    assert ref == 'T' and alt in 'ACG'
    ref, alt = model.indel(3, 'ACGT', 'I')
    assert ref == 'T' and alt[0] == 'T' and len(alt) == 6
