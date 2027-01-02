'''
Checks on the output of whole pipeline stages, using small genomes.
'''
import gzip
import re

import pytest

import radinitio as ri
from helpers import (apply_variants, cigar_lengths, expected_allele, expected_cigar, make_variant, plant, random_sequence, read_alleles,
                     read_master_vcf, write_fasta, write_master_vcf)

SITES = {'EcoRI' : 'GAATTC', 'MspI' : 'CCGG'}


class Run:
    '''Output of one simulation.'''
    def __init__(self, run_dir, genome, library_opts):
        self.run_dir = run_dir
        self.genome = genome
        self.library_opts = library_opts
        self.variants = read_master_vcf(run_dir / 'ref_loci_vars/ri_master.vcf.gz')
        self.samples = [ line.split('\t')[0] for line in open(run_dir / 'popmap.tsv') ]
        self.alleles = { s : read_alleles(run_dir / f'rad_alleles/{s}.alleles.fa.gz') for s in self.samples }
        self.loci = []
        with gzip.open(run_dir / 'ref_loci_vars/reference_rad_loci.fa.gz', 'rt') as fh:
            for line in fh:
                if line.startswith('>'):
                    locus_id, position = line[1:].split()
                    chrom, span = position.replace('ref_pos=', '').split(':')
                    start, end = [ int(i) - 1 for i in span.split('-') ]
                else:
                    self.loci.append(ri.ReferenceRADLocus(locus_id, chrom, None, start, end, line.strip()))
        with gzip.open(run_dir / 'rad_alleles/dropped_alleles.tsv.gz', 'rt') as fh:
            assert next(fh).split()[2:] == self.samples
            self.dropped_log = {}
            for line in fh:
                locus_id, allele, *status = line.split()
                for sample, value in zip(self.samples, status):
                    if value != '0':
                        self.dropped_log[(sample, locus_id, int(allele[1:]) - 1)] = int(value)

    def cutsite_start(self, locus):
        enz = self.library_opts.renz_1
        if locus.dir == 'positive':
            return locus.sta - (len(enz.cutsite) - len(enz.remainder))
        return locus.end - len(enz.remainder) + 1


# The sdRAD library uses MspI, since its cutsite is much shorter than that of the default enzyme (SbfI)
@pytest.fixture(scope='module', params=[('sdRAD', 'MspI'), ('ddRAD', 'EcoRI')], ids=['sdRAD', 'ddRAD'])
def run(request, tmp_path_factory):
    library_type, enzyme = request.param
    site = SITES[enzyme]
    genome = {}
    for i, chrom in enumerate(['chr1', 'chr2']):
        seq = random_sequence(40000, seed=10+i, avoid=[site])
        for position in range(2500, 38000, 2500):
            seq = plant(seq, position, site)
        # Few enough Ns to keep the loci at both sides of a cutsite
        for position in (5150, 4820):
            seq = plant(seq, position, 'N' * 20)
        genome[chrom] = seq
    out_dir = tmp_path_factory.mktemp(library_type)
    write_fasta(out_dir / 'genome.fa.gz', genome)
    library_opts = ri.LibraryOptions(library_type=library_type, renz_1=enzyme, renz_2='MspI', coverage=1)
    # High mutation and indel rates, to have many variants in every locus
    run_dir = out_dir / 'run'
    run_dir.mkdir()
    ri.simulate(
        out_dir=str(run_dir),
        genome_fa=str(out_dir / 'genome.fa.gz'),
        chromosomes=None,
        chrom_recomb_rates=3e-8,
        msprime_simulate_args=ri.simple_msp_island_model(3, 5000, 2, mutation_rate=5e-7),
        library_opts=library_opts,
        mutation_opts=ri.MutationModel(indel_prob=0.2),
        seed=1)
    return Run(run_dir, genome, library_opts)


def test_loci_with_ns_are_simulated(run):
    '''The Ns of the reference are also in the alleles.'''
    loci = [ locus for locus in run.loci if 'N' in locus.seq ]
    assert { locus.dir for locus in loci } == {'positive', 'negative'}
    for locus in loci:
        assert locus.seq.count('N') == 20
        for sample_i, sample in enumerate(run.samples):
            for allele_i in range(2):
                allele = run.alleles[sample].get((locus.id, allele_i))
                assert allele is not None or (sample, locus.id, allele_i) in run.dropped_log
                assert allele is None or 'N' in allele


def test_reference_alleles_match_genome(run):
    assert sum( len(v) for v in run.variants.values() ) > 100
    for chrom, variants in run.variants.items():
        for position, ref, alt, _ in variants:
            assert run.genome[chrom][position:position+len(ref)] == ref


def read_cigars(run):
    '''Returns { (sample, locus_id, allele_index) : CIGAR }, from the headers of the alleles.'''
    cigars = {}
    for sample in run.samples:
        for header, _ in ri.load_sample_alleles(sample, str(run.run_dir / 'rad_alleles')):
            name, cigar = header.split(' cig=')
            locus_id, _, allele = name.split(':')
            cigars[(sample, locus_id, int(allele[1:]) - 1)] = cigar
    return cigars


def test_cigars_match_the_lengths(run):
    '''In all the alleles, including those with indels at the ends.'''
    lengths = { locus.id : len(locus.seq) for locus in run.loci }
    for (sample, locus_id, allele), cigar in read_cigars(run).items():
        assert cigar_lengths(cigar) == (lengths[locus_id], len(run.alleles[sample][(locus_id, allele)]))


@pytest.mark.parametrize('strand', ['positive', 'negative'])
def test_alleles_can_be_rebuilt(run, strand):
    '''
    Rebuild every allele and its CIGAR from the genome, the VCF, and the genotypes.

    Skips alleles without a single clear answer: those with an indel at the cutsite (see
    test_alleles.py) or at the far end of the locus, and those with two variants at the
    same position (see the open questions in DEVELOPMENT.md).
    '''
    compared = with_variants = several = with_indels = 0
    cigars = read_cigars(run)
    reasons = set()
    wrong = []
    site_len = len(run.library_opts.renz_1.cutsite)
    for locus in [ l for l in run.loci if l.dir == strand ]:
        cut = run.cutsite_start(locus)
        far_end = locus.end if strand == 'positive' else locus.sta
        nearby = [ v for v in run.variants[locus.chrom] if min(cut, locus.sta) - 50 <= v[0] <= max(cut + site_len, locus.end) + 50 ]
        for sample_i, sample in enumerate(run.samples):
            for allele in (0, 1):
                carried = []
                for position, ref, alts, genotypes in nearby:
                    genotype = int(genotypes[sample_i * 2 + allele])
                    if genotype > 0:
                        carried.append((position, ref, alts.split(',')[genotype-1], genotypes))
                        several += ',' in alts
                if len({ v[0] for v in carried }) < len(carried):
                    continue
                indels = [ v for v in carried if len(v[1]) != len(v[2]) ]
                if any( v[0] <= cut + site_len and v[0] + len(v[1]) >= cut for v in indels ):
                    continue
                if any( v[0] <= far_end + 20 and v[0] + len(v[1]) >= far_end - 20 for v in indels ):
                    continue
                expected = expected_allele(run.genome[locus.chrom], locus, carried)
                dropped = int(any( cut <= v[0] < cut + site_len for v in carried ))
                if not dropped and run.library_opts.type == 'ddrad' and not ri.double_digest(expected, run.library_opts.renz_2, run.library_opts):
                    dropped = 2
                reasons.add(dropped)
                assert run.dropped_log.get((sample, locus.id, allele), 0) == dropped
                compared += 1
                with_variants += expected != locus.seq
                if run.alleles[sample].get((locus.id, allele)) != (None if dropped else expected):
                    wrong.append((sample, locus.id, allele))
                if not dropped:
                    assert cigars[(sample, locus.id, allele)] == expected_cigar(locus, carried)
                    with_indels += len(indels) > 0
    assert compared > 50 and with_variants > 50 and several > 10 and with_indels > 50, (several, with_indels)
    # Few alleles lose the second cutsite, so some runs do not have any
    assert {0, 1} <= reasons
    assert not wrong, f'{len(wrong)} of {compared} alleles are wrong, e.g., {wrong[:3]}'


@pytest.mark.parametrize('barcodes', [(5, 0), (0, 8)])
def test_reads_align_to_the_loci(run, tmp_path, barcodes):
    '''
    Place each base of the reads in its locus, using only the CIGAR in their name. The bases that do
    not match the locus must be at substitutions of the VCF.
    '''
    opts = ri.LibraryOptions(library_type=run.library_opts.type, renz_1=run.library_opts.renz_1.name, renz_2='MspI', coverage=10,
                             ierr=0.0, ferr=0.0, barcode_len=barcodes[0], barcode2_len=barcodes[1])
    loci = { locus.id : locus for locus in run.loci }
    substitutions = { locus.id : set() for locus in run.loci }
    for locus in run.loci:
        for position, ref, alts, _ in run.variants[locus.chrom]:
            if len(ref) == len(alts.split(',')[0]) and locus.sta <= position <= locus.end:
                substitutions[locus.id].add(position - locus.sta if locus.dir == 'positive' else locus.end - position)
    seen = {'N' : 0, 'D' : 0, 'I' : 0}
    mismatches = bases = 0
    for sample in run.samples[:3]:
        ri.sequence_sample(sample, str(tmp_path), ri.load_sample_alleles(sample, str(run.run_dir / 'rad_alleles')), opts)
        reads1, reads2 = ( gzip.open(tmp_path / f'{sample}.{i}.fa.gz', 'rt').read().splitlines() for i in (1, 2) )
        assert len(reads1) == len(reads2) > 200
        for name1, seq1, name2, seq2 in zip(reads1[::2], reads1[1::2], reads2[::2], reads2[1::2]):
            assert name1.removesuffix('/1') == name2.removesuffix('/2')
            locus_id, _, _, cigar, _, _ = name1[1:].split(':')
            template, i = [], 0
            for size, op in re.findall(r'(\d+)([MIDN])', cigar):
                if op in 'MI':
                    template += [ i + n if op == 'M' else None for n in range(int(size)) ]
                if op != 'I':
                    i += int(size)
                if op != 'M':
                    seen[op] += 1
            if 'N' in cigar:
                assert len(template) == len(seq1) + len(seq2)
            reference = loci[locus_id].seq
            for read, positions in ((seq1, template[:len(seq1)]), (ri.rev_comp(seq2), template[-len(seq2):])):
                assert len(read) == len(positions)
                for base, position in zip(read, positions):
                    if position is not None:
                        bases += 1
                        if base != reference[position]:
                            mismatches += 1
                            assert position in substitutions[locus_id], (name1, position)
    assert min(seen.values()) > 10 and 0 < mismatches < bases * 0.1, (seen, mismatches, bases)


@pytest.mark.parametrize('out_fmt', ['fasta', 'fastq'])
def test_exact_insert_sizes(run, tmp_path, monkeypatch, out_fmt):
    '''The insert sizes found from the files are the same as those used to make the reads.'''
    opts = ri.LibraryOptions(library_type=run.library_opts.type, renz_1=run.library_opts.renz_1.name, renz_2='MspI', coverage=10, output_format=out_fmt)
    sample, alleles_dir = run.samples[0], str(run.run_dir / 'rad_alleles')
    used = []
    def sample_a_template(*args):
        template = ri.sample_a_template(*args)
        used.append(template[1])
        return template
    monkeypatch.setattr(ri.sequencing, 'sample_a_template', sample_a_template)
    ri.sequence_sample(sample, str(tmp_path), ri.load_sample_alleles(sample, alleles_dir), opts)
    templates = list(ri.get_sample_templates(sample, str(tmp_path), alleles_dir))
    assert [ details['insert_len'] for _, details in templates ] == used and len(used) > 200
    for name, details in templates:
        assert details['gap'] - details['overlap'] == details['insert_len'] - opts.fw_len - opts.rv_len
    # Some gaps have indels, so their size is not the N of the name
    assert any( re.search('[ID]', details['gap_cigar']) for _, details in templates )
    with pytest.raises(SystemExit, match="'other' in"):
        next(ri.get_sample_templates('other', str(tmp_path), alleles_dir))
    with pytest.raises(SystemExit, match='are not in'):
        next(ri.get_sample_templates(sample, str(tmp_path), str(tmp_path)))


def test_loci_vcf(run):
    '''
    The alleles are the sequence of the locus with the variants of this VCF, and the dropped
    alleles are missing. The variants and genotypes of the others are the same as in the merged VCF.
    '''
    loci = { locus.id : locus for locus in run.loci }
    merged = { (chrom, v[0] + 1) : v for chrom, variants in run.variants.items() for v in variants }
    path = run.run_dir / 'rad_alleles/rad_loci.vcf.gz'
    with gzip.open(path, 'rt') as vcf:
        lines = vcf.read().splitlines()
    assert [ line for line in lines if line.startswith('##contig') ] == [ f'##contig=<ID={i},length={len(loci[i].seq)}>' for i in sorted(loci) ]
    assert [ line.split('\t')[9:] for line in lines if line.startswith('#CHROM') ] == [run.samples]
    variants = { locus_id : [] for locus_id in loci }
    n_cutsite = n_several = 0
    for fields in ( line.split('\t') for line in lines if not line.startswith('#') ):
        locus, position, ref, alts = loci[fields[0]], int(fields[1]) - 1, fields[3], fields[4].split(',')
        info = dict( (item.split('=') + [True])[:2] for item in fields[7].split(';') )
        chrom, chrom_pos = info['ref_pos'].split(':')
        original = merged[(chrom, int(chrom_pos))]
        assert chrom == locus.chrom and info['ref_alleles'].split(',') == [original[1], *original[2].split(',')]
        assert position >= 0 and ref and locus.seq.startswith(ref, position)
        genotypes = ''.join( genotype[0] + genotype[2] for genotype in fields[9:] )
        for i, (genotype, true_genotype) in enumerate(zip(genotypes, original[3])):
            if (run.samples[i // 2], locus.id, i % 2) in run.dropped_log:
                assert genotype == '.'
            else:
                assert genotype == true_genotype
                # The copies with these variants are always dropped
                assert 'cutsite' not in info or genotype == '0'
        n_cutsite += 'cutsite' in info
        n_several += len(alts) > 1
        variants[locus.id].append((position, ref, alts, genotypes))
    assert n_cutsite > 0 and n_several > 0
    for locus_id, records in variants.items():
        assert [ record[0] for record in records ] == sorted( record[0] for record in records )
        for i in range(2 * len(run.samples)):
            sample, allele = run.samples[i // 2], i % 2
            if (sample, locus_id, allele) in run.dropped_log:
                continue
            carried = [ (position, ref, alts[int(genotypes[i])-1], '') for position, ref, alts, genotypes in records if genotypes[i] != '0' ]
            seq = loci[locus_id].seq
            assert run.alleles[sample][(locus_id, allele)] == apply_variants(seq, 0, len(seq) - 1, carried)


def test_dropped_allele_log_matches_alleles(run):
    missing = { (sample, locus.id, allele)
                for sample in run.samples for locus in run.loci for allele in (0, 1)
                if (locus.id, allele) not in run.alleles[sample] }
    assert missing == set(run.dropped_log)
    samples, loci = ri.summarize_dropped_alleles(str(run.run_dir / 'rad_alleles/dropped_alleles.tsv.gz'))
    assert list(samples) == run.samples and sorted(loci) == sorted( locus.id for locus in run.loci )
    for sample in run.samples:
        found = ri.get_sample_dropped_alleles(str(run.run_dir / 'rad_alleles/dropped_alleles.tsv.gz'), sample)
        dropped = { (sample, locus_id, int(allele[1:]) - 1) for locus_id, alleles in found.items() for allele, status in alleles.items() if status != 'kept' }
        assert dropped == { key for key in missing if key[0] == sample } and len(dropped) == samples[sample]['dropped']
    for column, counts in ((0, samples), (1, loci)):
        for name, values in counts.items():
            assert values['dropped'] == values['main_cutsite'] + values['second_cutsite'] == sum( key[column] == name for key in missing )


@pytest.mark.parametrize('column', [3, 4])
@pytest.mark.parametrize('strand', ['positive', 'negative'])
def test_make_library_seq_uses_selected_enzyme(tmp_path, strand, column):
    '''Variants right after the MspI cutsite (C/CGG) must not drop the allele.'''
    cut = 3000
    seq = plant(random_sequence(6000, seed=2, avoid=[SITES['MspI']]), cut, SITES['MspI'])
    # The locus starts with the last three bases of the cutsite, so columns 0-2 are the cutsite
    position = cut + 1 + column if strand == 'positive' else cut + 2 - column
    variant = make_variant(seq, position, 'substitution', '1000')
    population, out_dir = tmp_path / 'population', tmp_path / 'library'
    (population / 'ref_loci_vars').mkdir(parents=True)
    out_dir.mkdir()
    write_fasta(tmp_path / 'genome.fa.gz', {'chr1' : seq})
    samples = write_master_vcf(population / 'ref_loci_vars/ri_master.vcf.gz', [variant])
    (population / 'popmap.tsv').write_text(''.join( f'{s}\tpop0\n' for s in samples ))
    ri.make_library_seq(
        out_dir=str(out_dir), genome_fa=str(tmp_path / 'genome.fa.gz'), chromosomes=None,
        make_pop_sim_dir=str(population), library_opts=ri.LibraryOptions(renz_1='MspI', coverage=1), seed=1)
    alleles = read_alleles(out_dir / f'rad_alleles/{samples[0]}.alleles.fa.gz')
    ids = [ key for key in alleles if key[0][-1] == strand[0] ]
    assert len(ids) == 2, 'one of the two alleles was dropped'
    carrier = [ alleles[key] for key in ids if key[1] == 0 ][0]
    reference = [ alleles[key] for key in ids if key[1] == 1 ][0]
    assert [ i for i in range(len(reference)) if carrier[i] != reference[i] ] == [column]


def test_variant_at_position_zero(tmp_path):
    '''With this mutation rate, there is always a variant at the start of the sequence.'''
    chromosome = ri.Chromosome('chr1', 'A' * 100)
    chromosome.rec = 3e-8
    model = ri.simple_msp_island_model(3, 5000, 2, mutation_rate=1e-3)
    ri.sim_one_chromosome(model, chromosome, str(tmp_path / 'chr1.vcf.gz'), seed=1)
