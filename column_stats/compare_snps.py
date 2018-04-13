#!/usr/bin/env python3

import sys, os, gzip, re, math, argparse, subprocess, pickle, bisect, inspect

def rev_compl(seq):
    out = []
    for nt in seq[::-1]:
        if nt == 'A':
            out.append('T')
        elif nt == 'C':
            out.append('G')
        elif nt == 'G':
            out.append('C')
        elif nt == 'T':
            out.append('A')
        else:
            assert nt in 'ACGT'
    return ''.join(out)

def parse_cigar(cig_str):
    cig_ops = re.findall('([0-9]+({}))'.format('|'.join('=DHIMNPSX')), cig_str)
    return [ ( int(op[0][:-1]), op[1] ) for op in cig_ops ]

def cigar_ref_length(cigar):
    l = 0
    for n, op in cigar:
        if op in 'MX=DN':
            l += n
    return l

def splice_column(col, cig):
    rem = col
    spl_col = 0
    for n, op in cig:
        if op in 'MX=':
            if rem < n:
                spl_col += rem
                return spl_col
            rem -= n
            spl_col += n
        elif op in 'IS':
            if rem < n:
                return None
            rem -= n
        elif op in 'DN':
            spl_col += n
        elif op in 'HP':
            pass
        else:
            raise Exception('Unknown cigar operation \'{}\''.format(op))
    raise Exception(
        'Consumed all the cigar (\'{}\') before reaching requested query column {}'
        .format(cig, col + 1))

def lnl_pair_to_gq(log10lik_best, log10lik_second):
    likratio = 2.0 * (log10lik_best - log10lik_second) * math.log(10)
    return bisect.bisect_left(lnl_pair_to_gq.thresholds, likratio)
lnl_pair_to_gq.thresholds = [
    0.0679615365255401, 0.230764766661193, 0.452421556097698, 0.714036104152315, 1.00448471501902,
    1.31668063342863, 1.64583886397469, 1.98858107774449, 2.34243609502603, 2.70554345409542,
    3.07646857913928, 3.45408274293754, 3.83748240184564, 4.22593339019369, 4.61883133337202,
    5.01567294625387, 5.41603482049954, 5.81955747770787, 6.22593319775977, 6.63489660102121,
    7.04621727098416, 7.45969391025114, 7.87514966368955, 8.29242834051146, 8.71139133617301,
    9.13191510451069, 9.55388906647803, 9.97721386826398, 10.4017999212068, 10.8275661706627,
    11.2544390521783, 11.6823516018745, 12.1112426945654, 12.5410563882771, 12.9717413578738,
    13.403250403671, 13.8355400234795, 14.2685700385079, 14.7023032652319, 15.1367052266236]

def load_alignments(bam_path):
    alignments = {}
    samtools_view = subprocess.Popen(
        ['samtools', 'view', bam_path],
        stdout=subprocess.PIPE, encoding='utf8')
    for line in samtools_view.stdout:
        j = line.index('\t')
        contig = line[:j]
        i = j + 1
        j = line.index('\t', i)
        flag = int(line[i:j])
        if flag & 0x904:
            # not primary
            continue
        strand = '-' if flag & 0x10 else '+'
        i = j + 1
        j = line.index('\t', i)
        chrom = line[i:j]
        i = j + 1
        j = line.index('\t', i)
        pos = int(line[i:j]) - 1
        for _ in range(2):
            i = j + 1
            j = line.index('\t', i)
        cigar = parse_cigar(line[i:j])
        assert cigar
        if strand == '-':
            cigar = cigar[::-1]
            pos = pos + cigar_ref_length(cigar) - 1
        alignments[contig] = (chrom, pos, strand, cigar)
    samtools_view.wait()
    if samtools_view.returncode != 0:
        print('Error: Parsing of BAM failed.', file=sys.stderr)
        sys.exit(1)
    return alignments

class SNP:
    def __init__(self,
            tloc, col0,
            alleles, gts, gqs=None,
            chrom=None, pos=None, iloc=None, icol0=None
            ):
        assert type(tloc) == str
        assert type(col0) == int
        assert type(alleles) == str
        assert type(gts) == str
        self.tloc = tloc
        self.col = col0
        self.alleles = ''.join(sorted(alleles))
        self.gts = gts
        self.gqs = gqs
        self.chrom = chrom
        self.pos = pos
        self.iloc = iloc
        self.icol = icol0

    def n_samples(self):
        assert len(self.gts) % 2 == 0
        return len(self.gts) // 2

    def mac(self):
        assert len(self.alleles) == 2
        return min(self.gts.count(self.alleles[0]), self.gts.count(self.alleles[1]))

    def assess_gts(self, true_snp):
        assert self.n_samples() == true_snp.n_samples()
        correct = 0
        wrong_homs = 0
        wrong_hets = 0
        for i in range(self.n_samples()):
                ii = 2 * i
                if self.gts[ii] == '.':
                    assert self.gts[ii+1] == '.'
                    continue
                if self.gts[ii:ii+2] == true_snp.gts[ii:ii+2]:
                    correct += 1
                elif self.gts[ii] == self.gts[ii+1]:
                    wrong_homs += 1
                else:
                    wrong_hets += 1
        return correct+wrong_homs+wrong_hets, correct, wrong_homs, wrong_hets

    def n_common_gts(self, other):
        assert self.n_samples() == other.n_samples()
        n = 0
        for gt_i in range(self.n_samples()):
                i = 2 * gt_i
                if self.gts[i:i+2] == other.gts[i:i+2]:
                    if not '.' in self.gts[i:i+2]:
                        n += 1
        return n

    def rev_compl(self):
        self.alleles = rev_compl(self.alleles)
        gts_revc = []
        for i in range(self.n_samples()):
            ii = 2 * i
            gt = self.gts[ii:ii+2]
            if gt != '..':
                gt = rev_compl(gt)
            gts_revc.append(gt)
        self.gts = ''.join(gts_revc)

    def gt_gq_threshold(self, min_gq):
        assert self.gqs is not None
        gts = []
        for i in range(self.n_samples()):
            ii = 2 * i
            gt = self.gts[ii:ii+2] if self.gqs[i] >= min_gq else '..'
            gts.append(gt)
        self.gts = ''.join(gts)

    @staticmethod
    def parse_vcf_snp(vcf_fields):
        # Alleles
        alleles = [ vcf_fields[3] ]
        gts = None
        gqs = None
        if vcf_fields[4][0] != '.':
            alleles += vcf_fields[4].split(',')
            # Check that we have a SNP.
            assert all([ len(a) == 1 for a in alleles ])
            assert all([ a in 'ACGT' for a in alleles ])
            alleles = ''.join(alleles)
            # Genotypes.
            gts = ['.' for _ in range(2 * (len(vcf_fields) - 9))]
            if vcf_fields[8][:2] == 'GT':
                for i, f in enumerate(vcf_fields[9:]):
                    if f[0] == '.':
                        continue
                    assert f[1] in '/|'
                    gts[2*i] = alleles[int(f[0]) - 1]
                    gts[2*i+1] = alleles[int(f[2]) - 1]
                    if gts[2*i+1] < gts[2*i]:
                        gts[2*i], gts[2*i+1] = gts[2*i+1], gts[2*i]
            else:
                assert 'GL' in vcf_fields[8]
                assert len(alleles) == 2
                gl_i = vcf_fields[8].split(':').index('GL')
                gqs = []
                for i, f in enumerate(vcf_fields[9:]):
                    if f[0] == '.':
                        continue
                    subf = f.split(':')
                    if gl_i >= len(subf):
                        continue
                    gls = [ float(x) for x in subf[gl_i].split(',') ]
                    assert len(gls) == 3 # ref/ref, ref/alt, alt/alt
                    best_gt = gls.index(max(gls))
                    ii = 2 * i
                    # TODO find a proper way to handle ANGSD's reverse order.
                    # TODO (currently reversed)
                    gts[ii] = alleles[1] if best_gt < 2 else alleles[0]
                    gts[ii+1] = alleles[1] if best_gt < 1 else alleles[0]
                    if gts[ii+1] < gts[ii]:
                        gts[ii], gts[ii+1] = gts[ii+1], gts[ii]
                    # GQ.
                    gls.sort(reverse=True)
                    gqs.append(lnl_pair_to_gq(gls[0], gls[1]))
        return alleles, ''.join(gts), gqs

class TrueLoc:
    def __init__(self, name, chrom, span, strand):
        assert type(strand) == str
        assert type(span) == list and len(span) == 2
        assert type(span[0]) == type(span[1]) == int
        assert span[0] <= span[1]
        self.name = name
        self.chrom = chrom
        self.span = span
        self.strand = strand

    @staticmethod
    def load_true_loci(true_fasta_f):
        true_loci = []
        for line in true_fasta_f:
            if line[0] != '>':
                continue
            fields = line[1:-1].split()
            name = fields[0]
            assert len(fields) >= 2
            chrom = None
            for f in fields[1:]:
                if f[:len('ref_pos=')] == 'ref_pos=':
                    assert f.count(':') == 1
                    chrom, span = f[len('ref_pos='):].split(':')
                    assert span.count('-') == 1
                    span = span.split('-')
                    span[0], span[1] = int(span[0]) - 1, int(span[1]) - 1
            assert chrom
            strand = '+' if name[-1] == 'p' else '-'
            true_loci.append(TrueLoc(name, chrom, span, strand))
        return true_loci

class TLocGuesser:
    def __init__(self, true_loci):
        self.lefts = {}
        self.rights = {}
        self.left_to_tloc = {}
        self.right_to_tloc = {}
        for tloc in true_loci:
            c = tloc.chrom
            self.lefts.setdefault(c, [])
            self.rights.setdefault(c, [])
            self.left_to_tloc.setdefault(c, {})
            self.right_to_tloc.setdefault(c, {})
            self.lefts[c].append(tloc.span[0])
            self.rights[c].append(tloc.span[1])
            assert tloc.span[0] not in self.left_to_tloc[c]
            assert tloc.span[1] not in self.right_to_tloc[c]
            self.left_to_tloc[c][tloc.span[0]] = tloc
            self.right_to_tloc[c][tloc.span[1]] = tloc
        [ lefts.sort() for lefts in self.lefts.values() ]
        [ rights.sort() for rights in self.rights.values() ]

    def guess(self, chrom, pos0):
        assert type(pos0) == int
        if not chrom in self.lefts:
            # Mapped to a chromosome that doesn't have any true loci.
            return None, None
        lefts = self.lefts[chrom]
        rights = self.rights[chrom]
        left_i1 = bisect.bisect(lefts, pos0)
        if left_i1 == 0:
            # Before the start of the first locus.
            return None, None
        left = lefts[left_i1 - 1]
        left_tloc = self.left_to_tloc[chrom][left]
        right_i = bisect.bisect_left(rights, pos0)
        if right_i == len(rights):
            # After the end of the last locus.
            return None, None
        right = rights[right_i]
        right_tloc = self.right_to_tloc[chrom][right]
        if left_tloc.name != right_tloc.name:
            # In between loci.
            # assert left_tloc.span[1] < right_tloc.span[0] # Not an overlap (or sorting issue).
            return None, None
        assert left_tloc is right_tloc
        col = pos0 - left if left_tloc.strand == '+' else right - pos0
        return left_tloc, col

def load_true_snps(loci_vcf_f):
    true_snps = {}
    loc = None
    for line in loci_vcf_f:
        if line[0] == '#':
            continue
        # Split fields.
        fields = line.strip().split('\t')
        if fields[4][0] == '.':
            # This position appeard monomorphic.
            continue
        elif len(fields[3]) > 1 or len(fields[4]) > 1:
            # Indel.
            assert ',' not in fields[4] # (Because MSprime & we've removed dropouts.)
            continue
        # Locus & column.
        if fields[0] != loc:
            loc = fields[0]
        col = int(fields[1]) - 1
        # Alleles & genotypes.
        alleles, gts, gqs = SNP.parse_vcf_snp(fields)
        try:
            assert len(alleles) == 2
        except:
            print(line)
            raise
        # Record it.
        true_snps[ (loc, col) ] = SNP(loc, col, alleles, gts, gqs=gqs)
    return true_snps

def load_inferred_snps(vcf_f, tloc_col_guesser, denovo_loci_alignments=None):
     # TODO Handle collisions!
    snps = {}
    snps[None] = {
        'monomorphic' : 0,
        'not_snp' : 0,
        'unmapped_ctg' : 0,
        'unmapped_col' : 0,
        'no_tloc' : 0
        }
    for line in vcf_f:
        if line[0] == '#':
            continue
        fields = line.rstrip('\n').split('\t')
        if fields[4] == '.':
            # Monomorphic column.
            snps[None]['monomorphic'] += 1
            continue
        elif len(fields[3]) != 1 or len(fields[4]) != 1:
            # Not a (binary) SNP.
            snps[None]['not_snp'] += 1
            continue
        # Alleles & genotypes.
        alleles, gts, gqs = SNP.parse_vcf_snp(fields)
        # Genomic pos.
        chrom = fields[0]
        pos = int(fields[1]) - 1
        strand = '+'
        # If this is a de novo analysis, map the SNP to the reference.
        if denovo_loci_alignments is not None:
            ctg, ctg_col = chrom, pos
            if not ctg in denovo_loci_alignments:
                # This contig is not aligned.
                snps[None]['unmapped_ctg'] += 1
                continue
            chrom, pos, strand, cigar = denovo_loci_alignments[ctg]
            try:
                spliced_ctg_col = splice_column(ctg_col, cigar)
            except:
                print('Error: At VCF record:', line.rstrip('\n'), sep='\n', file=sys.stderr)
                raise
            if spliced_ctg_col is None:
                # This part of the contig is not aligned.
                snps[None]['unmapped_col'] += 1
                continue
            pos += spliced_ctg_col if strand == '+' else -int(spliced_ctg_col)
        # True locus & column.
        tloc, col = tloc_col_guesser.guess(chrom, pos)
        if tloc is None:
            # For completeness, we create key '(chrom, pos)'.
            snps[None]['no_tloc'] += 1
            continue
        # Record it.
        if denovo_loci_alignments is not None:
            snp = SNP(tloc.name, col, alleles, gts, gqs=gqs,
                chrom=chrom, pos=pos, iloc=ctg, icol0=ctg_col)
        else:
            snp = SNP(tloc.name, col, alleles, gts, gqs=gqs)
        if fields[8][:2] != 'GT':
            snp.gt_gq_threshold(14)
        if strand != tloc.strand:
            snp.rev_compl()
        snps[ (tloc.name, col) ] = snp
    return snps

def true_snp_filter(snp):
    return all([
        #snp.col < 150,
        snp.mac() >= 1,
        ])

def inferred_snp_filter(snp):
    return all([
        #snp.col < 150,
        snp.mac() >= 3,
        ])

def print_func(func, out_f):
    lines = inspect.getsourcelines(func)[0]
    s = ''.join([ line for line in lines if not re.match('^ +#', line)])
    out_f.write(s)

def compare(
        common_snps_f,
        colstats_f,
        per_snp_stats_f,
        true_snps,
        inferred_snps
        ):
    # Total number of SNPs in each set.
    print('true SNPs:', len(true_snps))
    print('inferred SNPs:', len(inferred_snps))
    # Number of common SNPs (genomic position _and_ alleles):
    common = set(inferred_snps.keys()) & set(true_snps.keys())
    n_common_pos = len(common)
    common = { snp for snp in common if inferred_snps[snp].alleles == true_snps[snp].alleles }
    print('common SNPs:', len(common),
        '(plus', n_common_pos - len(common),
        'SNPs at known genomic positions but with unexpected alleles)')
    for tloc, col in common:
        common_snps_f.write('{}:{}\n'.format(tloc, col+1))
    # Precision & recall.
    print('\nSNPs @1-1000')
    print('precision:  {:.6f}'.format( len(common) / len(inferred_snps) ))
    print('recall:     {:.6f}'.format( len(common) / len(true_snps) ))
    # Precision & recall (basepairs 25-125).
    t_snps_24_124 = { pos for pos, snp in true_snps.items() if 24 <= snp.col <= 124 }
    ifr_snps_24_124 = { pos for pos, snp in inferred_snps.items() if 24 <= snp.col <= 124 }
    n_common_24_124 = len(t_snps_24_124 & ifr_snps_24_124)
    print('\nSNPs @25-125')
    print('precision:  {:.6f}'.format( n_common_24_124 / len(ifr_snps_24_124) ))
    print('recall:     {:.6f}'.format( n_common_24_124 / len(t_snps_24_124) ))
    # Columns.
    print('\nComputing and writing column stats...', flush=True)
    columns = [ [{}, {}] for col in range(1000) ]
    for (tloc, col), snp in true_snps.items():
        try:
            columns[col][0][tloc] = snp
        except:
            print(tloc, col, snp)
            print(columns)
            raise
    for (tloc, col), snp in inferred_snps.items():
        if not snp.tloc:
            # This SNP could not be mapped to a true locus & the dictionary key
            # is actually `(snp.chrom, snp.pos)`.
            continue
        columns[col][1][tloc] = snp
    colstats_f.write('\t'.join('''
        col
        true_snps   inferred_snps  common
        snp_recall  snp_precision
        gt_recall   gt_precision   gt_err_homcalls  gt_err_hetcalls
        '''.split()))
    colstats_f.write('\n')
    if per_snp_stats_f is not None:
        per_snp_stats_f.write('pos\ttrue_loc\tinferred_loc\tn_called\tn_correct\tn_wrong_hom\tn_wrong_het\n')
    n_samples = next(iter(inferred_snps.values())).n_samples()
    gt_n_true_24_124 = 0
    gt_n_ifr_24_124 = 0
    gt_n_common_24_124 = 0
    for col, (t_snps, g_snps) in enumerate(columns):
        # Common SNPs.
        common = set(t_snps.keys()) & set(g_snps.keys())
        common = { k for k in common if g_snps[k].alleles == t_snps[k].alleles }
        # Common genotyopes.
        n_called_gts = 0
        n_correct_gts = 0
        n_wrong_homs = 0
        n_wrong_hets = 0
        for k in common:
            g_snp = g_snps[k]
            t_snp = t_snps[k]
            called, correct, wrong_homs, wrong_hets = g_snp.assess_gts(t_snp)
            n_called_gts += called
            n_correct_gts += correct
            n_wrong_homs += wrong_homs
            n_wrong_hets += wrong_hets
            assert called == (len(g_snp.gts) - g_snp.gts.count('.')) // 2
            assert correct == g_snp.n_common_gts(t_snp)
            if per_snp_stats_f is not None:
                per_snp_stats_f.write(
                    '{pos}\t{tloc_col}\t{iloc_col}'
                    '\t{called}\t{correct}\t{w_hom}\t{w_het}\n'
                    .format(
                        pos='{}:{}'.format(g_snp.chrom, g_snp.pos+1),
                        tloc_col='{}:{}'.format(g_snp.tloc, g_snp.col+1),
                        iloc_col=('{}:{}'.format(g_snp.iloc, g_snp.icol+1)
                            if g_snp.iloc is not None else 'NA'),
                        called=called, correct=correct, w_hom=wrong_homs, w_het=wrong_hets))
        n_tot_gts = n_samples * len(common)
        colstats_f.write('{col}'
            '\t{n_true}\t{n_ifr}\t{n_common}'
            '\t{recall:.6f}\t{precision:.6f}'
            '\t{gt_recall:.6f}\t{gt_precision:.6f}'
            '\t{gt_err_homcalls:.6f}\t{gt_err_hetcalls:.6f}'
            '\n'
            .format(
                col = col + 1,
                n_true = len(t_snps),
                n_ifr = len(g_snps),
                n_common = len(common),
                recall = len(common) / len(t_snps) if t_snps else float('nan'),
                precision = len(common) / len(g_snps)  if g_snps else float('nan'),
                gt_recall = n_correct_gts / n_tot_gts if n_tot_gts > 0 else float('nan'),
                gt_precision = n_correct_gts / n_called_gts if n_called_gts else float('nan'),
                gt_err_homcalls = n_wrong_homs / n_called_gts if n_called_gts else float('nan'),
                gt_err_hetcalls = n_wrong_hets / n_called_gts if n_called_gts else float('nan')))
        if 24 <= col <= 124:
            gt_n_true_24_124 += n_tot_gts
            gt_n_ifr_24_124 += n_called_gts
            gt_n_common_24_124 += n_correct_gts
    # GT precision & recall (basepairs 25-125).
    print('\nGTs @25-125')
    print('precision:  {:.6f}'.format( gt_n_common_24_124 / gt_n_ifr_24_124 ))
    print('recall:     {:.6f}'.format( gt_n_common_24_124 / gt_n_true_24_124 ))

prog_name = os.path.basename(__file__)

argparser = argparse.ArgumentParser(
    prog=prog_name,
    usage='\n{} --sims SIMS_DIR --vcf SNPS [--contigs-bam ALNS]'.format(prog_name),
    description='Computes SNP and genotype precision and sensitivity/recall.')
argparser.add_argument('--sims', required=True, help='simulations directory', metavar='SIMS_DIR')
argparser.add_argument('--vcf', required=True, help='inferred snps', metavar='SNPS')
argparser.add_argument('--contigs-bam', help='aligments to the reference', metavar='ALNS')
argparser.add_argument('--haps-vcf', help='inferred haplotypes', metavar='HAPS')
argparser.add_argument('--snp-wl', metavar='PATH', help='whitelist of tloc:col')
argparser.add_argument('--per-snp-stats', action='store_true')
argparser.add_argument('--out-prefix',
    default='./{}'.format(re.sub(r'\.py3?','',prog_name)), metavar='PATH',
    help='(default: "./{}")'.format(re.sub(r'\.py3?','',prog_name)))
argparser.add_argument('--sims-fa-name', default='loci.fa.gz')
argparser.add_argument('--sims-vcf-name', default='loci.simple.vcf.gz')

def main(args):
    args.sims_fa = '{}/{}'.format(args.sims.rstrip('/'), args.sims_fa_name)
    args.sims_vcf = '{}/{}'.format(args.sims.rstrip('/'), args.sims_vcf_name)
    assert os.path.exists(args.sims_fa)
    assert os.path.exists(args.sims_vcf)
    assert os.path.exists(args.vcf)
    if args.contigs_bam is not None:
        assert os.path.exists(args.contigs_bam)
    if args.haps_vcf is not None:
        assert os.path.exists(args.contigs_bam)
    if args.snp_wl is not None:
        assert os.path.exists(args.snp_wl)

    if __name__ == '__main__':
        log_f = open('./{}.log'.format(args.out_prefix), 'w')
        sys.stdout = log_f
        sys.stderr = log_f

    # Load true SNPs.
    print('Loading true SNPs...', flush=True)
    if os.path.exists(args.sims_vcf + '.pkl'):
        print('(from pickle file)', flush=True)
        true_snps = pickle.load(open(args.sims_vcf + '.pkl', 'rb'))
    else:
        true_snps = load_true_snps(gzip.open(args.sims_vcf, 'rt'))
        pickle.dump(true_snps, open(args.sims_vcf + '.pkl', 'wb'))

    # Load inferred SNPs.
    print('Loading inferred SNPs...', flush=True)
    if os.path.exists(args.vcf + '.pkl'):
        print('(from pickle file)', flush=True)
        ifr_snps = pickle.load(open(args.vcf + '.pkl', 'rb'))
    else:
        # Read true loci positions.
        print('(loading true contig positions...)', flush=True)
        true_loci = TrueLoc.load_true_loci(gzip.open(args.sims_fa, 'rt'))
        tloc_col_guesser = TLocGuesser(true_loci)
        # Read denovo alignments
        print('(loading denovo contig alignments...)', flush=True)
        if args.contigs_bam is not None:
            denovo_alignments = load_alignments(args.contigs_bam)
        # Read the VCF.
        print('(parsing the VCF...)', flush=True)
        if re.search(r'\.gz$', args.vcf):
            inferred_vcf_f = gzip.open(args.vcf, 'rt')
        else:
            inferred_vcf_f = open(args.vcf)
        ifr_snps = load_inferred_snps(
            inferred_vcf_f,
            tloc_col_guesser,
            denovo_alignments if args.contigs_bam is not None else None)
        pickle.dump(ifr_snps, open(args.vcf + '.pkl', 'wb'))
    ifr_stats = ifr_snps.pop(None)
    print('The inferred SNPs VCF contained:\n'
        '  {ok:6d} SNPs mapped to true loci\n'
        '  {mono:6d} monomorphic records\n'
        '  {nonsnp:6d} non-SNP records\n'
        '  {uctg:6d} SNPs in unmapped contigs\n'
        '  {ucol:6d} SNPs of which the column is unmapped\n'
        '  {notloc:6d} SNPs that could not be mapped to a true locus\n'
        .format(
            ok = len(ifr_snps),
            mono = ifr_stats['monomorphic'],
            nonsnp = ifr_stats['not_snp'],
            uctg = ifr_stats['unmapped_ctg'],
            ucol = ifr_stats['unmapped_col'],
            notloc = ifr_stats['no_tloc']
        ), end='')

    if args.snp_wl is not None:
        print('\nSelecting required SNPs...', flush=True)
        selected_snps = set()
        for line in open(args.snp_wl):
            assert line.count(':') == 1, 'Format is TLOC:COL'
            tloc, col = line.rstrip('\n').split(':')
            col = int(col) - 1
            selected_snps.add( (tloc, col) )
            if (tloc, col) not in true_snps:
                print('Warning: {}:{} is not a true SNP.'.format(tloc, col+1), file=sys.stderr)
        true_snps = { pos : snp for pos, snp in true_snps.items() if pos in selected_snps }
        ifr_snps = { pos : snp for pos, snp in ifr_snps.items() if pos in selected_snps }
        print('Selection comprises {} SNPs.'.format(len(selected_snps)))
        print('Kept {} inferred SNPs.'.format(len(ifr_snps)))

    # Print and apply the SNP filters.
    print('\nApplying filters...', flush=True)
    print_func(true_snp_filter, sys.stdout)
    print_func(inferred_snp_filter, sys.stdout)
    n_true_snps_before = len(true_snps)
    n_ifr_snps_before = len(ifr_snps)
    true_snps = { pos : snp for pos, snp in true_snps.items() if true_snp_filter(snp) }
    ifr_snps = { pos : snp for pos, snp in ifr_snps.items() if inferred_snp_filter(snp) }
    assert len(true_snps) > 0
    assert len(ifr_snps) > 0
    for set_name, n_before, n_after in [
            ('true', n_true_snps_before, len(true_snps)),
            ('inferred', n_ifr_snps_before, len(ifr_snps))]:
        print('Discarded {} of {} {} SNPs ({:.1f}%)'.format(
            n_before - n_after, n_before, set_name, 100*(n_before-n_after)/n_before))

    # Compare the snps.
    print('Comparing true & inferred SNPs...', flush=True)
    compare(
        open(args.out_prefix+'.common_snps.list', 'w'),
        open(args.out_prefix+'.colstats.tsv', 'w'),
        open(args.out_prefix+'.snpstats.tsv', 'w') if args.per_snp_stats else None,
        true_snps,
        ifr_snps)

    print('\nDone.')

if __name__ == '__main__':
    sys.tracebacklimit = 1
    main(argparser.parse_args())
