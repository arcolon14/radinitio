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

    def n_calls(self):
        return (len(self.gts) - self.gts.count('.')) // 2

    def mac(self):
        assert len(self.alleles) == 2
        return min(self.gts.count(self.alleles[0]), self.gts.count(self.alleles[1]))

    def assess_gts(self, true_snp):
        assert self.n_samples() == true_snp.n_samples()
        n_called = 0
        n_homs = 0
        n_hets = 0
        correct = 0
        wrong_homs = 0
        wrong_hets = 0
        for i in range(self.n_samples()):
                ii = 2 * i
                if self.gts[ii] == '.':
                    assert self.gts[ii+1] == '.'
                    continue
                n_called += 1
                gt = self.gts[ii:ii+2]
                if gt[0] == gt[1]:
                    n_homs += 1
                else:
                    n_hets += 1
                t_gt = true_snp.gts[ii:ii+2]
                if gt == t_gt or gt[::-1] == t_gt:
                    correct += 1
                elif gt[0] == gt[1]:
                    wrong_homs += 1
                else:
                    wrong_hets += 1
        assert n_called == n_homs + n_hets
        assert n_called == correct + wrong_homs + wrong_hets
        return n_called, n_homs, n_hets, correct, wrong_homs, wrong_hets

    def n_common_gts(self, other):
        assert self.n_samples() == other.n_samples()
        n = 0
        for i in range(self.n_samples()):
                ii = 2 * i
                gt = self.gts[ii:ii+2]
                if not '.' in gt:
                    o_gt = other.gts[ii:ii+2]
                    if gt == o_gt or gt[::-1] == o_gt:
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
                    gts[2*i] = alleles[int(f[0])]
                    gts[2*i+1] = alleles[int(f[2])]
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
                    # N.B. Allele indexes are currently reversed; find a proper
                    # way to handle ANGSD's reverse order.
                    gts[ii] = alleles[1] if best_gt < 2 else alleles[0]
                    gts[ii+1] = alleles[1] if best_gt < 1 else alleles[0]
                    # SNP genotypes aren't phased anyway, sort them.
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
        guesses = []
        if not chrom in self.lefts:
            # Mapped to a chromosome that doesn't have any true loci.
            return guesses
        lefts = self.lefts[chrom]
        rights = self.rights[chrom]
        left_i1 = bisect.bisect(lefts, pos0)
        if left_i1 == 0:
            # Before the start of the first locus.
            return guesses
        left = lefts[left_i1 - 1]
        left_tloc = self.left_to_tloc[chrom][left]
        right_i = bisect.bisect_left(rights, pos0)
        if right_i == len(rights):
            # After the end of the last locus.
            return guesses
        right = rights[right_i]
        right_tloc = self.right_to_tloc[chrom][right]
        if left_tloc.name == right_tloc.name:
            col = TLocGuesser.pos_to_col(pos0, left_tloc)
            guesses.append( (left_tloc, col) )
        elif left_tloc.span[1] >= right_tloc.span[0]:
            # In a cutsite (as simulated loci are otherwise not overlapping).
            for tloc in [left_tloc, right_tloc]:
                col = TLocGuesser.pos_to_col(pos0, tloc)
                guesses.append( (tloc, col) )
        else:
            # In between loci.
            assert left_tloc.span[1] < pos0 < right_tloc.span[0]
        return guesses

    def map_by_cutsite(self, chrom, pos_firstbp):
        loc = None
        guesses = self.guess(chrom, pos_firstbp)
        for guess in guesses:
            if guess[1] == 0:
                assert loc is None # (At most one locus should match exactly.)
                loc = guess[0]
        return loc

    @staticmethod
    def pos_to_col(pos, tloc):
        assert tloc.span[0] <= pos <= tloc.span[1]
        return pos - tloc.span[0] if tloc.strand == '+' else tloc.span[1] - pos

class TLocHaplotypes:
    def __init__(self, tloc, tcols, hap_gts):
        assert type(tloc) == str
        assert type(tcols) == list
        self.tloc = tloc
        self.tcols = tcols
        self.gts = None
        if len(tcols) > 0:
            assert type(hap_gts) == list
            self.gts = []
            for gt in hap_gts:
                if gt is None:
                    self.gts.append('.' * (2 * len(tcols)))
                else:
                    assert type(gt)==list and len(gt)==2
                    assert type(gt[0]) == str and type(gt[1]) == str
                    assert len(gt[0]) == len(gt[1]) == len(tcols)
                    self.gts.append(gt[0])
                    self.gts.append(gt[1])
            self.gts = ''.join(self.gts)
            assert len(self.gts) % (2*len(tcols)) == 0
        self.iloc = None
        self.icols = None

    def n_samples(self):
        assert len(self.gts) % (2*len(self.tcols)) == 0
        return len(self.gts) // (2*len(self.tcols))

    def restrict_to_columns(self, tcols):
        col_indexes = [ self.tcols.index(c) for c in tcols ]
        gts_new = []
        for i in range(self.n_samples()):
            ii = i * len(self.tcols) * 2
            for c_i in col_indexes:
                gts_new.append(self.gts[ii+c_i])
            ii += len(self.tcols)
            for c_i in col_indexes:
                gts_new.append(self.gts[ii+c_i])
        self.gts = ''.join(gts_new)
        self.tcols = tcols
        assert len(self.gts) % (2*len(tcols)) == 0

    @staticmethod
    def build_haps(true_snps):
        assert type(true_snps) == list
        assert true_snps
        n_samples = true_snps[0].n_samples()
        assert all([ s.n_samples() == n_samples for s in true_snps ])
        hap_gts = [ None for _ in range(n_samples) ]
        for i in range(n_samples):
            left = []
            right = []
            for snp in true_snps:
                ii = 2*i
                left.append(snp.gts[ii])
                right.append(snp.gts[ii+1])
            hap_gts[i] = [''.join(left), ''.join(right)]
        return hap_gts

def parse_true_snps(loci_vcf_f):
    true_snps = {}
    true_haps = {}
    loc = None
    loc_snps = []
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
            if loc_snps:
                true_haps[loc] = TLocHaplotypes(
                    loc, [s.col for s in loc_snps],
                    TLocHaplotypes.build_haps(loc_snps))
            loc = fields[0]
            loc_snps = []
        col = int(fields[1]) - 1
        # Alleles & genotypes.
        alleles, gts, gqs = SNP.parse_vcf_snp(fields)
        assert len(alleles) == 2
        # Record it.
        snp = SNP(loc, col, alleles, gts, gqs=gqs)
        true_snps[ (loc, col) ] = snp
        loc_snps.append(snp)
    if loc_snps:
        true_haps[loc] = TLocHaplotypes(
            loc, [s.col for s in loc_snps],
            TLocHaplotypes.build_haps(loc_snps))
    return true_snps, true_haps

def parse_inferred_snps(vcf_f, tloc_col_guesser, denovo_loci_alignments=None):
     # FIXME: Handle collisions!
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
                snp = SNP(tloc='', col0=-1, alleles=alleles, gts='')
                snp.iloc = ctg
                snp.icol = ctg_col
                snps[ (ctg, ctg_col) ] = snp
                continue
            chrom, pos, strand, cigar = denovo_loci_alignments[ctg]
            spliced_ctg_col = splice_column(ctg_col, cigar)
            if spliced_ctg_col is None:
                # This part of the contig is not aligned.
                snps[None]['unmapped_col'] += 1
                snp = SNP(tloc='', col0=-1, alleles=alleles, gts='')
                snp.iloc = ctg
                snp.icol = ctg_col
                snps[ (ctg, ctg_col) ] = snp
                continue
            pos += spliced_ctg_col if strand == '+' else -int(spliced_ctg_col)
        # True locus & column.
        loc_guesses = tloc_col_guesser.guess(chrom, pos)
        if len(loc_guesses) != 1:
            snps[None]['no_tloc'] += 1
            snp = SNP(tloc='', col0=-1, alleles=alleles, gts='', chrom=chrom, pos=pos)
            if denovo_loci_alignments is not None:
                snp.iloc = ctg
                snp.icol = ctg_col
            snps[ (chrom, pos) ] = snp
            continue
        tloc, col = loc_guesses[0]
        # Record it.
        snp = SNP(tloc.name, col, alleles, gts, gqs=gqs, chrom=chrom, pos=pos)
        if denovo_loci_alignments is not None:
            snp.iloc = ctg
            snp.icol = ctg_col
        if fields[8][:2] != 'GT':
            snp.gt_gq_threshold(14)
        if strand != tloc.strand:
            snp.rev_compl()
        snps[ (tloc.name, col) ] = snp
    return snps

def parse_inferred_haps(haps_vcf_f, tloc_guesser, denovo_loci_alignments):
    haps = {}
    haps[None] = {
        'unmapped_ctg' : 0,
        'no_tloc' : 0}
    for line in haps_vcf_f:
        if line[0] == '#':
            continue
        fields = line.rstrip('\n').split('\t')
        # Genomic pos.
        chrom = fields[0]
        pos = int(fields[1]) - 1
        # Check if we have to remap the contig.
        if denovo_loci_alignments is not None:
            assert pos == 0
            ctg = chrom
            if not ctg in denovo_loci_alignments:
                # This contig is not aligned.
                haps[None]['unmapped_ctg'] += 1
                continue
            chrom, pos, _, cigar = denovo_loci_alignments[ctg]
        # Find the matching true locus.
        tloc = tloc_guesser.map_by_cutsite(chrom, pos)
        if tloc is None:
            haps[None]['no_tloc'] += 1
            continue
        # Alleles & genotypes.
        assert fields[4] != '.'
        alleles = [ fields[3] ] + fields[4].split(',')
        if denovo_loci_alignments is None and tloc.strand == '-':
            alleles = [ rev_compl(a) for a in alleles ]
        # Genotypes.
        gts = []
        assert fields[8].startswith('GT')
        for f in fields[9:]:
            if f[0] == '.':
                gts.append(None)
                continue
            i = f.find(':')
            a1, a2 = f.split('/') if i<0 else f[:i].split('/')
            gts.append([ alleles[int(a1)], alleles[int(a2)] ])
        # Columns.
        tcols = re.search(r'snp_columns=([0-9,]+)', fields[7])
        assert tcols
        tcols = [ int(c) - 1 for c in tcols.group(1).split(',') ]
        assert tcols
        hap = TLocHaplotypes(tloc.name, tcols, gts)
        if denovo_loci_alignments is not None:
            ctg_cols = tcols
            kept_cols = []
            tcols = []
            for c in ctg_cols:
                spliced_ctg_col = splice_column(c, cigar)
                if spliced_ctg_col is None:
                    # This part of the contig is not aligned.
                    continue
                kept_cols.append(c)
                tcols.append(spliced_ctg_col)
            if len(kept_cols) < len(ctg_cols):
                hap.restrict_to_columns(kept_cols)
            hap.tcols = tcols
            hap.iloc = ctg
            hap.icols = ctg_cols
        # Record it.
        haps[tloc.name] = hap
    return haps

def true_snp_filter(snp, locus_wl=None, snp_wl=None):
    return all([
        #snp.col < 150,
        locus_wl is None or snp.tloc in locus_wl,
        snp.mac() >= 1,
        ])

def inferred_snp_filter(snp, locus_wl=None, snp_wl=None):
    return all([
        #snp.col < 150,
        locus_wl is None or snp.tloc in locus_wl,
        snp.mac() >= 1,
        ])

def print_func(func, out_f):
    lines = inspect.getsourcelines(func)[0]
    s = ''.join([ line for line in lines if not re.match('^ +#', line)])
    out_f.write(s)

def compare(
        colstats_f,
        true_snps,
        inferred_snps,
        per_snp_stats_f=None, mac_recall_f=None, mac_precision_f=None):
    # Total number of SNPs in each set.
    print('true SNPs:', len(true_snps))
    print('inferred SNPs:', len(inferred_snps))
    # Number of common SNPs (genomic position _and_ alleles):
    common_snps = set(inferred_snps.keys()) & set(true_snps.keys())
    n_common_pos = len(common_snps)
    common_snps = { snp for snp in common_snps if inferred_snps[snp].alleles == true_snps[snp].alleles }
    print('common SNPs:', len(common_snps),
        '(plus', n_common_pos - len(common_snps),
        'SNPs at known genomic positions but with unexpected alleles)')
    # Precision & recall.
    print('\nSNPs @1-1000')
    print('precision:  {:.6f}'.format( len(common_snps) / len(inferred_snps) ))
    print('recall:     {:.6f}'.format( len(common_snps) / len(true_snps) ))
    # Precision & recall (basepairs 25-125).
    t_snps_24_124 = { pos for pos, snp in true_snps.items() if 24 <= snp.col <= 124 }
    ifr_snps_24_124 = { pos for pos, snp in inferred_snps.items() if 24 <= snp.col <= 124 }
    common_24_124 = t_snps_24_124 & ifr_snps_24_124
    print('\nSNPs @25-125')
    print('precision:  {:.6f}'.format( len(common_24_124) / len(ifr_snps_24_124) if ifr_snps_24_124 else float('NaN') ))
    print('recall:     {:.6f}'.format( len(common_24_124) / len(t_snps_24_124) if t_snps_24_124 else float('NaN') ))
    # Recall per true MAC class/precision per inferred-MAC class (basepairs 25-125).
    n_samples = next(iter(true_snps.values())).n_samples()
    if mac_recall_f is not None:
        snp_pos_per_true_mac = { i : set() for i in range(n_samples+1) }
        for pos in t_snps_24_124:
            snp_pos_per_true_mac[true_snps[pos].mac()].add(pos)
        mac_recall_f.write('t_mac\tn_true_snps\trecall\n')
        for t_mac, t_snps in snp_pos_per_true_mac.items():
            mac_recall_f.write('{}\t{}\t{:.6f}\n'.format(
                t_mac, len(t_snps),
                len(t_snps & ifr_snps_24_124) / len(t_snps) if t_snps else float('nan')))
    if mac_precision_f is not None:
        snp_pos_per_ifr_mac = { i : set() for i in range(n_samples+1) }
        for pos in ifr_snps_24_124:
            snp_pos_per_ifr_mac[inferred_snps[pos].mac()].add(pos)
        mac_precision_f.write('ifr_mac\tn_ifr_snps\tprecision\n')
        for ifr_mac, ifr_snps in snp_pos_per_ifr_mac.items():
            mac_precision_f.write('{}\t{}\t{:.6f}\n'.format(
                ifr_mac, len(ifr_snps),
                len(ifr_snps & t_snps_24_124) / len(ifr_snps) if ifr_snps else float('nan')))
    with open('./compare_snps.truesnps25-125.tsv', 'w') as f:
        for pos in sorted(t_snps_24_124):
            t_snp = true_snps[pos]
            t_mac = t_snp.mac()
            f.write('{}:{}\tt_mac={}\tfound={}\n'.format(
                pos[0], pos[1]+1, t_mac, pos in ifr_snps_24_124))
    with open('./compare_snps.ifrsnps25-125.tsv', 'w') as f:
        for pos in sorted(ifr_snps_24_124):
            i_snp = inferred_snps[pos]
            i_mac = i_snp.mac()
            f.write('{}:{}\t{}:{}\ti_mac={}\ttrue={}\n'.format(
                pos[0], pos[1]+1, i_snp.iloc, i_snp.icol, i_mac,
                pos in t_snps_24_124))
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
    n_wrong_homs_24_124 = 0
    n_wrong_hets_24_124 = 0
    n_called_homs_24_124 = 0
    n_called_hets_24_124 = 0
    for col, (t_snps, g_snps) in enumerate(columns):
        # Common SNPs.
        common = set(t_snps.keys()) & set(g_snps.keys())
        common = { k for k in common if g_snps[k].alleles == t_snps[k].alleles }
        # Common genotyopes.
        n_true_gts = 0
        n_called_gts = 0
        n_called_homs = 0
        n_called_hets = 0
        n_correct_gts = 0
        n_wrong_homs = 0
        n_wrong_hets = 0
        for k in common:
            g_snp = g_snps[k]
            t_snp = t_snps[k]
            n_true_gts += t_snp.n_calls()
            called, homs, hets, correct, wrong_homs, wrong_hets = g_snp.assess_gts(t_snp)
            n_called_gts += called
            n_called_homs += homs
            n_called_hets += hets
            n_correct_gts += correct
            n_wrong_homs += wrong_homs
            n_wrong_hets += wrong_hets
            assert called == g_snp.n_calls()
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
                gt_recall = n_correct_gts / n_true_gts if n_true_gts > 0 else float('nan'),
                gt_precision = n_correct_gts / n_called_gts if n_called_gts else float('nan'),
                gt_err_homcalls = n_wrong_homs / n_called_homs if n_called_homs else float('nan'),
                gt_err_hetcalls = n_wrong_hets / n_called_hets if n_called_hets else float('nan')))
        if 24 <= col <= 124:
            gt_n_true_24_124 += n_true_gts
            gt_n_ifr_24_124 += n_called_gts
            gt_n_common_24_124 += n_correct_gts
            n_wrong_homs_24_124 += n_wrong_homs
            n_wrong_hets_24_124 += n_wrong_hets
            n_called_homs_24_124 += n_called_homs
            n_called_hets_24_124 += n_called_hets
    # GT precision & recall (basepairs 25-125).
    print('\nGTs @25-125')
    print('precision:  {:.6f}'.format( gt_n_common_24_124 / gt_n_ifr_24_124 if gt_n_ifr_24_124 else float('nan') ))
    print('recall:     {:.6f}'.format( gt_n_common_24_124 / gt_n_true_24_124 if gt_n_true_24_124 else float('nan') ))
    print('err@hom:    {:.6f}'.format( n_wrong_homs_24_124 / n_called_homs_24_124 if n_called_homs_24_124 else float('nan') ))
    print('err@het:    {:.6f}'.format( n_wrong_hets_24_124 / n_called_hets_24_124 if n_called_hets_24_124 else float('nan') ))
    return common_snps

def compare_haps(true_haps, ifr_haps, common_snps):
    print('\nCOMPARE_HAPS', flush=True)
    bad_f = open('compare_snps.bad_haps', 'w') #TODO:
    n_tcols = 0
    n_icols = 0
    n_ccols = 0
    n_true_gts = 0
    n_called_gts = 0
    n_hom_calls = 0
    n_het_calls = 0
    n_correct_gts = 0
    n_wrong_to_io = 0 # wrong & true is hom, inferred is hom (but wrong allele)
    n_wrong_to_ie = 0 # wrong & true is hom inferred is het.
    n_wrong_te_io = 0
    n_wrong_te_ie = 0
    for tloc_name, i_haps in ifr_haps.items():
        assert tloc_name in true_haps
        t_haps = true_haps[tloc_name]
        common_cols = []
        for c in t_haps.tcols:
            if c in i_haps.tcols and (tloc_name, c) in common_snps:
                common_cols.append(c)
        n_tcols += len(t_haps.tcols)
        n_icols += len(i_haps.tcols)
        n_ccols += len(common_cols)
        if len(common_cols) == 0:
            continue
        t_haps.restrict_to_columns(common_cols)
        i_haps.restrict_to_columns(common_cols)
        assert len(i_haps.gts) == len(i_haps.gts)
        for i in range(t_haps.n_samples()):
            ii = i * len(common_cols) * 2
            if t_haps.gts[ii] == '.':
                continue
            n_true_gts += 1
            if i_haps.gts[ii] == '.':
                continue
            n_called_gts += 1
            t0 = t_haps.gts[ii:ii+len(common_cols)]
            t1 = t_haps.gts[ii+len(common_cols):ii+2*len(common_cols)]
            i0 = i_haps.gts[ii:ii+len(common_cols)]
            i1 = i_haps.gts[ii+len(common_cols):ii+2*len(common_cols)]
            if i0 == i1:
                n_hom_calls += 1
            else:
                n_het_calls += 1
            if (i0 == t0 and i1 == t1) or (i0 == t1 and i1 == t0):
                n_correct_gts += 1
            else:
                if i0 == i1:
                    if t0 == t1:
                        n_wrong_to_io += 1
                    else:
                        n_wrong_te_io += 1
                else:
                    if t0 == t1:
                        n_wrong_to_ie += 1
                    else:
                        n_wrong_te_ie += 1
                # Print some additional diagnostics.
                print(file=bad_f)
                print(tloc_name, i_haps.iloc, t_haps.tcols, file=bad_f)
                print('{}/{}  true: {}'.format(
                    min(t0, t1), max(t0, t1), 'hom' if t0==t1 else 'het'),
                    file=bad_f)
                print('{}/{}  ifr: {}'.format(
                    min(i0, i1), max(i0, i1), 'hom' if i0==i1 else 'het'),
                    file=bad_f)
                if i0==t0 or i0==t1 or i1==t0 or i1==t1:
                    print('one_good', file=bad_f)
                else:
                    print('both_wrong', file=bad_f)
                dp = 0
                dx = 0
                for i in range(len(common_cols)):
                    if i0[i] != t0[i]:
                        dp += 1
                    if i1[i] != t1[i]:
                        dp += 1
                    if i0[i] != t1[i]:
                        dx += 1
                    if i1[i] != t0[i]:
                        dx += 1
                print('d={}'.format(min(dp, dx)), file=bad_f)
    print('tcols:', n_tcols, 'icols:', n_icols, 'common:', n_ccols,
        f'-- {n_ccols/n_tcols:.4f} {n_ccols/n_icols:.4f}')
    print('true_gts:', n_true_gts, 'called_gts:', n_called_gts, 'correct:', n_correct_gts)
    print('Recall: {:.6f}'.format(n_correct_gts / n_true_gts))
    print('Precision: {:.6f}'.format(n_correct_gts / n_called_gts))
    print('Err. rate for hom. calls: {:.6f} (out of {})'.format((n_wrong_to_io+n_wrong_te_io) / n_hom_calls, n_hom_calls))
    print('Err. rate for het. calls: {:.6f} (out of {})'.format((n_wrong_to_ie+n_wrong_te_ie) / n_het_calls, n_het_calls))
    nw = n_wrong_to_io + n_wrong_te_io + n_wrong_to_ie + n_wrong_te_ie
    print('Error types:  thom-ihom:{:.3f}  thom-ihet:{:.3f}  thet-ihom:{:.3f}  thet-ihet:{:.3f}'
        .format(n_wrong_to_io/nw, n_wrong_to_ie/nw, n_wrong_te_io/nw, n_wrong_te_ie/nw))

def load_true_snps(sims_vcf_path):
    print('Loading true SNPs...', flush=True)
    if os.path.exists(sims_vcf_path + '.pkl'):
        print('(from pickle file)', flush=True)
        true_snps, true_haps = pickle.load(open(sims_vcf_path + '.pkl', 'rb'))
    else:
        true_snps, true_haps = parse_true_snps(gzip.open(sims_vcf_path, 'rt'))
        pickle.dump([true_snps, true_haps], open(sims_vcf_path + '.pkl', 'wb'))
    return true_snps, true_haps

def load_inferred_snps(vcf_path, sims_fa_path, ctg_bam_path=None, haps_vcf_path=None):
    ifr_snps = None
    ifr_haps = None
    true_loci = None
    tloc_guesser = None
    denovo_alignments = None
    # SNPs.
    print('Loading inferred SNPs...', flush=True)
    if os.path.exists(vcf_path + '.pkl'):
        print('(from pickle file)', flush=True)
        ifr_snps = pickle.load(open(vcf_path + '.pkl', 'rb'))
    else:
        true_loci = TrueLoc.load_true_loci(gzip.open(sims_fa_path, 'rt'))
        tloc_guesser = TLocGuesser(true_loci)
        if ctg_bam_path is not None:
            denovo_alignments = load_alignments(ctg_bam_path)
        ifr_vcf_f = gzip.open(vcf_path, 'rt') if vcf_path.endswith('.gz') else open(vcf_path)
        ifr_snps = parse_inferred_snps(
            ifr_vcf_f, tloc_guesser, denovo_alignments)
        pickle.dump(ifr_snps, open(vcf_path + '.pkl', 'wb'))
        with gzip.open(vcf_path + '.mapped.tsv.gz', 'wt') as mapped_snps_f: #TODO: ./compare_snps.ifr_snps.tsv.gz
            for pos, snp in ifr_snps.items():
                if pos is None:
                    continue
                mapped_snps_f.write(
                    '{tloc}:{tcol}\t{chrom}:{pos}\t{iloc}:{icol}\t{alleles}\n'
                    .format(
                    tloc = snp.tloc if snp.tloc else '',
                    tcol = snp.col+1 if snp.tloc else '',
                    chrom = snp.chrom if snp.chrom else '',
                    pos = snp.pos if snp.chrom else '',
                    iloc = snp.iloc if snp.iloc else '',
                    icol = snp.icol+1 if snp.iloc else '',
                    alleles = ''.join(sorted(snp.alleles))
                    ))

    # Haplotypes.
    if haps_vcf_path is not None:
        print('Loading inferred haplotypes...', flush=True)
        if os.path.exists(haps_vcf_path + '.pkl'):
            print('(from pickle file)', flush=True)
            ifr_haps = pickle.load(open(haps_vcf_path + '.pkl', 'rb'))
        else:
            if true_loci is None:
                true_loci = TrueLoc.load_true_loci(gzip.open(sims_fa_path, 'rt'))
            if tloc_guesser is None:
                tloc_guesser = TLocGuesser(true_loci)
            if ctg_bam_path is not None:
                if denovo_alignments is None:
                    denovo_alignments = load_alignments(ctg_bam_path)
            ifr_haps_f = gzip.open(haps_vcf_path, 'rt') if haps_vcf_path.endswith('.gz') else open(haps_vcf_path)
            ifr_haps = parse_inferred_haps(
                ifr_haps_f, tloc_guesser, denovo_alignments)
            pickle.dump(ifr_haps, open(haps_vcf_path + '.pkl', 'wb'))
    return ifr_snps, ifr_haps

prog_name = os.path.basename(__file__)
argparser = argparse.ArgumentParser(
    prog=prog_name,
    usage='\n{} --sims SIMS_DIR --vcf SNPS [--contigs-bam ALNS]'.format(prog_name),
    description='Computes SNP and genotype precision and sensitivity/recall.')
argparser.add_argument('--sims', required=True, help='simulations directory', metavar='SIMS_DIR')
argparser.add_argument('--vcf', required=True, help='inferred snps', metavar='SNPS')
argparser.add_argument('--contigs-bam', help='aligments to the reference', metavar='ALNS')
argparser.add_argument('--haps-vcf', help='inferred haplotypes', metavar='HAPS')
argparser.add_argument('--loc-wl', metavar='PATH', help='whitelist of tloci')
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
    assert args.contigs_bam is None or os.path.exists(args.contigs_bam)
    assert args.haps_vcf is None or os.path.exists(args.haps_vcf)
    assert args.loc_wl is None or os.path.exists(args.loc_wl)
    assert args.snp_wl is None or os.path.exists(args.snp_wl)

    # Load SNP lists.
    print('\nLoading SNPs...\n==========')
    # True SNPs.
    true_snps, true_haps = load_true_snps(args.sims_vcf)
    if args.haps_vcf is None:
        del true_haps
    # Inferred SNPs.
    ifr_snps, ifr_haps = load_inferred_snps(
        args.vcf, args.sims_fa, args.contigs_bam, args.haps_vcf)
    ifr_stats = ifr_snps[None]
    del ifr_snps[None]
    ifr_snps = { pos : snp for pos, snp in ifr_snps.items() if snp.tloc }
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
    if args.haps_vcf is not None:
        ifr_haps_stats = ifr_haps[None]
        del ifr_haps[None]
        print('The inferred haplotyoes VCF contained:\n'
            '  {ok:6d} loci mapped to a true locus\n'
            '  {ua:6d} unaligned loci\n'
            '  {um:6d} loci not matching a true locus\n'
            .format(
                ok = len(ifr_haps),
                ua = ifr_haps_stats['unmapped_ctg'],
                um = ifr_haps_stats['no_tloc']
            ), end='')
    else:
        del ifr_haps

    # Print and apply the SNP filters.
    print('\nApplying filters...\n==========', flush=True)
    locus_wl = None
    snp_wl = None
    if args.loc_wl is not None:
        locus_wl = set(open(args.loc_wl).read().split())
        print('Selecting {} loci.'.format(len(locus_wl)))
    if args.snp_wl is not None:
        snp_wl = [ pos.split(':') for pos in open(args.snp_wl).read().split() ]
        snp_wl = set([ (pos[0], int(pos[1]) - 1) for pos in snp_wl ])
        print('Selecting {} SNPs.'.format(len(snp_wl)))
        for pos in snp_wl:
            if pos not in true_snps:
                print('Warning: {}:{} is not a true SNP.'.format(pos[0], pos[1]+1), file=sys.stderr)
    print_func(true_snp_filter, sys.stdout)
    print_func(inferred_snp_filter, sys.stdout)
    n_true_snps_before = len(true_snps)
    n_ifr_snps_before = len(ifr_snps)
    true_snps = { pos : snp for pos, snp in true_snps.items()
        if true_snp_filter(snp, locus_wl, snp_wl) }
    ifr_snps = { pos : snp for pos, snp in ifr_snps.items()
        if inferred_snp_filter(snp, locus_wl, snp_wl) }
    assert len(true_snps) > 0
    assert len(ifr_snps) > 0
    for set_name, n_before, n_after in [
            ('true', n_true_snps_before, len(true_snps)),
            ('inferred', n_ifr_snps_before, len(ifr_snps))]:
        print('Discarded {} of {} {} SNPs ({:.1f}%)'.format(
            n_before - n_after, n_before, set_name, 100*(n_before-n_after)/n_before))

    # Compare the snps.
    print('\nComparing true & inferred SNPs...\n==========', flush=True)
    common_snps = compare(
        open(args.out_prefix+'.stats.tsv', 'w'), true_snps, ifr_snps,
        mac_recall_f = open(args.out_prefix+'.mac.recall.tsv', 'w'),
        mac_precision_f = open(args.out_prefix+'.mac.precision.tsv', 'w'),
        per_snp_stats_f = open(args.out_prefix+'.stats_snpwise.tsv', 'w') if args.per_snp_stats else None
        )

    # Compare the haps:
    if args.haps_vcf:
        compare_haps(true_haps, ifr_haps, common_snps)

    print('\nDone.')

if __name__ == '__main__':
    args = argparser.parse_args()
    log_f = open('./{}.log'.format(args.out_prefix), 'w')
    sys.stdout = log_f
    sys.stderr = log_f
    print('Called as:\n{}'.format(' '.join(sys.argv)))
    print('cwd:', os.getcwd())
    main(args)
