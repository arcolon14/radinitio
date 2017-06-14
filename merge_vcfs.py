#!/usr/bin/env python3

import sys, random, re, gzip, optparse, time
import numpy as np

#
# set command line variables:
#
p = optparse.OptionParser()
p.add_option('-g', '--genome',  dest='geno', type='str',   help='reference genome (gzipped fasta file)')
p.add_option('-v', '--vcf-dir', dest='vcfd', type='str',   help='directory of simulated per-chromosome VCFs')
p.add_option('-o', '--outpath', dest='outp', type='str',   help='output directory for master VCF')
p.add_option('-i', '--indel_p', dest='indp', type='float', help='probability of variant being an indel')
opts, args = p.parse_args()

starttime = time.time()
def elapsed():
    return round(time.time()-starttime, 2)

if opts.indp == None:
    indel_p = 0.0
else:
    indel_p = opts.indp
#
# function to change nucleotides
#
def change_nuc(seq, pos):
    ref = seq[pos]
    i = indel_p       # probability of an indel
    s = (1 - i)/3     # probability of a substitution
    mutations = []
    if ref == 'A':
        mutations = [ 'C', 'G', 'T', 'I' ]
    elif ref == 'C':
        mutations = [ 'A', 'G', 'T', 'I' ]
    elif ref == 'G':
        mutations = [ 'A', 'C', 'T', 'I' ]
    elif ref == 'T':
        mutations = [ 'A', 'C', 'G', 'I' ]
    elif ref not in [ 'A', 'C', 'G', 'T' ]:
        mutations = [ 'N', 'N', 'N', 'N' ]
    alt = np.random.choice( mutations, p = [s, s, s, i] )
    if alt != 'I':
        return ref, alt
    else:
        indel = random.choice(['In','Del'])
        if indel == 'In':
            size = 0
            while size == 0:
                size = np.random.poisson(lam=1)
            insert = [ref]
            for i in range(size):
                n = random.choice('ACGT')
                insert.append(n)
            return ref, ''.join(insert)
        else:
            size = 0
            while size == 0:
                size = np.random.poisson(lam=1)
            d_end = pos+size+1
            if d_end <= len(seq):
                deletion = seq[pos:d_end]
                return deletion, ref
            else:
                deletion = seq[pos:len(seq)]
                return deletion, ref

#
# load the genome
#
print(elapsed(), '- Loading the genome...')
sys.stdout.flush()

GENOME = {}
seq = []
head = None
for line in gzip.open(opts.geno, 'rt'):
    row = line.strip('\n')
    if row[0] == '>':
        if row[1] not in ('M', 's'):        #this removes both MT dna and scaffolds
            if head != None:
                GENOME[head] = ''.join(seq)

            regex = re.match('>(\S+)', row)
            #this creates a key for the dict using just the group number and not the whole fasta header
            head = regex.group(1)
            seq = []

        elif row[1] == 's':
            break    	#stop once you reach the scaffolds, the last sequences in the genome file

    elif row[0] != '>':
        seq.append(row)

GENOME[head] = ''.join(seq)
seq = None

#
# open output file
#
outfile = opts.outp
out = gzip.open(outfile, 'wt')

#
# work on the vcf header
#
meta = '''##fileformat=VCFv4.2
##source=msprime 0.4.0
##FILTER=<ID=PASS,Description="All filters passed">'''
out.write(meta+'\n')
meta = None

for k in sorted(GENOME.keys()):
    out.write('##contig=<ID='+str(k)+',length='+str(len(GENOME[k]))+'>'+'\n')

out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')

#
# process master vcf
#
for i, k in enumerate(sorted(GENOME.keys())):

    print(elapsed(), '- Processing VCF:', k)
    sys.stdout.flush()

    vcf_dir = opts.vcfd+k+'-simulated_snps.vcf'
    seq = GENOME[k]
    p_pos = 0
    for line in open(vcf_dir, 'rt'):

        # extract vcf header
        msp = []
        iden = []
        if line[0] == '#':
            if line[1:6] == 'CHROM':
                if i == 0:
                    fields = line.strip('\n').split('\t')
                    for f in fields:
                        if f[0:3] == 'msp':
                            msp.append(f)
                        else:
                            iden.append(f)
                    # determine pad size based on the length of largest sample number        
                    p = str(len(msp[-1][4:]))
                    pad = '0'+p+'d'
                    for m in range(len(msp)):
                        iden.append('msp_'+str(format(m, pad)))
                    out.write('\t'.join(iden)+'\n')
            continue

        row = ( line.strip('\n') ).split('\t')

        # in case any simulated positions are larger than the reference chromosome...
        if int(row[1]) <= len(seq):

            pos = (int(row[1]) - 1)                    # position of the SNP in the reference  sequence
            row[0] = k                                 # chromosome ID
            row[1] = str(pos)                          # new 0-based position of the polymorphism

            # remove variants if they are overlapping with indel sizes
            if pos > p_pos:

                # determine the new sequences of the reference and alternative alleles
                changes = change_nuc(seq, pos)
                row[3] = changes[0]                        # reference allele
                row[4] = changes[1]                        # alternative allele

                # change the p_pos value
                p_pos = pos + len(changes[0]) - 1

                # write new VCF line
                out.write('\t'.join(row)+'\n')

#
# close and finish
#
out.close()
print( elapsed(), '- Total Time')
sys.stdout.flush()

