#! /usr/bin/env python3

import random, gzip, time, sys, optparse, os
import numpy as np

#
# set command line variables:
#
p = optparse.OptionParser()
p.add_option('-l', '--loci-dir',   type='str',   dest='loci')
p.add_option('-o', '--out-dir',    type='str',   dest='out_d')
p.add_option('-c', '--coverage',   type='int',   dest='cov')
p.add_option('-r', '--read-len',   type='int',   dest='rlen')
p.add_option('-m', '--ins-mean',   type='int',   dest='mean', help='insert length mean')
p.add_option('-d', '--ins-stdv',   type='int',   dest='stdev', help='insert length standard deviation')
p.add_option('-i', '--init-error', type='float', dest='ierr', help='sequencing error rate at the beginning (5\') of reads')
p.add_option('-f', '--fin-error',  type='float', dest='ferr', help='sequencing error rate at the end (3\') of reads')

p.add_option('--outpath', type='str',   dest='outpath') # (For backwards compatibility.)

opts, args = p.parse_args()
if not p.out_d and p.outpath:
    p.out_d = p.outpath
del p.outpath
for required in ['loci', 'out_d', 'cov', 'rlen', 'mean', 'stdev', 'ierr', 'ferr']:
    if not opts.__dict__[required]:
        p.print_help()
        sys.exit(1)

opts.loci = opts.loci.rstrip('/')
opts.out_d = opts.out_d.rstrip('/')

# read 'loci' directory and obtain the number of samples
samples = []
for f in os.listdir(opts.loci):
    if f[:3] == 'msp':
        i = f.find('.')
        samples.append(f[:i])
samples.sort()

#
# function to reverse complete sequence. It finds complement and inverts the order
#
def rev_comp(seq):
    rev = []
    for nt in seq:
        if nt == 'A':
            rev.append('T')
        elif nt == 'C':
            rev.append('G')
        elif nt == 'G':
            rev.append('C')
        elif nt == 'T':
            rev.append('A')
        else:
            rev.append('N')
    return ''.join(rev[::-1])

#
# function to generate sequencing error
#
big = 1e6
i_thr = int(big * opts.ierr)
f_thr = int(big * opts.ferr)
step = int( (f_thr - i_thr)/(opts.rlen - 1))
# create an array that has the error threshold used for ALL reads
thr_array = np.empty((0, opts.rlen), dtype=np.int64)
thr = i_thr
for i in range(opts.rlen):
    thr_array = np.append(thr_array, thr)
    thr += step

# introduce errors
def seq_error(seq):
    lseq = list(seq)
    rdm = np.random.randint(big, size=opts.rlen)
    for i in range(opts.rlen):
        if rdm[i] < thr_array[i]:
            lseq[i] = random.choice(['A','C','G','T'])
    return ''.join(lseq)

starttime = time.time()
def elapsed():
    return round(time.time()-starttime, 2)

def split_cigar (cigar):
    cig = []
    prev = 0
    for i, c in enumerate(loc_cigar):
        if c in ('M', 'I', 'D'):
            cig.append(cigar[prev:i+1])
            prev=i+1
    return cig

#
# function to extract read CIGAR from locus CIGAR
#
def extract_cigar(cig, start, opts.rlen):
    cig_n = []
    ref_consumed = 0
    read_consumed = 0

    for op in cig:
        type = op[-1]
        if not type in ('M','D','I'):
            raise Exception('MDI')
        size = int(op[:-1])

        # Fast forward to the read region.
        if len(cig_n) == 0:
            if type == 'M':
                if ref_consumed + size <= start:
                    ref_consumed += size
                    continue
                elif ref_consumed < start:
                    consume = start - ref_consumed
                    ref_consumed += consume
                    size -= consume
            if type == 'D':
                start += size
                ref_consumed += size
                continue
            elif type == 'I':
                start -= size
                if ref_consumed <= start:
                    continue
                else:
                    size = ref_consumed - start

            if ref_consumed > 0:
                cig_n.append('{}H'.format(ref_consumed))

        # Write the cigar operations within the reads.
        if type == 'M':
            consume = min(size, opts.rlen - read_consumed)
            cig_n.append('{}M'.format(consume))
            read_consumed += consume
            ref_consumed += consume
        elif type == 'D':
            cig_n.append(op)
            ref_consumed += size
        elif type == 'I':
            consume = min(size, opts.rlen - read_consumed)
            cig_n.append('{}I'.format(consume))
            read_consumed += consume

        # Break after the read.
        if read_consumed == opts.rlen:
            if ref_consumed < 1000:
                cig_n.append('{}H'.format(1000 - ref_consumed))
            break
        elif read_consumed > opts.rlen:
            raise Exception('>opts.rlen')

    return cig_n

print('Extracting RAD Reads Parameters...')
print('Coverage: {}X'.format(opts.cov))
print('Read Length: {}bp'.format(opts.rlen))
print('Mean Insert Size: {}bp (sd={}bp)'.format(opts.mean, opts.stdev))
print('Sequencing Error: from {}% to {}%'.format(opts.ierr*100, opts.ferr*100))

for i, sample in enumerate(samples):

    print(elapsed(), 'Sample {} of {}, \'{}\''.format(i+1, len(samples), sample))

    # open output files
    out1 = gzip.open('{}/{}.1.fa.gz'.format(opts.out_d, sample), 'wt')
    out2 = gzip.open('{}/{}.2.fa.gz'.format(opts.out_d, sample), 'wt')

    # store loci into a list
    loci = []                    # [ (locus1, seq1), (locus2, seq2), ... ]
    print(elapsed(), 'Loading loci...')
    sys.stdout.flush()
    header = None
    for line in gzip.open('{}/{}.fa.gz'.format(opts.loci, sample), 'rt'):
        if line[0] == '>':
            header = line[1:-1]
        elif line[0] != '>':
            loci.append( ( header, line[:-1] ) )

    # calculate the number of iterations necessary for desired coverage
    n_reads = int( (len(loci) / 2) * opts.cov )

    # itereate randomly over our list of loci - number of iterations is representative of average coverage
    print(elapsed(), 'Drawing {} read pairs...'.format(n_reads))
    sys.stdout.flush()
    for i in range(n_reads):

        # select random loci from the list
        locus = random.choice(loci)
        loc_fields = locus[0].lstrip('>').split(' ')
        assert loc_fields[1][:4] == 'cig='
        loc_id = loc_fields[0]
        loc_cigar = split_cigar(loc_fields[1][4:])

        # cut it to a random insert length (from a normal distribution)
        insert_len = 0
        while insert_len < opts.rlen or insert_len > len(locus[1]):
            insert_len = int(np.random.normal(opts.mean, opts.stdev))

        # produce read name
        cig1 = extract_cigar(loc_cigar, 0, opts.rlen)
        cig2 = extract_cigar(loc_cigar, (insert_len - opts.rlen), opts.rlen)[::-1]
        read_n = '{}:r{}:{}:cig1={}:cig2={}'.format(loc_id, i, insert_len, ''.join(cig1), ''.join(cig2))

        # Forward read.
        out1.write('>{}/1\n'.format(read_n))
        out1.write(seq_error(locus[1][:opts.rlen]))
        out1.write('\n')

        # Reverse read.
        out2.write('>{}/2\n'.format(read_n))
        out2.write(rev_comp(seq_error(locus[1][(insert_len - opts.rlen):insert_len])))
        out2.write('\n')

print(elapsed(), 'Done')
