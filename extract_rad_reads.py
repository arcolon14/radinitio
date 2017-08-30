#! /usr/bin/env python3

import random, gzip, time, sys, optparse, os
import numpy as np

#
# set command line variables:
#
p = optparse.OptionParser()
p.add_option('-l', '--loci-dir',    type='str',   dest='loci')
p.add_option('-o', '--outpath',     type='str',   dest='outp')
p.add_option('-c', '--coverage',    type='int',   dest='cov')
p.add_option('-r', '--read-len',    type='int',   dest='rlen')
p.add_option('-m', '--ins-mean',    type='int',   dest='mean')
p.add_option('-d', '--ins-stdv',    type='int',   dest='stdv')
p.add_option('-i', '--init-error',  type='float', dest='ierr')
p.add_option('-f', '--fin-error',   type='float', dest='ferr')
opts, args = p.parse_args()

for required in ['loci', 'outp', 'cov', 'rlen', 'mean', 'stdv', 'ierr', 'ferr']:
    if not opts.__dict__[required]:
        p.print_help()
        sys.exit(1)

opts.loci = opts.loci.rstrip('/')
opts.outp = opts.outp.rstrip('/')

#
# variables
#
cov = opts.cov                     # depth of coverage
read_len = opts.rlen               # size of read length in bp
ins_mean = opts.mean               # mean insert size
ins_stdv = opts.stdv               # insert size standard deviation
i_err = opts.ierr                  # intial error rate (at the beginning (5') of the read)
f_err = opts.ferr                  # final error rate (at the end (3') of the read)
samples = []                       # sample list 

# read 'loci' directory and obtain the number of samples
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
i_thr = int(big * i_err)                               # initial threshold of errors
f_thr = int(big * f_err)                               # final threshold of errors
step = int( (f_thr - i_thr)/(read_len - 1))
thr = i_thr
# create an array that has the error threshold used for ALL reads
thr_array = np.empty((0, read_len), dtype=np.int64)
for i in range(read_len):
    thr_array = np.append(thr_array, thr)
    thr += step
# introduce errors
def seq_error(seq):
    lseq = list(seq)
    rdm = np.random.randint(big, size=read_len)
    for i in range(read_len):
        if rdm[i] < thr_array[i]:
            lseq[i] = random.choice(['A','C','G','T'])
    return ''.join(lseq)

starttime = time.time()
def elapsed():
    return round(time.time()-starttime, 2)

#
# function to extract read CIGAR from locus CIGAR
#
def extract_cigar(cig, start, read_len):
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
            consume = min(size, read_len - read_consumed)
            cig_n.append('{}M'.format(consume))
            read_consumed += consume
            ref_consumed += consume
        elif type == 'D':
            cig_n.append(op)
            ref_consumed += size
        elif type == 'I':
            consume = min(size, read_len - read_consumed)
            cig_n.append('{}I'.format(consume))
            read_consumed += consume

        # Break after the read.
        if read_consumed == read_len:
            if ref_consumed < 1000:
                cig_n.append('{}H'.format(1000 - ref_consumed))
            break
        elif read_consumed > read_len:
            raise Exception('>read_len')

    return cig_n

print('Extracting RAD Reads Parameters...')
print('Coverage: '+str(cov)+'X')
print('Read Length: '+str(read_len)+'bp')
print('Mean Insert Size: '+str(ins_mean)+'bp (sd = '+str(ins_stdv)+'bp)')
print('Sequencing Error: from '+str(i_err * 100)+'% to '+str(f_err * 100)+'%')

for i, sample in enumerate(samples):

    print(elapsed(), 'Sample {} of {}, \'{}\''.format(i+1, len(samples), sample))

    # open output files
    out1 = gzip.open('{}/{}.1.fa.gz'.format(opts.outp, sample), 'wt')
    out2 = gzip.open('{}/{}.2.fa.gz'.format(opts.outp, sample), 'wt')

    # store loci into a list
    loci = []                    # [ (locus1, seq1), (locus2, seq2), ... ]
    print(elapsed(), 'Loading loci...')
    sys.stdout.flush()
    header = None
    for line in gzip.open('{}/{}.fa.gz'.format(opts.loci, sample), 'rt'):
        if line[0] == '>':
            header = line[:-1]
        elif line[0] != '>':
            loci.append( ( header, line[:-1] ) )

    # calculate the number of iterations necessary for desired coverage
    n_reads = int( (len(loci) / 2) * cov )

    # itereate randomly over our list of loci - number of iterations is representative of average coverage
    print(elapsed(), 'Drawing {} read pairs...'.format(n_reads))
    sys.stdout.flush()
    for i in range(n_reads):

        # select random loci from the list
        locus = random.choice(loci)

        # cut it to a random insert length (from a normal distribution)
        insert_len = len(locus[1]) + 1
        while insert_len > len(locus[1]) or insert_len < read_len:
            insert_len = int(np.random.normal(ins_mean, ins_stdv))

        # format header components
        loc = locus[0].split(' ')
        cigar = loc[1][4:]

        # convert CIGAR string to CIGAR list
        cig = []
        mat = []
        for c in cigar:
            if c not in ['M', 'I', 'D']:
                mat.append(c)
            else:
                mat.append(c)
                cig.append(''.join(mat))
                mat = []

        # produce read CIGARs
        cig1 = extract_cigar(cig, 0, read_len)
        cig2 = extract_cigar(cig, (insert_len - read_len), read_len)[::-1]

        # produce read name
        read_n = '{}:r{}:{}:cig1={}:cig2={}'.format(loc[0], i, insert_len, ''.join(cig1), ''.join(cig2))

        # split into paired reads - forward read
        out1.write('{}/1\n'.format(read_n))
        # read is defined from the start of the locus to the read length
        out1.write('{}\n'.format(seq_error(locus[1][:read_len])))

        # split into paired reads - reverse read
        out2.write('{}/2\n'.format(read_n))
        # read is defined from the end of the locus at the insert length, minus the read length
        out2.write('{}\n'.format(rev_comp(seq_error(locus[1][(insert_len - read_len):insert_len]))))

    out1.close()
    out2.close()

print(elapsed(), 'Done')
