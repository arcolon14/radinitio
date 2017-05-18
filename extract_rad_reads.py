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

#
# variables
#
cov = opts.cov                     # depth of coverage
read_len = opts.rlen               # size of read length in bp
ins_mean = opts.mean               # mean insert size
ins_stdv = opts.stdv               # insert size standard deviation
i_err = opts.ierr                  # intial error rate (at the beginning (5') of the read)
f_err = opts.ferr                  # final error rate (at the end (3') of the read) 
samples = 0                        # number of samples

# read 'loci' directory and obtain the number of samples
for f in os.listdir(opts.loci):
    if f[:3] == 'msp':
        samples += 1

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
thr_array = np.empty((0, read_len))    
for i in range(read_len):
    thr_array = np.append(thr_array, thr)
    thr += step
# introduce errors
def seq_error(seq):
    lseq = list(seq)
    rdm = np.random.randint(big, size=read_len)
    if len(lseq) != read_len:
        print(len(lseq), len(seq), seq)
    for i in range(len(lseq)):
        if rdm[i] < thr_array[i]:
            lseq[i] = random.choice(['A','C','G','T'])
    return ''.join(lseq)

starttime = time.time()
def elapsed():
    return round(time.time()-starttime, 2)

print('Extracting RAD Reads Parameters...')
print('Coverage: '+str(cov)+'X')
print('Read Length: '+str(read_len)+'bp')
print('Mean Insert Size: '+str(ins_mean)+'bp (sd = '+str(ins_stdv)+'bp)')
print('Sequencing Error: from '+str(i_err * 100)+'% to '+str(f_err)+'%')

for sample_n in range(samples):
    print(elapsed(), '- Loading sample :', sample_n)
    sys.stdout.flush()
	
    # process input files
    infile = opts.loci+'msp_'+str(sample_n)+'-rad_loci.fa.gz'
	
    # process output files
    outpath = opts.outp+'msp_'+str(sample_n)+'-rad_reads.fa.gz'
    out = gzip.open(outpath, 'wt')
	
    header = None
    loci = []                    # [ (locus1, seq1), (locus2, seq2), ... ]
    
    # store loci into a list
    for line in gzip.open(infile, 'rt'):
        if line[0] == '>':
            header = line[:-1]
        elif line[0] != '>':
            loci.append( ( header, line[:-1] ) )

    # calculate the number of iterations necessary for desired coverage
    itrs = int( (len(loci) / 2) * cov )

    # itereate randomly over our list of loci - number of iterations is representative of average coverage
    print(elapsed(), '- Iterating over loci - sample :', sample_n)
    sys.stdout.flush()
	
    for i in range(itrs):
        # select random loci from the list
        locus = random.choice(loci)
                    
        # cut it to a random insert length (from a normal distribution)
        insert_len = len(locus[1]) + 1
        while insert_len > len(locus[1]):
            insert_len = int(np.random.normal(ins_mean, ins_stdv))
        
        frw = locus[1][:read_len]
        rev = locus[1][(insert_len - read_len):insert_len]
        
        if len(frw) != read_len or len(rev) != read_len:
            print(locus[1], len(frw), len(rev))
            print(frw)
            print(rev)
               
        # split into paired reads - forward read
        out.write('{}:read_{:d}:{:d}/1\n'.format(locus[0], i, insert_len))      # adds read # and insert length to the header
        # read is defined from the start of the locus to the read length
        out.write('{}\n'.format(seq_error(locus[1][:read_len])))    #trim[:read_len])))
		
        # split into paired reads - reverse read
        out.write('{}:read_{:d}:{:d}/2\n'.format(locus[0], i, insert_len))
        # read is defined from the end of the locus at the insert length, minus the read length 
        #out.write('{}\n'.format(seq_error(rev_comp(trim[-read_len:]))))
        out.write('{}\n'.format(seq_error(rev_comp(locus[1][(insert_len - read_len):insert_len]))))
                
    out.close()

print(elapsed(), '- Total time')
sys.stdout.flush()


