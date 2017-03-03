#! /usr/bin/python

import random, gzip, time, sys, optparse

#
# set command line variables:
#
p = optparse.OptionParser()
p.add_option('-l', '--loci_dir', dest='loci')
p.add_option('-o', '--outpath', dest='outp')
p.add_option('-s', '--samples', type='int', dest='sam')
p.add_option('-i', '--iteration', type='int', dest='itrs')
p.add_option('-r', '--read_len', type='int', dest='rlen')
p.add_option('-m', '--ins_mean', type='int', dest='mean')
p.add_option('-d', '--ins_stdv', type='int', dest='stdv')
opts, args = p.parse_args()

#
# variables
#
samples = opts.sam                 # number of samples
itrs = opts.itrs                   # number of iterations

read_len = opts.rlen               # size of read length in bp
ins_mean = opts.mean               # mean insert size
ins_stdv = opts.stdv               # insert size standard deviation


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
        elif nt not in ['A', 'C', 'G', 'T']:
            rev.append('N')
    return ''.join(rev[::-1])

#
# function to generate sequencing error
#
i_thr = 1000                               # initial threshold of errors
f_thr = 10000                              # final threshold of errors
rang = 1e9
step = int( (f_thr - i_thr)/(read_len) )

def seq_error(seq):
    lseq = list(seq)
    thr = 1000
    for i in range(seq_len):
        # introduce errors
        err = random.randrange(rang)        # thresh/err rate of error. rate changes along read
        if err < thr:
            lseq[i] = random.choice('ACGT') # change to a random nucleotide
        thr += step                         # increase of the error rate
    return ''.join(lseq)
                                                            

starttime = time.time()
def elapsed():
    return round(time.time()-starttime, 2)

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
        row = line.strip('\n')
        if row[0] == '>':
            header = row
        elif row[0] != '>':
            loci.append( ( header, row ) )
	
    # itereate randomly over our list of loci - number of iterations is representative of average coverage
    print(elapsed(), '- Iterating over loci - sample :', sample_n)
    sys.stdout.flush()
	
    for i in range(itrs):
        # select random loci from the list
        locus = random.choice(loci)
                		
        # cut it to a random insert length (from a normal distribution)
        insert_len = int(random.gauss(ins_mean, ins_stdv))            # mean ins length, sd of ins length
        if insert_len >= len(locus[1]):
            insert_len = len(locus[1]) - 1                            # to remove indexes bigger that the locus
        insert = locus[1][:insert_len]
		
        # split into paired reads - forward read
        out.write(locus[0]+':read_'+str(i)+':1'+'\n')
        # read is defined from the start of the locus to the read length
        out.write(seq_error(locus[1][:read_len])+'\n')
		
		
        # split into paired reads - reverse read
        out.write(locus[0]+':read_'+str(i)+':2'+'\n')
        # read is defined from the end of the locus at the insert length, minus the read length 
        out.write(seq_error(rev_comp(locus[1][(insert_len - read_len):insert_len]))+'\n')
        
    out.close()

print(elapsed(), '- Total time')
sys.stdout.flush()
