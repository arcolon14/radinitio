#! /usr/bin/python

import random, gzip, sys, time, optparse

#
# set command line variables:
#
p = optparse.OptionParser()
p.add_option('-r', '--rad_reads', dest='reads')
p.add_option('-o', '--outpath', dest='outp')
p.add_option('-l', '--read_length', type='int', dest='rlen')
opts, args = p.parse_args()

# later versions of the code could implement the parameters for the phred scores and errors as additional variables

#
# variables
#
seq_len = opts.rlen                            # length of the reads, comes from the previous step of analysis
phred = []                                     # list contains randomly generated phred scores 

starttime = time.time()
def elapsed():
    return round(time.time()-starttime, 2)

#
# function to introduce random errors into sequence
#
'''
def seq_error(seq):
    # determine number of errors
    mu = (1.0/100.0) * seq_len                 # number of errors defined by the error rate times the length of the sequence
    si = 2
    errors = int(round(random.gauss(mu, si)))
    if errors < 0:
        errors = 0
    # introduce error
    lseq = list(seq)
    for i in range(errors):                   
        e = random.randrange(seq_len)          # per error, determine its position in the sequence
        lseq[e] = random.choice('ACGTN')       # change to random nucleotide
    return ''.join(lseq)
# this function defines provides a constant error rate across the whole sequence. could be improved in the future. 
'''
def seq_error(seq):
    lseq = list(seq)     
    i_thr = 1000                               # initial threshold of errors        
    f_thr = 10000                              # final threshold of errors
    rang = 1e9
    thr = 1000
    for i in range(seq_len):
        # introduce errors
        err = random.randrange(rang)           # thresh/err rate of error. rate changes along read
        if err < thr:
            lseq[i] = random.choice('ACGTN')   # change to a random nucleotide 
        thr += int( (f_thr - i_thr)/(seq_len) )                         # increase of the error rate
    return ''.join(lseq)        

#
# generate random phred scores
#
print( elapsed(), '- Generating Phred...')
sys.stdout.flush()

for i in range(10):                            # generate 10 random phred scores
	score = []
	mu = 71.0                                  # average STARTING phred score (- 33)
	sigma = 1.0                                # deviation of starting phred score
	for bp in range(seq_len):              
		sc = int(random.gauss(mu, sigma))      # pick a random score based on normal distribution
		if sc > 73:
			sc = 73
		if sc < 33:
			sc = 33
		score.append(str(chr(sc)))             # convert that score to corresponfing ascii character
		mu += -0.025                           # rate of increase of phred score
		sigma += 0.025
	phred.append(''.join(score))	             

print( elapsed(), '- Phred Generated')
sys.stdout.flush()


#
# iterate for all samples
#
for sample in range(20):

    print( elapsed(), '- Processing sample :', sample)
    sys.stdout.flush()
    
    # open/create corresponding files
    indir = opts.reads+'msp_'+str(sample)+'-rad_reads.fa.gz'
    outpath = opts.outp+'msp_'+str(sample)+'-seq_processed.fq.gz'
    out = gzip.open(outpath, 'wt')

    header = None
    sequence = None
    for ln in gzip.open(indir, 'rt'):
        line = ln.strip('\n')
        if line[0] == '>':
            header = line                                       # determine and store header
        elif line[0] != '>':
            sequence = line                                     # determine and store sequence                       
            out.write('@'+header[1:]+'\n')                      # convert fasta to fastq header
            out.write(seq_error(sequence)+'\n')                 # introduce error to the sequence
            out.write('+\n')
            out.write(random.choice(phred)+'\n')                # create and introduce phred score
    
    # finish sample
    out.close()
    print( elapsed(), '- Finishing sample :', sample)
    sys.stdout.flush()
    	
print( elapsed(), '- Total time')
sys.stdout.flush()

