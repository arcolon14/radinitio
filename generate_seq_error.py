#! /usr/bin/python

import random, gzip, sys, time

fasta = '/home/angelgr2/research/simulations_rad/rad_reads/files_from_test/'
#fasta = '/home/angelgr2/research/simulations_rad/rad_reads/'

outdir = '/home/angelgr2/research/simulations_rad/fastq_files/files_from_test_v3/'

#
# variables
#
seq_len = 200                                  # length of the reads, comes from the previous step of analysis
phred = []                                     # list contains randomly generated phred scores 

starttime = time.time()
def elapsed():
        return round(time.time()-starttime, 2)

#
# function to introduce random errors into sequence
#
def seq_error(seq):
    lseq = list(seq)     
    thresh = 1                                 # threshold of errors. increased as you go along the read         
    for i in range(len(lseq)):
        # introduce errors
        err = random.choice(range(1000))       # thresh/err rate of error. rate changes along read
        if err < thresh:
            lseq[i] = random.choice('ACGTN')   # change to a random nucleotide 
        thresh += 0.05                         # increase of the error rate
	return ''.join(lseq)        


#
# generate random phred scores
#
print elapsed(), '- Generating Phred...'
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

print elapsed(), '- Phred Generated'
sys.stdout.flush()


#
# iterate for all samples
#
for sample in range(20):

    print elapsed(), '- Loading sample :', sample
    sys.stdout.flush()
    
    # open/create corresponding files
    indir = fasta+'msp_'+str(sample)+'-rad_reads.fa.gz'
    outpath = outdir+'msp_'+str(sample)+'-seq_processed.fq'
    out = open(outpath, 'w')

    header = None
    sequence = None
    for ln in gzip.open(indir, 'r'):
        line = ln.strip('\n')
        if line[0] == '>':
            header = line                                       # determine and store header
        elif line[0] != '>':
            sequence = line                                     # determine and store sequence                       
            out.write('@'+header[1:]+'\n')                      # convert fasta to fastq header
            out.write(seq_error(sequence)+'\n')                 # introduce error to the sequence
            out.write('+'+'\n')
            out.write(random.choice(phred)+'\n')                # create and introduce phred score

    out.close()
	

print elapsed(), '- Total time'
sys.stdout.flush()

