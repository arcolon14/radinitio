#! /usr/bin/python

import random, time, sys

fasta = '/home/angelgr2/research/simulations_rad/rad_loci/'
#fasta = '/home/angelgr2/research/simulations_rad/rad_loci/previous_test_v4/'

outdir = '/home/angelgr2/research/simulations_rad/rad_reads/'

#
# variables
#
samples = 20       # number of samples
itrs = 1000000     # number of iterations

read_len = 200     # size of read length in bp
ins_mean = 700     # mean insert size
ins_stdv = 75      # insert size standard deviation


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

starttime = time.time()
def elapsed():
	return round(time.time()-starttime)

samples = [0, 19]  #for testing a few samples

for sample_n in range(samples):
	print elapsed(), 'Loading sample', sample_n
	sys.stdout.flush()
	
	# process input files
	infile = fasta+'msp_'+str(sample_n)+'-rad_loci.fa'
	
	# process output files
	outpath = outdir+'msp_'+str(sample_n)+'-rad_reads.fa'
	out = open(outpath, 'w')
	
	header = None
	sequence = None
	loci = []                    # [ (locus1, seq1), (locus2, seq2), ... ]
	
	# store loci into a list
	print elapsed(), 'Loading loci - sample', sample_n
	sys.stdout.flush()
	
	for line in open(infile, 'r'):
		row = line.strip('\n')
		if row[0] == '>':
			header = row
		elif row[0] != '>':
			sequence = row
			loci.append( ( header, sequence ) )
	
	# itereate randomly over our list of loci - number of iterations is representative of average coverage
	print elapsed(), 'Iterating over loci - sample', sample_n
	sys.stdout.flush()
	
	for i in range(itrs):
		# select random loci from the list
                locus = random.choice(loci)
                		
		# cut it to a random insert length (from a normal distribution)
		insert_len = int(random.gauss(ins_mean, ins_stdv))            # mean ins length, sd of ins length
                if insert_len >= len(locus[1]):
                        insert_len = len(locus[1] - 1)                        # to remove indexes bigger that the locus
                insert = locus[1][:insert_len]
		
		# split into paired reads - forward read
		h1 = locus[0]+':read'+str(i)+':1'
                # read is defined from the start of the locus to the read length
		s1 = locus[1][:read_len]
		
		out.write(h1+'\n')
		out.write(s1+'\n')
		
		# split into paired reads - reverse read
		h2 = locus[0]+':read'+str(i)+':2'
                # read is defined from the end of the locus at the insert length, minus the read length 
		s2 = rev_comp(locus[1][(insert_len - read_len):insert_len])

		out.write(h2+'\n')
		out.write(s2+'\n')


	out.close()

print elapsed(), 'Total time'
sys.stdout.flush()
