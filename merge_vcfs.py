#!/usr/bin/python

import sys, random, re, gzip, optparse, time

#
# set command line variables:
#
p = optparse.OptionParser()
p.add_option('-g', '--genome', dest='geno')
p.add_option('-v', '--vcf_dir', dest='vcfd')
p.add_option('-o', '--outpath', dest='outp')
opts, args = p.parse_args()

#
# function to change nucleotides
#
def change_nuc( nt ):
    other_nts = [
        'CGT', # A
        'AGT', # C
        'ACT', # G
        'ACG'  # T
        ]
    if nt == 'A':
        return random.choice(other_nts[0])
    elif nt == 'C':
        return random.choice(other_nts[1])
    elif nt == 'G':
        return random.choice(other_nts[2])
    elif nt == 'T':
        return random.choice(other_nts[3])
    elif nt not in ['A','C','G','T']:
        return 'N'

starttime = time.time()
def elapsed():
    return round(time.time()-starttime, 2)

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
outfile = opts.outp+'master_snps.vcf.gz'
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
    out.write('##contig=<ID='+str(k)+'>'+'\n')

header = '''##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  msp_0   msp_1   msp_2   msp_3   msp_4   msp_5   msp_6   msp_7     msp_8   msp_9   msp_10  msp_11  msp_12  msp_13  msp_14  msp_15  msp_16  msp_17  msp_18  msp_19'''
out.write(header+'\n')
header = None

#
# process master vcf
#
for k in sorted(GENOME.keys()):
    print(elapsed(), '- Processing VCF:', k)
    sys.stdout.flush()
    
    vcf_dir = opts.vcfd+k+'-simulated_snps.vcf'
    seq = GENOME[k]
    for i, line in enumerate(open(vcf_dir, 'rt')):
        if line[0] == '#':
            continue
        row = ( line.strip('\n') ).split('\t')
        row[0] = k                                 # chromosome ID
        row[3] = seq[(int(row[1]) - 1)]            # position of the SNP in the reference sequence
        row[4] = change_nuc(row[3])                # change to the alternative allele
                
        out.write('\t'.join(row)+'\n')

#
# close and finish
#
out.close()
print( elapsed(), '- Total Time')
sys.stdout.flush()                 

