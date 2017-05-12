#! /usr/bin/env python3

import sys, re, gzip, time, optparse

#
# set command line variables:
#
p = optparse.OptionParser()
p.add_option('-g', '--genome',     dest='geno',  help='reference genome (gzipped fasta file)')
p.add_option('-v', '--master-vcf', dest='vcfd',  help='master vcf with snps for all chromosomes')
p.add_option('-o', '--outpath',    dest='outp',  help='output directory for rad loci fasta files')
p.add_option('-r', '--rad-vcf',    dest='fvcf',  help='output directory for rad loci vcf')
opts, args = p.parse_args()

enz = 'SbfI'
renz = {}                                #dictionary that contains info for many different enzymes
renz['SbfI']  = 'CCTGCAGG'               #it cuts CC|TGCAGG
renz['PstI']  =  'CTGCAG'                #it cuts CTGCA|G
renz['EcoRI'] =  'GAATTC'                #it cuts G|AATTC

#
# global variables and contents
#

GENOME = {}     # will contain sequences for all chromosomes
                # { groupI : ATCGCAGGACTTACG... }

SNPS = {}       # will contain the SNPs of all chromosomes as (pos, A/T, genotypes) - from the simulated VCF
                # { groupI : [(pos1, A, T, gt1gt2gt3gt4), ... ]}

CUTS = {}       # will contain the positions of all the cut sites in all chromosomes - from the finditer search of renz
                # { groupI : [ pos1, pos2, pos3, ... ] }

# For all of them, the keys are the chromome IDs (ex: groupI, groupII, etc)

samples = []    # will contain all the samples, as provided by the VCF
                # [ sam1, sam2, sam3, ... ]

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
    return round(time.time()-starttime, 2)

#
# load the genome into GENOME dictionary
# structure of this dictionary:     { groupI : ATCGCAGGACTTACG... }
#
print(elapsed(), '- Loading the genome...')
sys.stdout.flush()

seq = []
head = None
for line in gzip.open(opts.geno, 'rt'):
    row = line.strip('\n')
    if row[0] == '>':
        if row[1] not in ('M', 's'):        #this removes both MT dna and scaffolds
            if head != None:
                GENOME[head] = ''.join(seq)

            regex = re.match('>(\S+)', line)
            #this creates a key for the dict using just the group number and not the whole fasta header
            head = regex.group(1)
            seq = []

        elif row[1] == 's':
            break                           #stop once you reach the scaffolds, the last sequences in the genome file

    elif row[0] != '>':
        seq.append(row)

GENOME[head] = ''.join(seq)
seq = None


vout = gzip.open(opts.fvcf, 'wt')

#
# extract SNPs from VCF into a list of SNPs per chromosome in SNPS dictionary
# structure of this dictionary:    { groupI : [(pos1, A, T, gt1gt2gt3gt4), ... ]}
#
print(elapsed(), '- Loading the SNPs...')
sys.stdout.flush()

curr_chrom = None
chrom_snps = None
for line in gzip.open(opts.vcfd, 'rt'):
    if line[0] == '#':

        # Extract samples and output header to vcf
        if line[1:6] == 'CHROM':
            fields = line.strip('\n').split()
            header = []
            for f in fields:
                header.append(f)
                if f[0:3] == 'msp':
                    samples.append(f)
            vout.write('\t'.join(header)+'\n')
            
        # output rest of fasta header to filtered VCF 
        else:
            vout.write( line )

        continue

    fields = line.strip('\n').split('\t')

    # Look at the chromosome.
    chrom = fields[0]
    if chrom != curr_chrom:
        if curr_chrom != None:
            SNPS[curr_chrom] = chrom_snps
        curr_chrom = chrom
        chrom_snps = []

    # Process the record.
    genotypes = []
    for i in range(9, len(fields)):
        genotypes.append(fields[i][0])
        genotypes.append(fields[i][2])

    chrom_snps.append((
        int(fields[1]) - 1,
        fields[3],
        fields[4],
        ''.join(genotypes)
        ))
        # [ (pos1, A, T, gt1gt2gt3gt4), ... ]
    
SNPS[chrom] = chrom_snps

#
# find rad loci per chromosome - into CUTS dictionary
# structure of this dictionary:   { groupI : [ pos1, pos2, pos3, ... ] }
#
print(elapsed(), '- Finding cutsites...')
sys.stdout.flush()
for k in sorted(SNPS.keys()):

    print(elapsed(), '- For chromosome', k)
    cuts = []
    for match in re.finditer(renz[enz], GENOME[k]):
        cuts.append(match.start())
    CUTS[k] = cuts

#
# extract rad loci
#
print(elapsed(), '- Extracting RAD loci...')
sys.stdout.flush()

for sam_i, sam in enumerate(samples):
    print(elapsed(), '- Extracting Sample:', sam_i)
    sys.stdout.flush()

    outpath = opts.outp+sam+'-rad_loci.fa.gz'
    out = gzip.open(outpath, 'wt')

    loc_num = 0                     # loci number (ID) continuous across all chromosomes
    for k in sorted(CUTS.keys()):
        curr_snps = []              # list of current snps (in loci)
        csnps_index = 0             # index of the current SNP in the list
        cuts = CUTS[k]              # contains the list of cut sites for that chromosome
        var = SNPS[k]               # contains the list of SNPs for that chromosome
        seq = GENOME[k]             # contains sequence for that chromosome

        for i, cut in enumerate(cuts):
            if cut >= 1000:

                loc_num += 1
                #
                # identify snps for whole locus: forward + reverse
                #
                sta = ( cut - 994 )                 # start of the locus, start of reverse
                end = ( cut + 1002 )                # end of the locus, end of forward

                # remove SNPs from previous loci from list
                while len(curr_snps) > 0 and curr_snps[0][0] < sta:
                    curr_snps = curr_snps[1:]

                # go over new snps
                while csnps_index < len(var) and var[csnps_index][0] < sta:
                    csnps_index += 1
                while csnps_index < len(var) and var[csnps_index][0] < end:
                    curr_snps.append(var[csnps_index])
                    csnps_index += 1

                # create the locus
                copy = list(seq[sta:end])

                # for each allele...
                for allele in [0, 1]:
                    cut_i  = 994
                    cut_j = cut_i

                    for snp in curr_snps:

                        geno = int(snp[3][ (sam_i * 2) + allele ])
                        pos = snp[0] - sta
                        ref = snp[1]
                        alt = snp[2]
                        if geno == 1:

                            if len(ref) == 1 and len(alt) == 1:
                                # substitution
                                copy[pos] = alt

                            elif len(ref) > 1: 
                                # deletion
                                loc = pos
                                if pos <= cut_i:
                                    cut_j -= (len(ref) - 1)
                                for i in range(len(ref) - 1):
                                    loc += 1
                                    copy[loc] = ''
                            
                            elif len(alt) > 1: 
                                # insertion
                                copy[pos] = alt
                                if pos <= cut_i:
                                    cut_j += (len(alt) - 1)

                    # remove loci if they have mutations in the cut site
                    new = ''.join(copy)
                    if (new[cut_j:(cut_j+8)]) != renz[enz]:
                        print( (new[cut_j:(cut_j+8)]), renz[enz], sep='\t')

                    ##\\ MAKE SURE THE CUTSITE IS BEING EXTRACTED CORRECTLY!!!! //##
'''                
                    
                    # remove loci if they have mutations in the cut site
                    c_index = 994
                    cutsite = ''.join(copy[c_index:(c_index + 8)])
                    if cutsite != renz[enz]:
                        break                   

                    else:
                        # split into forward and reverse locus
                        f_locus = copy[-1000:]         # the last 1000 elements of the list
                        r_locus = copy[:1000]

                        # print RAD loci with changed SNPs - forward locus
                        h1 = '>locus'+str(format(loc_num, "05d"))+'p:'+k+':'+str(end - 1000)+'-'+str(end)+':'+sam+':copy'+str(allele+1)
                        s1 = ''.join(f_locus)

                        out.write(h1+'\n')
                        out.write(s1+'\n')

                        # print RAD loci with changed SNPs - reverse locus
                        h2 = '>locus'+str(format(loc_num, "05d"))+'n:'+k+':'+str(sta)+'-'+str(sta + 1000)+':'+sam+':copy'+str(allele+1)
                        s2 = rev_comp(r_locus)

                        out.write(h2+'\n')
                        out.write(s2+'\n')

                #
                # when processing the last sample, generate a RAD loci-only VCF
                #
                
                pos_loc_sta = end - 1000
                neg_loc_sta = sta + 1000
                        
                if sam_i == ( len(samples) - 1):

                    if loc_num == 1:
                        print(elapsed(), '- Generating RAD-only VCF...')
                        sys.stdout.flush()
                    
                    # select only Current SNPs 
                    for snp in curr_snps:

                        loc = 'locus'+str(format(loc_num, "05d"))
                        ref = 'ref_pos='+k+':'+str(snp[0] + 1)
                        col = 0                                              

                        # check if snp belongs to positive or negative locus
                        if snp[0] < neg_loc_sta:
                            loc += 'n'
                            col = neg_loc_sta - snp[0]

                        elif snp[0] >= pos_loc_sta:
                            loc += 'p'
                            col = snp[0] - pos_loc_sta
                        
                        # generate genotype line
                        genotypes = []
                        for geno_i, geno in enumerate(snp[2]):
                            if geno_i % 2 == 0:
                                genotypes.append(geno)
                                genotypes.append('|')
                            else:
                                genotypes.append(geno)
                                genotypes.append('\t')
                        genos = ''.join(genotypes)
                        
                        # VCF header format is:
                        #CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	sam_0	sam_1	sam_2	...
                        vout.write(loc+'\t'+str(col)+'\t.\t'+snp[1][0]+'\t'+snp[1][2]+'\t.\tPASS\t'+ref+'\tGT\t'+genos[:-1]+'\n')
            
    out.close()
    
vout.close()

print(elapsed(), '- Total Time')
sys.stdout.flush()


print('Restriction Enzyme Used:', enz)
print('Number of Loci Found Per Individual:', (loc_num * 2), '\n')



'''
