#! /usr/bin/python

import sys, re, gzip, time

#vcf = '/projects/catchenlab/rochette/tmp/all_snps.vcf.gz'
vcf = '/home/angelgr2/research/simulations_rad/all_snps.vcf.gz'
#vcf = '/home/angelgr2/research/simulations_rad/test_snps.vcf.gz'

#fasta = '/projects/catchenlab/rochette/ensembl/gac/Gasterosteus_aculeatus.BROADS1.dna.toplevel.fa.gz'
fasta = '/home/angelgr2/research/simulations_rad/Gasterosteus_aculeatus.BROADS1.dna.toplevel.fa.gz'
#fasta = '/home/angelgr2/research/simulations_rad/test_genome.fa.gz'

outdir = '/home/angelgr2/research/simulations_rad/rad_loci/'

enz = 'SbfI'

renz = {}                                #dictionary that contains info for many different enzymes
renz['SbfI']  = 'CCTGCAGG'               #it cuts CC|TGCAGG
renz['PstI']  = 'CTGCAG'                 #it cuts CTGCA|G
renz['EcoRI'] = 'GAATTC'                 #it cuts G|AATTC


#
# variables and contents
#

GENOME = {}     # will contain sequences for all chromosomes
                # { groupI : ATCGCAGGACTTACG... }

SNPS = {}       # will contain the SNPs of all chromosomes as (pos, A/T, genotypes) - from the simulated VCF
                # { groupI : [(pos1, A/T, gt1gt2gt3gt4), ... ]}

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
        return round(time.time()-starttime)

#
# load the genome into GENOME dictionary
# structure of this dictionary:     { groupI : ATCGCAGGACTTACG... }
#
print elapsed(), 'Loading the genome...'
sys.stdout.flush()
seq = []
head = None
for line in gzip.open(fasta, 'rt'):
        row = line.strip('\n')
        if row[0] == '>':
                if row[1] not in ('M', 's'):        #this removes both MT dna and scaffolds
                        if head != None:
                                GENOME[head] = ''.join(seq)

                        regex = re.match('>(\S+) dna:[a-z]+ [a-z]+:BROADS1:\S+:[0-9]+ REF', line)
                        #this creates a key for the dict using just the group number and not the whole fasta header
                        head = regex.group(1)
                        seq = []

                elif row[1] == 's':
                        break
                        #stop once you reach the scaffolds, the last sequences in the genome file

        elif row[0] != '>':
                seq.append(row)

GENOME[head] = ''.join(seq)
seq = None

#
# extract SNPs from VCF into a list of SNPs per chromosome in SNPS dictionary
# structure of this dictionary:    { groupI : [(pos1, A/T, gt1gt2gt3gt4), ... ]}
#
print elapsed(), 'Loading the SNPs...'
sys.stdout.flush()

curr_chrom = None
chrom_snps = None
for line in gzip.open(vcf, 'rt'):
    if line[0] == '#':

        # Extract samples
        if line[1:6] == 'CHROM':
            fields = line.strip('\n').split()
            for sample in fields[9:]:
                samples.append(sample)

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
        ','.join(fields[3:5]),
        ''.join(genotypes)
        ))
        # [ (pos1, A/T, gt1gt2gt3gt4), ... ]
    
SNPS[chrom] = chrom_snps


#
# find rad loci per chromosome - into CUTS dictionary
# structure of this dictionary:   { groupI : [ pos1, pos2, pos3, ... ] }
#
print elapsed(), 'Finding cutsites...'
sys.stdout.flush()
for k in sorted(SNPS.keys()):
        print('For chromosome \''+k+'\'...')
        cuts = []
        for match in re.finditer(renz[enz], GENOME[k]):
                cuts.append(match.start())
        CUTS[k] = cuts


#
# extract rad loci
#
print elapsed(), 'Extracting RAD loci...'
sys.stdout.flush()


for sam_i, sam in enumerate(samples):
        print(elapsed(), 'Sample \''+sam+'\'...')
        sys.stdout.flush()

        outpath = outdir+sam+'-rad_loci.fa'
        out = open(outpath, 'w')

        for k in sorted(CUTS.keys()):
                curr_snps = []              # list of current snps (in loci)
                csnps_index = 0             # index of the current SNP in the list
                cuts = CUTS[k]              # contains the list of cut sites for that chromosome
                var = SNPS[k]               # contains the list of SNPs for that chromosome
                seq = GENOME[k]             # contains sequence for that chromosome

                for i, cut in enumerate(cuts):
                        if cut >= 1000:

                                #
                                # identify snps for whole locus: forward + revers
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
                                for allele in [0, 1]:

                                        for snp in curr_snps:

                                                geno = int(snp[2][ (sam_i * 2) + allele ]) 
                                                pos = snp[0] - sta

                                                # change alleles based on genotype
                                                if geno == 1:
                                                        copy[pos] = snp[1][2]

                                        # split into forward and reverse locus
                                        f_locus = copy[-1000:]         # the last 1000 elements of the list
                                        r_locus = copy[:1000]

                                        # print RAD loci with changed SNPs - forward locus

                                        h1 = '>'+sam+':'+k+':loci'+str(i+1)+'+:copy'+str(allele+1)+':'+str(end - 1000)+'-'+str(end)
                                        s1 = ''.join(f_locus)

                                        out.write(h1+'\n')
                                        out.write(s1+'\n')

                                        # print RAD loci with changed SNPs - reverse locus

                                        h2 = '>'+sam+':'+k+':loci'+str(i+1)+'-:copy'+str(allele+1)+':'+str(sta)+'-'+str(sta + 1000)
                                        s2 = rev_comp(r_locus)

                                        out.write(h2+'\n')
                                        out.write(s2+'\n')

        out.close()

print elapsed()
sys.stdout.flush()
