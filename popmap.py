#! /usr/bin/env python3

import gzip, sys, optparse

p = optparse.OptionParser()
p.add_option('--vcf',       type='str', dest='vcf',   help='input vcf')
p.add_option('--n-samples', type='str', dest='n_sam', help='Integer (or comma-sep list of integers) giving the number of samples per population')
p.add_option('--n-pops',    type='int', dest='npops', help='number of populations')
opts, args = p.parse_args()

samples_list = [int(float(s)) for s in opts.n_sam.split(',')]
if len(samples_list) == 1:
    samples_list = [samples_list[0] for i in range(opts.npops)]

samples = [] 

vcf = '/home/angelgr2/research/simulations_rad/test_snps_model2.vcf.gz'
for line in gzip.open(opts.vcf, 'rt'):
    if line[1:6] == 'CHROM':
        fields = line.strip('\n').split('\t')
        for f in fields:
            if f[0:3] == 'msp':
                samples.append(f)

pops = []
sam  = 0
for p in samples_list:
    sam += p
    pops.append(sam)

P = 0
for i, s in enumerate(samples):
    if i < pops[P]:
        print('{}\tpop{:d}'.format(s, P+1))
    elif i >= pops[P]:
        P += 1
        if i < pops[P]:
            print('{}\tpop{:d}'.format(s, P+1))
