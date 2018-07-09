#!/usr/bin/env python3

import sys, re, gzip, time, argparse, os

#
# set command line variables:
#
p = argparse.ArgumentParser()
p.add_argument('-f', '--fai')
p.add_argument('-g', '--genome', dest='geno', type=int, action='append')

args = p.parse_args()

for i in args.geno:
    print(i)