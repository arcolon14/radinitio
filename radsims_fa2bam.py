#!/usr/bin/env python3

import sys, os, gzip, re, optparse

def get_loc_positions(loci_fa_f):
    loc_positions = {}
    for l in loci_fa_f:
        if l[0] != '>':
            continue
        m = re.search(r' ref_pos=(\w+):(\d+)-(\d+)', l)
        assert m
        id = l[1:l.index(' ')]
        loc_positions[id] = (m.group(1), int(m.group(2)), int(m.group(3)))
    return loc_positions

def print_sam_header(ordered_chrs, chr_sizes, sample_name):
    print('@HD\tVN:1.5')
    for chr in ordered_chrs:
        print('@SQ\tSN:{}\tLN:{}'.format(chr, chr_sizes[chr]))
    print('@RG\tID:{s}\tSM:{s}'.format(s=sample_name))

def cigar_local_to_global(cigar, loc_pos, reverse):
    assert isinstance(cigar, list)

    chr = loc_pos[0]
    offset = loc_pos[1]

    if reverse:
        cigar = cigar[::-1]
    else:
        cigar = cigar.copy()

    if cigar[0][-1] in ('H', 'D'):
        offset += int(cigar[0][:-1])
        del cigar[0]
    if cigar[-1][-1] in ('H', 'D'):
        del cigar[-1]

    assert cigar[0][-1]  in ('M', 'I')
    assert cigar[-1][-1] in ('M', 'I')

    return (chr, offset, cigar)

def rev_comp(seq):
    rev = []
    for nt in reversed(seq):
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
    return ''.join(rev)

def process_reads_file(reads_fa_path, loc_positions, ordered_chrs, chr_sizes):

    sample_name = re.search(r'^\w+', os.path.basename(reads_fa_path)).group(0)

    # Print the header.
    print_sam_header(ordered_chrs, chr_sizes, sample_name)

    # Print the records.
    name = None
    for l in gzip.open(reads_fa_path, 'rt'):
        if l[0] == '>':
            name = l[1:-1]
            assert name[-2:] in ('/1', '/2')
            continue

        assert l[0] in 'ACGT'

        # Parse the reads's header.
        loc_id = name[:name.index(':')]
        read1 = name[-1] == '1'
        if read1:
            cigar = re.search(r'cig1=(\w+)', name).group(1)
        else:
            cigar = re.search(r'cig2=(\w+)', name).group(1)
        cigar = re.findall(r'\d+[A-Z]', cigar)

        # Get the global/SAM position and CIGAR.
        loc_pos = loc_positions[loc_id]
        if loc_pos[0] == loc_id:
            # SAM targets are the RAD loci.
            reverse = not read1
        else:
            # SAM targets are actual chromosomes.
            reverse = (not read1 and loc_id[-1] == 'p') or (read1 and loc_id[-1] == 'n')
        aln = cigar_local_to_global(cigar, loc_pos, reverse)

        # Get the SAM flag.
        flag = 0x1 + 0x2 + (0x40 if read1 else 0x80)
        if reverse:
            flag += 0x10

        name = name[:-2]
        print('{name}\t{flag}\t{chr}\t{pos}\t255\t{cig}\t*\t0\t0\t{seq}\t*\tRG:Z:{sample}'.format(
            name=name,
            flag=flag,
            chr=aln[0],
            pos=aln[1],
            cig=''.join(aln[2]),
            seq=rev_comp(l[:-1]) if reverse else l[:-1],
            sample=sample_name
            ))

if __name__ == '__main__':

    # Parse options.
    p = optparse.OptionParser(
        usage='\n  {} --loci-fa PATH --reads-fa PATH [--fai PATH] | samtools view -b > BAM_PATH'
        .format(os.path.basename(sys.argv[0])))
    p.add_option('--loci-fa', type='str', dest='loci_fa_path')
    p.add_option('--reads-fa', type='str', dest='reads_fa_path')
    p.add_option('--fai', type='str', dest='genome_fai_path')

    opts, args = p.parse_args()
    for required in 'loci_fa_path reads_fa_path'.split():
        if not opts.__dict__[required]:
            print('Required argument \'{}\' is missing.'.format(required), file=sys.stderr)
            p.print_help()
            sys.exit(1)

    loc_positions = get_loc_positions(gzip.open(opts.loci_fa_path, 'rt'))

    ordered_chrs = []
    chr_sizes = {}
    if opts.genome_fai_path:
        # Get the list of chromosomes (if --fai was given).
        for l in open(opts.genome_fai_path):
            fields = l.split()
            assert len(fields) == 5
            ordered_chrs.append(fields[0])
            chr_sizes[fields[0]] = int(fields[1])
    else:
        # Every RAD locus is its own chromosome.
        ordered_chrs = sorted(loc_positions.keys())
        for loc_id, pos in loc_positions.items():
            chr_sizes[loc_id] = pos[2] - pos[1] + 1
        for loc_id in loc_positions:
            loc_positions[loc_id] = (loc_id, 1, chr_sizes[loc_id])

    # Process the reads.
    process_reads_file(opts.reads_fa_path, loc_positions, ordered_chrs, chr_sizes)
