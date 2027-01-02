'''
Library preparation and sequencing options.
'''
#
# Copyright 2023:
#     Julian Catchen <jcatchen@illinois.edu>
#     Angel G. Rivera-Colon <angelgr2@illinois.edu>
#
# This file is part of RADinitio.
#
# RADinitio is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# RADinitio is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with RADinitio. If not, see <http://www.gnu.org/licenses/>.
#

import numpy as np

from .enzymes import RestrictionEnzyme
from .utils import check_option

class LibraryOptions:
    '''
    Options of the RAD library and its sequencing. Fails if the options are not
    compatible with each other.
    Args:
        library_type :      (str) Library type: single-digest (sdRAD) or double-digest (ddRAD)
        renz_1 :            (str) Name of the main restriction enzyme
        renz_2 :            (str) Name of the second (common cutter) enzyme. Only used in ddRAD
        insert_mu :         (int) Mean insert size, in bp
        insert_sigma :      (int) Standard deviation of the insert size, in bp
        insert_min :        (int or None) Minimum insert size, in bp. It must be used together
                            with `insert_max`, and they replace `insert_mu` and `insert_sigma`
        insert_max :        (int or None) Maximum insert size, in bp
        coverage :          (int) Sequencing coverage of each locus
        read_len :          (int) Read length, in bp, including the barcode
        barcode_len :       (int) Length of the barcode in the forward read, in bp. It is
                            removed from the reads, making them shorter
        barcode2_len :      (int) Length of the barcode in the reverse read, in bp
        ierr :              (float) Probability of a sequencing error at the 5' end of the reads
        ferr :              (float) Probability of a sequencing error at the 3' end of the reads
        min_distance :      (int) Minimum distance between loci of different cutsites, in bp
        base_locus_length : (int) Length of the loci extracted from the genome, in bp
        max_n_prop :        (float) Maximum proportion of Ns in a reference locus
        output_format :     (str) Format of the reads: fasta or fastq
    Attributes:
        type :              (str) Library type, in lowercase
        renz_1, renz_2 :    (RestrictionEnzyme) Restriction enzymes
        ins_mu, ins_sig :   (int) Mean and standard deviation of the insert size. Used in sdRAD
        ins_min, ins_max :  (int) Range of insert sizes. Used in ddRAD. By default, the mean
                            plus or minus two standard deviations
        cov, rlen :         (int) Coverage and read length
        bar_len, bar2_len : (int) Lengths of the barcodes
        fw_len, rv_len :    (int) Bases of the insert in the forward and reverse reads, i.e., the
                            read length without the barcode
        ierr, ferr :        (float) Probabilities of a sequencing error
        err_probs :         (tuple) Error probability at each position of a read, as integers:
                            (scale, array of probabilities x scale)
        min_dist :          (int) Minimum distance between loci
        base_len :          (int) Length of the loci
        max_n_prop :        (float) Maximum proportion of Ns
        out_fmt :           (str) Format of the reads
    '''
    def __init__(self,
                 library_type='sdRAD',
                 renz_1='SbfI',
                 renz_2='MspI',
                 insert_mu=350,
                 insert_sigma=37,
                 insert_min=None,
                 insert_max=None,
                 coverage=20,
                 read_len=150,
                 barcode_len=5,
                 barcode2_len=0,
                 ierr=0.001,
                 ferr=0.01,
                 min_distance=1000,
                 base_locus_length=1000,
                 max_n_prop=0.10,
                 output_format='fasta'):
        # General library options. An enzyme that is not available also stops the run.
        check_option(library_type.lower() in ['sdrad', 'ddrad'], f"Library type ({library_type}) must be sdRAD or ddRAD.")
        check_option(coverage > 0, f"Coverage ({coverage}) must be greater than 0.")
        check_option(read_len >= 2, f"Read length ({read_len}) must be 2 bp or more.")
        check_option(0 <= max_n_prop < 1, f"Maximum proportion of Ns ({max_n_prop}) must be 0 or more, and smaller than 1.")
        check_option(min_distance >= base_locus_length, f"Minimum distance between loci ({min_distance:,}) must be at least the base locus length ({base_locus_length:,}).")
        self.type = library_type.lower()
        self.renz_1 = RestrictionEnzyme(renz_1)
        self.renz_2 = RestrictionEnzyme(renz_2)
        self.min_dist = min_distance
        self.cov = coverage
        self.rlen = read_len
        self.base_len = base_locus_length
        self.max_n_prop = max_n_prop
        # Insert sizes
        has_range = insert_min is not None
        check_option(has_range == (insert_max is not None), "The minimum and maximum insert sizes must be used together.")
        if has_range:
            # Calculate the mean and stdev from the range
            check_option(insert_min < insert_max, f"Minimum insert size ({insert_min}) must be smaller than the maximum ({insert_max}).")
            self.ins_min = insert_min
            self.ins_max = insert_max
            self.ins_mu  = int((self.ins_min+self.ins_max)/2)
            self.ins_sig = int((self.ins_max-self.ins_mu)/2)
        else:
            # Calculate the range from the size distribution: mean -/+ (2x st.dev)
            check_option(insert_sigma > 0, f"Insert size standard deviation ({insert_sigma}) must be greater than 0.")
            self.ins_mu = insert_mu
            self.ins_sig = insert_sigma
            self.ins_min = int(insert_mu - (insert_sigma * 2))
            self.ins_max = int(insert_mu + (insert_sigma * 2))
        check_option(self.ins_mu > self.rlen, f"Insert size mean ({self.ins_mu}) must be greater than read length ({self.rlen}).")
        check_option(self.ins_mu < self.base_len, f"Insert size mean ({self.ins_mu}) must be smaller than base locus length ({self.base_len:,}).")
        # In sdRAD, the calculated minimum is not used. Inserts shorter than the reads are sampled again.
        if has_range or self.type == 'ddrad':
            check_option(self.ins_min > self.rlen, f"Minimum insert size ({self.ins_min}) must be greater than read length ({self.rlen}).")
        check_option(self.ins_max < self.base_len, f"Maximum insert size ({self.ins_max}) must be smaller than base locus length ({self.base_len:,}).")
        # Barcodes
        check_option(0 <= barcode_len < self.rlen, f"Barcode 1 length ({barcode_len}) must be 0 or more, and smaller than read length ({self.rlen}).")
        check_option(0 <= barcode2_len < self.rlen, f"Barcode 2 length ({barcode2_len}) must be 0 or more, and smaller than read length ({self.rlen}).")
        self.bar_len = barcode_len
        self.bar2_len = barcode2_len
        self.fw_len = self.rlen - self.bar_len
        self.rv_len = self.rlen - self.bar2_len
        # Sequencing error parameters
        check_option(0 <= ierr < 1, f"Probability of error at the 5' end ({ierr}) must be 0 or more, and smaller than 1.")
        check_option(0 <= ferr < 1, f"Probability of error at the 3' end ({ferr}) must be 0 or more, and smaller than 1.")
        check_option(ferr >= ierr, f"Probability of error at the 3' end ({ferr}) cannot be smaller than at the 5' end ({ierr}).")
        self.ierr = ierr
        self.ferr = ferr
        # The error probability increases linearly from the 5' to the 3' end
        big_int = 1e6
        self.err_probs = (big_int,
            np.array([
                int( (self.ierr + (self.ferr - self.ierr) / (self.rlen - 1) * i) * big_int) for i in range(self.rlen)
                ], dtype=np.int64) )
        # Format for the output reads
        output_format = output_format.lower()
        check_option(output_format in ['fasta', 'fastq'], f"Format of the reads ({output_format}) must be fasta or fastq.")
        self.out_fmt = output_format
    def ins_len(self) -> int:
        '''Sample a random insert size from the size distribution, in bp. Used in sdRAD.'''
        return int(np.random.normal(self.ins_mu, self.ins_sig))
    def __str__(self):
        if self.type == 'sdrad':
            type_options = f'''library type:            sdRAD
    restriction enzyme:      {self.renz_1.name} ({self.renz_1.cut_pattern})
    insert size mean:        {self.ins_mu} bp
    insert size std dev:     {self.ins_sig} bp'''
        else:
            type_options = f'''library type:            ddRAD
    restriction enzyme 1:    {self.renz_1.name} ({self.renz_1.cut_pattern})
    restriction enzyme 2:    {self.renz_2.name} ({self.renz_2.cut_pattern})
    insert size mean:        {self.ins_mu} bp
    insert size min:         {self.ins_min} bp
    insert size max:         {self.ins_max} bp'''
        return f'''RAD Library Options:
    {type_options}
    read length:             {self.rlen} bp
    sequencing coverage:     {self.cov} x
    read1 barcode length:    {self.bar_len} bp
    read2 barcode length:    {self.bar2_len} bp
    5' sequencing error:     {self.ierr:.6g}
    3' sequencing error:     {self.ferr:.6g}
    base locus length:       {self.base_len:,} bp
    min locus distance:      {self.min_dist:,} bp
    max proportion Ns:       {self.max_n_prop:.6g}'''
