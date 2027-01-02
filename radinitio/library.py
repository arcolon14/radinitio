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
        # Check inputs
        assert (library_type.lower() in ['sdrad', 'ddrad']), "Library types must be: sdRAD and ddRAD."
        assert (insert_mu < base_locus_length), f"Insert size mean ({insert_mu}) must be smaller than base locus length ({base_locus_length:,})."
        assert (insert_mu > read_len), f"Insert size mean ({insert_mu}) must be greater than read length ({read_len})."
        if insert_max is not None:
            assert (insert_max < base_locus_length), f"Insert size max ({insert_max}) must be smaller than base locus length ({base_locus_length:,})."
            assert insert_min is not None, "Error: must specify both min-insert and max-insert options."
        if insert_min is not None:
            assert insert_max is not None, "Error: must specify both min-insert and max-insert options."
        assert 0 <= max_n_prop < 1.0, f"Max proportion of Ns in reference sequence must be >= 0 and < 1."
        assert min_distance >= base_locus_length, f"Min inter-locus ({min_distance}) distance must be >= than base locus length ({base_locus_length:,})."
        # General library options
        self.type = library_type.lower()
        self.renz_1 = RestrictionEnzyme(renz_1)
        self.renz_2 = RestrictionEnzyme(renz_2)
        self.min_dist = min_distance
        self.cov = coverage
        self.rlen = read_len
        self.base_len = base_locus_length
        self.max_n_prop = max_n_prop
        # Insert sizes
        self.ins_mu = insert_mu
        self.ins_sig = insert_sigma
        # Without a range, calculate it from the size distribution: mean -/+ (2x st.dev)
        self.ins_min = int(insert_mu - (insert_sigma * 2)) if insert_min is None else insert_min
        self.ins_max = int(insert_mu + (insert_sigma * 2)) if insert_max is None else insert_max
        assert (self.ins_min > self.rlen), f"Minimum insert size ({self.ins_min}) must be greater than read length ({self.rlen})."
        assert self.ins_max < self.base_len, f"Maximum insert size ({self.ins_max}) must be smaller than base locus length ({self.base_len})."
        assert self.ins_min < self.ins_max
        # With a range, calculate the mean and stdev from it
        if insert_min is not None and insert_max is not None:
            self.ins_mu  = int((self.ins_min+self.ins_max)/2)
            self.ins_sig = int((self.ins_max-self.ins_mu)/2)
        # Barcodes
        assert barcode_len < self.rlen, f"Barcode 1 length ({barcode_len}) must be smaller than read length ({self.rlen})"
        assert barcode2_len < self.rlen, f"Barcode 2 length ({barcode_len}) must be smaller than read length ({self.rlen})"
        self.bar_len = barcode_len
        self.bar2_len = barcode2_len
        self.fw_len = self.rlen - self.bar_len
        self.rv_len = self.rlen - self.bar2_len
        # Sequencing error parameters
        assert 0.0 <= ierr < 1.0, f"Probability of error at the 5' end ({ierr}) must be between 0 and 1"
        assert 0.0 <= ferr < 1.0, f"Probability of error at the 3' end ({ferr}) must be between 0 and 1"
        assert ferr >= ierr, f"3'-end error ({ferr}) but be higher than 5'-end error."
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
        assert output_format in ['fasta', 'fastq']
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
