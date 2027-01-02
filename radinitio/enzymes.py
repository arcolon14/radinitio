'''
Restriction enzymes.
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

import sys

# Compatible enzymes: { name in lowercase : (name, cutsite) }
# The `/` is the position of the cut in the 5' to 3' strand. The cutsites are the same in both strands, so
# the other one is cut at the same distance from its 5' end. Enzymes that cut before the middle of the
# cutsite leave a 5' overhang (e.g., EcoRI), and those that cut after it leave a 3' overhang (e.g., SbfI).
known_enzymes = { e[0].lower() : e for e in [
    # 4 cutters
    ('AluI',    'AG/CT'),
    ('BfaI',    'C/TAG'),
    ('BfuCI',   '/GATC'),
    ('Csp6I',   'G/TAC'),
    ('CviQI',   'G/TAC'),
    ('DpnII',   '/GATC'),
    ('HaeIII',  'GG/CC'),
    ('HinP1I',  'G/CGC'),
    ('HpaII',   'C/CGG'),
    ('MluCI',   '/AATT'),
    ('MseI',    'T/TAA'),
    ('MspI',    'C/CGG'),
    ('NlaIII',  'CATG/'),
    ('RsaI',    'GT/AC'),
    ('Sau3AI',  '/GATC'),
    ('TaqI',    'T/CGA'),
    # 6 cutters
    ('AgeI',    'A/CCGGT'),
    ('AseI',    'AT/TAAT'),
    ('BamHI',   'G/GATCC'),
    ('BglII',   'A/GATCT'),
    ('BspDI',   'AT/CGAT'),
    ('ClaI',    'AT/CGAT'),
    ('EcoRI',   'G/AATTC'),
    ('EcoRV',   'GAT/ATC'),
    ('EcoT22I', 'ATGCA/T'),
    ('HindIII', 'A/AGCTT'),
    ('KpnI',    'GGTAC/C'),
    ('NcoI',    'C/CATGG'),
    ('NdeI',    'CA/TATG'),
    ('NheI',    'G/CTAGC'),
    ('NsiI',    'ATGCA/T'),
    ('PstI',    'CTGCA/G'),
    ('SacI',    'GAGCT/C'),
    ('SphI',    'GCATG/C'),
    ('SpeI',    'A/CTAGT'),
    ('XbaI',    'T/CTAGA'),
    ('XhoI',    'C/TCGAG'),
    # 8 cutters
    ('NotI',    'GC/GGCCGC'),
    ('SbfI',    'CCTGCA/GG')
    ]}
# Names of the enzymes, in alphabetical order
known_enz_names = [ known_enzymes[e][0] for e in sorted(known_enzymes) ]
# Names in lowercase, to find an enzyme regardless of the case
known_enz_set = set(known_enzymes)

# TODO: How to add new enzymes?
class RestrictionEnzyme:
    '''
    Restriction enzyme, from the ones in `known_enzymes`. Exits if it is not available.
    Args:
        enzyme_name : (str) Name of the enzyme. It is not case sensitive
    Attributes:
        name :        (str) Name of the enzyme
        cut_pattern : (str) Cutsite with the position of the cut, e.g., G/AATTC
        cutsite :     (str) Sequence of the cutsite, e.g., GAATTC
        remainder :   (str) Part of the cutsite at the start of the RAD loci and reads,
                      e.g., AATTC. It includes the overhang, so it is the longest side
                      of the cut: TGCAGG for SbfI (CCTGCA/GG)
    '''
    def __init__(self, enzyme_name : str):
        if enzyme_name.lower() not in known_enz_set:
            sys.exit(f"ERROR: '{enzyme_name}' is not an available enzyme. Enzymes include: {' '.join(known_enz_names)}")
        self.name, self.cut_pattern = known_enzymes[enzyme_name.lower()]
        self.cutsite = self.cut_pattern.replace('/', '')
        remainder_length = max( len(part) for part in self.cut_pattern.split('/') )
        self.remainder = self.cutsite[-remainder_length:]
    def olap_len(self) -> int:
        '''Length of the overhang, in bp. It is 0 for blunt ends. Nothing in the package uses it.'''
        return 2 * len(self.remainder) - len(self.cutsite)
    def __str__(self):
        return f'{self.name} ({self.cut_pattern})'
