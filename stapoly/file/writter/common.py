###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                                           #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

from ...basic.format import Atom


def xyz_file_writter(atoms: dict, discrp, filename="./1.xyz", mode="a"):
    with open(filename, mode) as f:
        f.write(f"{len(atoms)}\n{discrp}\n")
        idList = list(atoms.keys())
        idList.sort()
        for id1 in idList:
            a1: Atom = atoms[id1]
            coord = a1.coordinate
            atom_type = a1.element
            f.write(f"{atom_type}")
            for i in coord:
                f.write(f" {i}")
            f.write("\n")
