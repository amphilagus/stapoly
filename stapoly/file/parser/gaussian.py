###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

from ...basic.format import (
    Atom,
    Bond,
)
import numpy as np


def gaussian_log_parser(filename):
    with open(filename, "r") as f:
        atoms = {}
        bonds = {}
        switch = 1
        switch1 = False
        count = 0
        for line in f.readlines():
            if switch1:
                if switch == 1 and "! R" in line:
                    line = line.split(",")
                    id1 = int(line[0].split("(")[-1])
                    id2 = int(line[1].split(")")[0])
                    bondlengh = float(line[1].split()[1])
                    if id1 not in atoms:
                        atoms[id1] = Atom(id=id1)
                    if id2 not in atoms:
                        atoms[id2] = Atom(id=id2)
                    id0 = len(bonds) + 1
                    b0 = Bond(id=id0, connection={id1: atoms[id1], id2: atoms[id2]})
                    b0.length = bondlengh
                    b0.species = 1
                    bonds[id0] = b0
                elif switch == 2 and len(line.split()) == 6:
                    count += 1
                    line = line.split()
                    id0 = int(line[0])
                    a0: Atom = atoms[id0]
                    a0.species = int(line[1])
                    a0.coordinate = np.array(
                        [float(line[3]), float(line[4]), float(line[5])]
                    )
                    if count == len(atoms):
                        switch = 0
                        count = 0
                elif (switch == 3 and len(line.split()) == 3) or (
                    switch == 4 and len(line.split()) == 4
                ):
                    count += 1
                    line = line.split()
                    id0 = int(line[0])
                    a0: Atom = atoms[id0]
                    a0.element = line[1]
                    a0.charge = float(line[2])
                    if count == len(atoms):
                        switch = 0
                        count = 0
                elif (
                    "Number     Number       Type             X           Y           Z"
                    in line
                ):
                    switch = 2
                elif "Mulliken charges:" in line:
                    switch = 3
                elif "Mulliken charges and spin densities:" in line:
                    switch = 4
                elif "The archive entry for this job was punched." in line:
                    break
            elif "!   Optimized Parameters   !" in line:
                switch1 = True
            elif "SCF Done:" in line:
                line = line.split()
                switch2 = False
                for i in line:
                    if switch2:
                        e = float(i)
                        switch2 = False
                    elif i == "=":
                        switch2 = True

    for id1 in bonds:
        b1: Bond = bonds[id1]
        for id2 in b1.connection:
            a2: Atom = b1.connection[id2]
            if id1 not in a2.connection:
                a2.connection[id1] = b1
                a2.Bconnection[id1] = b1

    # 给atoms排个序
    list1 = list(atoms.keys())
    list1.sort()
    atomsNew = {}
    for i in list1:
        atomsNew[i] = atoms[i]

    return atomsNew, bonds, e
