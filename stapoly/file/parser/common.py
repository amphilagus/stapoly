###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                                           #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################


from ...basic.format.particle import Atom
from ...basic.format.structure import Structure
from .lammps import DataParameters
from ...basic.analysis.basic_physical_data import element
import numpy as np


def xyz_file_parser(filename, frame, box):
    if frame == 0:
        with open(filename, "r") as f:
            num = 1
            count = 0
            switch = [False, 0]
            for line in f.readlines():
                text = line.split()
                if switch[0]:
                    switch[1] += 1
                    if switch[1] == num:
                        switch = [False, 0]
                elif switch[1] == 1:
                    switch = [True, 0]
                else:
                    count += 1
                    switch[1] = 1
                    num = int(text[0])
            frame = count

    with open(filename, "r") as f:
        num = 1
        count = 0
        switch = [False, 0]
        type_list = {}
        atom_list = []
        for line in f.readlines():
            text = line.split()
            if switch[0]:
                switch[1] += 1
                if frame == count:
                    atom = Atom()
                    atom.element_type = text[0]
                    atom.coordinate = np.array(list(map(float, text[1:4])))
                    atom.particle_id = switch[1]
                    if text[0] not in type_list:
                        type_list.update({text[0]: len(type_list) + 1})
                    atom.particle_species = type_list[text[0]]
                    atom_list.append(atom)
                if switch[1] == num:
                    switch = [False, 0]
                    if frame == count:
                        break

            elif switch[1] == 1:
                switch = [True, 0]
            else:
                count += 1
                switch[1] = 1
                num = int(text[0])
    structure = Structure(atom_list)
    atoms = {"types": len(type_list), "num": num}
    data_format = "full"
    masses = {}
    for e in type_list:
        masses.update({type_list[e]: element(e).mass()})
    data_parameters = DataParameters(
        atoms=atoms, data_format=data_format, masses=masses, box=box
    )

    return data_parameters, structure
