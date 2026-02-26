###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

from ..format import Structure, Object
import numpy as np


def del_molecules(structure, molecules, option, script=""):
    # 按照某种特殊规则删除体系的部分分子
    id_list = []
    particles = structure.particles
    atom_list = {}
    if option == "mass":
        mass0 = float(script)
        for mol_id in molecules:
            if molecules[mol_id].mass < mass0:
                id_list.append(mol_id)

    elif option == "id":
        id_list = script

    for mol_id in molecules:
        if mol_id not in id_list:
            for atom_id in molecules[mol_id].structure:
                atom_list.update({atom_id: particles[atom_id]})

    new_structure = Structure(particle_list=atom_list)
    return new_structure


def del_atoms_region(data_parameters, structure, option, script, reverse=True):
    atoms = structure.particles
    atom_list = []
    if option == "cylinder":
        # script = [axis, center, r], axis=0,1,2
        axis, center, r = script
        center = np.array(center)
        for atom_id in atoms:
            coord = np.delete(atoms[atom_id].coordinate, axis)
            r1 = np.linalg.norm(center - coord)
            if reverse:
                if r1 < r:
                    atom_list.append(atoms[atom_id])
            else:
                if r1 > r:
                    atom_list.append(atoms[atom_id])
    elif option == "rectangular":
        # script = [box,center], box = [lx/2,ly/2,lz/2]
        box, center = script
        center = np.array(center)
        if reverse:
            switch0 = True
        else:
            switch0 = False
        for atom_id in atoms:
            coord = abs(atoms[atom_id].coordinate - center)
            switch = switch0
            for i in range(3):
                if coord[i] > box[i]:
                    switch = not switch
                    break
            if switch:
                atom_list.append(atoms[atom_id])

        new_structure = Structure(atom_list)

    return new_structure


def rearrange_id(objects):
    # 用于调整序号
    newObs = {}
    count = 0
    for id1 in objects:
        count += 1
        ob1: Object = objects[id1]
        idOld = ob1.id
        ob1.id = count
        for id2 in ob1.connection:
            ob2: Object = ob1.connection[id2]
            if idOld in ob2.connection:
                ob2.connection.pop(idOld)
            ob2.connection[ob1.id] = ob1
        newObs[ob1.id] = ob1

    return newObs


def rearrange_type(structure, option="element", script=""):
    ## 调整结构中的原子种类
    atoms = structure.particles
    e_list = {}
    if option == "element":
        from ..analysis.basic_physical_data import element_list

        for atom_id in atoms:
            atom = atoms[atom_id]
            e = atom.element_type
            if e not in e_list:
                e_list.update({e: element_list[e][1]})
        e_value = list(e_list.values())
        e_value.sort()
        t_list = {}
        for i in range(len(e_value)):
            t_list.update({e_value[i]: i + 1})
        for e in e_list:
            e_list[e] = t_list[e_list[e]]

        for atom_id in atoms:
            atom = atoms[atom_id]
            e = atom.element_type
            atom.particle_species = e_list[e]
