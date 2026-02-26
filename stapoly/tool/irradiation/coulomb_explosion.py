###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                                           #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################


import json
import random
from copy import deepcopy
from ...basic import Structure
import numpy as np


def eh_assignment(ce_parameters, data_parameters, structure, logger):
    from ...basic.format.particle import Atom

    # 默认输入的长度单位是埃, 密度单位是 1/nm3
    atomlist = deepcopy(structure.particles)
    num_atoms = data_parameters.atoms["num"]
    e_type = len(data_parameters.masses) + 1
    h_type = e_type + 1
    option = ce_parameters.option
    charge_value = ce_parameters.charge_value

    box = data_parameters.box
    L = data_parameters.L
    center = np.array(
        [box[0][0] + L[0] * 0.5, box[1][0] + L[1] * 0.5, box[2][0] + L[2] * 0.5]
    )

    logger.info(
        f"  Activating the electron/hole distribution process...\
                \n  eh distribution file : {ce_parameters.dir_distribution_jsonfile}.\
                \n  MD option is {ce_parameters.option}"
    )

    V = L[0] * L[1] * L[2] / 1000  # unit = nm3
    density = structure.count() / V

    if option == "newatom" or option == "charge":
        newatom_types = {}
        num_types = data_parameters.atoms["types"]
        ###### 这里纯粹偷懒！！！！！！！！之后注意修改完善！！！！！！
        #########################################################
        density = structure.count(option="type", list=[4], reverse=False) / V

    with open(ce_parameters.dir_distribution_jsonfile, "r") as f:
        eh_distribution = json.load(f)

    from random import shuffle

    def random_dic(dicts):
        dict_key_ls = list(dicts.keys())
        shuffle(dict_key_ls)
        new_dic = {}
        for key in dict_key_ls:
            new_dic[key] = dicts.get(key)
        return new_dic

    structure.particles = random_dic(structure.particles)
    assigned_atomlist = []
    atoms_unaffected = []
    num_electrons = 0
    num_holes = 0
    for atom_id in structure.particles:
        coord = structure.particles[atom_id].coordinate
        r = np.linalg.norm(center[0:2] - coord[0:2])

        hole_density, electron_density = distribute_eh(
            r, eh_distribution, ce_parameters.distribution_mode
        )
        p = (hole_density + electron_density) / density

        if random.random() < p:
            p_e = electron_density / (electron_density + hole_density)
            atom = structure.particles[atom_id]
            if random.random() < p_e:
                ###### 这里纯粹偷懒！！！！！！！！之后注意修改完善！！！！！！
                #########################################################
                if option == "charge" and atom.particle_species == 4:
                    atom.charge -= charge_value
                elif option == "eh":
                    num_atoms += 1
                    e_id = num_atoms
                    e_coord = atom.coordinate
                    e_charge = -1
                    electron = Atom(
                        particle_id=e_id,
                        particle_species=e_type,
                        coordinate=e_coord,
                        charge=e_charge,
                        mass=0,
                    )
                    atomlist.update({electron.particle_id: electron})
                elif option == "newatom" and atom.element_type != "H":
                    new_type = atom.element_type + "-"
                    if new_type not in newatom_types:
                        num_types += 1
                        newatom_types.update({new_type: num_types})
                    atom.element_type = new_type
                    atom.particle_species = newatom_types[new_type]
                else:
                    continue
                num_electrons += 1
            else:
                # if option == "charge" and atom.element_type != 'H':
                if option == "charge":
                    structure.particles[atom_id].charge += charge_value
                elif option == "eh":
                    num_atoms += 1
                    h_id = num_atoms
                    h_coord = atom.coordinate
                    h_charge = 1
                    hole = Atom(
                        particle_id=h_id,
                        particle_species=h_type,
                        coordinate=h_coord,
                        charge=h_charge,
                        mass=-1,
                    )
                    atomlist.update({hole.particle_id: hole})
                elif option == "newatom" and atom.element_type != "H":
                    new_type = atom.element_type + "+"
                    if new_type not in newatom_types:
                        num_types += 1
                        newatom_types.update({new_type: num_types})
                    atom.element_type = new_type
                    atom.particle_species = newatom_types[new_type]
                else:
                    continue
                num_holes += 1

            assigned_atomlist.append(atom)
        else:
            atoms_unaffected.append(atom_id)

    logger.info(
        f"  First allocation finished.\
                \n  {num_holes} holes and {num_electrons} electrons are assigned.\
                \n  Num of unaffected atoms is {len(atoms_unaffected)}."
    )
    if option == "newatom":
        logger.info(f"  New atom types: {newatom_types} ")
    iteration = 0
    while num_holes != num_electrons and ce_parameters.neutralization:
        iteration += 1
        dx = num_holes - num_electrons
        logger.info(
            f"  Starting charge balance iteration {iteration}...\
                    \n  num_holes - num_electrons = {dx}"
        )
        new_atoms_unaffected = []
        for atom_id in atoms_unaffected:
            coord = structure.particles[atom_id].coordinate
            r = np.linalg.norm(center[0:2] - coord[0:2])
            hole_density, electron_density = distribute_eh(
                r, eh_distribution, ce_parameters.distribution_mode
            )

            p_e = electron_density / density
            p_h = hole_density / density

            switch_e = num_electrons < num_holes and random.random() < p_e
            switch_h = num_electrons > num_holes and random.random() < p_h
            atom = structure.particles[atom_id]
            if switch_e:
                num_electrons += 1
                if option == "charge" and atom.element_type != "H":
                    atom.charge -= 1
                elif option == "eh":
                    num_atoms += 1
                    e_id = num_atoms
                    e_coord = atom.coordinate
                    e_charge = -1
                    electron = Atom(
                        particle_id=e_id,
                        particle_species=e_type,
                        coordinate=e_coord,
                        charge=e_charge,
                        mass=0,
                    )
                    atomlist.update({electron.particle_id: electron})
                elif option == "newatom" and atom.element_type != "H":
                    new_type = atom.element_type + "-"
                    if new_type not in newatom_types:
                        num_types += 1
                        newatom_types.update({new_type: num_types})
                    atom.element_type = new_type
                    atom.particle_species = newatom_types[new_type]
                else:
                    continue
                assigned_atomlist.append(atom)

            elif switch_h:
                num_holes += 1
                if option == "charge" and atom.element_type != "H":
                    atom.charge += 1
                elif option == "eh":
                    num_atoms += 1
                    h_id = num_atoms
                    h_coord = atom.coordinate
                    h_charge = 1
                    hole = Atom(
                        particle_id=h_id,
                        particle_species=h_type,
                        coordinate=h_coord,
                        charge=h_charge,
                        mass=-1,
                    )
                    atomlist.update({hole.particle_id: hole})
                elif option == "newatom" and atom.element_type != "H":
                    new_type = atom.element_type + "-"
                    if new_type not in newatom_types:
                        num_types += 1
                        newatom_types.update({new_type: num_types})
                    atom.element_type = new_type
                    atom.particle_species = newatom_types[new_type]
                else:
                    continue
                assigned_atomlist.append(atom)
            else:
                new_atoms_unaffected.append(atom_id)

            if num_holes == num_electrons:
                logger.info(
                    f"  Now we have {num_electrons} electrons and {num_holes} holes assigned."
                )
                break

        atoms_unaffected = new_atoms_unaffected
    if not ce_parameters.neutralization:
        logger.info("  Neutralization process is neglected.")
    if option in ["charge", "newatom"]:
        new_structure = structure
    elif option == "eh":
        new_structure = Structure(atomlist)
    data_parameters.masses, data_parameters.atoms = structure.to_datafile()

    return data_parameters, new_structure, assigned_atomlist, num_electrons, num_holes


def distribute_eh(r, eh_distribution, distribution_mode):
    hole_density = 0
    electron_density = 0
    e_distribution = eh_distribution["e_distribution"]
    h_distribution = eh_distribution["h_distribution"]
    if distribution_mode == "analytic":
        r /= 10  # 单位转化
        n1 = len(e_distribution)
        for i in range(0, n1):
            if r < e_distribution[str(i)]["r1"]:
                c = e_distribution[str(i)]["c"]
                r0 = e_distribution[str(i)]["r0"]
                a = e_distribution[str(i)]["a"]
                electron_density = -c * (r0 / r) ** a
                break

        n1 = len(h_distribution)
        for i in range(0, n1):
            if r < h_distribution[str(i)]["r1"]:
                c = h_distribution[str(i)]["c"]
                r0 = h_distribution[str(i)]["r0"]
                a = h_distribution[str(i)]["a"]
                hole_density = c * (r0 / r) ** a
                break
    elif distribution_mode == "tabulate":
        for r0 in e_distribution:
            if r < float(r0):
                electron_density = e_distribution[r0]
                break
        for r0 in h_distribution:
            if r < float(r0):
                hole_density = h_distribution[r0]
                break
    elif distribution_mode == "uniform":
        electron_density = e_distribution
        hole_density = h_distribution

    return hole_density, electron_density
