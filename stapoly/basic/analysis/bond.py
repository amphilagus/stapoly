###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################


def bond_break_distribution(connection_primitive, structure):
    connection = structure.connection

    particles = structure.particles

    atoms_changed = {}
    for atom_id in connection:
        if connection[atom_id] != connection_primitive[atom_id]:
            atoms_changed.update(
                {
                    atom_id: {
                        "atom type": particles[atom_id].particle_species,
                        "coordinate": particles[atom_id].coordinate,
                    }
                }
            )

    return atoms_changed


def bond_distribution(connection_bo, structure, data_parameters):
    # structure should have mol id information
    # connection_bo means special connection format including bond order information
    particles = structure.particles
    bond_dic = {}
    bond_id = 0
    L = data_parameters.L

    for atom_id in particles:
        atom = particles[atom_id]
        mol_id = atom.mol_id
        if mol_id not in bond_dic:
            bond_dic.update({mol_id: {}})
        for atom2_id in connection_bo[atom_id]:
            atom_set = set([atom_id, atom2_id])
            switch = True
            for bond_id in bond_dic[mol_id]:
                if atom_set == bond_dic[mol_id][bond_id]["atom set"]:
                    switch = False
                    break
            if switch:
                atom2 = particles[atom2_id]
                ds = abs(atom.coordinate - atom2.coordinate)
                coordination = 0.5 * (
                    atom.coordinate + atom2.coordinate + ((ds + 0.5 * L) // L) * L
                )
                bond_order = connection_bo[atom_id][atom2_id]
                bond_id += 1
                atom_species = set([atom.particle_species, atom2.particle_species])
                bond_dic[mol_id].update(
                    {
                        bond_id: {
                            "atom set": atom_set,
                            "coordination": coordination,
                            "bond order": bond_order,
                            "atom species": atom_species,
                        }
                    }
                )

    return bond_dic
