###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################


## This function is designed to analyse the cross-linking points of the polymer system
def cross_linking_analysis(structure_pristine, structure, mass0=100):
    from collections import Counter

    # a dictionary from atom id to molecule id
    a2m_dic = structure_pristine.get_a2m()

    atoms = structure.atoms
    molecules = structure.molecules

    cl_distribution = {}
    for mol_id in molecules:
        id_list = []
        id_dic = {}
        molecule = molecules[mol_id]
        if molecule.mass > mass0:  ## ignore small molecules
            for atom_id in molecule.composition:
                # we should not include atoms like hydrogen et. al
                atom = atoms[atom_id]
                if atom.element_type not in ["H", "F", "Cl"]:
                    id_list.append(atom.mol_id)
                    id_dic.update({atom_id: atom.mol_id})
            y = Counter(id_list)
            if len(y) > 1:
                molecule.cl_analysis(id_dic, structure)
                for cl in molecule.cl_points:
                    elements = molecule.cl_points[cl]["elements"]
                    coord = molecule.cl_points[cl]["coordinate"]
                    if elements in cl_distribution:
                        cl_distribution[elements].append(coord)
                    else:
                        cl_distribution.update({elements: [coord]})

    return cl_distribution
