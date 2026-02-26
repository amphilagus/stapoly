###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                                           #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################


def Z1plus_config_writter(structure, data_parameters, molecules, filename):
    from copy import deepcopy

    particles = structure.particles
    L = data_parameters.L
    with open(filename, "w") as f:
        temp_mol = deepcopy(molecules)
        preinfo = ""
        ## 直接删除单原子分子的部分
        for mol_id in molecules:
            if len(molecules[mol_id].structure) > 1:
                preinfo += f"{len(molecules[mol_id].structure)} "
            else:
                del temp_mol[mol_id]
        molecules = temp_mol
        f.write(f"{len(molecules)}\n")
        f.write(" ".join(list(map(str, L))) + "\n")
        f.write(preinfo)
        f.write("\n")
        text = ""
        for mol_id in molecules:
            # print(f'mol {mol_id} arrangement started')
            ## 排序
            new_mol = {}
            for atom_id in molecules[mol_id].structure:
                if len(molecules[mol_id].structure[atom_id]) == 1:
                    id1 = atom_id
                    new_mol.update({atom_id: molecules[mol_id].structure[atom_id]})
                    break
            while len(new_mol) < len(molecules[mol_id].structure):
                if len(new_mol[id1]) == 0:
                    print(mol_id, id1)
                    raise ValueError("A very specific bad thing happened.")
                for atom_id in new_mol[id1]:
                    if atom_id not in new_mol:
                        new_mol.update({atom_id: molecules[mol_id].structure[atom_id]})
                        id1 = atom_id
            molecules[mol_id].structure = new_mol
            # print(f'mol {mol_id} output started')
            ## 输出
            switch = True
            atom0_id = 0
            for atom_id in molecules[mol_id].structure:
                if switch:
                    switch = False
                else:
                    # 如果不是按顺序记录就报错
                    if atom_id not in molecules[mol_id].structure[atom0_id]:
                        print(molecules[mol_id].structure)
                        raise ValueError("A very specific bad thing happened.")
                text += " ".join(list(map(str, particles[atom_id].coordinate))) + "\n"
                atom0_id = atom_id
        # print(f'coordinates writting started')
        f.write(text)
