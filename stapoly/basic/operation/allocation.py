###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################


def atom2subdomain(data_parameters, structure, d):
    box = data_parameters.box
    L = data_parameters.L

    n = []
    subdomain = {}
    for i in range(3):
        n.append(int(L[i] // d[i]))
    for i in range(n[0]):
        for j in range(n[1]):
            for k in range(n[2]):
                subdomain.update({(i, j, k): []})

    for atom_id in structure.particles:
        atom = structure.particles[atom_id]
        coord = atom.coordinate

        id = []
        for i in range(3):
            # 最后的不能被完整划分为一个指定边长的subdomain区域被划归到最后一个可以被完整划分的subdomain区域
            id.append(min(int(((coord[i] - box[i][0]) % L[i]) // d[i]), n[i] - 1))

        atom.subdomain_id = id
        subdomain[(id[0], id[1], id[2])].append(atom_id)

    structure.subdomain = subdomain
