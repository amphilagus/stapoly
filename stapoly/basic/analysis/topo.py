###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################


# topology = {'bond': bond_dic, 'angle': angle_dic, 'dihedral': dihedral_dic}
# bond_dic = {bond_type: {bond_id: set(atom1, atom2)}}
# bond_type.atom_set = set(lmptype1, lmptype2)
# angle_dic = {angle_type: {angle_id: [atom1(apex), set(atom2, atom3)]}}
# angle_type.atom_set = [lmptype1, set(lmptype2, lmptype3)]
# dihedral_dic = {dihedral_type: {dihedral_id: set('atom1#atom3', 'atom2#atom4')}} (atom1 and atom2 are apex)
# dihedral_type.atom_set = set('lmptype1#lmptype3','lmptype2#lmptype4')

# improper have no fixed format

# connection = {atom_id:set(atom_id, ...)}
# atomlist = {atom_id:Atom_lammps}


class TopoType:
    def __init__(self, atom_set):
        self.atom_set = atom_set


def connection2molecules(connection, structure):
    # from ..format.molecule import molecule2Molecule  # legacy module missing
    raise NotImplementedError(
        "connection2molecules is temporarily disabled due to missing module basic.format.molecule"
    )

    molecules = {}
    connection_left = connection.copy()
    id0 = list(connection.keys())[0]
    id1 = id0
    switch = True
    mol_id = 1
    father_dic = {}  # 用来记录每个原子在推演过程中的“父亲”
    while len(connection_left) > 0:
        if switch:
            # 新建一个分子
            molecules.update({mol_id: {id0: connection[id0]}})
            del connection_left[id0]
            switch = False
        else:
            switch2 = True
            for atom_id in connection[id1]:
                if atom_id not in molecules[mol_id].keys():
                    # 分子链的线性延续
                    molecules[mol_id].update({atom_id: connection[atom_id]})
                    del connection_left[atom_id]
                    father_dic.update({atom_id: id1})
                    id1 = atom_id
                    switch2 = False
                    break

            if switch2:
                if id1 == id0:
                    # 说明分子已构建完整
                    mol_id += 1
                    switch = True
                    id0 = list(connection_left.keys())[0]
                    id1 = id0
                # 线性延续到头，开始回档

                else:
                    id1 = father_dic[id1]
    # molecules = molecule2Molecule(molecules, structure)

    return molecules


def connection2topology(structure, topology_option):
    atomlist = structure.particles
    connection = structure.connection

    dic2set = False
    for i in connection:
        if type(connection[i]) == dict:
            dic2set = True
        break
    if dic2set:
        for i in connection:
            temp_list = []
            for j in connection[i]:
                temp_list.append(j)
            connection[i] = set(temp_list)

    topology = {}

    bond_dic = {}
    angle_dic = {}
    dihedral_dic = {}

    count_bond = 0
    count_angle = 0
    count_dihedral = 0

    switch_bond = "bond" in topology_option
    switch_angle = "angle" in topology_option
    switch_dihedral = "dihedral" in topology_option

    # set is unhashable, you should creat a tribute to save the set in key of dic
    for atom1 in atomlist:
        for atom2 in connection[atom1]:  # connection[atom1]是一个set
            switch1 = True  # 控制是否需要新建一个类型
            switch2 = True  # 控制否是已经有录入
            if switch_bond:
                bond_type_temp = set(
                    [atomlist[atom1].particle_species, atomlist[atom2].particle_species]
                )
                bond_temp = set([atom1, atom2])

                for j in bond_dic:
                    if bond_type_temp == j.atom_set:
                        for k in bond_dic[j]:
                            if bond_dic[j][k] == bond_temp:
                                switch2 = False
                                break
                        if switch2:
                            count_bond += 1
                            bond_dic[j].update({count_bond: bond_temp})
                        switch1 = False
                        break

                if switch1:
                    count_bond += 1
                    topo_type = TopoType(bond_type_temp)
                    bond_dic.update({topo_type: {count_bond: bond_temp}})

            for atom3 in connection[atom1] - set([atom2]):
                switch1 = True  # 控制是否需要新建一个类型
                switch2 = True  # 控制否是已经有录入
                if switch_angle:
                    angle_type_temp = [
                        atomlist[atom1].particle_species,
                        set(
                            [
                                atomlist[atom2].particle_species,
                                atomlist[atom3].particle_species,
                            ]
                        ),
                    ]
                    angle_temp = [atom1, set([atom2, atom3])]

                    for j in angle_dic:
                        if angle_type_temp == j.atom_set:
                            for k in angle_dic[j]:
                                if angle_dic[j][k] == angle_temp:
                                    switch2 = False
                                    break
                            if switch2:
                                count_angle += 1
                                angle_dic[j].update({count_angle: angle_temp})
                            switch1 = False
                            break

                    if switch1:
                        count_angle += 1
                        topo_type = TopoType(angle_type_temp)
                        angle_dic.update({topo_type: {count_angle: angle_temp}})

                for atom4 in (connection[atom2] | connection[atom3]) - set(
                    [atom1, atom2, atom3]
                ):
                    switch1 = True  # 控制是否需要新建一个类型
                    switch2 = True  # 控制否是已经有录入
                    if switch_dihedral:
                        # 不考虑四圆环情况
                        if atom4 in connection[atom2]:
                            dihedral_type_temp = set(
                                [
                                    f"{atomlist[atom1].particle_species}#\
                                                        {atomlist[atom3].particle_species}",
                                    f"{atomlist[atom2].particle_species}#\
                                                        {atomlist[atom4].particle_species}",
                                ]
                            )
                            dihedral_temp = set(
                                [f"{atom1}#{atom3}", f"{atom2}#{atom4}"]
                            )

                        elif atom4 in connection[atom3]:
                            dihedral_type_temp = set(
                                [
                                    f"{atomlist[atom1].particle_species}#\
                                                        {atomlist[atom2].particle_species}",
                                    f"{atomlist[atom3].particle_species}#\
                                                        {atomlist[atom4].particle_species}",
                                ]
                            )
                            dihedral_temp = set(
                                [f"{atom1}#{atom2}", f"{atom3}#{atom4}"]
                            )

                        for j in dihedral_dic:
                            if dihedral_type_temp == j.atom_set:
                                for k in dihedral_dic[j]:
                                    if dihedral_dic[j][k] == dihedral_temp:
                                        switch2 = False
                                        break
                                if switch2:
                                    count_dihedral += 1
                                    dihedral_dic[j].update(
                                        {count_dihedral: dihedral_temp}
                                    )
                                switch1 = False
                                break

                        if switch1:
                            count_dihedral += 1
                            topo_type = TopoType(dihedral_type_temp)
                            dihedral_dic.update(
                                {topo_type: {count_dihedral: dihedral_temp}}
                            )

    topology_new = {}
    for topo in topology_option:
        topology.update({topo: locals()[f"{topo}_dic"]})
        topology_new.update({topo: {}})

    # TopoType cannot be transformed into json format
    for i in topology:
        for topotype in topology[i]:
            topology_new[i][str(topotype.atom_set)] = topology[i][topotype]
    topology = topology_new

    return topology


# 统计各种拓扑结构的数值
# 暂时只统计键长和键角
def topology_data_get(data_parameters, structure, topology):
    atoms = structure.particles

    pass
