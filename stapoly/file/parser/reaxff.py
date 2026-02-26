###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

from ...basic.format import Molecule, Cluster, Bond, Atom
import numpy as np
from collections import defaultdict


def bonds_file_parser(filename, atoms: dict, box, frame=0):
    # 一般情况下，我们希望获得氢键的信息并将它们标注出来，因此需要提前知道哪些原子类型属于氢原子
    # 因此我们会直接把atoms作为参数导入，此时我们可以额外收获关于原子的孤电子对和电荷信息
    composition = {}
    connection = {}
    for id1 in atoms:
        composition.update({id1: atoms[id1]})

    if frame == 0:  # means choose the last frame
        with open(filename, "r") as f:
            for line in f.readlines():
                if line.find("Timestep") != -1:
                    frame += 1

    with open(filename, "r") as f:
        switch = [False, 0]

        bondID = 0
        bonds = {}
        for line in f.readlines():
            if switch[0] and line.find("#") == -1:
                # 基本信息读取
                text = line.split()
                atom_id = int(text[0])
                atom_type = int(text[1])
                nb = int(text[2])
                atom_list = list(map(int, text[3:3 + nb]))
                bo_list = list(map(float, text[4 + nb:4 + 2 * nb]))
                lp = float(text[-2])
                charge = float(text[-1])

                # 调用atoms中指定atom
                atom: Atom = atoms[atom_id]
                atom.charge = charge
                atom.lp = lp
                aplist = []
                for id1 in atom.connection:
                    b1: Bond = atom.connection[id1]
                    for id2 in b1.connection:
                        if id2 not in aplist:
                            aplist.append(id2)
                # 为atom在cluster中创造对应组分
                for i in range(len(atom_list)):
                    id1 = atom_list[i]
                    bo1 = bo_list[i]
                    if id1 not in aplist:
                        # 创造键
                        bondID += 1
                        atom1: Atom = atoms[id1]
                        bond = Bond(
                            id=bondID,
                            bo=bo1,
                            species=1,
                        )
                        bond.Bconnection = {atom_id: atom, id1: atom1}
                        bond.connection = {atom_id: atom, id1: atom1}
                        bond.Bcomposition = {bondID: bond}
                        bond.composition = {bondID: bond}
                        bonds[bondID] = bond
                        atom.connection[bondID] = bond
                        atom.Bconnection[bondID] = bond
                        atom1.connection[bondID] = bond
                        atom1.Bconnection[bondID] = bond
                        connection[bondID] = bond
                        bond.updateCoordinate(box)

            if line.find("Timestep") != -1:
                switch[1] += 1
                if switch[1] == frame:
                    switch[0] = True
                elif switch[1] == frame + 1:
                    switch[0] = False

        # 识别氢键
        for id1 in atoms:
            atom = atoms[id1]
            if atom.element == "H":
                connec = atom.connection
                if len(connec) == 2:
                    # 氢键的键级应该比共价键低
                    bo_min = 10
                    id_min = 0
                    for id2 in connec:
                        bond1: Bond = connec[id2]
                        bo = bond1.bo
                        if bo < bo_min:
                            bo_min = bo
                            id_min = id2
                    Hbond: Bond = connec[id_min]
                    Hbond.Hbond = True

        # 生成分子组
        cluster = Cluster(composition=composition, connection=connection)
        molecules = cluster.split2mol()

    return cluster, molecules, bonds


def xmolout_parser(filename, fort56=None, fort74=None, option="simple"):
    with open(filename, "r") as f:
        count = 0
        switch = False
        id0 = 0
        atomsDic = defaultdict(dict)
        num0 = 0
        step1 = -1
        for line in f.readlines():
            if switch:
                count += 1
                line = line.split()
                coord = np.array(list(map(float, line[1:4])))
                element = line[0]
                id1 = count
                atomsDic[id0][id1] = Atom(id=id1,
                                          element=element,
                                          coordinate=coord)
                if count == num0:
                    switch = False
            elif "90.00  90.00  90.00" in line:
                step0 = step1
                step1 = int(line.split()[-8])
                if (option == "simple"
                        and step1 > 0) or (option == "detailed"
                                           and step0 == step1) or (option
                                                                   == "any"):
                    switch = True
                    count = 0
                    id0 += 1
            elif len(line.split()) == 1:
                num0 = int(line.split()[0])
    if fort56 is not None:
        with open(fort56, "r") as f:
            id0 = 0
            count = 1
            for line in f.readlines():
                line = line.split()
                id1 = int(line[0])
                if id1 < id0:
                    count += 1
                a1: Atom = atomsDic[count][id1]
                a1.charge = float(line[1])
                id0 = id1
    if fort74 is not None:
        eDic = {}
        with open(fort74, "r") as f:
            id0 = 0
            count = 1
            for line in f.readlines():
                line = line.split()
                switch1 = False
                for i in line:
                    if switch1:
                        eDic[count] = float(i)
                        switch1 = False
                    elif "Emin:" in i:
                        switch1 = True
                count += 1
        return atomsDic, eDic
    return atomsDic
