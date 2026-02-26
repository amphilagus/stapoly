###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

from ...basic.format import (
    Topology,
    Atom,
    Bond,
    Angle,
    Dihedral,
    Improper,
    Structure,
    Trajectory,
    Molecule,
)
import numpy as np


class DataParameters:

    def __init__(
        self,
        box=None,
        Mlist=None,
        Plist=None,
        Tlist=None,
        Prlist=None,
        data_format="",
    ):
        if Mlist is None:
            self.Mlist = {}
        else:
            self.Mlist = Mlist  # list of atom's mass
            # Mlist = {atom species: {"mass": atom mass, "element": element type}, ...}
        if Plist is None:
            self.Plist = {}
        else:
            self.Plist = Plist  # list of particles
            # Plist = {particle type: {"species": total species, "num": total numbers}, ...}
        if Tlist is None:
            self.Tlist = {}
        else:
            self.Tlist = Tlist  # list of topologys
            # Tlist = {topology type: {"species": total species, "num": total numbers}, ...}
        if box is None:
            self.box = np.array([10, 10, 10])
        else:
            self.box = np.array(box)
        self.L = np.array([
            box[0][1] - box[0][0], box[1][1] - box[1][0], box[2][1] - box[2][0]
        ])
        if Prlist is None:
            self.Prlist = {}
        else:
            self.Prlist = Prlist
        self.data_format = data_format


def data_file_parser(filename, bondfile=None, noTopo=False):
    import numpy as np
    from ...basic.analysis import mass2element
    from ...basic.format import Cluster
    from collections import defaultdict

    Plist = {
        "atom": {
            "species": 0,
            "num": 0
        },
        "molecule": {
            "species": 0,
            "num": 0
        }
    }
    Tlist = {
        "bond": {
            "species": 0,
            "num": 0
        },
        "angle": {
            "species": 0,
            "num": 0
        },
        "dihedral": {
            "species": 0,
            "num": 0
        },
        "improper": {
            "species": 0,
            "num": 0
        },
    }

    Mlist = {}
    switch_Masses = [False, 0]
    switch_Pairs = [False, 0, False]
    flagPair = False
    PrList = defaultdict(dict)

    box = [[], [], []]

    atoms = {}
    molecules = {}
    bonds = {}
    angles = {}
    dihedrals = {}
    impropers = {}
    connection = Cluster()

    with open(filename, "r") as f:
        ### INITIALIZATION ###
        switch = "Basic"
        data_format = "full"
        data_type = "lammpsdata"
        count = 0

        ### PARSERING ###
        for line in f.readlines():
            text = line.split()
            if len(text) == 0:
                continue
            # Basic part
            if switch == "Basic":
                # basic statistics of model
                if "atoms" in line:
                    Plist["atom"]["num"] = int(text[0])
                elif "bonds" in line:
                    Tlist["bond"]["num"] = int(text[0])
                elif "angles" in line:
                    Tlist["angle"]["num"] = int(text[0])
                elif "dihedrals" in line:
                    Tlist["dihedral"]["num"] = int(text[0])
                elif "impropers" in line:
                    Tlist["improper"]["num"] = int(text[0])
                elif "atom types" in line:
                    Plist["atom"]["species"] = int(text[0])
                elif "bond types" in line:
                    Tlist["bond"]["species"] = int(text[0])
                elif "angle types" in line:
                    Tlist["angle"]["species"] = int(text[0])
                elif "dihedral types" in line:
                    Tlist["dihedral"]["species"] = int(text[0])
                elif "improper types" in line:
                    Tlist["improper"]["species"] = int(text[0])
                # box setting
                elif "xlo" in line:
                    xlo = float(text[0])
                    xhi = float(text[1])
                    box[0] = [xlo, xhi]
                elif "ylo" in line:
                    ylo = float(text[0])
                    yhi = float(text[1])
                    box[1] = [ylo, yhi]
                elif "zlo" in line:
                    zlo = float(text[0])
                    zhi = float(text[1])
                    box[2] = [zlo, zhi]
                    box = np.array(box)
                # mass list
                elif switch_Masses[0]:
                    if len(text) != 0:
                        switch_Masses[1] += 1
                        mass = float(text[1])
                        e_type = mass2element(mass)
                        Mlist.update(
                            {int(text[0]): {
                                 "mass": mass,
                                 "element": e_type
                             }})
                    if switch_Masses[1] == Plist["atom"]["species"]:
                        switch_Masses[0] = False

                elif switch_Pairs[0]:
                    if len(text) != 0:
                        switch_Pairs[1] += 1
                        if switch_Pairs[2]:
                            a1 = int(text[0])
                            a2 = int(text[1])
                            epsilon = float(text[2])
                            sigma = float(text[3])
                            PrList[a1][a2] = [epsilon, sigma]
                            PrList[a2][a1] = [epsilon, sigma]
                            n = ((1 + Plist["atom"]["species"]) *
                                 Plist["atom"]["species"] / 2)
                            if switch_Pairs[1] == n:
                                switch_Pairs[0] = False
                        else:
                            a1 = int(text[0])
                            epsilon = float(text[1])
                            sigma = float(text[2])
                            PrList[a1][a1] = [epsilon, sigma]

                            if switch_Pairs[1] == Plist["atom"]["species"]:
                                switch_Pairs[0] = False
                elif "Pair" in line:
                    switch_Pairs[0] = True
                    flagPair = True
                    pairStyle = text[-1]
                    if "PairIJ" in line:
                        switch_Pairs[2] = True

                elif "Masses" in line:
                    switch_Masses[0] = True

            # Atoms part
            elif switch == "Atoms" and count < Plist["atom"]["num"]:
                count += 1
                atom = Atom()
                atom.read(line, data_type, data_format)
                atom.mass = Mlist[atom.species]["mass"]
                atom.element = Mlist[atom.species]["element"]
                atoms.update({atom.id: atom})
                connection.composition[atom.id] = atom
                if flagPair:
                    atom.epsilon = PrList[atom.species][atom.species][0]
                    atom.sigma = PrList[atom.species][atom.species][1]

            # Bonds part
            elif switch == "Bonds" and count < Tlist["bond"][
                    "num"] and not noTopo:
                count += 1
                bond = Bond()
                bond.read(line, data_type, atoms)
                bonds.update({bond.id: bond})
                connection.connection[bond.id] = bond
                bond.updateCoordinate(box)

            # Angles part
            elif switch == "Angles" and count < Tlist["angle"][
                    "num"] and not noTopo:
                count += 1
                angle = Angle()
                angle.read(line, data_type, atoms)
                angles.update({angle.id: angle})

            # Dihedrals part
            elif switch == "Dihedrals" and count < Tlist["dihedral"][
                    "num"] and not noTopo:
                count += 1
                dihedral = Dihedral()
                dihedral.read(line, data_type, atoms)
                dihedrals.update({dihedral.id: dihedral})

            # Impropers part
            elif switch == "Impropers" and count < Tlist["improper"][
                    "num"] and not noTopo:
                count += 1
                improper = Improper()
                improper.read(line, data_type, atoms)
                impropers.update({improper.id: improper})

            # Velocities part
            elif switch == "Velocities" and count < Plist["atom"]["num"]:
                count += 1
                v = np.array(list(map(float, text[1:4])))
                atom_id = int(text[0])
                atoms[atom_id].velocity = v

            ## 判断开关
            if "Atoms" in line:
                switch = "Atoms"
                count = 0
                if len(text) > 1:
                    data_format = text[-1]
            elif "Bonds" in line:
                switch = "Bonds"
                count = 0
            elif "Angles" in line:
                switch = "Angles"
                count = 0
            elif "Dihedrals" in line:
                switch = "Dihedrals"
                count = 0
            elif "Impropers" in line:
                switch = "Impropers"
                count = 0
            elif "Velocities" in line:
                switch = "Velocities"
                count = 0

    # 获得分子
    if bondfile is not None:
        from . import bonds_file_parser

        connection, molecules, bonds = bonds_file_parser(bondfile, atoms, box)

        # 给原子分子编号
        for id1 in molecules:
            mol: Molecule = molecules[id1]
            for id2 in mol.composition:
                a1: Atom = atoms[id2]
                a1.mol_id = id1
            for id2 in mol.connection:
                b2: Bond = bonds[id2]
                b2.mol_id = id1
    elif Tlist["bond"]["num"] > 0:
        molecules = connection.split2mol()

    Plist["molecule"]["num"] = len(molecules)

    data_parameters = DataParameters(box, Mlist, Plist, Tlist, PrList,
                                     data_format)

    # 给原子添加CC属性
    for id1 in atoms:
        a1: Atom = atoms[id1]
        a1.updateCC()

    object_dic = {
        "atom": atoms,
        "molecule": molecules,
        "bond": bonds,
        "angle": angles,
        "dihedral": dihedrals,
        "improper": impropers,
        "cluster": connection,
    }

    environment = {"box": np.array(box)}

    structure = Structure(object_dic, environment)

    return data_parameters, structure


def dump_file_parser(dumpfile: str, datafile: str = "", dt=1, wrap=True):
    from ...basic.format import Environment
    import re
    import os

    if datafile == "":
        traj0 = Trajectory({})
        trajs = {}
    else:
        data_parameters, structure = data_file_parser(datafile)
        structure: Structure
        # 一个记录环境信息的trajectory
        box = structure.environment["box"]
        traj0 = Trajectory({0: Environment(box=box)})

        # 每个原子各对应一个trajectory
        atoms = structure.atoms
        trajs = {}
        for atom_id in atoms:
            traj = Trajectory({0: atoms[atom_id]})
            trajs.update({atom_id: traj})

    # dumpfile有时候会被分割成几个文件，所以往往需要读取一系列文件
    dumpfile = dumpfile.split("\\")
    dir = "\\".join(dumpfile[:-1])
    filename = dumpfile[-1]
    filenames = []
    # 切换为正则表达式
    if "*" in filename:
        namesRegex = re.compile(r"\*")
        filename = namesRegex.sub(".*", filename)
    file_list = os.listdir(dir)
    for f in file_list:
        if re.match(filename, f):
            filenames.append(f)
    if len(filenames) == 0:
        raise Exception("No files specified in the folder!")
    for filename in filenames:
        with open(dir + "\\" + filename, "r") as f:
            switch = ""
            count = 0
            box = []
            data_format = "x"
            for line in f.readlines():
                if switch == "timestep":
                    time = int(line) * dt
                    switch = ""
                elif switch == "num":
                    num_atoms = int(line)
                    switch = ""
                elif switch == "box":
                    line = list(map(float, line.split()))
                    count += 1
                    box.append(line)
                    if count == 3:
                        count = 0
                        switch = ""
                        box = np.array(box)
                        traj0.add_frame({time: Environment(box=box)})
                elif switch == "atom":
                    count += 1
                    atom = Atom()
                    atom.read(line, "lammpsdump", data_format)
                    if wrap:
                        atom.wrap(box)
                    if atom.id not in trajs:
                        trajs[atom.id] = Trajectory({})
                    traj: Trajectory = trajs[atom.id]
                    traj.add_frame({time: atom})
                    if count == num_atoms:
                        count = 0
                        switch = ""
                elif "ITEM: TIMESTEP" in line:
                    switch = "timestep"
                elif "ITEM: NUMBER OF ATOMS" in line:
                    switch = "num"
                elif "ITEM: BOX BOUNDS" in line:
                    switch = "box"
                    box = []
                elif "ITEM: ATOMS " in line:
                    switch = "atom"
                    data_format = line.split()[4]

    if datafile == "":
        traj0.get_object()
        for id in trajs:
            trajs[id].get_object()

    return traj0, trajs, data_parameters, structure
