###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

# 大幅度改写Structure类

import numpy as np
from .particle import Atom
from .object import Particle
from .topology import Bond


class Structure:

    def __init__(self, object_dic, environment: dict):
        # object_dic = {"atom": atoms, "molecule": molecules,
        #               "bond": bonds, "ring": rings, ...}

        self.object_dic = object_dic
        self.environment = environment
        # 所有对象的加入都需要一个注册regedit的过程
        self.regedit = []
        for type in object_dic:
            if type == "particle":
                self.particles = object_dic[type]
            elif type == "atom":
                self.atoms = object_dic[type]
            elif type == "molecule":
                self.molecules = object_dic[type]
            elif type == "topology":
                self.topologys = object_dic[type]
            elif type == "bond":
                self.bonds = object_dic[type]
            elif type == "angle":
                self.angles = object_dic[type]
            elif type == "dihedral":
                self.dihedrals = object_dic[type]
            elif type == "improper":
                self.impropers = object_dic[type]
            elif type == "ring":
                self.rings = object_dic[type]
            elif type == "cluster":
                self.cluster = object_dic[type]
            else:
                self.objects = object_dic[type]
                type = "undefined object"
            self.regedit.append(type)

    def translate(self, ds, wrap=True):
        box = self.environment["box"]
        L = box.T[1] - box.T[0]
        if type(ds) is not np.ndarray:
            ds = np.array(ds)
        for atom_id in self.atoms:
            atom: Atom = self.atoms[atom_id]
            coord = atom.coordinate
            coord += ds
            if wrap:
                coord = (coord - box.T[0]) % L + box.T[0]

    def get_a2m(self):
        a2m_dic = {}
        for atom_id in self.atoms:
            mol_id = self.atoms[atom_id].mol_id
            a2m_dic.update({atom_id: mol_id})

        return a2m_dic

    def delete_atoms(self, option, script):
        if option == "type":
            new_p = {}
            for atom_id in self.particles:
                atom = self.particles[atom_id]
                if atom.particle_species not in script:
                    new_p.update({atom_id: atom})
            self.particles = new_p

    def to_DataParameters(self, dataFormat="full"):
        from ...file.parser import DataParameters
        import operator

        def complement(a):
            id0 = 1
            while id0 < max(a):
                if id0 not in a:
                    if type(a) is list:
                        a.append(id0)
                    elif type(a) is dict:
                        a[id0] = {"mass": 1.0}
                id0 += 1

        box = self.environment["box"]
        Mlist = {}
        num_atom = 0
        for id1 in self.atoms:
            num_atom += 1
            atom: Particle = self.atoms[id1]
            if atom.species not in Mlist:
                Mlist[atom.species] = {"mass": atom.mass}
        complement(Mlist)
        Mlist = dict(sorted(Mlist.items(), key=operator.itemgetter(0)))

        Plist = {"atom": {"species": len(Mlist), "num": num_atom}}

        Tlist = {}
        if "bond" in self.regedit:
            num_bond = 0
            btList = []
            for id1 in self.bonds:
                num_bond += 1
                bond: Bond = self.bonds[id1]
                if bond.species not in btList:
                    btList.append(bond.species)
            complement(btList)
            Tlist["bond"] = {"species": len(btList), "num": num_bond}

        data_paramters = DataParameters(box,
                                        Mlist,
                                        Plist,
                                        Tlist,
                                        data_format=dataFormat)

        return data_paramters

    def get_bondorder(self):
        for id in self.particles:
            bo = 0
            for i in self.connection[id]:
                bo += self.connection[id][i]
            self.particles[id].bondorder = bo

    def classification(self, option):
        if option == "molecule":
            mol_dic = {}
            for atom_id in self.particles:
                atom = self.particles[atom_id]
                if atom.mol_id in mol_dic:
                    mol_dic[atom.mol_id].update(
                        {atom.particle_id: atom.coordinate})
                else:
                    mol_dic.update(
                        {atom.mol_id: {
                            atom.particle_id: atom.coordinate
                        }})
            return mol_dic

    def copy(self):
        from copy import deepcopy

        structure = Structure()
        structure.particles = deepcopy(self.particles)
        structure.connection = deepcopy(self.connection)

        return structure

    def get_species(self, masses):
        # from ..analysis import masses2species  # legacy symbol missing
        raise NotImplementedError(
            "get_species is temporarily disabled due to missing masses2species"
        )

    def get_mol_id(self, molecules):
        mol_dic = {}
        for mol_id in molecules:
            for atom_id in molecules[mol_id].structure:
                mol_dic.update({atom_id: mol_id})
        for atom_id in self.particles:
            self.particles[atom_id].mol_id = mol_dic[atom_id]

    def count(self, option="element", list=["all"], reverse=False):
        if "all" in list:
            num = len(self.particles)
        else:
            num = 0
            if option == "element":
                for particle_id in self.particles:
                    if reverse:
                        if self.particles[
                                particle_id].element_type not in list:
                            num += 1
                    else:
                        if self.particles[particle_id].element_type in list:
                            num += 1
            elif option == "type":
                for particle_id in self.particles:
                    if reverse:
                        if self.particles[
                                particle_id].particle_species not in list:
                            num += 1
                    else:
                        if self.particles[
                                particle_id].particle_species in list:
                            num += 1

        return num
