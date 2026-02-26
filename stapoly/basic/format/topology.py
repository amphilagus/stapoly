###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

from .object import Topology, Particle
from .particle import Atom
from copy import copy
from collections import Counter, defaultdict
import numpy as np
from numpy import pi, sin, cos, exp, arccos


class MultiRing(Topology):

    def __init__(
        self,
        id=0,
        species=0,
        time=0,
        coordinate=None,
        unit="real",
        rings=None,
    ):
        type0 = "multiring"
        composition = {}
        connection = {}
        for id1 in rings:
            r1: Chain = rings[id1]
            for id2 in r1.composition:
                composition[id2] = r1.composition[id2]
            for id2 in r1.connection:
                connection[id2] = r1.connection[id2]

        super().__init__(
            id,
            species,
            type0,
            time,
            coordinate,
            unit,
            composition,
            connection,
        )
        self.rings = rings
        self.updateRingsEdge()
        self.updateDiameter()

    def updateRingsBond(self):
        ringsBond = defaultdict(dict)
        for id1 in self.rings:
            r1: Chain = self.rings[id1]
            for id2 in r1.composition:
                ringsBond[id2][id1] = r1
        self.ringsBond = ringsBond

    def updateRingsEdge(self):
        self.updateRingsBond()
        bondsEdge = {}
        ringsEdge = {}
        for id1 in self.ringsBond:
            if len(self.ringsBond[id1]) == 1:
                b1: Bond = self.composition[id1]
                c1 = Chain(id=id1, composition={id1: b1})
                bondsEdge[id1] = c1
        cid = 0
        while len(bondsEdge) > 0:
            id0 = min(bondsEdge)
            cid += 1
            switch = True
            c0: Chain = bondsEdge[id0]
            bondsEdge.pop(id0)
            while switch:
                switch = False
                for id1 in bondsEdge:
                    c1: Chain = bondsEdge[id1]
                    c2 = c0.extend(c1)
                    if c2 is not None:
                        c0 = c2
                        switch = True
                        bondsEdge.pop(id1)
                        break
            # 对于复杂情况不一定能成环
            # if not c0.isRing():
            #     raise Exception("Something Wrong!!")
            ringsEdge[cid] = c0
        self.ringsEdge = ringsEdge
        circumference = 0
        if len(ringsEdge) != 0:
            for id1 in ringsEdge:
                r1: Chain = ringsEdge[id1]
                if circumference < r1.length:
                    circumference = r1.length
                    r2 = r1
            circumference = 0
            for id1 in r2.composition:
                b1: Bond = r2.composition[id1]
                circumference += b1.length
        self.circumference = circumference

    def absorb(self, r1, update=True):
        r1: Chain = r1
        switch = False
        for id1 in r1.composition:
            if id1 in self.composition:
                switch = True
                break
        if switch:
            for id1 in r1.composition:
                self.composition[id1] = r1.composition[id1]
            for id1 in r1.connection:
                self.connection[id1] = r1.connection[id1]
            self.rings[r1.id] = r1
            if update:
                self.updateBasicComposition()
                self.updateBasicConnection()
                self.updateRingsEdge()
                self.updateDiameter()
            return True
        else:
            return False

    def updateDiameter(self):
        lmax = 0
        if len(self.ringsEdge) > 0:
            for id1 in self.ringsEdge:
                r1: Chain = self.ringsEdge[id1]
                if lmax < r1.length:
                    lmax = r1.length
                    r2 = r1
            bList = copy(r2.simpleCompo)
            if r2.isRing():
                bList.pop(0)
            l0 = len(bList)
            sList = []
            for i in range(l0):
                id1 = bList[i]
                j = (i + 1 + round(l0 / 2)) % l0 - 1
                id2 = bList[j]
                a1: Atom = r2.Bconnection[id1]
                a2: Atom = r2.Bconnection[id2]
                sList.append(np.linalg.norm(a1.coordinate - a2.coordinate))
            self.diameter = [max(sList), min(sList)]
        else:
            self.diameter = [0, 0]


class Chain(Topology):

    def __init__(
        self,
        id=0,
        species=0,
        time=0,
        coordinate=None,
        unit="real",
        composition=None,
        connection=None,
        head=None,
    ):
        type0 = "chain"
        super().__init__(
            id,
            species,
            type0,
            time,
            coordinate,
            unit,
            composition,
            connection,
        )

        # simpleCompo = [head, ..., tail]
        self.length = len(self.composition)
        self.updateSimpleCompo(head)

    def updateSimpleCompo(self, head=None):
        self.simpleCompo = []
        # 寻找头尾原子
        pList = []
        for id1 in self.composition:
            b1: Topology = self.composition[id1]
            for id2 in b1.connection:
                pList.append(id2)
        pCounter = Counter(pList)
        HandT = []
        for id1 in pCounter:
            if pCounter[id1] == 1:
                HandT.append(id1)
        if len(HandT) == 0:
            if len(self.connection) != 0:
                self.head = min(self.connection)
            else:
                self.head = min(pCounter)
            self.tail = self.head
        elif len(HandT) == 1:
            self.head = HandT[0]
            self.tail = self.head
        else:
            self.head = HandT[0]
            self.tail = HandT[1]

        # 头原子是可以手动确定的
        if head is not None:
            if self.head != head:
                self.tail = self.head
                self.head = head

        # 待处理的键表
        pendingList: list = list(self.composition.keys())
        id0 = self.head
        self.simpleCompo.append(id0)
        for id1 in pendingList:
            b1: Topology = self.composition[id1]
            if id0 in b1.connection:
                pendingList.remove(id1)
                break
        if len(pendingList) > 0:
            switch = True
        else:
            switch = False
        while switch:
            b1: Topology = self.composition[id1]
            id2 = b1.another(id0)
            self.simpleCompo.append(id2)
            for id3 in pendingList:
                b3: Topology = self.composition[id3]
                if id2 in b3.connection:
                    break

            if len(pendingList) == 0:
                switch = False
            else:
                id0 = id2
                id1 = id3
                pendingList.remove(id1)

    def extend(self, chain1, bothside=False):
        chain1: Chain = chain1
        comp1: dict = copy(self.composition)
        comp2: dict = copy(chain1.composition)
        comp1.update(comp2)

        # 如果两条链不能相连，或有交叠就返回None
        conne1: dict = copy(self.Bconnection)
        for id1 in self.connection:
            if id1 in conne1:
                conne1.pop(id1)
        conne2: dict = copy(chain1.Bconnection)
        for id1 in chain1.connection:
            if id1 in conne2:
                conne2.pop(id1)
        for id1 in conne1:
            if id1 in conne2:
                return None
        if bothside:
            if (self.tail not in chain1.connection
                    and self.head not in chain1.connection):
                return None
        elif self.tail not in chain1.connection:
            return None

        conne1 = {}
        if self.tail == chain1.head:
            conne1 = {
                self.head: self.connection[self.head],
                chain1.tail: chain1.connection[chain1.tail],
            }
        elif self.tail == chain1.tail:
            conne1 = {
                self.head: self.connection[self.head],
                chain1.head: chain1.connection[chain1.head],
            }

        chainNew = Chain(composition=comp1, connection=conne1, head=self.head)

        return chainNew

    def isRing(self):
        # 真正的环链内连接度一定是2
        idCounter = defaultdict(int)
        for id1 in self.composition:
            t1: Topology = self.composition[id1]
            id2 = min(t1.connection)
            id3 = max(t1.connection)
            idCounter[id2] += 1
            idCounter[id3] += 1
        for id1 in idCounter:
            if idCounter[id1] != 2:
                return False
        return True

    def belongto(self, chain1, sequential=True):
        comp: list = copy(chain1.simpleCompo)
        if sequential:
            if comp[0] == comp[-1]:
                comp.pop(-1)
            str1 = ".".join(list(map(str, self.simpleCompo)))
            str2 = ".".join(list(map(str, comp))) + "." + ".".join(
                list(map(str, comp)))
            comp.reverse()
            str3 = ".".join(list(map(str, comp))) + "." + ".".join(
                list(map(str, comp)))

            if str1 in str2 or str1 in str3:
                return True
            return False
        else:
            for id1 in self.simpleCompo:
                if id1 not in comp:
                    return False
            return True

    def REA(self):
        # ring element analysis
        Clist = []
        for id1 in self.Bconnection:
            a1: Atom = self.Bconnection[id1]
            Clist.append(a1.element == "C")

        if all(Clist):
            self.element = "carbon ring"
        else:
            self.element = "heterocyclic ring"

    def equal(self, chain1):
        if self.head == self.tail:
            c1 = copy(self.simpleCompo[1:])
            c2: list = copy(chain1.simpleCompo[1:])
            s1 = "".join(list(map(str, c1)))
            s2 = "".join(list(map(str, c2))) * 2
            c2.reverse()
            s3 = "".join(list(map(str, c2))) * 2
            if s1 in s2 or s1 in s3:
                return True

        elif self.head == chain1.head and self.simpleCompo == chain1.simpleCompo:
            return True
        elif self.head == chain1.tail:
            c1: list = copy(chain1.simpleCompo)
            c1.reverse()
            if self.simpleCompo == c1:
                return True

        return False


class Bond(Topology):

    def __init__(
        self,
        id=0,
        species=0,
        time=0,
        coordinate=None,
        unit="real",
        composition=None,
        connection=None,
        bo=0.0,
        Hbond=False,
        mol_id=0,
        basic=True,
    ):
        type0 = "bond"
        super().__init__(
            id,
            species,
            type0,
            time,
            coordinate,
            unit,
            composition,
            connection,
            basic,
        )
        self.bo = bo
        self.Hbond = Hbond
        self.mol_id = mol_id

    def read(self, line, data_type, atoms):
        super().read(line, data_type, atoms)

    def updateLength(self, L):
        a1: Atom = self.connection[min(self.connection)]
        a2: Atom = self.connection[max(self.connection)]
        coord1 = a1.coordinate
        coord2 = a2.coordinate
        ds = np.sign(coord2 - coord1) * (
            (abs(coord2 - coord1) + 0.5 * L) % L - 0.5 * L)
        self.length = np.linalg.norm(ds)
        self.vector = ds


class Pair(Topology):

    def __init__(
        self,
        id=0,
        species=0,
        time=0,
        coordinate=None,
        unit="real",
        composition=None,
        connection=None,
        PrList=None,
        style="lj/cut/coul/cut",
    ):
        type0 = "pair"
        super().__init__(
            id,
            species,
            type0,
            time,
            coordinate,
            unit,
            composition,
            connection,
        )
        a1: Atom = list(self.connection.values())[0]
        a2: Atom = list(self.connection.values())[1]
        if PrList is not None and a2.species in PrList[a1.species]:
            self.epsilon = PrList[a1.species][a2.species][0]
            self.sigma = PrList[a1.species][a2.species][1]
        else:
            self.epsilon = (a1.epsilon * a2.epsilon)**0.5
            self.sigma = (a1.sigma * a2.sigma)**0.5
        self.style = style
        self.calculateEnergy()

    def calculateEnergy(self):
        self.energy = 0.0
        a1: Atom = list(self.connection.values())[0]
        a2: Atom = list(self.connection.values())[1]
        r = np.linalg.norm(a1.coordinate - a2.coordinate)
        # e = 1.602176634e-19 # C
        # epsilon0 = 8.854187817e-12 # F/m
        # NA = 6.02e23
        # C = e**2/(4*np.pi*epsilon0)*1e10/1e3*NA/4.184 # real单位制换算
        if "lj/cut" in self.style:
            self.energy += (4 * self.epsilon * ((self.sigma / r)**12 -
                                                (self.sigma / r)**6))
        if "coul" in self.style:
            C = 331.9456706144637
            self.energy += C * a1.charge * a2.charge / r


class Angle(Topology):

    def __init__(
        self,
        id=0,
        species=0,
        time=0,
        coordinate=None,
        unit="real",
        composition=None,
        connection=None,
        apex=None,
    ):
        type0 = "angle"
        super().__init__(
            id,
            species,
            type0,
            time,
            coordinate,
            unit,
            composition,
            connection,
        )
        if apex is not None:
            self.apex = apex
        else:
            self.getApex()

    def read(self, line, data_type, atoms):
        super().read(line, data_type, atoms)

    def getApex(self):
        countDic = defaultdict(int)
        aDic = {}
        self.end = {}
        for id1 in self.composition:
            b1: Bond = self.composition[id1]
            for id2 in b1.connection:
                countDic[id2] += 1
                aDic[id2] = b1.connection[id2]
        for id1 in countDic:
            if countDic[id1] == 2:
                self.apex = aDic[id1]
            else:
                self.end[id1] = aDic[id1]

    def calDegree(self):
        id1, id2 = list(self.end.keys())
        aApex: Atom = self.apex
        a1: Atom = self.end[id1]
        a2: Atom = self.end[id2]
        v1: np.ndarray = a1.coordinate - aApex.coordinate
        v2: np.ndarray = a2.coordinate - aApex.coordinate
        costheta = v1.dot(v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
        self.degree = np.arccos(costheta)


class Dihedral(Topology):

    def __init__(
        self,
        id=0,
        species=0,
        time=0,
        coordinate=None,
        unit="real",
        composition=None,
        connection=None,
    ):
        type0 = "dihedral"
        super().__init__(
            id,
            species,
            type0,
            time,
            coordinate,
            unit,
            composition,
            connection,
        )
        self.getCenter()

    def getCenter(self):
        self.branch = {}
        for id1 in self.composition:
            b1: Bond = self.composition[id1]
            count = 0
            for id2 in b1.CC:
                if id2 in self.composition:
                    count += 1
            if count == 2:
                self.center = b1
            else:
                self.branch[id1] = b1

    def calDegree(self):
        b0: Bond = self.center
        b1: Bond = self.branch[min(self.branch)]
        b2: Bond = self.branch[max(self.branch)]
        v1 = np.cross(b0.vector, b1.vector)
        v2 = np.cross(b0.vector, b2.vector)
        self.degree = np.arccos(
            np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))
        # 检查方向
        z = np.dot(np.cross(v1, v2), b0.vector)
        if z < 0:
            self.degree *= -1

    def read(self, line, data_type, atoms):
        super().read(line, data_type, atoms)

    def calConjEnergy(self, p1, p2, tors13=False):
        b0 = self.center
        b1: Bond = self.branch[min(self.branch)]
        b2: Bond = self.branch[max(self.branch)]
        bojk = b0.bo
        boij = b1.bo
        bokl = b2.bo
        thetaijk = arccos(
            np.dot(b0.vector, b1.vector) / (b0.length * b1.length))
        thetajkl = arccos(
            np.dot(b0.vector, b2.vector) / (b0.length * b2.length))
        if tors13:
            f12 = (sin(boij * pi / 3) * sin(bojk * pi / 3) *
                   sin(bokl * pi / 3))**4
        else:
            f12 = exp(-p2 * (boij - 1.5)**2) * exp(
                -p2 * (bojk - 1.5)**2) * exp(-p2 * (bokl - 1.5)**2)
        self.conjE = f12 * p1 * (
            1 + (cos(self.degree)**2 - 1) * sin(thetaijk) * sin(thetajkl))

        return self.conjE

    def getDtype(self):
        b0 = self.center
        b1: Bond = self.branch[min(self.branch)]
        b2: Bond = self.branch[max(self.branch)]
        a2: Atom = b0.connection[min(b0.connection)]
        a3: Atom = b0.connection[max(b0.connection)]
        if a2.id in b1.connection:
            a1: Atom = b1.connection[b1.another(a2.id)]
            a4: Atom = b2.connection[b2.another(a3.id)]
        else:
            a1: Atom = b2.connection[b2.another(a2.id)]
            a4: Atom = b1.connection[b1.another(a3.id)]
        self.dtype = [
            f"{a1.element}{a2.element}{a3.element}{a4.element}",
            f"{a4.element}{a3.element}{a2.element}{a1.element}"
        ]


class Improper(Topology):

    def __init__(
        self,
        id=0,
        species=0,
        time=0,
        coordinate=None,
        unit="real",
        composition=None,
        connection=None,
    ):
        type0 = "improper"
        super().__init__(
            id,
            species,
            type0,
            time,
            coordinate,
            unit,
            composition,
            connection,
        )

    def read(self, line, data_type, atoms):
        super().read(line, data_type, atoms)
