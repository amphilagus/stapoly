###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

from .object import Cluster, Object, Particle
from .particle import Atom
from .topology import Chain


class Molecule(Cluster):
    # 分子是原子相互通过共价键相连的团簇
    def __init__(
        self,
        id=0,
        species=0,
        time=0,
        coordinate=None,
        unit="real",
        composition=None,
        connection=None,
        velocity=None,
        mass=0.0,
        abbreviation="",
        label="P",
    ):
        type0 = "molecule"
        super().__init__(
            id,
            species,
            type0,
            time,
            coordinate,
            unit,
            composition,
            connection,
            velocity,
            mass,
            label,
        )
        # abbreviation是指的是分子的缩写
        self.abbreviation = abbreviation
        for id1 in self.composition:
            a1: Atom = self.composition[id1]
            a1.mol_id = self.id

    def getAbbrev(self):
        abbDic = {"C": 0, "H": 0, "O": 0, "N": 0}
        abb = ""
        for id1 in self.composition:
            a1: Atom = self.composition[id1]
            abbDic[a1.element] += 1
        for i in abbDic:
            j = abbDic[i]
            if j > 0:
                if j == 1:
                    abb += i
                else:
                    abb += i + str(j)
        self.abbreviation = abb

    def splitA(self, atomID):
        from .particle import Atom
        from .topology import Bond

        # 将一个分子以一个原子为中心分裂
        if self.label == "P":
            atoms = self.composition
        else:
            atoms = self.connection
        a1: Atom = atoms[atomID]
        bList = []
        for id1 in a1.connection:
            b1: Bond = a1.connection[id1]
            bList.append(b1)
        for b1 in bList:
            b1.unband()
        mols = self.split2mol()
        return mols

    def splitB(self, bondID):
        from .particle import Atom
        from .topology import Bond

        # 将一个分子以一个键为中心分裂
        if self.label == "T":
            bonds = self.composition
        else:
            bonds = self.connection
        b1: Bond = bonds[bondID]
        b1.unband()
        mols = self.split2mol()
        return mols

    def getAngles(self):
        from .particle import Atom
        from .topology import Bond, Angle
        from itertools import combinations

        if self.label == "T":
            self.trans()
        angles = {}
        idAng = 0
        for id1 in self.composition:
            a1: Atom = self.composition[id1]
            if len(a1.connection) > 1:
                bList = list(a1.connection.keys())
                pairList = list(combinations(bList, 2))
                for i, j in pairList:
                    b1: Bond = a1.connection[i]
                    b2: Bond = a1.connection[j]
                    idAng += 1
                    ang1 = Angle(id=idAng, composition={b1.id: b1, b2.id: b2})
                    angles[idAng] = ang1
                    ang1.calDegree()
        return angles

    def getDihedrals(self):
        from .particle import Atom
        from .topology import Bond, Dihedral
        from itertools import product
        if self.label == "T":
            self.trans()
        dihedrals = {}
        idDhdrl = 0
        for id1 in self.connection:
            b1: Bond = self.connection[id1]
            a1: Atom = b1.connection[min(b1.connection)]
            a2: Atom = b1.connection[max(b1.connection)]
            p1 = list(a1.connection.keys())
            p1.remove(id1)
            p2 = list(a2.connection.keys())
            p2.remove(id1)
            if len(p1) > 0 and len(p2) > 0:
                pairList = list(product(p1, p2))
                for i, j in pairList:
                    bi: Bond = b1.CC[i]
                    bj: Bond = b1.CC[j]
                    i1 = bi.another(a1.id)
                    i2 = bj.another(a2.id)
                    if i1 != i2:
                        idDhdrl += 1
                        dhdrl = Dihedral(id=idDhdrl,
                                         composition={
                                             b1.id: b1,
                                             bi.id: bi,
                                             bj.id: bj
                                         })
                        dihedrals[idDhdrl] = dhdrl
                        dhdrl.calDegree()
                        dhdrl.getDtype()
        return dihedrals


class Graph(Cluster):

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
        type0 = "graph"
        label = "T"
        super().__init__(
            id,
            species,
            type0,
            time,
            coordinate,
            unit,
            composition,
            connection,
            label=label,
        )

    def analyse_ring(self, lmax=10, element=True):
        # lmax限制环的大小
        from collections import defaultdict
        import itertools

        # 先把链的连接和链连接
        self.updateCompConneConne()

        Plist = {}
        pending_list = []
        for id1 in self.composition:
            ob1: Object = self.composition[id1]
            for id2 in ob1.connection:
                Plist[id2] = ob1.connection[id2]
                if id2 not in pending_list:
                    pending_list.append(id2)

        originalchain_pending_list = defaultdict(list)

        if len(pending_list) == 0:
            return {}

        id0 = pending_list[0]
        switch_new = True
        switch_final = True
        ring_id = 0
        rings = {}
        while switch_final:
            if switch_new:
                pending_list.remove(id0)
                iter1 = 0
                p0: Particle = Plist[id0]
                chain0 = Chain(composition={}, connection={id0: p0})
                # chain_tree = {iter:{tail_id: [chain1, chain2, ...]}}
                chain_root = {}
                for id1 in p0.Bconnection:
                    chain_root[id1] = p0.Bconnection[id1]
                chain_tree = {iter1: {id0: [chain0]}}
                chain_list = defaultdict(list)
                chain_list[id0].append(chain0)
                chain_pending_list = []
                ring_list = {}
                switch_loading = True
                switch_new = False
            elif switch_loading:
                # 加载所有需要考察的链
                iter0 = iter1
                iter1 += 1
                chain_tree.update({iter1: defaultdict(list)})
                for id1 in chain_tree[iter0]:
                    # 考察第iter0次链尾为id1的链的接续
                    # 可能不止一条，选最短链
                    p1: Particle = Plist[id1]
                    chain_old_list = chain_tree[iter0][id1]
                    clmin = 99999
                    for c1 in chain_old_list:
                        if c1.length < clmin:
                            clmin = c1.length
                            chain_old = c1
                    for id2 in p1.connection:
                        if id2 not in chain_pending_list:
                            # 每条链只算一次
                            c2: Chain = p1.connection[id2]
                            chain_new: Chain = chain_old.extend(c2)
                            if chain_new is not None and chain_new.length < lmax:
                                # 有链长限制
                                id4 = chain_new.tail
                                chain_tree[iter1][id4].append(chain_new)
                                chain_pending_list.append(c2.id)
                                chain_list[id4].append(chain_new)

                if len(chain_tree[iter1]) == 0:
                    switch_loading = False
                    switch_analysing = True
            elif switch_analysing:
                idTemp = 0
                for id1 in chain_list:
                    if len(chain_list[id1]) > 1:
                        for c1, c2 in list(
                                itertools.combinations(chain_list[id1], 2)):
                            # c3能加入预选名单的条件：1.是环；2.长度小于上限
                            c1: Chain
                            c3: Chain = c1.extend(c2)
                            if c3 is not None and c3.isRing(
                            ) and c3.length < lmax:
                                idTemp += 1
                                ring_list.update({idTemp: c3})

                # 接下来把重复的环删掉(每一个基础链组合只取最小的一个环)
                ringPendinglist = []
                if len(ring_list) > 1:
                    rCombi = list(itertools.combinations(ring_list, 2))
                    for id1, id2 in rCombi:
                        r1: Chain = ring_list[id1]
                        r2: Chain = ring_list[id2]
                        switch1 = False
                        for id3 in chain_root:
                            if id3 in r1.Bcomposition or id3 in r2.Bcomposition:
                                switch1 = True
                        if switch1:
                            t1 = r1.union(r2)
                            t2 = r1.intersection(r2)
                            t3 = t2.complement(t1)
                            chainTest = Chain(composition=t3.composition)
                            if chainTest.isRing() and chainTest.length < max(
                                [r1.length, r2.length]):
                                if r1.length < r2.length:
                                    ringPendinglist.append(id2)
                                else:
                                    ringPendinglist.append(id1)

                # 起始边不能同时属于某一个已存在的环
                for id1 in ring_list:
                    if id1 not in ringPendinglist:
                        rootList = []
                        r1: Chain = ring_list[id1]
                        for id2 in chain_root:
                            if id2 in r1.Bcomposition:
                                rootList.append(id2)
                        rid1 = originalchain_pending_list[rootList[0]]
                        rid2 = originalchain_pending_list[rootList[1]]
                        if len(list(set(rid1) & set(rid2))) != 0:
                            ringPendinglist.append(id1)

                # 清除不合适的环
                for id1 in ringPendinglist:
                    if id1 in ring_list:
                        ring_list.pop(id1)
                for id1 in ring_list:
                    r1: Chain = ring_list[id1]

                # 装填
                for idTemp in ring_list:
                    ring_id += 1
                    r1: Chain = ring_list[idTemp]
                    r1.id = ring_id
                    for id1 in r1.Bcomposition:
                        if ring_id not in originalchain_pending_list[
                                id1] and id1 != 0:
                            originalchain_pending_list[id1].append(ring_id)
                    # 环元素分析
                    if element:
                        r1.REA()
                    rings.update({ring_id: r1})

                # 进入下一个循环
                if len(pending_list) == 0:
                    switch_final = False
                else:
                    id0 = pending_list[0]
                    switch_analysing = False
                    switch_new = True
        return rings
