###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

# 在分子动力学后处理过程中，我们通过基础的坐标和相互作用信息计算出需要的参数，
# 同时以各种方式利用获得的数据去进行统计、分析和人为处理。对于简单的需求，
# 例如统计粒子到达特定区域所花的时间可以通过一百行代码即刻实现，但相对复杂的需求，
# 例如跟踪反应体系碳环结构的演化不是一个几小时就能完成的项目。后处理项目的特点是需求多，
# 跨度大，总体复杂度不高，因此没有特别的必要为某一项目专门开发代码，但每次“从零开发”
# 又会出现大量的代码复写现象，严重影响开发效率。根据早期的开发经验，几乎所有的开发问题
# 在于前期基础类开发不完善导致后期代码过度堆砌导致的尾大不掉现象，因此对研究对象的
# 合理定义是后处理代码开发的核心基础。
#
# 所以物理的知识是什么？弦理论带给我们绝妙的物理图像：两个球被一根弦连接。球、粒子、点或
# 其他类似的概念的最核心之处莫过于其指出运动的本质是一个可以用数字代表的时空坐标，
# 脱离数字的描述就会使言之凿凿变成不甚了了；而弦、连接、相互作用、拓扑等概念则是脱离时空而存在的，
# 不论是从海山升明月到相对论协变性均讲述的同一件事：把握时空变化中的不变才能把握变化的时空。
# 综上所述，研究的对象（object）无非属于二类：粒子（particle）和拓扑（topology）。
#
# 在具体应用中，我们输入的信息分为原子（atom）、键（bond）和远程相互作用（pair）三类。
# 原子是粒子，且往往可以取其本意即不可分割，但我们也需要研究大量可分割的粒子：
# 分子（molecule）、团簇（cluster）或者基团（group）。因此一个粒子应该有一个
# 属性次级粒子组成（secondary particle composition），这些成分指向了组成此粒子的次级粒子，
# 次级粒子的成分又会指向次次级粒子，以此循环，直到不可分割（自指）。粒子的标志属性
# 坐标和速度自然在创建一个粒子时就要赋值，这些数值也应该随着底层不可分割粒子数值的更新而更新
# （这一步似乎只能通过手动使用方法实现）。键是标准的拓扑概念，因为其代表着稳定的连接，
# 此外同原子一样，键也被认为是不可分割的对象。键可以组成角（angle）、二面角（dihedral）、
# 翻转角（improper）、链（chain）、环（ring）等多种拓扑结构，换言之拓扑也应该有次级拓扑组成
# （secondary topology composition）这一属性。粒子和拓扑的关系类似图论中的顶点和连接，
# 因此粒子和拓扑也应该有一个共同的属性连接（connection）指向对方。除了不可分割的对象，
# 其他所有的粒子/拓扑的组成都能通过连接指向拓扑/粒子，换句话说，粒子和拓扑的真正内在差别
# 在于他们的连接而非组成。我们在模糊粒子和拓扑定义边界的同时确定了分类的意义：粒子和拓扑的分类
# 在于研究问题的视角上而非对象的本质，就像我们即需要了解分子的结构，也需要了解环的分布。
# 我们把链的两端原子加上，就得到一个链状团簇，把一个基团外延的共价键纳入体系，则得到一个基团键。
# 在所有对象都能相互转化的前提下，我们是否应该直接把粒子和拓扑两类直接合并？我认为不可，
# 首先不同对象都有各自的倾向，比如角自然倾向于拓扑，而粗粒化原子则倾向于粒子；
# 其次二者的方法会出现冲突，比如读取和写入一个拓扑和一个粒子的格式完全不同；
# 其三是相互的转化是方便便捷的，因为不可分割的原子和键是相互联系的；最后则是基于对称性的美学。
# 粒子和拓扑在分子上实现了对立统一：因为分子既没有原子的外部延续，也没有键的外部延续，
# 即分子可以看作粒子与拓扑的完全统一。目前看来远程相互作用没有太多处理的难度，
# 因此我们可将其归为拓扑类，即使后者并不能真正优化前者的处理过程。

import numpy as np
import types
import operator
from copy import copy

from collections import defaultdict


class Object:

    def __init__(
        self,
        id=0,
        species=0,
        type="object",
        time=0,
        coordinate=None,
        unit="real",
        composition=None,
        connection=None,
        basic=False,
    ):
        self.id = id
        self.species = species
        self.type = type
        self.time = time
        self.unit = unit
        if coordinate is None:
            self.coordinate = np.array([0.0, 0.0, 0.0])
        else:
            self.coordinate: np.ndarray = coordinate

        if not basic:
            if connection is None:
                if composition is None:
                    self.composition = {}
                    self.connection = {}
                    self.updateBasicComposition()
                else:
                    self.composition: dict = composition
                    self.updateBasicComposition()
                    self.updateConnection()
            else:
                if composition is None:
                    self.composition = {self.id: self}
                else:
                    self.composition: dict = composition
                self.updateBasicComposition()
                self.connection: dict = connection

            self.updateBasicConnection()
        else:
            self.composition = {self.id: self}
            self.Bcomposition = {self.id: self}
            if connection is None:
                self.connection = {}
                self.Bconnection = {}
            else:
                self.connection = connection
                self.Bconnection = copy(self.connection)

    def sortdic(self, x: dict):
        return dict(sorted(x.items(), key=operator.itemgetter(0)))

    def sort(self):
        self.connection = self.sortdic(self.connection)
        self.Bconnection = self.sortdic(self.Bconnection)
        self.composition = self.sortdic(self.composition)
        self.Bcomposition = self.sortdic(self.Bcomposition)

    def updateBasicComposition(self):
        self.Bcomposition = {}
        for id1 in self.composition:
            obj: Object = self.composition[id1]
            self.Bcomposition.update(obj.getBasicComposition())

    def getBasicComposition(self):
        Bcomposition = {}
        if len(self.Bcomposition) != 0:
            Bcomposition = self.Bcomposition
        else:
            for id1 in self.composition:
                obj: Object = self.composition[id1]
                if obj == self:
                    raise Exception(
                        "A basic object should not update its basic composition by this function!"
                    )
                Bcomposition.update(obj.getBasicComposition())

        return Bcomposition

    def AbelongtoB(self, objA, objB):
        objA: Object = objA
        objB: Object = objB
        basicCompA = objA.Bcomposition
        basicCompB = objB.Bcomposition
        for id1 in basicCompA:
            if id1 not in basicCompB:
                return False
        return True

    def updateConnection(self):
        # 根据组分的外连接得到连接
        self.connection = {}
        for id1 in self.composition:
            ob1: Object = self.composition[id1]
            for id2 in ob1.connection:
                ob2: Object = ob1.connection[id2]
                if len(ob2.connection) == 1:
                    self.connection[id2] = ob2
                else:
                    for id3 in ob2.connection:
                        # 组分连接的连接即组分的CC
                        ob3: Object = ob2.connection[id3]
                        if not self.AbelongtoB(ob3, ob1):
                            # 如果一个CC不属于组分，则这个CC对应的组分的连接是其外连接
                            self.connection[id2] = ob2
                            break

    def updateBasicConnection(self):
        # 基础连接应该包含所有基础组分的所有基础连接
        self.Bconnection = {}
        for id1 in self.Bcomposition:
            ob1: Object = self.Bcomposition[id1]
            if ob1 == self:
                raise Exception(
                    "A basic object should not update its basic connection by this function!"
                )
            for id2 in ob1.Bconnection:
                self.Bconnection[id2] = ob1.Bconnection[id2]

    def getDetailedConnection(self):
        self.Oconnection = {}  # outer connection
        self.Iconnection = {}  # inner connection
        for id1 in self.connection:
            switch = True
            ob1: Object = self.connection[id1]
            for id2 in ob1.connection:
                if id2 not in self.composition:
                    # 说明是外连接
                    self.Oconnection[id1] = self.connection[id1]
                    switch = False
                    break
            if switch:
                # 说明是内连接
                self.Iconnection[id1] = self.connection[id1]

    def another(self, id1):
        for id2 in self.connection:
            if id1 != id2:
                return id2

    def clearCC(self):
        self.composition = {}
        self.connection = {}
        self.Bcomposition = {}
        self.Bconnection = {}

    def intersection(self, ob1):
        ob1: Object = ob1
        compoNew = {}
        for id1 in self.composition:
            if id1 in ob1.composition:
                compoNew[id1] = self.composition[id1]
        return Object(composition=compoNew)

    def union(self, ob1):
        ob1: Object = ob1
        compoNew = copy(self.composition)
        compoNew.update(ob1.composition)
        return Object(composition=compoNew)

    def complement(self, ob1):
        ob1: Object = ob1
        compoNew = {}
        for id1 in ob1.composition:
            if id1 not in self.composition:
                compoNew[id1] = ob1.composition[id1]
        return Object(composition=compoNew)

    def updateCoordinate(self, box: np.ndarray, unwrap=True, wrap=True):
        L = box.T[1] - box.T[0]
        self.coordinate = np.array([0.0, 0.0, 0.0])
        numCompo = len(self.Bcomposition)
        if unwrap:
            self.unwrap(L)
        if numCompo > 1:
            for id1 in self.Bcomposition:
                ob1: Object = self.Bcomposition[id1]
                self.coordinate += ob1.coordinate
            self.coordinate /= len(self.Bcomposition)
        else:
            for id1 in self.Bconnection:
                ob1: Object = self.Bconnection[id1]
                self.coordinate += ob1.coordinate
            self.coordinate /= len(self.Bconnection)
        if wrap:
            self.wrap(box)

    def recenter(self, coord1=None):
        if coord1 is None:
            coord1 = np.array([0.0, 0.0, 0.0])
        self.coordinate = coord1
        cm = np.array([0.0, 0.0, 0.0])
        for id1 in self.composition:
            ob1: Object = self.composition[id1]
            cm += ob1.coordinate
        cm /= len(self.composition)
        for id1 in self.composition:
            ob1: Object = self.composition[id1]
            ob1.coordinate += coord1 - cm

    def wrap(self, box: np.ndarray):
        L = box.T[1] - box.T[0]
        self.coordinate = (self.coordinate - box.T[0]) % L + box.T[0]

    def unwrap(self, L):
        # 此函数是原来的pbc_check函数，但整体已经大大修改
        # 以前把这个方法给了Cluster，现在给所有对象用
        # 此方法只适合连通的对象
        if len(self.Bcomposition) > 1:
            composition = self.Bcomposition
        else:
            composition = self.Bconnection

        id0 = min(composition)

        pFixed = [id0]
        pFixedReal = []  # 不仅是本身，连接的粒子也被固定的粒子

        count = 0
        while len(pFixed) != len(composition):
            count += 1
            if count > 999999:
                print(pFixed, pFixedReal)
                print(id)
                raise Exception("pbc_check failed!")
            for id1 in pFixed:
                if id1 not in pFixedReal:
                    p1: Particle = composition[id1]
                    for tId in p1.Bconnection:
                        t1: Topology = p1.Bconnection[tId]
                        for id2 in t1.Bconnection:
                            if id2 != id1 and id2 in composition and id2 not in pFixed:
                                # 这些就是适合分析的粒子
                                p2: Particle = t1.Bconnection[id2]
                                if np.linalg.norm(
                                        p1.coordinate - p2.coordinate,
                                        ord=np.inf,
                                ) < 0.5 * min(L):
                                    pass
                                else:
                                    for k in range(3):
                                        dl = p2.coordinate[k] - p1.coordinate[k]
                                        if abs(dl) > 0.5 * L[k]:
                                            n = int(abs(dl) / L[k] - 0.5) + 1
                                            p2.coordinate[
                                                k] -= n * L[k] * np.sign(dl)
                                pFixed.append(id2)
                    pFixedReal.append(id1)

    def simpleCopy(self, a):
        for x in dir(self):
            if "_" not in x:
                atri = copy(getattr(self, x))
                if type(atri) is not types.MethodType:
                    a.__setattr__(x, atri)

    def updateCC(self):
        # CC == connection's connection
        self.CC = {}
        for id1 in self.connection:
            ob1: Object = self.connection[id1]
            for id2 in ob1.connection:
                ob2: Object = ob1.connection[id2]
                if ob2 is not self:
                    self.CC[id2] = ob2

    def Compo2All(self):
        # 通过组分更新其他所有重要属性
        self.updateConnection()
        self.updateBasicComposition()
        self.updateBasicConnection()

    def reset(self):
        # 重新用basic结构标定结构
        self.composition = copy(self.Bcomposition)
        self.connection = copy(self.Bconnection)


class Particle(Object):

    def __init__(
        self,
        id=0,
        species=0,
        type="particle",
        time=0,
        coordinate=None,
        unit="real",
        composition=None,
        connection=None,
        velocity=None,
        mass=0.0,
        basic=False,
    ):
        super().__init__(
            id,
            species,
            type,
            time,
            coordinate,
            unit,
            composition,
            connection,
            basic,
        )
        if velocity is None:
            self.velocity = np.array([0.0, 0.0, 0.0])
        else:
            self.velocity: np.ndarray = velocity
        self.mass = mass
        self.label = "P"

    def translate(self, ds):
        for id1 in self.composition:
            p1: Particle = self.composition[id1]
            p1.coordinate += ds

    def rotate(self, center, axis, radian, L):
        from .topology import Bond
        import scipy.linalg as linalg
        if "label" in dir(self) and self.label == "T":
            self.trans()
        rot_matrix = linalg.expm(
            np.cross(np.eye(3), axis / linalg.norm(axis) * radian))
        for id1 in self.composition:
            a1: Particle = self.composition[id1]
            a1.coordinate -= center
            a1.coordinate = np.dot(rot_matrix, a1.coordinate)
            a1.coordinate += center
        if self.type == "molecule":
            for id1 in self.connection:
                b1: Bond = self.connection[id1]
                b1.updateLength(L)

    def read(self, line, data_type, data_format, box=[]):
        line = line.split()

        if data_type == "lammpsdata":
            if data_format == "full":
                self.id = int(line[0])
                self.mol_id = int(line[1])
                self.species = int(line[2])
                self.charge = float(line[3])
                self.coordinate = np.array(list(map(float, line[4:7])))
                self.flag = list(map(int, line[7:10]))
            elif data_format == "atomic":
                self.id = int(line[0])
                self.species = int(line[1])
                self.coordinate = np.array(list(map(float, line[2:5])))
                self.flag = list(map(int, line[5:8]))
            elif data_format == "charge":
                self.id = int(line[0])
                self.species = int(line[1])
                self.charge = float(line[2])
                self.coordinate = np.array(list(map(float, line[3:6])))
                self.flag = list(map(int, line[6:9]))
            else:
                raise Exception(f"Unrecognized data format : {data_format}")

        elif data_type == "lammpsdump":
            self.id = int(line[0])
            self.species = int(line[1])
            self.coordinate = np.array(list(map(float, line[2:5])))
            self.velocity = np.array(list(map(float, line[5:8])))
            self.coordinate_style = data_format
            if data_format == "xsu" or data_format == "xs":
                for i in range(3):
                    self.coordinate[i] = (self.coordinate[i] *
                                          (box[i][1] - box[i][0]) + box[i][0])
                    self.velocity[i] = self.velocity[i] * (box[i][1] -
                                                           box[i][0])

        else:
            raise Exception(f"Unrecognized data type : {data_type}")

        self.composition = {self.id: self}
        self.Bcomposition = {self.id: self}

    def write(self, data_type, data_format):
        if data_type == "lammpsdata":
            basic_line = list(
                map(
                    str,
                    [
                        self.id,
                        self.species,
                        self.coordinate[0],
                        self.coordinate[1],
                        self.coordinate[2],
                        "\n",
                    ],
                ))

            if data_format == "full":
                basic_line.insert(1, str(self.mol_id))
                basic_line.insert(3, str(self.charge))

            elif data_format == "atomic":
                pass

            elif data_format == "charge":
                basic_line.insert(2, str(self.charge))

            else:
                raise Exception(f"Unrecognized data format : {data_format}")

            line = "  ".join(basic_line)
            return line

        else:
            raise Exception(f"Unrecognized data type : {data_type}")

    def updateMass(self, basic=False):
        if basic:
            compo = self.Bcomposition
        else:
            compo = self.composition
        self.mass = 0
        for id1 in compo:
            ob1: Particle = compo[id1]
            self.mass += ob1.mass

    def updateCharge(self, basic=False):
        if basic:
            compo = self.Bcomposition
        else:
            compo = self.composition
        self.charge = 0
        for id1 in compo:
            ob1: Particle = compo[id1]
            self.charge += ob1.charge


class Topology(Object):

    def __init__(
        self,
        id=0,
        species=0,
        type="topology",
        time=0,
        coordinate=None,
        unit="real",
        composition=None,
        connection=None,
        basic=False,
    ):
        super().__init__(
            id,
            species,
            type,
            time,
            coordinate,
            unit,
            composition,
            connection,
            basic,
        )
        self.label = "T"

    def unband(self):
        # 为什么这不是对象的方法？因为如果出现悬挂的键会很怪
        # Bconnection是不允许被unband的
        for id1 in self.connection:
            p1: Particle = self.connection[id1]
            p1.connection.pop(self.id)
        self.connection = {}

    def ChangeConnectionSpecies(self, speciesNew):
        for id1 in self.composition:
            for id2 in self.composition[id1]:
                for id3 in self.composition[id1][id2]:
                    connection: Topology = self.composition[id1][id2][id3]
                    connection.species = speciesNew

    def GetConnection(self):
        connection = defaultdict()
        for id1 in self.composition:
            for id2 in self.composition[id1]:
                for id3 in self.composition[id1][id2]:
                    connection[id3] = self.composition[id1][id2][id3]
        self.connection = connection

    def combi(self, topo1):
        compo: dict = self.compocopy(topo1.composition)
        for id1 in self.composition:
            if id1 not in compo:
                compo[id1] = self.composition[id1]
            else:
                for id2 in self.composition[id1]:
                    if id2 not in compo[id1]:
                        compo[id1][id2] = self.composition[id1][id2]
                    else:
                        for id3 in self.composition[id1][id2]:
                            if id3 not in compo[id1][id2]:
                                compo[id1][id2][id3] = self.composition[id1][
                                    id2]
        return compo

    def read(self, line, data_type, atoms: dict):
        # 此函数用来读取结构文件中的拓扑信息
        # 不可分割粒子的信息需要作为输入
        # 键表的格式应该是{"id1.id2": bond}
        # 读入的内容都默认是底层结构
        from .particle import Atom

        # 读取前先主动清空一下
        self.clearCC()

        line = line.split()
        if data_type == "lammpsdata":
            line = list(map(int, line))
            idList = line[2:]
            self.id = int(line[0])
            self.species = int(line[1])

            if self.type == "bond":
                self.composition[self.id] = self
                for id1 in idList:
                    self.connection[id1] = atoms[id1]
                    # 作为不可分割键的信息更新，同时更新原子的信息
                    atom1: Atom = atoms[id1]
                    atom1.connection[self.id] = self
                    atom1.Bconnection[self.id] = self

            elif self.type in ["angle", "dihedral"]:
                for i in range(len(idList) - 1):
                    id1 = idList[i]
                    id2 = idList[i + 1]
                    # 找到id1和id2共同的键
                    atom1: Atom = atoms[id1]
                    atom2: Atom = atoms[id2]
                    for id3 in atom1.connection:
                        if id3 in atom2.connection:
                            break
                    self.composition[id3] = atom1.connection[id3]
                for id1 in idList:
                    self.connection[id1] = atoms[id1]
            elif self.type == "improper":
                id0 = idList[1]
                idList.remove(id0)
                for id1 in idList:
                    # 找到id0和id1共同的键
                    atom0: Atom = atoms[id0]
                    atom1: Atom = atoms[id1]
                    for id2 in atom0.connection:
                        if id2 in atom1.connection:
                            break
                    self.composition[id2] = atom0.connection[id2]
                for id1 in idList:
                    self.connection[id1] = atoms[id1]
        # 最后添加基础信息
        # self.updateBasicComposition()
        # self.updateBasicConnection()
        self.Bcomposition = copy(self.composition)
        self.Bconnection = copy(self.connection)

    def getP(self, particles):
        self.particles = {}
        for index in particles:
            if index in self.composition:
                self.particles.update({index: particles[index]})

    def filter(self, mode="protrusion", option=1):
        # 理论上，particle和topology都有自己的filter方法

        # 如果还没有外部连接和内部连接这两个属性，先进行分配
        if "Oconnection" not in dir(self):
            self.getDetailedConnection()

        if mode == "protrusion":
            # 筛掉突起
            pending_list = []
            # 不去动外部连接
            for index in self.Iconnection:
                pending_list.append(index)
            switch = True
            while switch:
                switch = False
                for index in pending_list:
                    p1: Particle = self.Iconnection[index]
                    if len(p1.connection) <= option:
                        switch = True
                        # p1属于突起，因此删除p1和对应的拓扑
                        self.connection.pop(index)
                        while len(p1.connection) > 0:
                            id1 = min(p1.connection)
                            b1: Topology = p1.connection[id1]
                            b1.unband()
                            self.composition.pop(id1)
                        pending_list.remove(index)
        self.getDetailedConnection()
        self.updateBasicComposition()
        self.updateBasicConnection()

    def toGraph(self):
        # 图是一个纯粹拓扑概念
        # 度为2的原子变成链Chain，两个节点之间可以有多条链
        # 在使用此函数前，确保拓扑的内外连接是合理的！
        # 转化为图的拓扑的组分的连接不能超过2
        from .topology import Chain
        from .cluster import Graph

        # 将待分析的键存入pending_list
        pendingList = []
        for id1 in self.composition:
            pendingList.append(id1)

        chainID = 0
        compositionGraph = {}
        if len(pendingList) > 0:
            id0 = pendingList[0]
            id1 = id0
            switch_newchain = True
            switch_final = True
        else:
            switch_final = False

        while switch_final:
            if switch_newchain:
                # 准备建立一个新链
                chainID += 1
                composition = {}
                connectionTotal = {}
                connection = {}
                pendingList.remove(id0)
                switch_newchain = False
                father_dic = {}  # 用来记录每条链在推演过程中的“父亲”
            else:
                switch_reachend = True
                t1: Topology = self.composition[id1]
                composition[id1] = t1
                for id2 in t1.connection:
                    p2: Particle = t1.connection[id2]
                    if id2 not in connectionTotal:
                        connectionTotal[id2] = p2
                        # 先判断是不是外部连接，再判断限制连接度是否为2，需均满足
                        if id2 not in self.Oconnection and len(
                                p2.connection) == 2:
                            # 转到下一个键
                            id3 = p2.another(id1)
                            # 更新父表
                            father_dic.update({id3: id1})
                            id1 = id3
                            switch_reachend = False
                            if id1 in pendingList:
                                # 如果条件不成立说明是个简单环
                                pendingList.remove(id1)
                            break
                        else:
                            connection[id2] = p2
                # 到头就返回
                if switch_reachend:
                    # 说明链已构建完整
                    if id1 == id0:
                        switch_newchain = True
                        if len(pendingList) == 0:
                            switch_final = False
                        else:
                            id0 = pendingList[0]
                            id1 = id0

                        # 创建一条链
                        chain = Chain(
                            id=chainID,
                            composition=composition,
                            connection=connection,
                            species=1,
                        )
                        compositionGraph[chainID] = chain
                    # 线性延续到头，开始回档
                    else:
                        id1 = father_dic[id1]

        graph = Graph(composition=compositionGraph)

        return graph


class Cluster(Particle, Topology):
    # cluster是完备的object，其特点是Bconnection和Bcomposition可以互相转换
    def __init__(
        self,
        id=0,
        species=0,
        type="cluster",
        time=0,
        coordinate=None,
        unit="real",
        composition=None,
        connection=None,
        velocity=None,
        mass=0.0,
        label="P",
    ):
        Particle.__init__(
            self,
            id,
            species,
            type,
            time,
            coordinate,
            unit,
            composition,
            connection,
            velocity,
            mass,
        )
        self.label = label

    def split2mol(self):
        # 将一个cluster拆分成若干molecule
        from .cluster import Molecule
        from .topology import Bond
        from .particle import Atom

        molecules = {}
        connection_valent = copy(self.connection)
        compostion_left = copy(self.composition)

        # 去除氢键
        for id1 in self.connection:
            bond1: Bond = connection_valent[id1]
            if bond1.type == "bond" and bond1.Hbond:
                connection_valent.pop(id1)

        if len(self.composition) > 0:
            id0 = list(self.composition.keys())[0]
            switchFinal = True
        else:
            switchFinal = False
            id0 = 1
        id1 = id0
        switch = True
        mol_id = 1
        father_dic = {}  # 用来记录每个原子在推演过程中的“父亲”

        while switchFinal:
            if switch:
                # 新建一个分子
                molecule = Molecule(id=mol_id,
                                    composition={id0: self.composition[id0]})
                molecules.update({mol_id: molecule})
                del compostion_left[id0]
                switch = False
            else:
                switch2 = True
                atom1: Atom = self.composition[id1]
                for bondId in atom1.connection:
                    if bondId in connection_valent:
                        bond1: Bond = atom1.connection[bondId]
                        molecule.connection[bondId] = bond1
                        id2 = bond1.another(id1)
                        if id2 not in molecule.composition:
                            # 分子链的线性延续
                            molecule.composition[id2] = bond1.connection[id2]
                            compostion_left.pop(id2)
                            father_dic.update({id2: id1})
                            id1 = id2
                            switch2 = False
                            break

                if switch2:
                    if id1 == id0:
                        # 说明分子已构建完整
                        molecule.updateBasicComposition()
                        molecule.updateBasicConnection()
                        molecule.prune()
                        mol_id += 1
                        switch = True
                        if len(compostion_left) > 0:
                            id0 = min(compostion_left)
                            id1 = id0
                        else:
                            switchFinal = False
                    # 线性延续到头，开始回档
                    else:
                        id1 = father_dic[id1]

        return molecules

    def trans(self):
        dic1 = self.composition
        dic2 = self.connection
        self.composition = dic2
        self.connection = dic1
        if "Oconnection" in dir(self):
            self.Iconnection = self.connection
            self.Oconnection = {}
        dic1 = self.Bcomposition
        dic2 = self.Bconnection
        self.Bcomposition = dic2
        self.Bconnection = dic1

        if self.label == "P":
            self.label = "T"
        else:
            self.label = "P"

    def filterTopo(self, mode="protrusion", option=1):
        if self.label == "P":
            self.trans()
        return Topology.filter(self, mode, option)

    def updateCompConneConne(self):
        # 更新组分连接的连接列表
        # update composition's connection's connection
        for id1 in self.composition:
            ob1: Object = self.composition[id1]
            for id2 in ob1.connection:
                # 清空每一个组分的每一个连接的连接
                ob2: Object = ob1.connection[id2]
                ob2.connection = {}

        for id1 in self.composition:
            ob1: Object = self.composition[id1]
            for id2 in ob1.connection:
                ob2: Object = ob1.connection[id2]
                ob2.connection[id1] = ob1

    def prune(self):
        # 修剪cluster
        # 在未来会替代updateCompConneConne
        connectionNew = copy(self.connection)
        for id1 in self.connection:
            ob1: Object = self.connection[id1]
            for id2 in ob1.connection:
                if id2 not in self.composition:
                    connectionNew.pop(id1)
                    break
        self.connection = connectionNew
