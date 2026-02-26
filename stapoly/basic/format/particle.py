###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

# 粒子Particle被定义为所有点状研究对象的共同类，因为这些对象包含共通的属性包括坐标、
# 质量、速度等。原子Atom可以看作Particle，分子Molecule、团簇Cluster等也可以看作
# 广义的Particle，从代码的角度上讲它们均为Particle的子类。


import numpy as np
from .object import Particle


class Atom(Particle):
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
        mol_id=0,
        element="",
        charge=0.0,
        lp=0.0,
        sigma=1.0,
        epsilon=0.0,
        basic=True,
    ):
        type0 = "atom"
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
            basic,
        )

        self.mol_id = mol_id
        self.element = element
        self.charge = charge
        self.lp = lp  # 孤电子对
        self.sigma = sigma
        self.epsilon = epsilon

    def getBoLe(self):
        from ..analysis import element_list

        bo = 0
        for id1 in self.Bconnection:
            b1 = self.Bconnection[id1]
            bo += b1.bo
        # 如果总键级大于了合理值，就认为没有孤电子
        if (bo + element_list[self.element][2]) > 8:
            le = 0
        else:
            le = (element_list[self.element][2] - bo) % 2
        self.bo = bo
        self.le = le
