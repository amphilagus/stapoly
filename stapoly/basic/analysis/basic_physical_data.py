###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################


element_list = {
    "C": [12.0107, 6, 4],
    "H": [1.00794, 1, 1],
    "N": [14.0067, 7, 5],
    "O": [15.9994, 8, 6],
    "He": [4.002602, 2, 0],
    "K": [39.0983, 19, 1],
    "Mg": [24.3050, 12, 2],
    "Cl": [35.45, 17, 7],
    "El": [0, 99, 0],
    "Eh": [-1, 100, 0],
}


class element:
    def __init__(self, name):
        self.name = name

    def mass(self):
        count = 0
        element_mass = -1
        for type in element_list:
            if self.name.split("_")[0] == type:  # C_1会被识别为C
                element_mass = element_list[type][0]
                count = 1
                break
        if count == 0:
            raise Exception(
                f"There is no element name {self.name}, \
                              please check again\n"
            )

        return element_mass


def mass2element(mass):
    for element in element_list:
        if abs(mass - element_list[element][0]) < 0.1:
            return element


def EqualorNOt(x: list, y: list):
    length = len(y)
    for i in range(length):
        y1 = []
        id_dic = {}
        for j in range(length):
            j1 = (j + i) % length
            id_dic.update({j1: j})
        for j in range(length):
            y1.append(y[id_dic[j]])
        if x == y1:
            return True
    y.reverse()
    for i in range(length):
        y1 = []
        id_dic = {}
        for j in range(length):
            j1 = (j + i) % length
            id_dic.update({j1: j})
        for j in range(length):
            y1.append(y[id_dic[j]])
        if x == y1:
            return True
    return False
