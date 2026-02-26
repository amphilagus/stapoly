###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################
import numpy as np
from collections import defaultdict
from copy import copy
from ..format import Object, Particle


def density_distribution(
    objects: dict, box: np.ndarray, mode: str, option: defaultdict, check=False
):
    # axis = 0,1,2 which means x,y,z
    # default unit of distance is angstrom
    precision: float = option["precision"]
    axis: int = option["axis"]
    densityType: str = option["type"]
    L = list(box.T[1] - box.T[0])

    # 检查前置条件是否满足
    if check:
        coord0 = np.array([0.0, 0.0, 0.0])
        for id1 in objects:
            ob1: Object = objects[id1]
            if all(ob1.coordinate == coord0):
                # 这个是坐标的默认值
                ob1.updateCoordinate(box)

    def choose_axis():
        # 轴向的选择
        axis2D = {}
        for i in range(3):
            if i != axis:
                axis2D[i] = L[i]
        lengthAxis = L[axis]

        return axis2D, lengthAxis

    def weightedDensity(ob1: Object):
        if densityType == "num":
            # 这里有从埃到纳米的单位换算
            wd = 1000
        elif densityType == "mass":
            # 这里从 原子单位/埃3 到 g/cm3的换算
            ob1: Particle = ob1
            wd = ob1.mass / 0.602

        return wd

    def radial_density_distribution():
        center = np.delete((box.T[0] + box.T[1]) / 2, axis)
        axis2D, lengthAxis = choose_axis()

        rmin = min(axis2D.values()) / 2
        N = int(rmin // precision)
        density = [0.0] * N
        r = []
        for i in range(N):
            r.append(i * precision)
        r = np.array(r)

        for id1 in objects:
            ob1: Object = objects[id1]
            coord: np.ndarray = np.delete(ob1.coordinate, axis)
            dis = np.linalg.norm(coord - center)
            n = int(dis // precision)
            if n < N:
                density[n] += weightedDensity(ob1)

        for i in range(N):
            volume = lengthAxis * np.pi * ((r[i] + precision) ** 2 - (r[i]) ** 2)
            density[i] /= volume

        return r, density

    # 模式选择
    if mode == "radial":
        r, density = radial_density_distribution()

    density = np.array(density)
    return r, density


def axial_density_distribution(
    structure, data_parameters, axis, precision, option=["num"]
):
    # the coordinates of model should be wrapped!
    # axis = 0,1,2 which means x,y,z
    # default unit of distance is angstrom
    from copy import deepcopy
    # from .basic_physical_data import masses2species  # legacy symbol missing
    import numpy as np

    structure = deepcopy(structure)
    particles = structure.particles
    box = data_parameters.box
    L = list(deepcopy(data_parameters.L))

    # 轴向的选择
    a = [0, 1, 2]
    del a[axis]
    length_axis = L[axis]
    del L[axis]

    N = int(length_axis // precision)
    density = [0.0] * N
    r = []
    for i in range(N):
        r.append(i * precision + box[axis][0])
    r = np.array(r)

    if option[0] == "element":
        # legacy helper masses2species is missing in current codebase
        raise NotImplementedError(
            "option='element' is temporarily disabled due to missing masses2species"
        )

    for atom_id in particles:
        atom = particles[atom_id]
        dis = atom.coordinate[axis] - box[axis][0]
        n = int(dis // precision)
        if n < N:
            if option[0] == "num":
                density[n] += 1
            elif option[0] == "mass":
                density[n] += atom.mass
            elif option[0] == "element":
                if species[atom.particle_species] in option[1]:
                    density[n] += 1

    for i in range(N):
        if option[0] == "num" or option[0] == "element":
            # transform unit from angstrom to nanometer
            volume = precision * L[0] * L[1] / 1000
            density[i] /= volume
        elif option[0] == "mass":
            # g/cm3
            volume = precision * L[0] * L[1]
            density[i] /= volume * 0.602
    return r, density


def planar_density_distribution(
    structure, data_parameters, axis, precision, option=["num"]
):
    # the coordinates of model should be wrapped!
    # axis = 0,1,2 which means x,y,z
    # default unit of distance is angstrom
    from copy import deepcopy
    # from .basic_physical_data import masses2species  # legacy symbol missing
    import numpy as np

    structure = deepcopy(structure)
    particles = structure.particles
    box = data_parameters.box
    L = list(deepcopy(data_parameters.L))

    center = []
    for i in range(3):
        center.append((box[i][0] + box[i][1]) / 2)

    # 轴向的选择
    a = [0, 1, 2]
    del a[axis]
    length_axis = L[axis]
    del L[axis]

    N1 = int(L[0] // precision)
    N2 = int(L[1] // precision)
    density = [0.0] * np.zeros((N1, N2), dtype=float)

    if option[0] in ["element", "electron"]:
        # legacy helper masses2species is missing in current codebase
        raise NotImplementedError(
            "option='element'/'electron' is temporarily disabled due to missing masses2species"
        )

    for atom_id in particles:
        atom = particles[atom_id]
        r = []
        for i in a:
            r.append((atom.coordinate[i] - box[i][0]))
        n = [int(r[0] // precision), int(r[1] // precision)]
        if n[0] == N1:
            n[0] = N1 - 1
        if n[1] == N2:
            n[1] = N2 - 1
        if option[0] == "num":
            density[n[1]][n[0]] += 1
        elif option[0] == "mass":
            density[n[1]][n[0]] += atom.mass
        elif option[0] == "element":
            if species[atom.particle_species] in option[1]:
                density[n[1]][n[0]] += 1
        elif option[0] == "electron":
            density[n[1]][n[0]] += element_list[species[atom.particle_species]][1]

    for i in range(N1):
        for j in range(N2):
            volume = (
                length_axis
                * (precision - np.heaviside(i + 1 - N1, 1) * (N1 * precision - L[0]))
                * (precision - np.heaviside(j + 1 - N2, 1) * (N2 * precision - L[1]))
            )
            if option[0] in ["num", "element", "electron"]:
                # transform unit from angstrom to nanometer
                volume /= 1000
            elif option[0] == "mass":
                # g/cm3
                volume *= 0.602
            density[j][i] /= volume

    return density
