###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                                           #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

import json
import numpy as np

from ...file.parser import DataParameters, IrradiationParameters, ThermalspikeParameters
from ...basic.format import Structure


def velocity_assignment(
    ts_parameters: ThermalspikeParameters,
    data_parameters: DataParameters,
    structure: Structure,
    logger,
    i_parameters: IrradiationParameters,
):
    box = data_parameters.box
    L = data_parameters.L
    center = box.T[0] + L * 0.5
    axis = i_parameters.axis
    unit = i_parameters.unit

    logger.info(f"  Activating the velocity assignment process...\n\
  kenetic energy distribution file : {ts_parameters.dir_distribution_jsonfile}."
                )

    center = np.delete(center, axis)

    with open(ts_parameters.dir_distribution_jsonfile, "r") as f:
        ke_distribution = json.load(f)

    # 使用插值平滑分布函数，目前只处理atom类的原子，其它两类用不上
    from scipy import interpolate

    ke = ke_distribution["atom"]
    x = []
    y = []
    for i in ke:
        x.append(i)
        y.append(ke[i])
    tck = interpolate.splrep(x, y)

    for atom_id in structure.atoms:
        atom = structure.atoms[atom_id]
        coord = atom.coordinate
        mass = atom.mass
        v = atom.velocity
        coord = np.delete(coord, axis)
        r = np.linalg.norm(center - coord)
        v = distribute_velocity(r, tck, mass, v, unit)
        atom.velocity = v


def distribute_velocity(r, tck, mass, v, unit):
    from scipy import interpolate

    m = mass
    ke = float(interpolate.splev(r, tck))
    if ke < 0:
        ke = 0

    k1 = np.sign(np.random.random() - 0.5) * np.random.random() / 10
    ke *= 1 + k1

    k = 2 * 1.6022 * 6.02 * 1e-3
    if unit == "metal":
        k *= 1e6
    ke += m * np.linalg.norm(v)**2 / k

    random_vector = np.random.random([3]) - 0.5
    random_vector /= np.linalg.norm(random_vector)

    v = random_vector * np.sqrt(k * ke / m)

    return v
