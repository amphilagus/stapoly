###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################
import numpy as np


def cal_MSD(atom_id, trajectory, direction="default"):
    ## make sure that the displacement between two frames is shorter than the half of the corresponding periodic distance
    traj = trajectory.particles[atom_id]
    if direction == "default":

        def cal_dis(coord1, coord2):
            dis = sum((coord1 - coord2) ** 2)
            return dis

    else:
        if direction == "x":
            i = 0
        elif direction == "y":
            i = 1
        elif direction == "z":
            i = 2

        def cal_dis(coord1, coord2):
            dis = (coord1[i] - coord2[i]) ** 2
            return dis

    traj = unwrap_trajectory(traj, trajectory.frames)

    msd = [[], []]
    switch = True
    for step in traj:
        coord2 = traj[step]["coordinate"]
        if switch:
            coord1 = traj[step]["coordinate"]
            switch = False
        msd[0].append(step)
        msd[1].append(cal_dis(coord1, coord2))

    msd[0] = np.array(msd[0])
    msd[1] = np.array(msd[1])

    return msd


def unwrap_trajectory(traj, frames):
    steps = []

    for step in traj:
        steps.append(step)

    for i in range(len(steps) - 1):
        coord1 = traj[steps[i]]["coordinate"]
        coord2 = traj[steps[i + 1]]["coordinate"]
        box = frames[steps[i + 1]]["box"]
        L = np.array([])
        for j in range(3):
            L = np.append(L, box[j][1] - box[j][0])

        if sum(abs((coord1 - coord2) // (0.5 * L))) != 0:
            flag = (abs(coord1 - coord2) + 0.5 * L) // L * np.sign(coord1 - coord2)
            ds = flag * L
            for j in range(i + 1, len(steps)):
                traj[steps[j]]["coordinate"] += ds

    return traj
