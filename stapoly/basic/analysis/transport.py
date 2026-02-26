###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

import numpy as np
from ..format import Trajectory


def count_arrival_events(
    trajs, target_box: np.ndarray, species, time_period=[-np.inf, np.inf], single=True
):
    from collections import Counter

    arrival_list = []
    for atom_id in trajs:
        traj: Trajectory = trajs[atom_id]
        if traj.object.species == species:
            time_list = traj.residence_time(target_box, time_period, single)
            if time_list is not None:
                for i in range(len(time_list)):
                    if i % 2 == 0:
                        arrival_list.append(time_list[i])

    num_ions = 0
    arrival_dic = dict(Counter(arrival_list))
    arrival_ions = [0]
    t_list = list(arrival_dic.keys())
    t_list.sort()
    for t in t_list:
        x = arrival_dic[t]
        num_ions += x
        arrival_ions.append(num_ions)
    t_list.insert(0, 0)
    t_list = np.array(t_list)
    arrival_ions = np.array(arrival_ions)

    return t_list, arrival_ions


def analyse_residence_time(
    trajs, target_box: np.ndarray, species, time_period=[-np.inf, np.inf]
):
    from collections import defaultdict

    timetable = []
    for atom_id in trajs:
        traj: Trajectory = trajs[atom_id]
        if traj.object.species == species:
            time = traj.residence_time(target_box, time_period)
            if time is not None:
                timetable.append(time)
    timetable = np.array(timetable)

    times_in = timetable.T[0]
    times_out = timetable.T[1]
    times_residence = times_out - times_in

    aim_index = np.where(times_residence == np.inf)[0]
    times_residence = np.delete(times_residence, aim_index)

    times_inout = defaultdict(int)

    for t in times_in:
        times_inout[t] += 1
    for t in times_out:
        if t != np.inf:
            times_inout[t] -= 1
    times_inout = sorted(times_inout.items(), key=lambda x: x[0])

    particles_residence = {0: 0}
    num_ions = 0
    for event in times_inout:
        num_ions += event[1]
        particles_residence.update({event[0]: num_ions})

    times_in.sort()
    t0 = np.delete(times_in, -1, axis=0)
    t0 = np.insert(t0, 0, 0, axis=0)
    times_loading = times_in - t0

    return times_residence, particles_residence, times_loading
