###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

from .object import Object, Particle
import numpy as np


# 从对称性角度重新定义轨迹Trajectory类：结构Structure是同一时刻不同对象，轨迹Trajectory则是同一对象不同时刻


class Trajectory:
    # default coordinate format is x
    # 总是默认frame的排序是依据时间顺序的！
    def __init__(self, frames: dict):
        self.frames = frames
        # 所有基础信息从self.object中调用
        if len(frames) != 0:
            self.object: Object = frames[min(frames)]
            self.type = self.object.type

    def get_object(self):
        self.object: Object = self.frames[min(self.frames)]
        self.type = self.object.type

    def add_frame(self, frame):
        self.frames.update(frame)

    def wrap(self, traj0):
        for t in self.frames:
            particle: Particle = self.frames[t]
            env: Environment = traj0.frames[t]
            box = env.box
            coord = particle.coordinate
            L = box.T[1] - box.T[0]
            coord = (coord - box.T[0]) % L + box.T[0]
            particle.coordinate = coord

    def arrival_time(self, target_box, time_period=[-np.inf, np.inf]):
        # 到达时间只对Particle类有定义
        for time in self.frames:
            if not self.inperiod(time, time_period):
                continue
            particle: Particle = self.frames[time]
            coord = particle.coordinate
            if (target_box.T[0] < coord).all() and (target_box.T[1] > coord).all():
                return time

    def departure_time(self, target_box, time_period=[-np.inf, np.inf]):
        # 离开时间只对Particle类有定义
        for time in self.frames:
            if not self.inperiod(time, time_period):
                continue
            particle: Particle = self.frames[time]
            coord = particle.coordinate
            if (target_box.T[0] > coord).any() or (target_box.T[1] < coord).any():
                return time

    def residence_time(
        self, target_box, time_period=[-np.inf, np.inf], single=True, box_extending=10
    ):
        recording_time = []

        t1 = time_period[0]
        tmax = time_period[1]

        ds = box_extending
        depature_box = target_box + np.array([[-ds, ds], [-ds, ds], [-ds, ds]])
        inregion = False
        while 1:
            if not inregion:
                t2 = self.arrival_time(target_box, [t1, tmax])
                if t2 is None:
                    break
                else:
                    recording_time.append(t2)
                    inregion = True
                    t1 = t2
            else:
                t2 = self.departure_time(depature_box, [t1, tmax])
                if t2 is None:
                    break
                else:
                    recording_time.append(t2)
                    inregion = False
                    t1 = t2
                    if single:
                        break

        if len(recording_time) % 2 == 1:
            recording_time.append(np.inf)

        if len(recording_time) > 1:
            return np.array(recording_time)

    def inperiod(self, time, time_period=[-np.inf, np.inf]):
        if time >= time_period[0] and time <= time_period[1]:
            return True
        return False


class Environment(Object):
    def __init__(self, box: np.ndarray, type="environment", time=0, unit="real"):
        super().__init__(type=type, time=time, unit=unit)
        self.box = box
