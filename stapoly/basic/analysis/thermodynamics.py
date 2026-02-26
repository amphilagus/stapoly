###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################


import json
import logging
import time

import numpy as np

logger = logging.getLogger("stapoly")


def pbc_check(atoms, L, connection):
    import numpy as np

    # this function can be also used to construct a long molecule in different perodic regions
    # atoms = {id: coordinate, ...}
    atoms_list = list(atoms)

    atoms_fixed = {}
    atoms_fixed[atoms_list[0]] = atoms[atoms_list[0]]
    atoms_unfixed = atoms
    atoms_unfixed.pop(atoms_list[0])

    count = 0
    while atoms_unfixed != {}:
        count += 1
        if count > 500000:
            raise Exception("pbc_check failed!")

        atoms_unfixed_new = {}

        for atom_unfixed in atoms_unfixed:
            switch = True

            for atom_fixed in atoms_fixed:
                if atom_unfixed in connection[atom_fixed]:
                    if np.linalg.norm(
                        atoms_unfixed[atom_unfixed] - atoms_fixed[atom_fixed],
                        ord=np.inf,
                    ) < 0.5 * min(L):
                        pass
                    else:
                        for k in range(3):
                            dl = (
                                atoms_unfixed[atom_unfixed][k]
                                - atoms_fixed[atom_fixed][k]
                            )
                            if abs(dl) > 0.5 * L[k]:
                                n = int(abs(dl) / L[k] - 0.5) + 1
                                atoms_unfixed[atom_unfixed][k] -= n * L[k] * np.sign(dl)

                    atoms_fixed[atom_unfixed] = atoms_unfixed[atom_unfixed]
                    switch = False
                    break

            if switch:
                atoms_unfixed_new[atom_unfixed] = atoms_unfixed[atom_unfixed]

        atoms_unfixed = atoms_unfixed_new

    if (len(atoms_fixed) - (len(atoms) + 1)) != 0:
        raise Exception(
            f"atoms in pbc check are not connected!\n\natomlist before pbc check:\n{atoms}\n\natomlist after pbc check:\n{atoms_fixed}"
        )

    return atoms_fixed


def rotation2z(v1):
    costheta = np.dot(v1, np.array([0, 0, 1])) / np.linalg.norm(v1)
    sintheta = np.sqrt(1 - costheta**2)

    v1_proj = np.array([v1[0], v1[1], 0])
    cosphi = np.dot(v1_proj, np.array([1, 0, 0])) / np.linalg.norm(v1_proj)
    if v1[1] > 0:
        sinphi = np.sqrt(1 - cosphi**2)
    else:
        sinphi = -np.sqrt(1 - cosphi**2)

    R_phi = np.mat([[cosphi, -sinphi, 0], [sinphi, cosphi, 0], [0, 0, 1]])
    R_theta = np.mat([[costheta, 0, sintheta], [0, 1, 0], [-sintheta, 0, costheta]])

    R_rot = R_phi * R_theta

    v_test = v1 * R_rot / np.linalg.norm(v1)
    error = np.linalg.norm(v_test - np.array([[0, 0, 1]])) * np.linalg.norm(
        v_test + np.array([[0, 0, 1]])
    )
    if error > 1e-4:
        raise Exception(f"rotation matrix failed!\nv_test = {v_test}\nerror = {error}")

    return R_rot


def extract_id(atomlist, flag):
    ids = []
    if flag == "bond":
        ids = list(atomlist)

    elif flag == "angle":
        id1 = list(atomlist[1])[0]
        id2 = atomlist[0]
        id3 = list(atomlist[1])[1]
        for i in range(3):
            ids.append(locals()[f"id{i+1}"])

    elif flag == "dihedral":
        atomlist = list(atomlist)
        for i in range(2):
            atomlist[i] = list(map(int, atomlist[i].split("#")))
        id2 = atomlist[0][0]
        id1 = atomlist[0][1]
        id3 = atomlist[1][0]
        id4 = atomlist[1][1]
        for i in range(4):
            ids.append(locals()[f"id{i+1}"])

    elif flag == "improper":
        ids = atomlist

    return ids


def cal_bond(atomlist, coordinates, L, connection):
    import numpy as np

    id1, id2 = extract_id(atomlist, "bond")

    atom1 = np.array(coordinates[id1])
    atom2 = np.array(coordinates[id2])

    atoms = {id1: atom1, id2: atom2}
    atoms = pbc_check(atoms, L, connection)

    atom1 = atoms[id1]
    atom2 = atoms[id2]

    bond_length = round(np.linalg.norm(atom1 - atom2), 2)
    if bond_length > 0.5 * min(L):
        raise Exception(
            f"fatal error in bond length = {bond_length} between atom {id1} and atom {id2}"
        )

    return bond_length


def cal_angle(atomlist, coordinates, L, connection):  # atom2 is apex
    import math

    import numpy as np

    id1, id2, id3 = extract_id(atomlist, "angle")

    atom1 = np.array(coordinates[id1])
    atom2 = np.array(coordinates[id2])
    atom3 = np.array(coordinates[id3])

    atoms = {id1: atom1, id2: atom2, id3: atom3}
    atoms = pbc_check(atoms, L, connection)

    atom1 = atoms[id1]
    atom2 = atoms[id2]
    atom3 = atoms[id3]

    v1 = atom2 - atom1
    v2 = atom2 - atom3

    cos_value = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    angle_value = round(180 * math.acos(cos_value) / np.pi, 1)

    return angle_value


def cal_dihedral(atomlist, coordinates, L, connection):
    import math

    import numpy as np

    id1, id2, id3, id4 = extract_id(atomlist, "dihedral")

    atom2 = np.array(coordinates[id2])
    atom1 = np.array(coordinates[id1])
    atom3 = np.array(coordinates[id3])
    atom4 = np.array(coordinates[id4])

    atoms = {id1: atom1, id2: atom2, id3: atom3, id4: atom4}
    atoms = pbc_check(atoms, L, connection)

    atom1 = atoms[id1]
    atom2 = atoms[id2]
    atom3 = atoms[id3]
    atom4 = atoms[id4]

    v1 = atom2 - atom3  # 主轴
    v2 = atom1 - atom2
    v3 = atom4 - atom3

    R_rot = rotation2z(v1)

    v2 = (v2 * R_rot)[0]
    v3 = (v3 * R_rot)[0]

    v2_proj = np.array([v2[0, 0], v2[0, 1], 0])
    cosphi_v2 = np.dot(v2_proj, np.array([1, 0, 0])) / np.linalg.norm(v2_proj)
    if v2[0, 1] > 0:
        sinphi_v2 = np.sqrt(1 - cosphi_v2**2)
    else:
        sinphi_v2 = -np.sqrt(1 - cosphi_v2**2)

    R_phi_v2 = np.mat(
        [[cosphi_v2, -sinphi_v2, 0], [sinphi_v2, cosphi_v2, 0], [0, 0, 1]]
    )

    v3 = v3 * R_phi_v2
    phi_v3 = math.atan2(v3[0, 0], v3[0, 1])

    phi = round(phi_v3 * 180 / np.pi, 0)

    return phi


def allocation_collection(topo_type, topo_dic, coordinates, L, connection):
    collection = []
    for i in topo_dic:
        value = globals()[f"cal_{topo_type}"](topo_dic[i], coordinates, L, connection)
        collection.append(value)

    return collection


### if bond length > L/2 , translate
def topo_distribution_analysis(trajectory, topology, structure):
    from collections import Counter

    check_text = ""
    check_text += "  CHECKING TOPOLOGY:\n"
    for topo in topology:
        for j in topology[topo]:
            check_text += f"   num of {topo} {j} is {len(topology[topo][j])}\n"
    check_text += "  CHECKING TRAJECTORY:\n"
    check_text += "   num of atoms in trajectory is {structure.count()}"
    logger.info(check_text)

    connection = structure.connection
    topo_distribution = {}
    # topo_distribution = {'bond': {'TopoType':{...}}, 'angle': {...} ...}

    for topo_type in topology:
        topo_distribution.update({topo_type: {}})
        for i in topology[topo_type]:
            topo_distribution[topo_type].update({i: []})

    for timestep in trajectory.frames:
        # collect coordinates at timestep = timestep
        # print(f'\ntimestep = {timestep} of topo distribution collection')
        coordinates = {}
        box = trajectory.frames[timestep]["box"]
        L = []
        for i in box:
            L.append(i[1] - i[0])

        for particle_id in trajectory.particles:
            coordinates.update(
                {particle_id: trajectory.particles[particle_id][timestep]["coordinate"]}
            )

        for topo_type in topology:
            for i in topology[topo_type]:
                topo_distribution[topo_type][i] += allocation_collection(
                    topo_type, topology[topo_type][i], coordinates, L, connection
                )
    for topo_type in topo_distribution:
        for i in topo_distribution[topo_type]:
            data = Counter(topo_distribution[topo_type][i])
            # sorted
            data = sorted(data.items(), key=lambda x: x[0])
            # normalization
            dx = data[1][0] - data[0][0]
            sum_y = 0
            for k in range(1, len(data) - 1):
                sum_y += data[k][1]
            sum_y += 0.5 * (data[0][1] + data[-1][1])
            data_new = {}
            for k in range(len(data)):
                data_new.update({data[k][0]: data[k][1] / sum_y})

            topo_distribution[topo_type][i] = data_new

    return topo_distribution


def inverse_boltzman(topo_distribution, func_list, T, title):
    import matplotlib.pyplot as plt
    import numpy as np
    from scipy.optimize import curve_fit

    def harmonic(x, x0, k, b):
        return k * (x - x0) ** 2 + b

    def quartic(x, x0, k1, k2, k3, b):
        return k1 * (x - x0) ** 2 + k2 * (x - x0) ** 3 + k3 * (x - x0) ** 4 + b

    def fourier(x, k1, k2, k3, k4, b):
        return (
            k1 * np.cos(x * np.pi / 180)
            + k2 * np.cos(2 * x * np.pi / 180)
            + k3 * np.cos(3 * x * np.pi / 180)
            + k4 * np.cos(4 * x * np.pi / 180)
            + b
        )

    def exp_harmonic(x, x0, k, b):
        return np.exp(-harmonic(x, x0, k, b))

    def exp_quartic(x, x0, k1, k2, k3, b):
        return np.exp(-quartic(x, x0, k1, k2, k3, b))

    def exp_fourier(x, k1, k2, k3, k4, b):
        return np.exp(-fourier(x, k1, k2, k3, k4, b))

    def integral_weight(flag, y, x):
        if flag == "bond":
            for i in range(len(y)):
                y[i] /= x[i] ** 2
            # 注意补零
            lx = int((x[-1] - x[0]) / 0.02)
            for i in range(lx):
                y.insert(0, 0)
                y.append(0)
                x.insert(0, x[0] - 0.01)
                x.append(x[-1] + 0.01)

        elif flag == "angle":
            y1 = []
            for i in range(len(y)):
                if abs(np.sin(np.pi * x[i] / 180)) < 1e-4:
                    y1.append(abs((y[i] - y[i - 1]) / (x[i] - x[i - 1])))
                else:
                    y1.append(y[i] / np.sin(np.pi * x[i] / 180))
            y = y1

        return y, x

    def intelligent_log(y, x):
        y_log = y.copy()
        n = y.index(max(y))

        # 寻找非零最小值作为两侧截断
        for j in range(n, len(y)):
            if y[j] == 0:
                m1 = y.index(min(y[n:j]))
                break
        if j == len(y) - 1:
            m1 = y.index(min(y[n : len(y)]))

        for j in range(n, m1 + 1):
            y_log[j] = -np.log(y[j])

        for j in range(n - 1, -1, -1):
            if y[j] == 0:
                break
        m2 = y.index(min(y[j + 1 : n]))

        for j in range(n - 1, m2 - 1, -1):
            y_log[j] = -np.log(y[j])

        x_log = x[m2 : m1 + 1]
        y_log = y_log[m2 : m1 + 1]

        return y_log, x_log

    def extend(x, y):
        x_extend = x.copy()
        y_extend = y.copy()

        for i in range(len(x_extend) - 1):
            x_extend.append(2 * x[-1] - x[-2 - i])
            y_extend.append(y[-2 - i])

        return x_extend, y_extend

    E0 = 1.192323 * (T / 600)  # kT,单位Kcal/mol
    coeff_dic1 = {}
    coeff_dic2 = {}
    count = 0
    for i in topo_distribution:
        func = func_list[count]
        coeff_dic1.update({f"{i} in {func}": {}})
        coeff_dic2.update({f"{i} in {func}": {}})
        flag = i
        count += 1
        for j in topo_distribution[i]:
            coeff_dic1[f"{i} in {func}"].update({j: {}})
            coeff_dic2[f"{i} in {func}"].update({j: {}})
            data = topo_distribution[i][j]
            # sorted
            data = sorted(data.items(), key=lambda x: x[0])

            x, y = [], []
            for x1, y1 in data:
                x.append(x1)
                y.append(y1)

            fig = plt.figure(figsize=(10, 10))
            ax1 = fig.add_subplot(221)
            ax2 = fig.add_subplot(222)
            ax3 = fig.add_subplot(223)
            ax4 = fig.add_subplot(224)

            y, x = integral_weight(flag, y, x)
            ax1.plot(x, y)

            y_log, x_log = intelligent_log(y, x)
            ax2.plot(x_log, y_log)

            # print(f'\n{title}_curvefitting_{j}\n')
            if i == "bond":
                # pre-fit
                # index_min = y_log.index(min(y_log))
                # index_right = len(y_log)-1
                # y_log_0 = [y_log[0], y_log[int(0.5*index_min)],
                #           min(y_log), y_log[int(0.5*(index_min+index_right))], y_log[index_right]]
                # x_log_0 = [x_log[0], x_log[int(0.5*index_min)],
                #           x_log[index_min], x_log[int(0.5*(index_min+index_right))], x_log[index_right]]

                # popt0, pcov0 = curve_fit(locals()[func], x_log_0, y_log_0, maxfev = 100000)
                if func == "quartic":
                    p0 = [x[y.index(max(y))], 0, 0, 0, 0]
                elif func == "harmonic":
                    p0 = [x[y.index(max(y))], 0, 0]
                popt2, pcov2 = curve_fit(
                    locals()[func], x_log, y_log, maxfev=100000, p0=p0
                )
                popt1, pcov1 = curve_fit(
                    locals()["exp_" + func], x, y, maxfev=100000, p0=popt2
                )
                if func == "quartic" and abs(popt1[0] - x[y.index(max(y))]) > 2:
                    logger.info(f"  {j}: change the fit func from quartic to harmonic")
                    func1 = "harmonic"
                    popt2, pcov2 = curve_fit(
                        locals()[func1], x_log, y_log, maxfev=100000
                    )
                    popt1, pcov1 = curve_fit(
                        locals()["exp_" + func1], x, y, maxfev=100000, p0=popt2
                    )

                    popt1 = list(popt1)
                    popt1.insert(-1, 0)
                    popt1.insert(-1, 0)
                    popt2 = list(popt2)
                    popt2.insert(-1, 0)
                    popt2.insert(-1, 0)

            if i == "angle":
                popt2, pcov2 = curve_fit(locals()[func], x_log, y_log, maxfev=100000)
                popt1, pcov1 = curve_fit(
                    locals()["exp_" + func], x, y, maxfev=100000, p0=popt2
                )

                if popt2[0] > 180:
                    x_log_extend, y_log_extend = extend(x_log, y_log)
                    x_extend, y_extend = extend(x, y)

                    popt2, pcov2 = curve_fit(
                        locals()[func], x_log_extend, y_log_extend, maxfev=100000
                    )
                    popt1, pcov1 = curve_fit(
                        locals()["exp_" + func],
                        x_extend,
                        y_extend,
                        maxfev=100000,
                        p0=popt2,
                    )

            Y1 = []
            for k in range(len(x)):
                Y1.append(locals()["exp_" + func](x[k], *popt1))
            ax3.plot(x, Y1, color="red")
            ax3.plot(x, y, ls=":", lw=0.7)

            Y2 = []
            for k in range(len(x_log)):
                Y2.append(locals()[func](x_log[k], *popt2))
            ax4.plot(x_log, Y2, color="red")
            ax4.plot(x_log, y_log, ls=":", lw=0.7)

            plt.savefig(f"./output/pics/{title}_curvefitting_{j}.png")

            for k in range(2):
                coeff_temp = []
                popt_temp = locals()[f"popt{k+1}"]

                if func == "harmonic":
                    if i == "angle":
                        popt_temp[1] *= (180 / np.pi) ** 2
                    coeff_temp.append(float(E0 * popt_temp[1]))
                    coeff_temp.append(float(popt_temp[0]))
                else:
                    coeff_temp.append(float(popt_temp[0]))
                    for p in range(1, len(popt_temp) - 1):
                        coeff_temp.append(float(E0 * popt_temp[p]))

                locals()[f"coeff_dic{k+1}"][f"{i} in {func}"][j] = coeff_temp

    jsondata = json.dumps(coeff_dic1, indent=4, separators=(",", ": "))
    with open(f"./output/{title}_coeff_1.json", "w") as f:
        f.write(jsondata)

    jsondata = json.dumps(coeff_dic2, indent=4, separators=(",", ": "))
    with open(f"./output/{title}_coeff_2.json", "w") as f:
        f.write(jsondata)

    return coeff_dic2
