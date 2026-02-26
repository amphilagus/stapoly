###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

import configparser


class IrradiationParameters:
    def __init__(
        self,
        dir_new_datafile,
        irradiation_center,
        axis,
        unit,
        switch_ts,
        switch_ce,
    ):
        self.dir_new_datafile = dir_new_datafile
        self.irradiation_center = list(map(float, irradiation_center.split(",")))
        self.switch_ts = switch_ts
        self.switch_ce = switch_ce
        self.axis = axis
        self.unit = unit


class CoulexplosionParameters:
    def __init__(
        self,
        dir_distribution_jsonfile,
        distribution_mode,
        option,
        neutralization,
        expectation_value,
        num_electrons,
        num_holes,
        charge_value,
    ):
        self.dir_distribution_jsonfile = dir_distribution_jsonfile
        self.distribution_mode = distribution_mode
        self.option = option
        self.neutralization = neutralization
        self.expectation_value = expectation_value
        self.num_electrons = list(map(float, num_electrons.split(",")))
        self.num_holes = list(map(float, num_holes.split(",")))
        self.charge_value = charge_value


class ThermalspikeParameters:
    def __init__(
        self,
        dir_distribution_jsonfile,
    ):
        self.dir_distribution_jsonfile = dir_distribution_jsonfile


def irradiation_file_parser(filename):
    config = configparser.ConfigParser()
    config.read(filename)
    # === general setting === #
    i_info = config["IRRADIATION_PARAMETERS"]
    dir_new_datafile = i_info.get("dir_new_datafile")
    irradiation_center = i_info.get("irradiation_center")
    switch_ts = i_info.getboolean("switch_ts")
    switch_ce = i_info.getboolean("switch_ce")
    axis = i_info.getint("axis")
    unit = i_info.get("unit")

    i_parameters = IrradiationParameters(
        dir_new_datafile, irradiation_center, axis, unit, switch_ts, switch_ce
    )

    # === coulomb explosion === #
    ce_info = config["COULEXPLOSION_PARAMETERS"]
    dir_distribution_jsonfile = ce_info.get("dir_distribution_jsonfile")
    distribution_mode = ce_info.get("distribution_mode")
    option = ce_info.get("option")
    neutralization = ce_info.getboolean("neutralization")
    expectation_value = ce_info.getboolean("expectation_value", False)
    num_electrons = ce_info.get("num_electrons", "0,0")
    num_holes = ce_info.get("num_holes", "0,0")
    charge_value = ce_info.getfloat("charge_value", 1.0)

    ce_parameters = CoulexplosionParameters(
        dir_distribution_jsonfile,
        distribution_mode,
        option,
        neutralization,
        expectation_value,
        num_electrons,
        num_holes,
        charge_value,
    )

    # === thermal spike === #
    ts_info = config["THERMALSPIKE_PARAMETERS"]
    dir_distribution_jsonfile = ts_info.get("dir_distribution_jsonfile")

    ts_parameters = ThermalspikeParameters(dir_distribution_jsonfile)

    return i_parameters, ce_parameters, ts_parameters
