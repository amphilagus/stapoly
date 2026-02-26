###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                                           #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################


import configparser


class ModelParameters:
    def __init__(
        self, polymerization, num_atomsinmonomer, num_atomsinendgroup, num_chains
    ):
        self.polymerization = polymerization
        self.num_atomsinmonomer = num_atomsinmonomer
        self.num_atomsinendgroup = num_atomsinendgroup

        self.atoms_perchain = (
            num_atomsinmonomer * polymerization + num_atomsinendgroup * 2
        )
        self.num_chains = num_chains


class InputParameters:
    def __init__(self, dir_datafile, dir_dumpfile):
        self.dir_datafile = dir_datafile
        self.dir_dumpfile = dir_dumpfile


def model_file_parser(filename):
    config = configparser.ConfigParser()
    config.read(filename)

    # === model part ===#
    md_info = config["MODEL_PARAMETERS"]
    polymerization = md_info.getint("polymerization", 0)
    num_atomsinmonomer = md_info.getint("num_atomsinmonomer", 0)
    num_atomsinendgroup = md_info.getint("num_atomsinendgroup", 0)
    num_chains = md_info.getint("num_chains", 1)

    model_parameters = ModelParameters(
        polymerization, num_atomsinmonomer, num_atomsinendgroup, num_chains
    )

    # === input part ===#
    ip_info = config["INPUT_PARAMETERS"]
    dir_datafile = ip_info.get("dir_datafile")
    dir_dumpfile = ip_info.get("dir_dumpfile")

    input_parameters = InputParameters(dir_datafile, dir_dumpfile)

    parameters = {"model": model_parameters, "input": input_parameters}

    return parameters
