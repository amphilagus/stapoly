###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

import argparse
import logging
import os
import copy
import numpy as np
import random
import string

from .file import model_file_parser
from .file.parser import DataParameters
from .basic.format import Structure
from .lib import init_logging

logger = logging.getLogger("stapoly")

if __name__ == "__main__":
    init_logging()

    PARSER = argparse.ArgumentParser()
    PARSER.add_argument(
        "--option",
        type=str,
        default="",
        help="choose what you want to do",
        required=True,
    )
    PARSER.add_argument(
        "--config",
        type=str,
        default="",
        help="config file for specific parameters",
        required=True,
    )
    PARSER.add_argument(
        "--model", type=str, default="", help="model file", required=True
    )
    FLAGS, UNPARESD = PARSER.parse_known_args()

    if FLAGS.option == "irradiation":
        from .file import irradiation_file_parser, data_file_parser, data_file_writter
        from .tool.irradiation import eh_assignment, velocity_assignment
        from copy import deepcopy

        logger.info(" Activating the irradiation process...")
        i_parameters, ce_parameters, ts_parameters = irradiation_file_parser(
            FLAGS.config
        )
        model_parameters = model_file_parser(FLAGS.model)
        # read the structure and move to irradiation center
        data_file = model_parameters["input"].dir_datafile
        data_parameters, structure = data_file_parser(data_file)
        data_parameters: DataParameters
        structure: Structure
        box = data_parameters.box
        L = data_parameters.L
        center = box.T[0] + L * 0.5
        irradiation_center = np.array(i_parameters.irradiation_center)

        axis = ["x", "y", "z"]
        logger.info(
            f"  Initial model : {data_file}.\n\
  Irradiation center is {irradiation_center}.\n\
  Irradiation axis is {axis[i_parameters.axis]}."
        )

        ds = -irradiation_center
        # wrap the atoms at new center
        structure.translate(ds, wrap=True)

        # activate electron/hole distribution process
        abstract = ""
        if i_parameters.switch_ce:
            abstract += f"ce file: {ce_parameters.dir_distribution_jsonfile}\n"

            if ce_parameters.expectation_value:
                num_electrons = 0
                num_holes = 0
                while (
                    abs(num_electrons - ce_parameters.num_electrons[0])
                    > ce_parameters.num_electrons[1]
                    or abs(num_holes - ce_parameters.num_holes[0])
                    > ce_parameters.num_holes[1]
                ):
                    new_data_parameters = deepcopy(data_parameters)
                    new_structure = deepcopy(structure)
                    (
                        new_data_parameters,
                        new_structure,
                        assigned_atomlist,
                        num_electrons,
                        num_holes,
                    ) = eh_assignment(
                        ce_parameters, new_data_parameters, new_structure, logger
                    )
                data_parameters = new_data_parameters
                structure = new_structure
            else:
                (
                    data_parameters,
                    structure,
                    assigned_atomlist,
                    num_electrons,
                    num_holes,
                ) = eh_assignment(ce_parameters, data_parameters, structure, logger)

            structure1 = Structure(assigned_atomlist)
            data_parameters1 = deepcopy(data_parameters)
            data_parameters1.atoms["num"] = len(assigned_atomlist)
            new_model = i_parameters.dir_new_datafile.split("/")[-1].strip(".data")
            data_file_writter(
                data_parameters1,
                structure1,
                [],
                [],
                f"./output/{new_model}_assigned-atoms.data",
                abstract,
            )
        else:
            logger.info("  Bypass the coulomb explosion process.")

        # activate temperature distribution process
        if i_parameters.switch_ts:
            velocity_assignment(
                ts_parameters, data_parameters, structure, logger, i_parameters
            )
            abstract += f"ts file: {ts_parameters.dir_distribution_jsonfile} "
        else:
            logger.info("  Bypass the thermal spike process.")
        # write the final datafile
        filename = i_parameters.dir_new_datafile
        if os.path.exists(i_parameters.dir_new_datafile):
            filename = filename.split(".")
            count = 1
            new_filename = copy.copy(filename)
            new_filename[-2] += f"-{count}"
            new_filename = ".".join(new_filename)
            while os.path.exists(new_filename):
                count += 1
                new_filename = copy.copy(filename)
                new_filename[-2] += f"-{count}"
                new_filename = ".".join(new_filename)
            filename = new_filename

        id_sequence = "".join(random.sample(string.ascii_letters + string.digits, 42))
        abstract += f"|| id sequence : {id_sequence}\n"
        data_file_writter(
            data_parameters, structure, filename, abstract, topo_option=[]
        )
        logger.info(f"  ID Sequence: {id_sequence}")
        logger.info("  Mission successed!")
    else:
        raise Exception(f"wrong option :{FLAGS.option}")
