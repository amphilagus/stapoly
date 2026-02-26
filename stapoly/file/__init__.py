###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                                           #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

from .parser import (
    bonds_file_parser,
    irradiation_file_parser,
    data_file_parser,
    dump_file_parser,
    model_file_parser,
)
from .writter import (
    data_file_copy,
    data_file_writter,
    dump_file_writter,
    data_file_prepare,
)


def modifyfilename(filename):
    import os
    import copy

    if os.path.exists(filename):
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
    else:
        new_filename = filename

    return new_filename
