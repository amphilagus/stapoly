###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                                           #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################


class Entanglement:
    def __init__(
        self,
        coordinate,
        chain_id,
        chain_id2,
    ) -> None:
        self.coordinate = coordinate
        self.chain_id = chain_id
        self.chain_id2 = chain_id2


def z1plus_parser(filename):
    import numpy as np

    entangelments = {}
    with open(filename, "r") as f:
        lines = f.readlines()
        num_chains = int(lines[0])
        chain_id = 0
        L = np.array(list(map(float, lines[1].split())))
        for line in lines[2:]:
            line = line.split()
            if len(line) == 1:
                chain_id += 1
                entangelments.update({chain_id: {}})
                count = 0
            elif line[4] == "1":
                coord = np.array(list(map(float, line[0:3])))
                coord = (coord + 0.5 * L) % L - 0.5 * L
                chain_id2 = int(line[5])
                count += 1
                entangelments[chain_id].update(
                    {count: Entanglement(coord, chain_id, chain_id2)}
                )

    return entangelments, L
