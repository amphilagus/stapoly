###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################

from ...basic.format import Atom


def gjf_writter(
    atoms: dict, filename: str, chkdir: str, command: str, fixed=None, charge=0, spin=1
):
    # 自旋多重度默认为1，但要根据具体结构来判断自旋多重度
    with open(filename, "w") as f:
        f.write(f"%chk={chkdir}\n")
        f.write(f"# {command}\n\n")
        f.write("Title Card Required\n\n")
        f.write(f"{charge}  {spin}\n")
        idList = list(atoms.keys())
        idList.sort()  # 一定要排序
        for id1 in idList:
            a1: Atom = atoms[id1]
            e1 = a1.element
            f.write(f"{e1}(PDBName={e1},ResName=MOL,ResNum=1)        ")
            coord = a1.coordinate
            for i in coord:
                f.write("%.8f" % i + "   ")
            f.write("\n")
        f.write("\n")
        if fixed is not None:
            for fixcombi in fixed:
                for id1 in fixcombi:
                    f.write(f"{id1}   ")
                f.write("F\n")
        f.write("\n")
