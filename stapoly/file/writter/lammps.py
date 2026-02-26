###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################


from ..parser import DataParameters
from ...basic.format import Structure, Atom, Topology, Cluster


def dump_file_writter(trajectory, filename):
    atoms = trajectory.particles
    frames = trajectory.frames

    with open(filename, "w") as f:
        for timestep in frames:
            text = "ITEM: TIMESTEP\n"
            text += f"{timestep}\n"
            text += "ITEM: NUMBER OF ATOMS\n"
            text += f"{len(atoms)}\n"
            text += "ITEM: BOX BOUNDS pp pp pp\n"
            box = frames[timestep]["box"]
            for i in range(3):
                text += f"{box[i][0]}  {box[i][1]}\n"
            text += "ITEM: ATOMS id type x y z vx vy vz\n"
            for atom in atoms:
                atom_type = atoms[atom][timestep]["species"]
                coord = atoms[atom][timestep]["coordinate"]
                velocity = atoms[atom][timestep]["velocity"]

                text += f"{atom} {atom_type} "
                for i in range(3):
                    text += f" {coord[i]} "
                for i in range(3):
                    text += f" {velocity[i]} "
                text += "\n"

            f.write(text)


def data_file_copy(
    old_filename, new_filename, new_structure: Structure, format="default"
):
    from ..parser import data_file_parser

    data_parameters: DataParameters = data_file_parser(old_filename)[0]

    num_atoms = data_parameters.Plist["atom"]["num"]

    with open(old_filename, "r") as f:
        text = ""
        switch = [False, 0]
        for line in f.readlines():
            if line == "\n":
                text += line
                continue
            if switch[0] == "Atoms" and switch[1] < num_atoms:
                line = line.split()
                atom_id = int(line[0])
                new_atom: Atom = new_structure.atoms[atom_id]
                if format == "default":
                    new_line = new_atom.write("lammpsdata", data_parameters.data_format)
                else:
                    new_line = new_atom.write("lammpsdata", format)
                text += new_line
                switch[1] += 1

            elif switch[0] == "Velocity" and switch[1] < num_atoms:
                line = line.split()
                atom_id = int(line[0])
                new_atom: Atom = new_structure.atoms[atom_id]
                v = new_atom.velocity
                new_line = f"{atom_id}  {v[0]}  {v[1]}  {v[2]}\n"
                text += new_line
                switch[1] += 1

            elif "Atoms" in line:
                switch = ["Atoms", 0]
                if format != "default":
                    text += f"Atoms # {format}\n\n"
                else:
                    text += line
            elif "Velocities" in line:
                switch = ["Velocities", 0]
                text += line
            else:
                text += line

        with open(new_filename, "w") as f:
            f.write(text)


def _format_topology_section(
    topo_type: str,
    topology_dic: dict,
) -> list:
    """Format topology section (bonds, angles, etc.)."""
    lines = [f"\n{topo_type.capitalize()}s\n\n"]
    for topo_id in topology_dic[topo_type]:
        topo: Topology = topology_dic[topo_type][topo_id]
        line = f"{topo_id}  {topo.species} "
        for atom_id in topo.connection:
            line += f"{atom_id} "
        if len(topo.connection) == 1:
            line += f"{topo.connection[0]} "
        lines.append(line + "\n")
    return lines


def _format_velocity_section(atoms: dict) -> list:
    """Format velocity section."""
    lines = ["Velocities\n\n"]
    for atom_id in atoms:
        atom: Atom = atoms[atom_id]
        v = atom.velocity
        lines.append(f"{atom_id}  {v[0]}  {v[1]}  {v[2]}\n")
    return lines


def data_file_writter(
    data_parameters: DataParameters,
    structure: Structure,
    filename="./default.data",
    abstract="LAMMPS data file.",
    topo_option=["bond", "angle", "dihedral", "improper"],
    ff_parameters={},
):
    """
    Write LAMMPS data file with optimized string building.
    
    Uses list accumulation instead of repeated string concatenation for better performance.
    """
    Plist = data_parameters.Plist
    Tlist = data_parameters.Tlist
    Mlist = data_parameters.Mlist

    box = structure.environment["box"]
    atoms = structure.atoms
    topology_dic = structure.object_dic

    lines = []  # Use list for efficient string building

    # Header
    lines.append(f"{abstract}\n\n")

    # num and types of atoms, bonds, angles ...
    num_atoms = Plist["atom"]["num"]
    lines.append(f"{num_atoms}  atoms\n")

    # Topology counts
    for topo in topo_option:
        topo_data = Tlist[topo]
        lines.append(f"{topo_data['num']}  {topo}s\n")

    # Atom types
    num_types_atom = Plist["atom"]["species"]
    lines.append(f"\n{num_types_atom}  atom types\n")

    for topo in topo_option:
        topo_data = Tlist[topo]
        lines.append(f"{topo_data['species']}  {topo} types\n")

    # Box bounds
    lines.append("\n")
    axis = ["x", "y", "z"]
    for i in range(3):
        lines.append(f"{box[i][0]}  {box[i][1]} {axis[i]}lo {axis[i]}hi\n")

    # Masses
    lines.append("\nMasses\n\n")
    for mass_id in Mlist:
        lines.append(f"{mass_id}  {Mlist[mass_id]['mass']}\n")

    # Force field coefficients
    for topo_type_str in ff_parameters:
        topo_parts = topo_type_str.split()
        lines.append(f"\n{topo_parts[0].capitalize()} Coeffs # {topo_parts[2]}\n\n")
        for count_type, topo_type in enumerate(ff_parameters[topo_type_str], 1):
            line = f"{count_type}  "
            line += "  ".join(str(coeff) for coeff in ff_parameters[topo_type_str][topo_type])
            lines.append(f"{line}  # {topo_type}\n")

    # Atom information
    lines.append(f"\nAtoms # {data_parameters.data_format}\n\n")
    for atom_id in atoms:
        atom: Atom = atoms[atom_id]
        lines.append(atom.write("lammpsdata", data_parameters.data_format))

    # Topology information
    for topo_type in topo_option:
        lines.extend(_format_topology_section(topo_type, topology_dic))

    # Velocity information
    lines.extend(_format_velocity_section(atoms))

    # Write to file in one operation
    with open(filename, "w") as f:
        f.write("".join(lines))


def in_file_copy(
    model="model", ref_list=[], ref_filename="./ref.in", filename="./default.in"
):
    count = 0
    text = ""
    with open(ref_filename, "r") as f:
        for line in f.readlines():
            line = line.replace("model", model)
            if line.find("ref_list") != -1:
                line = line.replace("ref_list", ref_list[count])
                count += 1

            text += line

    with open(filename, "w") as f:
        f.write(text)


def data_file_prepare(cluster: Cluster, box, topo_option=[], Basic=False):
    # 把Cluster转化为Structure同时生成对应的DataParameters
    if Basic:
        compo = cluster.Bcomposition
        conne = cluster.Bconnection
    else:
        compo = cluster.composition
        conne = cluster.connection

    if cluster.label == "P":
        atoms = compo
        bonds = conne
    else:
        atoms = conne
        bonds = compo

    object_dic = {"atom": atoms}
    if "bond" in topo_option:
        object_dic["bond"] = bonds
    environment = {"box": box}

    structure_new = Structure(object_dic, environment)
    data_parameters = structure_new.to_DataParameters()

    return structure_new, data_parameters
