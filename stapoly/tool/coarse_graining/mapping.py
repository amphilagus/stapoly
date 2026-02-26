###########################################################################
# Copyright (c), The Amphilagus group. All rights reserved.               #
# This file is part of the STAP code.                                     #
#                                                                         #
# The code is hosted at https://github.com/amphilagus/stap                                           #
# For further information on the license, see the LICENSE.txt file        #
###########################################################################


def single_atom_mapping(particles, molecules, cg_strategy):
    # from ...basic.format.particle import CGatom  # legacy symbol missing
    # from ...basic.format.structure import Structure
    # from ...basic.analysis.topo import connection2topology
    raise NotImplementedError(
        "single_atom_mapping is temporarily disabled due to missing CGatom"
    )

    ## 创建粗粒字典
    cg_molecules = {}
    cg_atom_id = 0

    for mol_id in molecules:
        ## 寻找进行粗粒化的指定原子
        cg_molecules.update({mol_id: {}})
        mol = molecules[mol_id]
        for atom_id in mol.structure:
            atom = particles[atom_id]
            if atom.particle_species in cg_strategy:
                template = cg_strategy[atom.particle_species]["connection"]
                connection_species = {}
                for atom2_id in mol.structure[atom_id]:
                    atom2_species = particles[atom2_id].particle_species
                    if atom2_species not in connection_species:
                        connection_species.update({atom2_species: 0})
                    connection_species[atom2_species] += 1
                if template == connection_species:
                    cg_atom_id += 1
                    cg_molecules[mol_id].update(
                        {
                            atom_id: {
                                "species": cg_strategy[atom.particle_species][
                                    "species"
                                ],
                                "connection": [],
                                "cg atom id": cg_atom_id,
                            }
                        }
                    )
        ## 构建拓扑关系，方法是构建分子的魔改版
        new_mol = []

        father_dic = {}  # 用来记录每个原子在推演过程中的“父亲”
        for atom0_id in cg_molecules[mol_id]:
            new_mol.append(atom0_id)
            id0 = atom0_id
            id1 = id0
            switch = True
            while switch:
                switch2 = True
                for atom_id in mol.structure[id1]:
                    if atom_id in cg_molecules[mol_id] and atom_id != atom0_id:
                        cg_molecules[mol_id][atom0_id]["connection"].append(
                            cg_molecules[mol_id][atom_id]["cg atom id"]
                        )
                        cg_molecules[mol_id][atom_id]["connection"].append(
                            cg_molecules[mol_id][atom0_id]["cg atom id"]
                        )
                        continue
                    elif atom_id not in new_mol:
                        # 分子链的线性延续
                        new_mol.append(atom_id)
                        father_dic.update({atom_id: id1})
                        id1 = atom_id
                        switch2 = False
                        break
                if switch2:
                    if id1 == id0:
                        switch = False
                    # 线性延续到头，开始回档
                    else:
                        id1 = father_dic[id1]

    ## 转化成一般格式的particles和topology
    new_particles = {}
    connection = {}
    for mol_id in cg_molecules:
        for atom0_id in cg_molecules[mol_id]:
            coord = particles[atom0_id].coordinate
            atom_id = cg_molecules[mol_id][atom0_id]["cg atom id"]
            species = cg_molecules[mol_id][atom0_id]["species"]
            atom = CGatom(atom_id, species, mol_id, coord)
            new_particles.update({atom_id: atom})
            connection.update(
                {atom_id: set(cg_molecules[mol_id][atom0_id]["connection"])}
            )

    structure = Structure(new_particles)
    structure.connection = connection
    topology = connection2topology(structure, ["bond"])
    structure.get_species(structure.to_datafile()[0])

    return structure, topology
