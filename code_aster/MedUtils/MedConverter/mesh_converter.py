# coding=utf-8
# --------------------------------------------------------------------
# Copyright (C) 1991 - 2026 - EDF - www.code-aster.org
# This file is part of code_aster.
#
# code_aster is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# code_aster is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with code_aster.  If not, see <http://www.gnu.org/licenses/>.
# --------------------------------------------------------------------

import libaster
import numpy as np
from ...Utilities import MPI, medcoupling as medc


def _cell_blocks(cells_types, aster_flat_conn, aster_to_med_types):
    """Split the cells of a code_aster mesh into blocks of consecutive cells of the same type.

    The cells of a code_aster mesh are sorted by type, so there are a few blocks.

    Arguments:
        cells_types (np.ndarray): code_aster type of each cell.
        aster_flat_conn (np.ndarray): Flat connectivity of all cells (1-based).
        aster_to_med_types (dict): MED type of each code_aster cell type.

    Returns:
        list[tuple]: For each block: dimension, MED type, medcoupling type, number of
        nodes per cell, first cell, last cell (excluded), connectivity of the block
        (view of shape: number of cells x number of nodes).
    """
    bounds = (np.flatnonzero(np.diff(cells_types)) + 1).tolist()
    blocks = []
    pos = 0
    for first, last in zip([0] + bounds, bounds + [len(cells_types)]):
        aster_type = int(cells_types[first])
        if aster_type not in aster_to_med_types:
            aster_type_name = libaster.getCellTypeName(aster_type)
            raise RuntimeError(f"Unknown Aster cell type: {aster_type_name}")
        med_type = aster_to_med_types[aster_type]
        mc_type = medc.MEDFileUMesh.ConvertFromMEDFileGeoType(med_type)
        nb_nodes = medc.MEDCouplingMesh.GetNumberOfNodesOfGeometricType(mc_type)
        dim = medc.MEDCouplingMesh.GetDimensionOfGeometricType(mc_type)
        size = (last - first) * nb_nodes
        conn = aster_flat_conn[pos : pos + size].reshape(last - first, nb_nodes)
        blocks.append((dim, med_type, mc_type, nb_nodes, first, last, conn))
        pos += size
    if pos != len(aster_flat_conn):
        raise RuntimeError(
            f"MED connectivity size mismatch: expected {pos}, got {len(aster_flat_conn)}"
        )
    return blocks


def convertMesh2MedCoupling(as_mesh, spacedim_3d=False):
    """Convert a Code_Aster *Mesh* into a MEDCoupling *MEDFileUMesh* object.

    The conversion relies on zero-copy access to Aster memory arrays, groups cells
    by topological level (dimension), applies Aster-to-MED nodal permutation on the fly,
    and maps cell and node groups to their corresponding MEDCoupling levels.

    Arguments:
        as_mesh (Mesh): Source Code_Aster mesh object to be converted.
        spacedim_3d (bool): If True, force the space dimension of the MEDCoupling mesh to 3
            (otherwise uses the dimension of the mesh).

    Returns:
        medc.MEDFileUMesh: Equivalent multi-level unstructured MEDCoupling mesh object.
    """

    # -------------------------------------------------------------------------
    # 0. NOM MED
    # -------------------------------------------------------------------------

    med_name = as_mesh.getTitle().strip()
    if len(med_name) == 0 or len(med_name) > 64:
        med_name = as_mesh.getName()

    # -------------------------------------------------------------------------
    # 1. COORDONNÉES NODALES ET TABLES DE CORRESPONDANCE
    # -------------------------------------------------------------------------
    space_dim = 3 if spacedim_3d else as_mesh.getDimension()
    mc_mesh = medc.MEDFileUMesh()

    # Coordonnées spatiales tronquées à 'space_dim'
    # avec copie numpy pour casser le lien avec l'objet aster
    coords_np = as_mesh.getCoordinates().toNumpy()[:, :space_dim].copy()
    coords = medc.DataArrayDouble(coords_np)
    coords.setInfoOnComponents(["{} [INCONNU]".format(chr(ord("X") + i)) for i in range(space_dim)])

    aster_to_med_types = libaster.getAsterToMedTypes()
    aster_to_med_conn = libaster.getAsterToMedConnectivity()

    # -------------------------------------------------------------------------
    # 2. MAILLES : vues sans copie sur le maillage aster
    # -------------------------------------------------------------------------
    # JEVEUX peut déplacer ses objets : aucun appel à JEVEUX ne doit avoir lieu tant que
    # ces vues sont utilisées (jusqu'à la fin de l'étape 3)
    cells_types = libaster._typesToNumpy(as_mesh)
    aster_flat_conn = libaster._connectivityToNumpy(as_mesh)
    num_cells = len(cells_types)

    if num_cells == 0:
        raise RuntimeError("Cannot convert empty mesh.")

    blocks = _cell_blocks(cells_types, aster_flat_conn, aster_to_med_types)

    present_dims = sorted({blk[0] for blk in blocks})
    max_dim = max(present_dims)
    # MEDFile convention : le niveau le plus élevé (max_dim) est le niveau 0, puis -1, -2, etc.
    levels = {d: d - max_dim for d in range(max_dim, -1, -1)}

    # Dimension et indice local (0-based) dans sa dimension de chaque maille aster
    cell_topo_dim = np.empty(num_cells, dtype=np.int64)
    original_to_new_cell_idx = np.empty(num_cells, dtype=np.int64)

    # 'o2n_per_dim' : Stocke la permutation renvoyée par MEDCoupling après tri des cellules par type
    o2n_per_dim = {}

    # -------------------------------------------------------------------------
    # 3. CRÉATION DES MAILLAGES MEDCOUPLING PAR DIMENSION
    # -------------------------------------------------------------------------

    # Il est important d'effectuer le tri selon la dimension max vers min
    for dim in sorted(present_dims, reverse=True):
        lvl = levels[dim]
        # pour les types aster, l'ordre MED est celui des numéros de type MED croissants :
        # les mailles sont créées directement dans l'ordre attendu (tri stable)
        dim_blocks = sorted((blk for blk in blocks if blk[0] == dim), key=lambda blk: blk[1])
        nb_cells_at_dim = sum(last - first for _, _, _, _, first, last, _ in dim_blocks)
        conn_size = sum((last - first) * (nbno + 1) for _, _, _, nbno, first, last, _ in dim_blocks)

        # Tableaux medcoupling alloués une fois et remplis sur place :
        # 'mc_flat_conn' = [mc_type, node_0, node_1, ..., mc_type, ...] et ses index de début
        da_conn = medc.DataArrayInt(conn_size)
        da_index = medc.DataArrayInt(nb_cells_at_dim + 1)
        aster_ids_cur_dim = medc.DataArrayInt(nb_cells_at_dim)
        mc_flat_conn = da_conn.toNumPyArray()
        mc_conn_index = da_index.toNumPyArray()
        aster_ids = aster_ids_cur_dim.toNumPyArray()

        icell = ipos = 0
        for _, med_type, mc_type, nbno, first, last, conn in dim_blocks:
            nbc = last - first
            cells = slice(icell, icell + nbc)
            view = mc_flat_conn[ipos : ipos + nbc * (nbno + 1)].reshape(nbc, nbno + 1)
            view[:, 0] = mc_type
            # permutation Aster -> MED colonne par colonne, sans tableau intermédiaire,
            # et passage en base 0
            for col, src in enumerate(aster_to_med_conn[med_type]):
                np.subtract(conn[:, src], 1, out=view[:, col + 1])
            mc_conn_index[cells] = ipos + np.arange(nbc, dtype=np.int64) * (nbno + 1)
            # identifiants aster (1-based) et correspondance aster -> indice local
            aster_ids[cells] = np.arange(first + 1, last + 1, dtype=np.int64)
            original_to_new_cell_idx[first:last] = np.arange(icell, icell + nbc, dtype=np.int64)
            cell_topo_dim[first:last] = dim
            icell += nbc
            ipos += nbc * (nbno + 1)
        mc_conn_index[nb_cells_at_dim] = ipos

        # Instanciation et assemblage du maillage non structuré MEDCoupling
        mc_mesh_level = medc.MEDCouplingUMesh(med_name, dim)
        mc_mesh_level.setCoords(coords)
        mc_mesh_level.setConnectivity(da_conn, da_index)

        # Tri MED des mailles par type (identité en principe) et mise à jour des identifiants
        o2n = mc_mesh_level.sortCellsInMEDFileFrmt()
        o2n_per_dim[dim] = o2n
        aster_ids_cur_dim.renumberInPlace(o2n)
        mc_mesh_level.checkConsistencyLight()

        mc_mesh.setMeshAtLevel(lvl, mc_mesh_level)
        mc_mesh.setRenumFieldArr(lvl, aster_ids_cur_dim)

    # -------------------------------------------------------------------------
    # 4. TRAITEMENT DES GROUPES DE MAILLES
    # -------------------------------------------------------------------------
    groups_cells_per_dim = {dim: [] for dim in present_dims}
    # tous les groupes en un seul appel : l'accès groupe par groupe dans une collection
    # dispersée JEVEUX coûte un parcours de toute la collection
    for group_name, raw_cells in libaster._groupsOfCellsToNumpy(as_mesh).items():
        valid_mask = raw_cells > 0
        if not np.any(valid_mask):
            continue

        # Passage en base 0 pour les ids de mailles du groupe
        # Ce passage fait une copie et casse le lien avec le maillage aster
        cells_in_group = raw_cells[valid_mask] - 1
        dims = cell_topo_dim[cells_in_group]
        new_ids = original_to_new_cell_idx[cells_in_group]

        # Répartition du groupe sur chaque dimension concernée
        for dim in np.unique(dims).tolist():
            group_da = medc.DataArrayInt(new_ids[dims == dim])
            # Application de la permutation post-tri de MEDCoupling
            group_da.transformWithIndArr(o2n_per_dim[dim])
            group_da.setName(group_name)
            groups_cells_per_dim[dim].append(group_da)

    for dim, groups in groups_cells_per_dim.items():
        if groups:
            mc_mesh.setGroupsAtLevel(levels[dim], groups)

    # -------------------------------------------------------------------------
    # 5. TRAITEMENT DES GROUPES DE NŒUDS (Toujours rattachés au niveau 1)
    # -------------------------------------------------------------------------
    groups_nodes = []
    for group_name, raw_nodes in libaster._groupsOfNodesToNumpy(as_mesh).items():
        valid_mask = raw_nodes > 0
        if np.any(valid_mask):
            # Décalage 1-based (Aster) vers 0-based (MEDCoupling)
            # Ce passage fait une copie et casse le lien avec le maillage aster
            group_da = medc.DataArrayInt(raw_nodes[valid_mask] - 1)
            group_da.setName(group_name)
            groups_nodes.append(group_da)

    if groups_nodes:
        mc_mesh.setGroupsAtLevel(1, groups_nodes)

    # -------------------------------------------------------------------------
    # 6. GESTION DU PARALLÉLISME (Joints et numérotation globale)
    # -------------------------------------------------------------------------

    if as_mesh.isParallel():
        num_nodes = as_mesh.getNumberOfNodes()

        # 6.1. Numérotation globale des nœuds (taille == num_nodes)
        l2g = as_mesh.getLocalToGlobalNodeIds()
        if len(l2g) == 0:
            raise RuntimeError(f"Parallel mesh '{as_mesh.getName()}' is missing global node IDs.")

        glob_nodes_arr = np.asarray(l2g, dtype=np.int64)
        if len(glob_nodes_arr) != num_nodes:
            raise RuntimeError(
                f"Inconsistent global node numbering size for mesh '{as_mesh.getName()}': "
                f"expected {num_nodes}, got {len(glob_nodes_arr)}"
            )

        mc_mesh.setGlobalNumFieldAtLevel(1, medc.DataArrayInt(glob_nodes_arr))

        # 6.2. Extraction et validation des joints inter-domaines
        rank = MPI.ASTER_COMM_WORLD.Get_rank()
        opp_domains = as_mesh.getOppositeDomains()

        if opp_domains:
            mc_joints = medc.MEDFileJoints()

            for idx, remote in enumerate(opp_domains):
                if remote == rank:
                    raise RuntimeError(
                        f"Invalid joint on rank {rank}: remote domain cannot be itself ({remote})."
                    )

                send_corr = np.asarray(as_mesh.getSendJoint(idx), dtype=np.int64)
                recv_corr = np.asarray(as_mesh.getReceiveJoint(idx), dtype=np.int64)

                # Définition des deux joints (Send et Receive)
                recv_tuple = (f"{rank} {remote}", "Receive joint", recv_corr)
                send_tuple = (f"{remote} {rank}", "Send joint", send_corr)

                ordered_joints = (
                    [recv_tuple, send_tuple] if rank < remote else [send_tuple, recv_tuple]
                )

                for joint_name, joint_desc, corr_arr in ordered_joints:
                    corr_len = len(corr_arr)
                    if corr_len == 0:
                        continue
                    if corr_len % 2 != 0:
                        raise ValueError(
                            f"Joint '{joint_name}' correspondence array size must be even (got {corr_len})."
                        )

                    joint = medc.MEDFileJoint()
                    joint.setLocalMeshName(med_name)
                    joint.setRemoteMeshName(med_name)
                    joint.setDomainNumber(int(remote))
                    joint.setJointName(joint_name)
                    joint.setDescription(joint_desc)

                    step = medc.MEDFileJointOneStep()
                    step.pushCorrespondence(
                        medc.MEDFileJointCorrespondence(medc.DataArrayInt(corr_arr))
                    )
                    joint.pushStep(step)

                    mc_joints.pushJoint(joint)

            if mc_joints.getNumberOfJoints() > 0:
                mc_mesh.setJoints(mc_joints)

    # -------------------------------------------------------------------------
    # 7. FINALISATION DU FICHIER MEDCOUPLING
    # -------------------------------------------------------------------------

    mc_mesh.rearrangeFamilies()

    return mc_mesh
