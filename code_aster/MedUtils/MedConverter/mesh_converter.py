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


def _get_cells_geometric_properties(cells_types):
    """Query MEDCoupling to extract geometric metadata associated with each cell in the Aster mesh.

    Arguments:
        cells_types (np.ndarray): 1D array of Aster cell types (e.g., TRI3, TETRA4).

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray]:
            - cell_mc_type (np.ndarray, int64): Integer identifier of the MEDCoupling geometric type.
            - cell_topo_dim (np.ndarray, int64): Topological dimension of the cell (0, 1, 2, or 3).
            - cell_nb_nodes (np.ndarray, int64): Number of nodes defining the cell.
    """
    num_cells = len(cells_types)
    aster_to_med_types = libaster.getAsterToMedTypes()

    cell_topo_dim = np.empty(num_cells, dtype=np.int64)
    cell_nb_nodes = np.empty(num_cells, dtype=np.int64)
    cell_mc_type = np.empty(num_cells, dtype=np.int64)

    # Itération uniquement sur les types géométriques distincts présents dans le maillage
    for aster_type in np.unique(cells_types):
        if aster_type not in aster_to_med_types:
            aster_type_name = libaster.getCellTypeName(aster_type)
            raise RuntimeError(f"Unknown Aster cell type: {aster_type_name}")

        cell_med_type = aster_to_med_types[aster_type]
        mc_type = medc.MEDFileUMesh.ConvertFromMEDFileGeoType(cell_med_type)
        nb_nodes = medc.MEDCouplingMesh.GetNumberOfNodesOfGeometricType(mc_type)
        dim = medc.MEDCouplingMesh.GetDimensionOfGeometricType(mc_type)

        mask = cells_types == aster_type
        cell_mc_type[mask] = mc_type
        cell_nb_nodes[mask] = nb_nodes
        cell_topo_dim[mask] = dim

    return cell_mc_type, cell_topo_dim, cell_nb_nodes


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
    # 1. RÉCUPÉRATION DES DONNÉES BRUTES ET PROPRIÉTÉS GÉOMÉTRIQUES
    # -------------------------------------------------------------------------
    cells_types = libaster._typesToNumpy(as_mesh)
    aster_flat_conn = libaster._connectivityToNumpy(as_mesh)
    num_cells = len(cells_types)

    if num_cells == 0:
        raise RuntimeError("Cannot convert empty mesh.")

    aster_to_med_types = libaster.getAsterToMedTypes()
    aster_to_med_conn = libaster.getAsterToMedConnectivity()

    # Métadonnées vectorielles pour chaque maille (mc_type, dimension, nb_noeuds)
    cell_mc_type, cell_topo_dim, cell_nb_nodes = _get_cells_geometric_properties(cells_types)

    # 'aster_cell_start' : Tableau d'offsets (indices cumulés) indiquant l'indice de début
    # de chaque maille Aster dans le tableau plat 'aster_flat_conn'.
    aster_cell_start = np.zeros(num_cells + 1, dtype=np.int64)
    np.cumsum(cell_nb_nodes, out=aster_cell_start[1:])

    if aster_cell_start[-1] != len(aster_flat_conn):
        raise RuntimeError(
            f"MED connectivity size mismatch: expected {aster_cell_start[-1]}, got {len(aster_flat_conn)}"
        )

    # -------------------------------------------------------------------------
    # 2. COORDONNÉES NODALES ET GESTION DES NIVEAUX DE DIMENSION
    # -------------------------------------------------------------------------
    space_dim = 3 if spacedim_3d else as_mesh.getDimension()
    mc_mesh = medc.MEDFileUMesh()

    # Coordonnées spatiales tronquées à 'space_dim'
    # avec copie numpy pour casser le lien avec l'objet aster
    coords_np = as_mesh.getCoordinates().toNumpy()[:, :space_dim].copy()
    coords = medc.DataArrayDouble(coords_np)
    coords.setInfoOnComponents(["{} [INCONNU]".format(chr(ord("X") + i)) for i in range(space_dim)])

    present_dims = np.unique(cell_topo_dim).tolist()
    max_dim = max(present_dims)
    # MEDFile convention : le niveau le plus élevé (max_dim) est le niveau 0, puis -1, -2, etc.
    levels = {d: d - max_dim for d in range(max_dim, -1, -1)}

    # 'original_to_new_cell_idx' : Table globale de correspondance permettant de retrouver
    # le nouvel indice local (0-based) d'une maille dans sa dimension respective.
    original_to_new_cell_idx = np.empty(num_cells, dtype=np.int64)

    # 'o2n_per_dim' : Stocke la permutation renvoyée par MEDCoupling après tri des cellules par type
    o2n_per_dim = {}

    # -------------------------------------------------------------------------
    # 3. CRÉATION DES MAILLAGES MEDCOUPLING PAR DIMENSION
    # -------------------------------------------------------------------------

    # Il est important d'effectuer le tri selon la dimension max vers min
    for dim in sorted(present_dims, reverse=True):
        lvl = levels[dim]
        cells_ids = np.flatnonzero(cell_topo_dim == dim)
        nb_cells_at_dim = len(cells_ids)

        # Enregistrement du nouvel index local (0-based) et conservation de l'ID Aster (1-based)
        original_to_new_cell_idx[cells_ids] = np.arange(nb_cells_at_dim, dtype=np.int64)
        cells_renum = cells_ids + 1

        # Format MEDCoupling : chaque maille occupe (1 + nb_noeuds) emplacements entiers
        nodes_per_cell = cell_nb_nodes[cells_ids]
        conn_entry_sizes = nodes_per_cell + 1

        # 'mc_conn_index' : Tableau d'indexation MEDCoupling (pointeurs de début de maille)
        mc_conn_index = np.zeros(nb_cells_at_dim + 1, dtype=np.int64)
        np.cumsum(conn_entry_sizes, out=mc_conn_index[1:])

        # 'mc_flat_conn' : Tableau plat final [mc_type, node_0, node_1, ..., mc_type, ...]
        mc_flat_conn = np.empty(mc_conn_index[-1], dtype=np.int64)
        c_starts = mc_conn_index[:-1]  # Index de début de chaque maille dans 'mc_flat_conn'

        # Renseignement vectorisé des types géométriques en début de chaque maille
        mc_flat_conn[c_starts] = cell_mc_type[cells_ids]

        # Remplissage par type géométrique pour permettre le broadcast vectoriel NumPy 2D
        types_at_dim = cell_mc_type[cells_ids]
        for mc_t in np.unique(types_at_dim):
            t_mask = types_at_dim == mc_t
            t_cell_ids = cells_ids[t_mask]
            t_c_starts = c_starts[t_mask]
            n_nodes = nodes_per_cell[t_mask][0]
            aster_geo_type = cells_types[t_cell_ids[0]]

            # Ordre de permutation nodale Aster -> MED (si applicable pour cet élément)
            med_geo_type = aster_to_med_types[aster_geo_type]
            identity_perm = np.arange(n_nodes)
            nodal_perm = np.array(aster_to_med_conn[med_geo_type], dtype=np.int64)
            needs_renum = not np.array_equal(nodal_perm, identity_perm)

            # 'target_ids' (2D) : Positions cibles des nœuds dans le tableau 'mc_flat_conn'
            # Format (N_mailles, N_noeuds) via broadcasting colonne [:, None] + ligne [0, 1, ..]
            target_ids = t_c_starts[:, None] + 1 + identity_perm

            # 'source_ids' (2D) : Positions sources dans le tableau Aster 'aster_flat_conn'
            if needs_renum:
                source_ids = aster_cell_start[t_cell_ids, None] + nodal_perm
            else:
                source_ids = aster_cell_start[t_cell_ids, None] + identity_perm

            # Transfert mémoire groupé en C et décalage base 1 (Aster) -> base 0 (MED)
            mc_flat_conn[target_ids] = aster_flat_conn[source_ids] - 1

        # Instanciation et assemblage du maillage non structuré MEDCoupling
        mc_mesh_level = medc.MEDCouplingUMesh(med_name, dim)
        mc_mesh_level.setCoords(coords)
        mc_mesh_level.setConnectivity(
            medc.DataArrayInt(mc_flat_conn), medc.DataArrayInt(mc_conn_index)
        )

        aster_ids_cur_dim = medc.DataArrayInt(cells_renum)

        # Tri MED des mailles par type et mise à jour des identifiants Aster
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
    for group_name in as_mesh.getGroupsOfCells():
        raw_cells = libaster._groupOfCellsToNumpy(as_mesh, group_name)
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
    for group_name in as_mesh.getGroupsOfNodes():
        raw_nodes = libaster._groupOfNodesToNumpy(as_mesh, group_name)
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
