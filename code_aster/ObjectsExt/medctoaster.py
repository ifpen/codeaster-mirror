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

import os
import libaster
import numpy as np
from collections import OrderedDict

from ..Messages import UTMESS
from ..Utilities import MPI, Timer, no_new_attributes
from ..Utilities import medcoupling as medc


class MEDCouplingMeshHelper:
    """This object extracts properties from a medcoupling mesh as expected
    to create or manipulate a code_aster mesh.
    """

    _mc_mesh = _mesh_name = _file_name = _space_dim = _timer = None
    _coords = _groups_of_cells = _groups_of_nodes = _aster_flat_conn = None
    _cell_nb_nodes = _cell_types = None
    # For parallel meshes
    _domains = _djoints = _nodesOwner = _gNodesNumbering = None
    # For incomplete meshes
    _node_range = _cell_range = _cell_family = _node_family = _families = None

    __setattr__ = no_new_attributes(object.__setattr__)

    def __init__(self):
        self._mc_mesh = None
        self._mesh_name = ""
        self._file_name = ""
        self._space_dim = 0
        self._coords = None
        self._groups_of_cells = OrderedDict()
        self._groups_of_nodes = OrderedDict()
        self._aster_flat_conn = np.empty(0, dtype=np.int64)
        self._cell_nb_nodes = np.empty(0, dtype=np.int64)
        self._cell_types = np.empty(0, dtype=np.int64)
        # for the joints
        self._domains = []
        self._djoints = {}
        self._nodesOwner = []
        self._gNodesNumbering = []
        # for incomplete
        self._node_range = []
        self._cell_range = []
        self._cell_family = []
        self._node_family = []
        self._families = {}
        # timer
        self._timer = Timer(title="medcoupling conversion")

    def setMedCouplingMesh(self, mc_mesh):
        """Define the medcoupling mesh to be converted.

        Arguments:
            mc_mesh (medc.MEDFileUMesh): medcoupling mesh object.
        """
        self._mc_mesh = mc_mesh
        self._mesh_name = mc_mesh.getName()

    def readMedFile(self, path: str, mesh_name: str = None):
        """Define the medcoupling mesh by reading a MED file.

        Arguments:
            path (Path|str): Path to the med file.
            mesh_name (str): Name of the mesh to be read from file.
        """
        self.setMedCouplingMesh(medc.MEDFileUMesh(os.fspath(path), mesh_name))
        self._file_name = path

    def buildMesh(self, as_mesh, verbose=0):
        """Convert the MEDCoupling mesh.

        Arguments:
            as_mesh (Mesh|ParallelMesh|IncompleteMesh): The Mesh object to be filled.
            verbose (int): Verbosity between 0 (a few details) to 2 (more verbosy).

        Returns:
            Mesh: The same Mesh/ParallelMesh object completed.
        """
        assert as_mesh.getDimension() == 0, "the mesh object is not empty"
        if self._file_name:
            minversion = "3.0.0" if as_mesh.isIncomplete() else "2.0.0"
            check_medfile_version(self._file_name, minversion)

        if verbose > 0:
            UTMESS("I", "MED_10", valk=self.name)
        timer = self._timer
        with timer("medcoupling parsing"):
            self.parse()
        if verbose & 4:
            self.debugPrint()
        with timer("nodes, connectivity"):
            libaster._initDefinition(
                as_mesh,
                max(self._space_dim, 2),
                self.coordinates,
                self.connectivity,
                self.cellsdim,
                self.types,
            )

        if not as_mesh.isIncomplete():
            with timer("groups of cells"):
                libaster._setGroupsOfCells(as_mesh, self.groupsOfCells)

            with timer("groups of nodes"):
                libaster._setGroupsOfNodes(as_mesh, self.groupsOfNodes)

        else:
            with timer("families"):
                as_mesh._setNodeFamily(self._node_family)
                as_mesh._setCellFamily(self._cell_family)
                for famId, famVal in self._families.items():
                    as_mesh._addFamily(famId, famVal)

        if as_mesh.isParallel():
            with timer("creating joints"):
                as_mesh._create_joints(
                    self.domains, self.globalNodeIds, self.nodesOwner, [], self.getAllJoints(), 1
                )

        with timer("completion"):
            if not as_mesh.isIncomplete():
                as_mesh._endDefinition()
            else:
                as_mesh._setNodeRange(self._node_range)
                as_mesh._setCellRange(self._cell_range)

        as_mesh.setTitle(self.name)

        # cheat code for debugging and detailed time informations: 1989
        with timer("show details"):
            as_mesh.show(verbose & 3)
        if verbose & 4:
            print(repr(timer), flush=True)
        return as_mesh

    def debugPrint(self):
        """Print internal content for debugging."""

        def _info_grp(groups, label):
            if not groups:
                return
            names, groups = groups
            cumsize = sum(map(len, groups))
            minsize = min(map(len, groups))
            meansize = cumsize / len(groups)
            maxsize = max(map(len, groups))
            etc = "..." if len(groups) > 10 else ""
            print(f"+ number of groups of {label}: {len(groups)}, first 10: {names[:10]}{etc}")
            print(f"+ cumsize of groups of {label}: {cumsize}")
            print(f"+ size of groups of {label} (min/mean/max): {minsize}/{meansize:.1f}/{maxsize}")

        print(f"+ mesh name: {self.name}")
        print(f"+ number of cells: {self.numberOfCells}")
        print(f"+ number of nodes: {self.numberOfNodes}")
        _info_grp(list(zip(*self.groupsOfCells.items())), "cells")
        _info_grp(list(zip(*self.groupsOfNodes.items())), "nodes")
        print(f"+ domains: {self.domains}")
        for key, jts in self._djoints.items():
            print(f"+ joints: {key}, size {len(jts)}: {jts[:10]}...")
        print(f"+ number of joints: {len(self._djoints) // 2}", flush=True)

    def parse(self):
        """Walk the medcoupling mesh to extract informations."""

        mc_mesh = self._mc_mesh
        self._space_dim = mc_mesh.getSpaceDimension()

        # ---------------------------------------------------------------------
        # COORDONNEES
        # ---------------------------------------------------------------------
        nb_nodes = mc_mesh.getNumberOfNodes()
        coords_raw = mc_mesh.getCoords().toNumPyArray().reshape(nb_nodes, self._space_dim)
        self._coords = np.zeros((nb_nodes, 3), dtype=np.float64)
        self._coords[:, : self._space_dim] = coords_raw

        conn_blocks = []
        types_blocks = []
        nb_nodes_blocks = []

        _groups_of_cells = {}
        _groups_of_nodes = {}
        level_cell_shift = 0

        # Récupération des tables de correspondance Aster <-> MED
        med_to_aster_types = libaster.getMedToAsterTypes()
        med_to_aster_conn = libaster.getMedToAsterConnectivity()
        mc_to_aster_types = {
            medc.MEDFileUMesh.ConvertFromMEDFileGeoType(med_t): aster_t
            for med_t, aster_t in med_to_aster_types.items()
        }

        # ---------------------------------------------------------------------
        # CONNECTIVITE
        # ---------------------------------------------------------------------
        for level in sorted(mc_mesh.getNonEmptyLevels(), reverse=False):
            mc_mesh_level = mc_mesh[level]
            num_cells_level = mc_mesh_level.getNumberOfCells()
            if num_cells_level == 0:
                continue

            # Tableaux plats de connectivité MEDCoupling (Zero-Copy)
            # mc_flat_conn est structuré en : [mc_type_0, node_0, node_1, ..., mc_type_1, ...]
            mc_flat_conn = mc_mesh_level.getNodalConnectivity().toNumPyArray()
            mc_conn_index = mc_mesh_level.getNodalConnectivityIndex().toNumPyArray()

            c_starts = mc_conn_index[:-1]
            mc_types_per_cell = mc_flat_conn[c_starts]
            unique_mc_types = np.unique(mc_types_per_cell).tolist()
            # Tri des types géométriques selon l'ordre strict attendu par Aster (croissant)
            unique_mc_types.sort(key=mc_to_aster_types.get)

            # Table de correspondance : med_cell_idx -> aster_cell_idx_in_level
            med_to_aster_local = np.empty(num_cells_level, dtype=np.int64)
            cur_local_idx = 0

            for mc_type in unique_mc_types:
                med_geo_type = medc.MEDFileUMesh.ConvertToMEDFileGeoType(mc_type)
                aster_geo_type = med_to_aster_types[med_geo_type]
                nb_nodes = medc.MEDCouplingUMesh.GetNumberOfNodesOfGeometricType(mc_type)
                nodal_perm = np.array(med_to_aster_conn[med_geo_type], dtype=np.int64)
                identity_perm = np.arange(nb_nodes)

                cell_mask = np.flatnonzero(mc_types_per_cell == mc_type)
                n_cells_type = len(cell_mask)
                if n_cells_type == 0:
                    continue

                # Enregistrement de la permutation locale
                med_to_aster_local[cell_mask] = np.arange(
                    cur_local_idx, cur_local_idx + n_cells_type, dtype=np.int64
                )
                cur_local_idx += n_cells_type

                # Indices cibles dans mc_flat_conn :
                # + 1 saute le type géométrique stocké au début de chaque cellule dans mc_flat_conn
                type_c_starts = c_starts[cell_mask]
                needs_renum = not np.array_equal(nodal_perm, identity_perm)

                if needs_renum:
                    source_ids = type_c_starts[:, None] + 1 + nodal_perm
                else:
                    source_ids = type_c_starts[:, None] + 1 + identity_perm

                # Connectivité nodale convertie en base-1 (Aster)
                conn_type = mc_flat_conn[source_ids] + 1

                conn_blocks.append(conn_type.ravel())
                types_blocks.append(np.full(n_cells_type, aster_geo_type, dtype=np.int64))
                nb_nodes_blocks.append(np.full(n_cells_type, nb_nodes, dtype=np.int64))

            # -----------------------------------------------------------------
            # GROUPES DE MAILLES DU NIVEAU
            # -----------------------------------------------------------------
            with self._timer(". store groups of cells"):
                groups_cells = mc_mesh.getGroupsOnSpecifiedLev(level)
                for group_name in groups_cells:
                    if len(group_name) > 24:
                        UTMESS("A", "MED_7", valk=group_name)
                        continue

                    group_da = mc_mesh.getGroupArr(level, group_name)
                    if group_da is None or group_da.getNumberOfTuples() == 0:
                        continue

                    grp_med_indices = group_da.toNumPyArray()

                    # Mapping vectorisé MED -> Aster + Passage en base-1 global
                    grp_aster_indices = med_to_aster_local[grp_med_indices] + (1 + level_cell_shift)
                    _groups_of_cells.setdefault(group_name, []).append(grp_aster_indices)

            level_cell_shift += num_cells_level

        # ---------------------------------------------------------------------
        # GROUPES DE NOEUDS
        # ---------------------------------------------------------------------
        with self._timer(". store groups of nodes"):
            groups_nodes = mc_mesh.getGroupsOnSpecifiedLev(1)
            for group_name in groups_nodes:
                if len(group_name) > 24:
                    UTMESS("A", "MED_7", valk=group_name)
                    continue

                group_da = mc_mesh.getGroupArr(1, group_name)
                if group_da is None or group_da.getNumberOfTuples() == 0:
                    continue

                # 0-based -> 1-based Aster
                arr = group_da.toNumPyArray() + 1
                _groups_of_nodes.setdefault(group_name, []).append(arr)

        with self._timer(". pack arrays"):
            self._aster_flat_conn = (
                np.concatenate(conn_blocks) if conn_blocks else np.empty(0, dtype=np.int64)
            )
            self._cell_types = (
                np.concatenate(types_blocks) if types_blocks else np.empty(0, dtype=np.int64)
            )
            self._cell_nb_nodes = (
                np.concatenate(nb_nodes_blocks) if nb_nodes_blocks else np.empty(0, dtype=np.int64)
            )

            # Groupes selon leur stockage global
            assert len(self._groups_of_nodes) == 0
            assert len(self._groups_of_cells) == 0
            for name in mc_mesh.getGroupsNames():
                if name in _groups_of_nodes:
                    v = _groups_of_nodes[name]
                    if len(v) > 1:
                        items = np.concatenate(v)
                    else:
                        items = v[0]
                    self._groups_of_nodes[name] = items
                if name in _groups_of_cells:
                    v = _groups_of_cells[name]
                    if len(v) > 1:
                        items = np.concatenate(v)
                    else:
                        items = v[0]
                    self._groups_of_cells[name] = items

        # ---------------------------------------------------------------------
        # JOINTS
        # ---------------------------------------------------------------------
        with self._timer("extracting joints"):
            self.extract_joints()

        # ---------------------------------------------------------------------
        # FAMILIES for incomplete meshes
        # ---------------------------------------------------------------------
        with self._timer("extracting families"):
            pass

    def extract_joints(self):
        """Extract informations about joints between domains."""
        # _testrank is reserved for testcases, only with one process
        rank = MPI.ASTER_COMM_WORLD.Get_rank()
        self._nodesOwner = np.ones(self._mc_mesh.getNumberOfNodes(), np.int64) * rank
        domains = set()
        self._djoints = {}
        mc_joints = self._mc_mesh.getJoints()
        if mc_joints:
            for joint_name in mc_joints.getJointsNames():
                joint = mc_joints.getJointWithName(joint_name)
                remote = joint.getDomainNumber()
                # assert remote < size and remote != rank # only in parallel!
                domains.add(remote)
                d_in, d_out = [int(i) for i in joint_name.split()]
                assert rank in (
                    d_in,
                    d_out,
                ), f"inconsistent domains: {rank} not in ({d_in}, {d_out})"
                key = ("R" if d_in == rank else "E") + f"{remote:x}".upper()
                assert joint.getNumberOfSteps() == 1, "unexpected value"
                assert joint[0].getNumberOfCorrespondences() == 1, "unexpected value"
                values = joint[0][0].getCorrespondence().toNumPyArray().ravel()
                self._djoints[key] = values.tolist()
                if d_in == rank:
                    values.shape = (len(values) // 2, 2)
                    self._nodesOwner[values[:, 0] - 1] = -1

        self._domains = sorted(domains)
        glob_num_nodes = self._mc_mesh.getGlobalNumFieldAtLevel(1)
        if glob_num_nodes:
            self._gNodesNumbering = glob_num_nodes.toNumPyArray().tolist()

    def getAllJoints(self):
        """Return the definition of all the joints.

        Returns:
            list[list[int]]: Contains the definition of the joints E/R for the
            first domain, E/R for the second, etc. (`2 * number of domains`
            lists of integers).
        """
        if not self._domains:
            return []
        retlist = []
        for dom in self._domains:
            for typ in "ER":
                key = f"{typ}{dom:x}".upper()
                retlist.append(self._djoints[key])
        return retlist

    @property
    def domains(self):
        """list[int]: List of the remote domains."""
        return self._domains

    @property
    def globalNodeIds(self):
        """list[int]: List of the global number of each node."""
        return self._gNodesNumbering

    @property
    def nodesOwner(self):
        """list[int]: List of the owner of each node."""
        return self._nodesOwner

    @property
    def mesh(self):
        """medc.MEDFileUMesh: The medcoupling mesh."""
        return self._mc_mesh

    @property
    def name(self):
        """str: The mesh name."""
        return self._mesh_name

    @property
    def numberOfNodes(self):
        """int: Number of nodes."""
        return self._coords.shape[0]

    @property
    def numberOfCells(self):
        """int: Number of cells."""
        return len(self._cell_nb_nodes)

    @property
    def coordinates(self):
        """list[float]: List of coordinates of each node."""
        return self._coords.ravel()

    @property
    def connectivity(self):
        """list[list[int]]: Connectivity as a list of lists."""
        return self._aster_flat_conn

    @property
    def cellsdim(self):
        """array[int]: Number of nodes for each cell."""
        return self._cell_nb_nodes

    @property
    def types(self):
        """array[int]: Cell type for each cell."""
        return self._cell_types

    @property
    def groupsOfCells(self):
        """dict: Dict of cells contained in each group of cells."""
        return self._groups_of_cells

    @property
    def groupsOfNodes(self):
        """dict: Dict of nodes contained in each group of nodes."""
        return self._groups_of_nodes


def check_medfile_version(file_name, min_vers):
    """Check MED file version.

    Arguments:
        file_name (str): Path to the MED file.
        min_vers (str): Minimal required version (ex.: 3.0.0).
    """

    def _vers2tupl(verstr):
        res = []
        for i in verstr.split("."):
            try:
                num = int(i)
            except ValueError:
                num = i
            res.append(num)
        return tuple(res)

    med_vers_min = _vers2tupl(min_vers)
    med_vers_num = _vers2tupl(medc.MEDFileVersionOfFileStr(file_name))
    if med_vers_num < med_vers_min:
        UTMESS("F", "MED_20", valk=(min_vers, medc.MEDFileVersionOfFileStr(file_name)))
