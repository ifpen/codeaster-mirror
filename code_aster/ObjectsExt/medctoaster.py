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

# Conversion d'un maillage medcoupling (MEDFileUMesh) en maillage code_aster :
#   1. parse() / parse_incomplete() extraient du maillage medcoupling les noeuds, les
#      mailles (par blocs d'un même type, rangés dans l'ordre des types code_aster) et
#      les familles ;
#   2. les groupes sont reconstruits à partir des familles (une entité appartient à une
#      seule famille, une famille porte zéro ou plusieurs groupes) ;
#   3. buildMesh() remplit directement les objets JEVEUX du maillage.
# Conventions MED : familles > 0 pour les noeuds, < 0 pour les mailles, 0 = aucun groupe ;
# niveau 1 = noeuds, niveaux 0, -1, -2 = mailles de dimension maximale, puis inférieures.


class MEDCouplingMeshHelper:
    """This object extracts properties from a medcoupling mesh as expected
    to create or manipulate a code_aster mesh.
    """

    _mc_mesh = _mesh_name = _file_name = _space_dim = _timer = None
    _coords = _nb_nodes = _groups_of_cells = _groups_of_nodes = _cell_blocks = None
    _cell_nb_nodes = _cell_types = _owns_mesh = None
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
        # sources (vues sur le maillage medcoupling) libérées après la conversion
        self._coords = None
        self._cell_blocks = []
        self._owns_mesh = False
        self._nb_nodes = 0
        self._groups_of_cells = OrderedDict()
        self._groups_of_nodes = OrderedDict()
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

    def readMedFile(self, path: str, mesh_name: str = None, partial: bool = False):
        """Define the medcoupling mesh by reading a MED file.

        Arguments:
            path (Path|str): Path to the med file.
            mesh_name (str): Name of the mesh to be read from file.
            partial (bool): If *True*, the mesh is not loaded here: only the part
                assigned to the current process will be read during the conversion
                (for an IncompleteMesh, *mesh_name* is then mandatory).
        """
        path = os.fspath(path)
        if partial:
            assert mesh_name, "the mesh name is required for a partial reading"
            self._mesh_name = mesh_name
        else:
            self.setMedCouplingMesh(medc.MEDFileUMesh(path, mesh_name))
        self._file_name = path
        # le maillage medcoupling lu ici peut être libéré dès la fin de la conversion
        self._owns_mesh = True

    def buildMesh(self, as_mesh, verbose=0):
        """Convert the MEDCoupling mesh.

        Arguments:
            as_mesh (Mesh|ParallelMesh|IncompleteMesh): The Mesh object to be filled.
            verbose (int): Verbosity between 0 (a few details) to 2 (more verbosy).

        Returns:
            Mesh: The same Mesh/ParallelMesh object completed.
        """
        if as_mesh.getDimension() != 0:
            # exception testée dans mesh001a
            raise RuntimeError("the mesh object is not empty")
        if self._file_name:
            minversion = "3.0.0" if as_mesh.isIncomplete() else "2.0.0"
            check_medfile_version(self._file_name, minversion)

        if verbose > 0:
            UTMESS("I", "MED_10", valk=self.name)
        timer = self._timer
        # 1. lecture des entités du maillage medcoupling
        with timer("medcoupling parsing"):
            if as_mesh.isIncomplete():
                self.parse_incomplete()
            else:
                self.parse()
        if verbose & 4:
            self.debugPrint()
        # 2. coordonnées et connectivité
        with timer("nodes, connectivity"):
            # remplissage direct des objets du maillage, sans tableau intermédiaire ;
            # JEVEUX peut déplacer ses objets : aucun appel à JEVEUX ne doit avoir lieu
            # entre l'allocation et la fin du remplissage
            med_to_aster_conn = libaster.getMedToAsterConnectivity()
            coords, connect = libaster._allocateDefinition(
                as_mesh, max(self._space_dim, 2), self.numberOfNodes, self.cellsdim, self.types
            )
            self._fill_definition(coords, connect, med_to_aster_conn)
            del coords, connect
            self._release_sources()

        # 3. groupes ; un IncompleteMesh reçoit à la place les familles et leurs groupes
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
                as_mesh._setLocalToGlobalNodeIds(self.globalNodeIds)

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
        with self._timer(". nodes"):
            nb_nodes = mc_mesh.getNumberOfNodes()
            self._set_nodes(mc_mesh.getCoords(), _family_field(mc_mesh, 1, nb_nodes))
        with self._timer(". cells"):
            self._set_cells(mc_mesh)
        with self._timer(". groups"):
            self._set_groups()
        with self._timer("extracting joints"):
            self.extract_joints()

    def parse_incomplete(self):
        """Read from the MED file the part of the mesh assigned to the current process.

        Used for an IncompleteMesh: the nodes and then the cells of each geometric type
        are split into contiguous blocks over the processes. The connectivity refers to
        the global node ids (numbering of the file) and the groups are described by
        the families.
        """
        # Contrairement à parse(), le maillage complet n'est jamais chargé : chaque
        # processus ne lit que sa tranche de noeuds et, pour chaque type géométrique,
        # sa tranche de mailles (même découpage que splitEntitySet côté C++).
        assert self._file_name, "an incomplete mesh can only be read from a MED file"
        path, name = self._file_name, self._mesh_name
        rank = MPI.ASTER_COMM_WORLD.Get_rank()
        nbprocs = MPI.ASTER_COMM_WORLD.Get_size()
        types_by_level, _, space_dim, nb_nodes_glob = medc.GetUMeshGlobalInfo(path, name)
        self._space_dim = space_dim

        with self._timer(". nodes"):
            start, nbno = split_entity_set(nb_nodes_glob, rank, nbprocs)
            coords, _, node_fam, _, _ = medc.MEDFileUMesh.LoadPartCoords(
                path, name, -1, -1, [""] * space_dim, start, start + nbno
            )
            self._set_nodes(coords, _to_int64(node_fam, nbno))
            self._node_range = [start, start + nbno]
            # medcoupling ne permet pas de lire partiellement une éventuelle numérotation
            # globale des noeuds : on retient leur rang dans le fichier (base 0), qui est
            # aussi celui de la connectivité.
            self._gNodesNumbering = np.arange(start, start + nbno, dtype=np.int64)

        # tranche de mailles de chaque type géométrique, dans l'ordre code_aster
        mc_to_aster_types = _medc_to_aster_types()
        all_types = [(mc_type, nbcells) for level in types_by_level for mc_type, nbcells in level]
        all_types.sort(key=lambda item: mc_to_aster_types[item[0]])
        mc_types = []
        slices = []
        self._cell_range = []
        cum_cells = 0
        for mc_type, nbcells in all_types:
            start, nbma = split_entity_set(nbcells, rank, nbprocs)
            mc_types.append(mc_type)
            slices.extend([start, start + nbma, 1])
            self._cell_range.append([cum_cells + start, cum_cells + start + nbma])
            cum_cells += nbcells

        with self._timer(". cells"):
            part = medc.MEDFileUMesh.LoadConnectivityOnlyPartOf(path, name, mc_types, slices)
            # conservé jusqu'au remplissage du maillage (les blocs de mailles sont des vues)
            self._mc_mesh = part
            self._owns_mesh = True
            self._set_cells(part)

        # groupes portés par chaque famille (noeuds > 0, mailles < 0)
        with self._timer(". families"):
            fam_ids = _family_ids(part).values()
            self._families = {fam_id: [] for fam_id in fam_ids if fam_id != 0}
            for name, group_fam_ids in _group_family_ids(part).items():
                if len(name) > 24:
                    continue
                for fam_id in group_fam_ids:
                    if fam_id != 0:
                        self._families[fam_id].append(name)

    def _set_nodes(self, coords, families):
        """Store the coordinates and the families of the nodes.

        Arguments:
            coords (medc.DataArrayDouble): Coordinates (in space dimension).
            families (array[int]): Family of each node.
        """
        self._nb_nodes = coords.getNumberOfTuples()
        self._coords = coords.toNumPyArray().reshape(self._nb_nodes, self._space_dim)
        self._node_family = families

    def _set_cells(self, mc_mesh):
        """Walk the cells of all levels by type, in the order of code_aster cell types.

        Cells are sorted by code_aster cell type, which is also the order of
        increasing dimensions. Types, number of nodes and family of each cell are
        stored; the connectivity is kept as views to be converted by
        `_fill_definition()`.

        Arguments:
            mc_mesh (medc.MEDFileUMesh): medcoupling mesh (coordinates are not used).
        """
        mc_to_aster_types = _medc_to_aster_types()
        # un bloc par type géométrique et par niveau, trié dans l'ordre des types aster
        blocks = []
        for level in mc_mesh.getNonEmptyLevels():
            blocks.extend(_cell_blocks(mc_mesh, level))
        blocks.sort(key=lambda blk: mc_to_aster_types[blk[0]])
        self._cell_blocks = blocks

        # description maille par maille, dans l'ordre des blocs : c'est la numérotation
        # des mailles du maillage code_aster
        nb_cells = sum(len(fam) for _, _, fam in blocks)
        self._cell_types = np.empty(nb_cells, np.int64)
        self._cell_nb_nodes = np.empty(nb_cells, np.int64)
        self._cell_family = np.empty(nb_cells, np.int64)
        icell = 0
        for mc_type, conn, fam in blocks:
            cells = slice(icell, icell + len(fam))
            self._cell_types[cells] = mc_to_aster_types[mc_type]
            self._cell_nb_nodes[cells] = conn.shape[1]
            self._cell_family[cells] = fam
            icell += len(fam)

    def _fill_definition(self, coords, connect, med_to_aster_conn):
        """Fill the coordinates and the connectivity of the mesh.

        Arguments:
            coords (array[float]): Coordinates to fill (shape: number of nodes x 3).
            connect (array[int]): Flat connectivity to fill.
            med_to_aster_conn (dict): Nodes permutation for each MED cell type.
        """
        # code_aster stocke toujours 3 coordonnées : compléter par des zéros
        coords[:, : self._space_dim] = self._coords
        coords[:, self._space_dim :] = 0.0
        # les blocs sont écrits à la suite, dans l'ordre de numérotation des mailles
        ipos = 0
        for mc_type, conn, _ in self._cell_blocks:
            nbc, nbno = conn.shape
            med_type = medc.MEDFileUMesh.ConvertToMEDFileGeoType(mc_type)
            out = connect[ipos : ipos + conn.size].reshape(nbc, nbno)
            # renumérotation des noeuds de chaque maille, écrite directement dans le
            # maillage ("clip" évite une copie intermédiaire), puis passage en base 1
            np.take(conn, med_to_aster_conn[med_type], axis=1, out=out, mode="clip")
            out += 1
            ipos += conn.size

    def _release_sources(self):
        """Release the views on the medcoupling mesh, and this mesh if it was read here."""
        self._coords = None
        self._cell_blocks = []
        if self._owns_mesh:
            self._mc_mesh = None

    def _set_groups(self):
        """Build the groups of nodes and cells from the families."""
        # un groupe est la réunion des entités de ses familles : on indexe une fois les
        # entités par famille, puis chaque groupe est une concaténation de tranches
        mc_mesh = self._mc_mesh
        node_groups = set(mc_mesh.getGroupsOnSpecifiedLev(1))
        cell_groups = set()
        for level in mc_mesh.getNonEmptyLevels():
            cell_groups.update(mc_mesh.getGroupsOnSpecifiedLev(level))
        # un même nom peut désigner un groupe de noeuds et un groupe de mailles
        node_index = _FamilyIndex(self._node_family) if node_groups else None
        cell_index = _FamilyIndex(self._cell_family) if cell_groups else None
        group_fam_ids = _group_family_ids(mc_mesh)
        # on conserve l'ordre des groupes du fichier
        for name in mc_mesh.getGroupsNames():
            if name not in node_groups and name not in cell_groups:
                continue
            if len(name) > 24:
                UTMESS("A", "MED_7", valk=name)
                continue
            fam_ids = group_fam_ids[name]
            for groups, index, on_level in (
                (self._groups_of_nodes, node_index, name in node_groups),
                (self._groups_of_cells, cell_index, name in cell_groups),
            ):
                if on_level:
                    ids = index.select(fam_ids)
                    if len(ids) > 0:
                        groups[name] = ids
        # les familles ne servent plus pour un maillage complet
        self._node_family = np.empty(0, dtype=np.int64)
        self._cell_family = np.empty(0, dtype=np.int64)

    def extract_joints(self):
        """Extract informations about joints between domains."""
        # Pour un maillage partitionné : chaque joint relie le domaine courant à un domaine
        # voisin et donne les couples (noeud local, noeud distant) partagés. Le joint
        # « d_in d_out » est un joint de réception (R) si le domaine courant est d_in,
        # d'émission (E) sinon. Les noeuds reçus appartiennent au domaine voisin : leur
        # propriétaire est marqué -1.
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
        # pour chaque domaine voisin, par numéro croissant : joint E puis joint R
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
        return self._nb_nodes

    @property
    def numberOfCells(self):
        """int: Number of cells."""
        return len(self._cell_nb_nodes)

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


def split_entity_set(nb_entities, rank, nbprocs):
    """Split a set of entities into contiguous blocks over the processes.

    Same splitting as `splitEntitySet` used by the C++ MED reader: each process
    gets `nb_entities // nbprocs` entities, the last one gets the remainder.

    Arguments:
        nb_entities (int): Total number of entities.
        rank (int): Rank of the current process.
        nbprocs (int): Number of processes.

    Returns:
        tuple(int, int): Index of the first entity (0-based) and number of entities
        assigned to the current process.
    """
    nb_local = nb_entities // nbprocs
    start = rank * nb_local
    if rank == nbprocs - 1:
        nb_local = nb_entities - start
    return start, nb_local


def _family_ids(mc_mesh):
    """Return the id of each family.

    Arguments:
        mc_mesh (medc.MEDFileUMesh): medcoupling mesh.

    Returns:
        dict: Id of each family name.
    """
    names = mc_mesh.getFamiliesNames()
    return dict(zip(names, mc_mesh.getFamiliesIds(names)))


def _group_family_ids(mc_mesh):
    """Return the ids of the families of each group.

    Arguments:
        mc_mesh (medc.MEDFileUMesh): medcoupling mesh.

    Returns:
        dict: List of the family ids for each group name.
    """
    # getFamiliesIdsOnGroup et getGroupsOnFamily parcourent toutes les familles à chaque
    # appel (coût quadratique avec beaucoup de groupes) : on passe par les noms
    fam_ids = _family_ids(mc_mesh)
    return {
        name: [fam_ids[fam] for fam in mc_mesh.getFamiliesOnGroup(name)]
        for name in mc_mesh.getGroupsNames()
    }


def _to_int64(array, size):
    """Convert a medcoupling array of integers, zeros if it does not exist.

    Arguments:
        array (medc.DataArrayInt64|None): medcoupling array.
        size (int): Expected size.

    Returns:
        array[int]: NumPy array (without copy if already of int64 type).
    """
    if array is None:
        return np.zeros(size, dtype=np.int64)
    # toNumPyArray partage la mémoire et la rend à numpy si le tableau medcoupling est
    # détruit : pas de copie nécessaire
    return array.toNumPyArray().astype(np.int64, copy=False).ravel()


def _family_field(mc_mesh, level, size):
    """Return the families of the entities of a level, zeros if not defined.

    Arguments:
        mc_mesh (medc.MEDFileUMesh): medcoupling mesh.
        level (int): Level (1 for nodes, 0, -1... for cells).
        size (int): Number of entities on this level.

    Returns:
        array[int]: Family of each entity.
    """
    return _to_int64(mc_mesh.getFamilyFieldAtLevel(level), size)


class _FamilyIndex:
    """Index of entities by family to extract groups efficiently.

    Arguments:
        families (array[int]): Family of each entity.
    """

    def __init__(self, families):
        # _order : entités triées par famille (tri stable : chaque famille forme une
        # tranche contiguë, rangée par numéro croissant) ;
        # _bounds : tranche [début, fin) de chaque famille dans _order
        self._order = np.empty(0, dtype=np.int64)
        self._bounds = {}
        if len(families) == 0:
            return
        # Le tri et le comptage se font sur un indice « dense » : la position de la
        # famille de chaque entité dans fam_ids, entre 0 et len(fam_ids) - 1 (les numéros
        # MED peuvent être négatifs et ne commencent pas à 0).
        # span : nombre d'entiers entre le plus petit et le plus grand numéro de famille,
        # en général petit (familles peu nombreuses, numérotées de façon presque contiguë).
        fmin = int(families.min())
        span = int(families.max()) - fmin + 1
        if span <= 2**16:
            # Cas courant : fam_ids = tous les entiers de fmin à fmax et
            # dense = families - fmin, sans tri. Les numéros sans entité ont un effectif
            # nul et sont écartés de _bounds. Le seuil 2**16 borne la taille de fam_ids
            # et de counts, et garantit que dense tient sur 16 bits (voir plus bas).
            fam_ids = np.arange(fmin, fmin + span)
            dense = families - fmin
        else:
            # Numéros très dispersés : np.unique ne garde que les numéros présents
            # (coûteux : il trie toutes les entités).
            fam_ids, dense = np.unique(families, return_inverse=True)
        # dense est stocké dans le plus petit entier non signé suffisant : uint8 jusqu'à
        # 256 familles, uint16 jusqu'à 2**16, uint32 au-delà. Sur 8 ou 16 bits, le tri
        # stable de numpy est un tri radix, linéaire, ~10 fois plus rapide qu'en 64 bits
        # (3,5 M d'entités : 40 ms au lieu de 500 ms).
        dense = dense.astype(np.min_scalar_type(len(fam_ids) - 1))
        self._order = np.argsort(dense, kind="stable")
        # effectif de chaque famille, d'où les bornes de sa tranche dans _order
        counts = np.bincount(dense, minlength=len(fam_ids))
        ends = np.cumsum(counts)
        self._bounds = {
            fid: (end - count, end)
            for fid, count, end in zip(fam_ids.tolist(), counts.tolist(), ends.tolist())
            if count > 0
        }

    def select(self, fam_ids):
        """Return the entities that belong to some families.

        Arguments:
            fam_ids (list[int]): Family ids.

        Returns:
            array[int]: Sorted ids of the entities (1-based).
        """
        parts = [self._order[slice(*self._bounds[fid])] for fid in fam_ids if fid in self._bounds]
        if not parts:
            return np.empty(0, dtype=np.int64)
        if len(parts) == 1:
            # déjà rangée par numéro croissant
            return parts[0] + 1
        # plusieurs familles : les tranches sont triées séparément, il faut retrier
        ids = np.concatenate(parts)
        ids.sort()
        ids += 1
        return ids


def _medc_to_aster_types():
    """Return the correspondence between medcoupling and code_aster cell types.

    Returns:
        dict: code_aster cell type for each medcoupling geometric type.
    """
    return {
        medc.MEDFileUMesh.ConvertFromMEDFileGeoType(med_t): aster_t
        for med_t, aster_t in libaster.getMedToAsterTypes().items()
    }


def _cell_blocks(mc_mesh, level):
    """Return the cells of a level by geometric type, without copy.

    In a MEDFileUMesh, the cells of a level are sorted by geometric type (MED
    convention), so each type is a contiguous block. The storage of the mesh is
    used as is: by type for a mesh read from a file, as a MEDCouplingUMesh for a
    mesh built in memory (a conversion would copy the connectivity).

    Arguments:
        mc_mesh (medc.MEDFileUMesh): medcoupling mesh.
        level (int): Level of the cells (0, -1...).

    Returns:
        list[tuple]: For each type: medcoupling type, MED connectivity (0-based,
        shape: number of cells x number of nodes), family of each cell.
    """
    blocks = []
    # maillage lu dans un fichier : stockage par type, une connectivité par type
    try:
        parts = mc_mesh.getDirectUndergroundSingleGeoTypeMeshes(level)
    except medc.InterpKernelException:
        parts = None
    if parts is not None:
        types = [part.getCellModelEnum() for part in parts]
        sizes = [part.getNumberOfCells() for part in parts]
        conns = [part.getNodalConnectivity().toNumPyArray() for part in parts]
    else:
        # maillage construit en mémoire (MEDCouplingUMesh) : connectivité unique, découpée
        # en blocs aux changements de type de maille
        # mc_flat_conn est structuré en : [mc_type_0, node_0, node_1, ..., mc_type_1, ...]
        umesh = mc_mesh[level]
        mc_flat_conn = umesh.getNodalConnectivity().toNumPyArray()
        mc_conn_index = umesh.getNodalConnectivityIndex().toNumPyArray()
        cell_types = mc_flat_conn[mc_conn_index[:-1]]
        # indices de début de chaque bloc (changement de type) et fin du dernier
        bounds = [0, *(np.flatnonzero(np.diff(cell_types)) + 1).tolist(), len(cell_types)]
        types, sizes, conns = [], [], []
        for first, last in zip(bounds[:-1], bounds[1:]):
            mc_type = int(cell_types[first])
            nbno = medc.MEDCouplingUMesh.GetNumberOfNodesOfGeometricType(mc_type)
            # vue sans le type géométrique stocké au début de chaque maille
            block = mc_flat_conn[mc_conn_index[first] : mc_conn_index[last]]
            types.append(mc_type)
            sizes.append(last - first)
            conns.append(block.reshape(last - first, nbno + 1)[:, 1:])
    nb_cells = sum(sizes)
    if nb_cells == 0:
        return blocks
    # familles du niveau, découpées selon les mêmes blocs
    fam_level = _family_field(mc_mesh, level, nb_cells)
    first = 0
    for mc_type, size, conn in zip(types, sizes, conns):
        if size > 0:
            nbno = medc.MEDCouplingUMesh.GetNumberOfNodesOfGeometricType(mc_type)
            blocks.append((mc_type, conn.reshape(size, nbno), fam_level[first : first + size]))
        first += size
    return blocks


def check_medfile_version(file_name, min_vers):
    """Check MED file version.

    Arguments:
        file_name (str): Path to the MED file.
        min_vers (str): Minimal required version (ex.: 3.0.0).
    """

    # "4.1.0" -> (4, 1, 0), pour comparer les versions numériquement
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
