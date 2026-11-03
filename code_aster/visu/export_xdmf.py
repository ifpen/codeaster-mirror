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
"""
Export de champs Code_Aster au format XDMF + HDF5.

Point d'entrée unique : export_field_to_xdmf()
  - Champ NOEU  → grille maillage classique, nœuds partagés   (Center="Node")
  - Champ ELNO  → grille à nœuds dupliqués, champ discontinu  (Center="Node")
  - Champ ELGA  → nuage PolyVertex, un point par PG           (Center="Node")
                  nécessite de passer coor_elga_field en argument

Gestion des composantes hétérogènes (spécificité Code_Aster)
  Dans Code_Aster, les composantes d'un champ ne sont pas nécessairement
  définies sur tous les éléments/nœuds du modèle (ex. modèles mixtes coques
  + volumiques, conditions de contact avec multiplicateurs de Lagrange…).
  On utilise getValuesWithDescription() qui retourne, pour une liste de
  composantes cible, les valeurs homogénéisées sur toutes les entités,
  avec NaN là où la composante n'est pas définie.
  Les composantes LAGR (multiplicateurs de Lagrange) sont exclues.

Champ ELNO — représentation discontinue
  Chaque élément dispose de ses propres copies des nœuds (coordonnées
  dupliquées). La connectivité est séquentielle et les valeurs du champ
  s'alignent directement sur ces nœuds dupliqués (Center="Node"), ce qui
  permet à ParaView / VisIt de visualiser la discontinuité aux interfaces.

Groupes de nœuds et de mailles
  Si le maillage expose getGroupsOfNodes() / getGroupsOfCells() / getNodes()
  / getCells() (API Code_Aster standard), les groupes sont exportés comme
  éléments <Set> XDMF dans chaque grille. Ils apparaissent dans ParaView
  sous "Selection / Extract Selection" ou dans le panneau "Find Data".
  Pour NOEU, les indices sont remappés en local par sous-grille dimensionnelle.
  Pour ELNO, seuls les groupes de mailles sont exportés (les nœuds dupliqués
  ne correspondent pas 1:1 aux nœuds du maillage d'origine).
  Pour ELGA, aucun groupe n'est exporté (les PG n'ont pas de groupes Aster).
  Si l'API de groupes est absente (maillage sans groupes ou ancienne API),
  l'export continue sans groupes, sans erreur.

API Code_Aster utilisée
  Maillage        : getCoordinates().getValues(),
                    getConnectivity(), getCellTypeName()
                    getGroupsOfNodes(), getNodes(name)
                    getGroupsOfCells(), getCells(name)
  Champ générique : getLocalization(), getComponents(),
                    getValuesWithDescription(components)
                      → NOEU         : (values_flat, (nodes_idx, comp_names))
                                       2 éléments dans description
                      → ELNO / ELGA : (values_flat,
                                       (cells_idx, comp_names, points_idx, _))
                                       4 éléments dans description
                      Dans les deux cas, cells_idx/points_idx/nodes_idx sont
                      0-based.
  COOR_ELGA       : même API — composantes X, Y, Z (W ignoré)

Dépendances (hors environnement Code_Aster) :
  pip install h5py numpy

Note MPI / conflit HDF5
  h5py n'est PAS importé au niveau du module mais localement dans chaque
  fonction d'écriture (_write_xdmf_mesh, _write_xdmf_elno, _write_xdmf_elga).
  Raison : dans un contexte Code_Aster compilé avec MPI, une libhdf5.so est
  souvent déjà chargée en mémoire (par mpi4py, MED, petsc4py…) avant que
  Python n'importe h5py. Si cette libhdf5 diffère de celle attendue par les
  extensions Cython de h5py, l'import échoue avec une erreur typique :
      ValueError: Not a datatype (not a datatype)
        (h5py/h5t.pyx, init h5py.h5t, h5py.h5t.typewrap)
  Importer h5py localement, au moment de l'écriture plutôt qu'à la lecture
  du module, ne supprime pas la cause (conflit de versions de libhdf5) mais
  évite que le seul "import export_xdmf" plante systématiquement dans un
  contexte MPI où l'export n'est par exemple effectué que par le rang 0.
  Si l'erreur persiste au moment de l'écriture elle-même, importer h5py
  AVANT code_aster/mpi4py/med en tête du script utilisateur règle
  généralement le conflit (la première libhdf5.so chargée fait référence).
"""

# aslint: disable=C4008

import numpy as np
from pathlib import Path
from typing import Optional

# ---------------------------------------------------------------------------
# Correspondance types de mailles Code_Aster → XDMF topology (Mixed)
# topo_dim : dimension topologique de la maille (1D, 2D, 3D)
# ---------------------------------------------------------------------------
ASTER_TO_XDMF_TOPOLOGY = {
    "SEG2": {"xdmf_id": 2, "n_nodes": 2, "topo_dim": 1},
    "SEG3": {"xdmf_id": 34, "n_nodes": 3, "topo_dim": 1},
    "TRIA3": {"xdmf_id": 4, "n_nodes": 3, "topo_dim": 2},
    "TRIA6": {"xdmf_id": 36, "n_nodes": 6, "topo_dim": 2},
    "QUAD4": {"xdmf_id": 5, "n_nodes": 4, "topo_dim": 2},
    "QUAD8": {"xdmf_id": 37, "n_nodes": 8, "topo_dim": 2},
    "TETRA4": {"xdmf_id": 6, "n_nodes": 4, "topo_dim": 3},
    "TETRA10": {"xdmf_id": 38, "n_nodes": 10, "topo_dim": 3},
    "HEXA8": {"xdmf_id": 9, "n_nodes": 8, "topo_dim": 3},
    "HEXA20": {"xdmf_id": 48, "n_nodes": 20, "topo_dim": 3},
    "PENTA6": {"xdmf_id": 8, "n_nodes": 6, "topo_dim": 3},
    "PENTA15": {"xdmf_id": 40, "n_nodes": 15, "topo_dim": 3},
    "PYRAM5": {"xdmf_id": 7, "n_nodes": 5, "topo_dim": 3},
    "PYRAM13": {"xdmf_id": 39, "n_nodes": 13, "topo_dim": 3},
}

# Noms des sous-Grid par dimension topologique (lisibles dans ParaView)
_DIM_NAMES = {1: "Lines", 2: "Surfaces", 3: "Volumes"}

# XDMF topology ids pour les éléments 1D (format Mixed)
_XDMF_SEG2_ID = 2
_XDMF_SEG3_ID = 34

# Mapping xdmf_id → (TopologyType XDMF natif, NodesPerElement)
# Pour les éléments 1D, le lecteur VTK/ParaView n'interprète pas correctement
# le format Mixed (le préfixe xdmf_id est ignoré ou mal lu).
# On utilise les TopologyType natifs Polyline (SEG2) et Edge_3 (SEG3) à la place,
# avec une connectivité plate [n0, n1, n0', n1', ...] sans préfixe.
_XDMF_1D_NATIVE_TOPO = {_XDMF_SEG2_ID: ("Polyline", 2), _XDMF_SEG3_ID: ("Polyline", 3)}


def _conn_is_pure_1d(conn: np.ndarray) -> tuple:
    """
    Détecte si une connectivité Mixed ne contient que des éléments 1D
    d'un seul type (tous SEG2 ou tous SEG3).

    Retourne (True, xdmf_id, n_nodes_per_elem) si homogène 1D,
             (False, None, None) sinon.

    La détection lit simplement le premier entier : si c'est 2 (SEG2) ou
    34 (SEG3), on parcourt la connectivité pour vérifier l'homogénéité.
    """
    if len(conn) == 0:
        return False, None, None
    first_id = int(conn[0])
    if first_id not in _XDMF_1D_NATIVE_TOPO:
        return False, None, None
    n_nodes = _XDMF_1D_NATIVE_TOPO[first_id][1]
    stride = 1 + n_nodes  # xdmf_id + nœuds
    # Vérifier que TOUS les blocs commencent par le même xdmf_id
    for i in range(0, len(conn), stride):
        if int(conn[i]) != first_id:
            return False, None, None
    return True, first_id, n_nodes


def _conn_strip_1d_ids(conn: np.ndarray, n_nodes_per_elem: int) -> np.ndarray:
    """
    Retire les préfixes xdmf_id d'une connectivité Mixed homogène 1D.
    Retourne la connectivité plate [n0, n1, n0', n1', ...] attendue
    par TopologyType="Polyline" avec NodesPerElement fixe.
    """
    stride = 1 + n_nodes_per_elem
    indices = []
    for i in range(0, len(conn), stride):
        indices.extend(conn[i + 1 : i + 1 + n_nodes_per_elem])
    return np.array(indices, dtype=np.int64)


# Composantes d'un tenseur Voigt contraintes/déformations (noms Aster)
# Von Mises n'est calculé QUE si les composantes correspondent exactement
# à l'un de ces deux ensembles — pas sur n'importe quel champ à 6 composantes
_VOIGT_STRESS_COMPS = frozenset({"SIXX", "SIYY", "SIZZ", "SIXY", "SIXZ", "SIYZ"})
_VOIGT_STRAIN_COMPS = frozenset({"EPXX", "EPYY", "EPZZ", "EPXY", "EPXZ", "EPYZ"})
_DISPL_COMPS = frozenset({"DX", "DY", "DZ"})


def _import_h5py():
    """
    Importe h5py à la demande (et pas au niveau module) pour éviter qu'un
    simple "import export_xdmf" échoue dans un contexte Code_Aster/MPI où
    une libhdf5.so incompatible est déjà chargée en mémoire (MED, mpi4py,
    petsc4py…). L'échec ne se produit alors qu'au moment réel de l'écriture,
    et seulement sur les rangs MPI qui appellent effectivement l'export.

    En cas d'erreur de type :
        ValueError: Not a datatype (not a datatype)
    (visible dans h5py/h5t.pyx, init h5py.h5t, h5py.h5t.typewrap), la cause
    est un conflit entre la libhdf5.so déjà chargée par un autre module
    (souvent MED ou mpi4py) et celle attendue par h5py. Le contournement le
    plus fiable est d'importer h5py EN PREMIER, avant code_aster / mpi4py /
    med, dans le script utilisateur — la première libhdf5.so chargée en
    mémoire fait référence pour tout le process.
    """
    try:
        import h5py
    except (ImportError, ValueError) as exc:
        raise RuntimeError(
            "Échec de l'import de h5py : " + str(exc) + "\n\n"
            "Si l'erreur est 'ValueError: Not a datatype (not a datatype)' "
            "ou mentionne h5py/h5t.pyx, il s'agit très probablement d'un "
            "conflit entre deux versions de libhdf5.so chargées dans le "
            "même process (cas fréquent en contexte Code_Aster + MPI, où "
            "MED ou mpi4py chargent déjà leur propre HDF5).\n"
            "Contournement : dans votre script utilisateur (le .py lancé "
            "par mpiexec/srun), importez h5py TOUT EN HAUT, AVANT les "
            "imports code_aster / mpi4py / med, par exemple :\n\n"
            "    import h5py            # en tout premier\n"
            "    from code_aster.Commands import *\n"
            "    ...\n"
            "    from export_xdmf import export_field_to_xdmf\n"
        ) from exc
    return h5py


# ===========================================================================
# BLOC 1 — Extraction du maillage (NOEU / ELNO)
# ===========================================================================


def _extract_mesh_data(mesh) -> dict:
    """
    Extrait coordonnées et connectivité d'un maillage Code_Aster,
    en partitionnant les mailles par dimension topologique (1D / 2D / 3D).

    Contexte
    --------
    Un maillage Code_Aster de modèle mixte (poutres + coques + volumes) contient
    des mailles de dimensions topologiques différentes (SEG2=1D, TRIA3/QUAD4=2D,
    HEXA8/TETRA4/…=3D). XDMF/VTK ne supporte pas une topologie Mixed mélangeant
    des dimensions différentes dans une même <Grid> — le lecteur vtkXdmfReader
    échoue avec "Failed to read data". La solution est d'utiliser une
    <Grid GridType="Collection" CollectionType="Spatial"> contenant une
    <Grid> par dimension présente, chacune avec sa propre topologie Mixed
    homogène en dimension, ses propres nœuds réindexés localement, et ses
    propres attributs alignés sur ces nœuds.

    Retourne
    --------
    coordinates : np.ndarray (n_nodes, 3)  — coordonnées globales partagées
    dims        : dict[int → dim_data]     — une entrée par dimension présente
      dim_data = {
        "connectivity"     : np.ndarray  — Mixed XDMF local [id, loc0, loc1, ...]
        "n_cells"          : int
        "global_node_ids"  : np.ndarray (n_local_nodes,) int  — idx global 0-based
                             des nœuds locaux de cette dimension, dans l'ordre
                             de leur première apparition → coordinates[global_node_ids]
                             donne les coordonnées locales à écrire dans le HDF5
        "n_local_nodes"    : int  = len(global_node_ids)
        "global_to_local"  : dict[int → int]  — correspondance global→local
                             pour indexer les attributs NOEU dans cette sous-grille
        "cell_global_ids"  : np.ndarray (n_cells,) int  — indice global 0-based
                             de chaque maille locale dans l'ordre d'apparition
                             (utilisé pour remaçer les groupes de mailles)
      }
    n_nodes : int
    n_cells : int  — total toutes dimensions
    """
    coords_flat = mesh.getCoordinates().getValues()
    coords = np.array(coords_flat, dtype=np.float64).reshape(-1, 3)
    n_nodes = coords.shape[0]

    # Grouper les mailles par type Aster, en conservant l'ordre et l'index global
    cells_by_type = {}
    for idx_, conn_ in enumerate(mesh.getConnectivity()):
        cells_by_type.setdefault(mesh.getCellTypeName(idx_), []).append((idx_, conn_))

    # Construire une structure par dimension topologique
    # dim_cells[d] = liste de (global_cell_idx, xdmf_id, [global_node_0, ...])
    dim_cells: dict[int, list] = {}
    # cell_catalog : accès rapide par index global pour l'extraction par groupes
    # global_cell_idx → (xdmf_id, global_nodes_list, topo_dim)
    cell_catalog: dict = {}
    n_cells_total = 0

    for aster_type, indexed_cells in cells_by_type.items():
        topo = ASTER_TO_XDMF_TOPOLOGY.get(aster_type)
        if topo is None:
            print(f"[WARN] Type de maille inconnu ignoré : {aster_type}")
            continue
        dim = topo["topo_dim"]
        xdmf_id = topo["xdmf_id"]
        for global_cell_idx, nodes in indexed_cells:
            nodes_list = list(nodes)
            dim_cells.setdefault(dim, []).append((global_cell_idx, xdmf_id, nodes_list))
            cell_catalog[global_cell_idx] = (xdmf_id, nodes_list, dim)
            n_cells_total += 1

    # Pour chaque dimension, réindexer les nœuds localement
    dims = {}
    for dim in sorted(dim_cells.keys()):
        cells = dim_cells[dim]
        global_to_local: dict[int, int] = {}
        global_node_ids: list[int] = []
        cell_global_ids: list[int] = []

        conn_list: list[int] = []
        for global_cell_idx, xdmf_id, global_nodes in cells:
            cell_global_ids.append(global_cell_idx)
            conn_list.append(xdmf_id)
            for g in global_nodes:
                if g not in global_to_local:
                    global_to_local[g] = len(global_node_ids)
                    global_node_ids.append(g)
                conn_list.append(global_to_local[g])

        dims[dim] = {
            "connectivity": np.array(conn_list, dtype=np.int64),
            "n_cells": len(cells),
            "global_node_ids": np.array(global_node_ids, dtype=np.int64),
            "n_local_nodes": len(global_node_ids),
            "global_to_local": global_to_local,
            "cell_global_ids": np.array(cell_global_ids, dtype=np.int64),
        }

    return {
        "coordinates": coords,
        "dims": dims,
        "n_nodes": n_nodes,
        "n_cells": n_cells_total,
        "cell_catalog": cell_catalog,
    }


def _extract_mesh_data_elno(mesh, field_values: dict) -> dict:
    """
    Construit une grille à nœuds dupliqués pour un champ ELNO discontinu,
    de type Galerkin discontinu (DG) : chaque maille possède son propre jeu
    de sommets, non partagés avec ses voisines.

    Contrairement à une reconstruction par hypothèse sur l'ordre Aster, on
    s'appuie ici directement sur entity_cells / entity_points retournés par
    field.getValuesWithDescription() (cf. _extract_field_values) : c'est la
    description exacte donnée par Code_Aster pour chaque valeur, donc aucune
    supposition sur l'ordre de parcours n'est nécessaire — y compris si les
    composantes ou les types d'éléments sont hétérogènes.

    Principe
    --------
    Pour chaque entité (maille i, point local p) du champ ELNO, on crée un
    nouveau nœud dont les coordonnées sont copiées depuis le nœud Aster
    correspondant au point p de la maille i (résolu via getConnectivity()).
    La connectivité de la maille i, dans la grille dupliquée, pointe vers
    l'ensemble de ses propres nœuds dupliqués.

    Paramètres
    ----------
    mesh         : maillage Code_Aster (pour les coordonnées + connectivité)
    field_values : dict retourné par _extract_field_values() pour CE champ
                   ELNO — fournit entity_cells et entity_points, alignés
                   ligne à ligne avec field_values['values'].

    Retourne
    --------
    coordinates       : np.ndarray (n_dup, 3)  — n_dup = field_values['n_entities']
    connectivity      : np.ndarray (N,)        — format Mixed XDMF
    n_nodes           : int  = n_dup
    n_cells           : int  — nombre de mailles distinctes réellement présentes
                               dans le champ ELNO
    cell_global_ids   : np.ndarray (n_cells,) int — indice global 0-based de chaque
                        maille, dans l'ordre de leur apparition dans la grille ELNO
                        (utilisé pour remaçer les groupes de mailles)
    """
    coords_orig = np.array(mesh.getCoordinates().getValues(), dtype=np.float64).reshape(-1, 3)

    mesh_connectivity = mesh.getConnectivity()  # list[list[int]], 0-based

    entity_cells = field_values["entity_cells"]  # (n_dup,) maille 0-based
    entity_points = field_values["entity_points"]  # (n_dup,) point local 0-based
    n_dup = field_values["n_entities"]

    # Coordonnées dupliquées : une ligne par entité (maille, point local)
    coordinates = np.empty((n_dup, 3), dtype=np.float64)
    for ent_idx in range(n_dup):
        cell_i = int(entity_cells[ent_idx])
        point_i = int(entity_points[ent_idx])
        global_node = mesh_connectivity[cell_i][point_i]  # 0-based
        coordinates[ent_idx] = coords_orig[global_node]

    # Connectivité : regrouper les entités par maille, dans l'ordre des
    # points locaux, pour reconstituer la liste de sommets de chaque maille.
    cell_to_entities: dict = {}
    for ent_idx in range(n_dup):
        cell_i = int(entity_cells[ent_idx])
        cell_to_entities.setdefault(cell_i, []).append(ent_idx)

    conn_list = []
    cell_global_ids = []
    cell_to_dup_nodes: dict = {}  # global_cell_idx → [dup_idx, ...] sorted par point local
    cell_xdmf_ids_map: dict = {}  # global_cell_idx → xdmf_id
    n_cells = 0
    for cell_i, ent_indices in cell_to_entities.items():
        # Trier par point local pour respecter l'ordre topologique Aster
        ent_indices_sorted = sorted(ent_indices, key=lambda e: int(entity_points[e]))
        n_loc = len(ent_indices_sorted)

        aster_type = mesh.getCellTypeName(cell_i)
        topo = ASTER_TO_XDMF_TOPOLOGY.get(aster_type)
        if topo is None:
            print(f"[WARN] Type de maille ignoré : {aster_type}")
            continue
        if topo["n_nodes"] != n_loc:
            print(
                f"[WARN] Maille {cell_i} ({aster_type}) : {n_loc} points "
                f"dans le champ ELNO mais {topo['n_nodes']} attendus — "
                "maille ignorée."
            )
            continue

        conn_list.append(topo["xdmf_id"])
        conn_list.extend(ent_indices_sorted)  # indices = nœuds dupliqués
        cell_global_ids.append(cell_i)
        cell_to_dup_nodes[cell_i] = ent_indices_sorted
        cell_xdmf_ids_map[cell_i] = topo["xdmf_id"]
        n_cells += 1

    return {
        "coordinates": coordinates,
        "connectivity": np.array(conn_list, dtype=np.int64),
        "n_nodes": n_dup,
        "n_cells": n_cells,
        "cell_global_ids": np.array(cell_global_ids, dtype=np.int64),
        "cell_to_dup_nodes": cell_to_dup_nodes,
        "cell_xdmf_ids": cell_xdmf_ids_map,
    }


# ===========================================================================
# BLOC 1b — Extraction et écriture des groupes (nœuds et mailles)
# ===========================================================================


def _extract_groups(mesh) -> dict:
    """
    Extrait les groupes de nœuds et de mailles d'un maillage Code_Aster.

    Utilise getGroupsOfNodes() / getNodes(name) et getGroupsOfCells() /
    getCells(name). Si ces méthodes sont absentes (maillage sans groupes,
    ancienne API, maillage factice en test), retourne des dicts vides.

    Retourne
    --------
    dict avec deux clés :
      "nodes" : dict[str → np.ndarray(int64)]  — indices globaux 0-based des nœuds
      "cells" : dict[str → np.ndarray(int64)]  — indices globaux 0-based des mailles
    """
    groups: dict = {"nodes": {}, "cells": {}}

    # Groupes de nœuds
    try:
        node_group_names = mesh.getGroupsOfNodes()
    except AttributeError:
        node_group_names = []
    for gname in node_group_names:
        try:
            ids = mesh.getNodes(gname)
            if ids:
                groups["nodes"][gname] = np.array(ids, dtype=np.int64)
        except Exception as exc:
            print(f"[WARN] Groupe de nœuds '{gname}' ignoré : {exc}")

    # Groupes de mailles
    try:
        cell_group_names = mesh.getGroupsOfCells()
    except AttributeError:
        cell_group_names = []
    for gname in cell_group_names:
        try:
            ids = mesh.getCells(gname)
            if ids:
                groups["cells"][gname] = np.array(ids, dtype=np.int64)
        except Exception as exc:
            print(f"[WARN] Groupe de mailles '{gname}' ignoré : {exc}")

    return groups


def _write_groups_noeu(hf, mesh_data: dict, groups: dict) -> None:
    """
    Écrit les groupes de nœuds et de mailles dans le HDF5 pour une grille NOEU.

    Structure HDF5 produite :
      /Groups/<DimName>/Nodes/<group_name>  : indices locaux (int64)
      /Groups/<DimName>/Cells/<group_name>  : indices locaux (int64)

    Les indices globaux Aster sont remappés en indices locaux par sous-grille
    dimensionnelle. Un groupe dont aucun membre n'appartient à une dimension
    donnée est simplement absent pour cette dimension.
    """
    hf_groups = hf.require_group("Groups")
    for dim, dim_data in mesh_data["dims"].items():
        dim_name = _DIM_NAMES[dim]
        hf_dim = hf_groups.require_group(dim_name)
        global_to_local = dim_data["global_to_local"]

        # Groupes de nœuds
        if groups["nodes"]:
            hf_ng = hf_dim.require_group("Nodes")
            for gname, global_ids in groups["nodes"].items():
                local_ids = np.array(
                    [global_to_local[int(g)] for g in global_ids if int(g) in global_to_local],
                    dtype=np.int64,
                )
                if local_ids.size > 0:
                    hf_ng.create_dataset(gname, data=local_ids, compression="gzip")

        # Groupes de mailles
        if groups["cells"]:
            global_cell_to_local = {
                int(g): loc for loc, g in enumerate(dim_data["cell_global_ids"])
            }
            hf_cg = hf_dim.require_group("Cells")
            for gname, global_ids in groups["cells"].items():
                local_ids = np.array(
                    [
                        global_cell_to_local[int(g)]
                        for g in global_ids
                        if int(g) in global_cell_to_local
                    ],
                    dtype=np.int64,
                )
                if local_ids.size > 0:
                    hf_cg.create_dataset(gname, data=local_ids, compression="gzip")


def _write_groups_elno(hf, mesh_data: dict, groups: dict) -> None:
    """
    Écrit les groupes de mailles dans le HDF5 pour une grille ELNO.

    Seuls les groupes de mailles sont exportés : les nœuds dupliqués de la
    grille ELNO ne correspondent pas aux nœuds du maillage d'origine, donc
    les groupes de nœuds Aster n'ont pas de sens direct dans ce contexte.

    Structure HDF5 produite :
      /Groups/Cells/<group_name> : indices locaux dans la grille ELNO (int64)
    """
    if not groups["cells"]:
        return
    cell_global_ids = mesh_data.get("cell_global_ids")
    if cell_global_ids is None or len(cell_global_ids) == 0:
        return

    global_cell_to_local = {int(g): loc for loc, g in enumerate(cell_global_ids)}
    hf_groups = hf.require_group("Groups")
    hf_cg = hf_groups.require_group("Cells")
    for gname, global_ids in groups["cells"].items():
        local_ids = np.array(
            [global_cell_to_local[int(g)] for g in global_ids if int(g) in global_cell_to_local],
            dtype=np.int64,
        )
        if local_ids.size > 0:
            hf_cg.create_dataset(gname, data=local_ids, compression="gzip")


def _groups_xml_noeu(mesh_data: dict, groups: dict, h5_name: str) -> dict:
    """
    Construit les fragments XML <Set> pour les groupes NOEU.

    Retourne un dict {dim (int) → xml_str} : le fragment à insérer dans la
    <Grid> de chaque dimension. Les dimensions sans groupe ont une chaîne vide.
    """
    result = {}
    for dim, dim_data in mesh_data["dims"].items():
        dim_name = _DIM_NAMES[dim]
        global_to_local = dim_data["global_to_local"]
        xml = ""

        for gname, global_ids in groups["nodes"].items():
            local_ids = [int(g) for g in global_ids if int(g) in global_to_local]
            if not local_ids:
                continue
            n = len(local_ids)
            xml += (
                f'    <Set Name="{gname}" SetType="Node">\n'
                f'      <DataItem Format="HDF" NumberType="Int" Precision="8" '
                f'Dimensions="{n}">\n'
                f"        {h5_name}:/Groups/{dim_name}/Nodes/{gname}\n"
                f"      </DataItem>\n"
                f"    </Set>\n"
            )

        global_cell_to_local = {int(g): loc for loc, g in enumerate(dim_data["cell_global_ids"])}
        for gname, global_ids in groups["cells"].items():
            local_ids = [int(g) for g in global_ids if int(g) in global_cell_to_local]
            if not local_ids:
                continue
            n = len(local_ids)
            xml += (
                f'    <Set Name="{gname}" SetType="Cell">\n'
                f'      <DataItem Format="HDF" NumberType="Int" Precision="8" '
                f'Dimensions="{n}">\n'
                f"        {h5_name}:/Groups/{dim_name}/Cells/{gname}\n"
                f"      </DataItem>\n"
                f"    </Set>\n"
            )

        result[dim] = xml
    return result


def _groups_xml_elno(mesh_data: dict, groups: dict, h5_name: str) -> str:
    """
    Construit les fragments XML <Set> pour les groupes ELNO (mailles uniquement).

    Retourne une chaîne XML à insérer dans la <Grid> ELNO.
    """
    if not groups["cells"]:
        return ""
    cell_global_ids = mesh_data.get("cell_global_ids")
    if cell_global_ids is None or len(cell_global_ids) == 0:
        return ""

    global_cell_to_local = {int(g): loc for loc, g in enumerate(cell_global_ids)}
    xml = ""
    for gname, global_ids in groups["cells"].items():
        local_ids = [int(g) for g in global_ids if int(g) in global_cell_to_local]
        if not local_ids:
            continue
        n = len(local_ids)
        xml += (
            f'    <Set Name="{gname}" SetType="Cell">\n'
            f'      <DataItem Format="HDF" NumberType="Int" Precision="8" '
            f'Dimensions="{n}">\n'
            f"        {h5_name}:/Groups/Cells/{gname}\n"
            f"      </DataItem>\n"
            f"    </Set>\n"
        )
    return xml


# ===========================================================================
# BLOC 1c — Extraction par groupes (sous-grilles IndependentBlock ParaView)
# ===========================================================================


def _safe_h5_name(name: str) -> str:
    """Sanitise un nom de groupe Aster pour l'utiliser comme chemin HDF5/XDMF.
    Remplace les séparateurs '/' et '\\' qui seraient interprétés comme
    des niveaux de groupes HDF5 / attributs XML.
    """
    return name.replace("/", "_").replace("\\", "_")


def _extract_mesh_by_groups(mesh_data: dict, groups: dict, topo_dims: set) -> dict:
    """
    Construit un sous-maillage (connectivité + renumérotation locale des nœuds)
    pour chacun des groupes de mailles, ainsi qu'un groupe synthétique "TOUT"
    contenant toutes les mailles de topo_dims.

    Seules les mailles appartenant à topo_dims sont retenues dans chaque groupe
    (même logique que le filtre dimensionnel existant).

    Les nœuds ne sont pas partagés entre groupes : si un nœud appartient à deux
    groupes, ses coordonnées sont copiées dans chacun des sous-maillages. Cela
    simplifie l'alignement des champs et permet des overlaps.

    Retourne
    --------
    dict {safe_group_name → group_data}
    group_data = {
        "connectivity"    : np.ndarray — Mixed XDMF, indices LOCAUX
        "n_cells"         : int
        "global_node_ids" : np.ndarray (n_local_nodes,) — idx global de chaque
                            nœud local, dans l'ordre d'apparition
        "n_local_nodes"   : int
        "global_to_local" : dict[int → int]
    }
    Renvoie un dict vide si aucune maille ne passe les filtres.
    """
    cell_catalog = mesh_data["cell_catalog"]

    def _build(cell_ids_iter):
        global_to_local: dict = {}
        global_node_ids: list = []
        conn_list: list = []
        n_cells = 0
        for gci in cell_ids_iter:
            entry = cell_catalog.get(int(gci))
            if entry is None:
                continue
            xdmf_id, global_nodes, dim = entry
            if dim not in topo_dims:
                continue
            conn_list.append(xdmf_id)
            for g in global_nodes:
                if g not in global_to_local:
                    global_to_local[g] = len(global_node_ids)
                    global_node_ids.append(g)
                conn_list.append(global_to_local[g])
            n_cells += 1
        if n_cells == 0:
            return None
        return {
            "connectivity": np.array(conn_list, dtype=np.int64),
            "n_cells": n_cells,
            "global_node_ids": np.array(global_node_ids, dtype=np.int64),
            "n_local_nodes": len(global_node_ids),
            "global_to_local": global_to_local,
        }

    result = {}
    for gname, cell_ids in groups["cells"].items():
        gdata = _build(cell_ids)
        if gdata is not None:
            result[_safe_h5_name(gname)] = gdata
    # Groupe synthétique "TOUT" = toutes les mailles de topo_dims
    tout = _build(list(cell_catalog.keys()))
    if tout is not None:
        result["TOUT"] = tout
    return result


def _extract_elno_by_groups(mesh_data_elno: dict, groups: dict) -> dict:
    """
    Construit un sous-maillage ELNO (nœuds dupliqués) pour chaque groupe
    de mailles, plus un groupe synthétique "TOUT".

    Utilise cell_to_dup_nodes (cell_idx → liste d'indices de nœuds dupliqués)
    et cell_xdmf_ids (cell_idx → xdmf_id topologique) calculés lors de
    _extract_mesh_data_elno().

    Retourne
    --------
    dict {safe_group_name → group_data}
    group_data = {
        "coordinates" : np.ndarray (n_nodes, 3) — coordonnées dupliquées locales
        "connectivity": np.ndarray  — Mixed XDMF, indices LOCAUX
        "n_nodes"     : int = len(coordinates)
        "n_cells"     : int
        "dup_indices" : np.ndarray (n_nodes,) — indices dans le tableau dup
                        global, pour aligner les valeurs du champ (field_values
                        ["values"][dup_indices] donne les valeurs locales)
    }
    """
    coordinates = mesh_data_elno["coordinates"]  # (n_dup, 3) global dup
    cell_to_dup_nodes = mesh_data_elno["cell_to_dup_nodes"]
    cell_xdmf_ids = mesh_data_elno["cell_xdmf_ids"]

    def _build(cell_ids_iter):
        new_coords: list = []
        conn_list: list = []
        dup_indices: list = []  # orig dup idx → pour aligner les valeurs
        n_cells = 0
        for gci in cell_ids_iter:
            gci = int(gci)
            if gci not in cell_to_dup_nodes:
                continue
            xdmf_id = cell_xdmf_ids[gci]
            orig_dups = cell_to_dup_nodes[gci]  # liste triée d'indices dup
            local_base = len(new_coords)
            for orig_idx in orig_dups:
                new_coords.append(coordinates[orig_idx])
                dup_indices.append(orig_idx)
            conn_list.append(xdmf_id)
            for local_i in range(len(orig_dups)):
                conn_list.append(local_base + local_i)
            n_cells += 1
        if n_cells == 0:
            return None
        return {
            "coordinates": np.array(new_coords, dtype=np.float64),
            "connectivity": np.array(conn_list, dtype=np.int64),
            "n_nodes": len(new_coords),
            "n_cells": n_cells,
            "dup_indices": np.array(dup_indices, dtype=np.int64),
        }

    result = {}
    for gname, cell_ids in groups["cells"].items():
        gdata = _build(cell_ids)
        if gdata is not None:
            result[_safe_h5_name(gname)] = gdata
    # Groupe synthétique "TOUT"
    tout = _build(list(cell_to_dup_nodes.keys()))
    if tout is not None:
        result["TOUT"] = tout
    return result


def _extract_elga_by_groups(gauss_data: dict, field_values: dict, groups: dict) -> dict:
    """
    Construit un sous-ensemble de points de Gauss pour chaque groupe
    de mailles, plus un groupe synthétique "TOUT".

    Utilise entity_cells (field_values["entity_cells"]) pour retrouver
    quels PG appartiennent à quelles mailles.

    Retourne
    --------
    dict {safe_group_name → group_data}
    group_data = {
        "coords"     : np.ndarray (n_pg, 3)
        "n_pg"       : int
        "pg_indices" : np.ndarray (n_pg,) — indices dans le tableau PG global
                       pour aligner field_values["values"]
    }
    """
    coords_all = gauss_data["coords"]  # (n_pg_total, 3)
    entity_cells = field_values["entity_cells"]  # (n_pg_total,), 0-based cell idx

    # Construire la table inverse : cell_idx → [pg_indices]
    cell_to_pgs: dict = {}
    for pg_i, cell_i in enumerate(entity_cells):
        cell_to_pgs.setdefault(int(cell_i), []).append(pg_i)

    def _build(cell_ids_iter):
        pg_idx_list: list = []
        for gci in cell_ids_iter:
            pg_idx_list.extend(cell_to_pgs.get(int(gci), []))
        if not pg_idx_list:
            return None
        pg_idx = np.array(pg_idx_list, dtype=np.int64)
        return {"coords": coords_all[pg_idx], "n_pg": len(pg_idx), "pg_indices": pg_idx}

    result = {}
    for gname, cell_ids in groups["cells"].items():
        gdata = _build(cell_ids)
        if gdata is not None:
            result[_safe_h5_name(gname)] = gdata
    # Groupe synthétique "TOUT" = tous les PG
    n_total = len(entity_cells)
    result["TOUT"] = {
        "coords": coords_all,
        "n_pg": n_total,
        "pg_indices": np.arange(n_total, dtype=np.int64),
    }
    return result


# ===========================================================================
# BLOC 2 — Extraction des coordonnées des points de Gauss (ELGA)
# ===========================================================================


def _extract_gauss_coords(coor_elga_field, field) -> dict:
    """
    Extrait les coordonnées XYZ depuis le champ COOR_ELGA
    (produit par CALC_CHAM_ELEM OPTION='COOR_ELGA').

    Composantes Aster : ['X','Y','Z','W'] en 3D, ['X','Y','W'] en 2D.
    Le poids W est ignoré — on demande explicitement X, Y, Z via
    getValuesWithDescription() pour ne pas perturber le reshape.

    Retourne
    --------
    coords : np.ndarray (n_pg, 3)   — Z=0 si maillage 2D
    n_pg   : int
    is_2d  : bool
    """
    all_components = [c.strip().upper() for c in coor_elga_field.getComponents()]
    is_2d = "Z" not in all_components

    # On ne demande que les composantes spatiales, pas W
    coor_elga = coor_elga_field.toSimpleFieldOnCells()
    sief = field.toSimpleFieldOnCells()
    sxx = getattr(sief, sief.getComponents()[0])
    valx = coor_elga.X.onSupportOf(sxx).values.compressed()
    valy = coor_elga.Y.onSupportOf(sxx).values.compressed()
    if not is_2d:
        valz = coor_elga.Z.onSupportOf(sxx).values.compressed()

    n_pg = len(valx)

    coords = np.zeros((n_pg, 3), dtype=np.float64)
    coords[:, 0] = valx  # X
    coords[:, 1] = valy  # Y
    if not is_2d:
        coords[:, 2] = valz  # Z

    return {"coords": coords, "n_pg": n_pg, "is_2d": is_2d}


# ===========================================================================
# BLOC 3 — Extraction des valeurs d'un champ (tous types)
# ===========================================================================


def _extract_field_values(field) -> dict:
    """
    Extrait composantes et valeurs d'un champ Code_Aster, en tenant compte
    de l'hétérogénéité des composantes.

    Spécificité Code_Aster
    -----------------------
    Toutes les entités (nœuds, ou couples maille/nœud-local pour ELNO) n'ont
    pas forcément les mêmes composantes définies (ex. modèle mixte coque +
    3D, présence de DDL de Lagrange sur certains nœuds seulement, modes
    incompatibles...). field.getValuesWithDescription(components) renvoie
    des valeurs ET une description dont la FORME DÉPEND DE LA LOCALISATION :

      NOEU (FieldOnNodesReal)
        description = (nodes_idx, comp_names)            ← 2 éléments
        nodes_idx[i]  = numéro de nœud global 0-based associé à la valeur i

      ELNO / ELGA (FieldOnCellsReal)
        description = (cells_idx, comp_names, points_idx, _)  ← 4 éléments
        cells_idx[i]  = numéro de maille 0-based associé à la valeur i
        points_idx[i] = numéro de point local (nœud ELNO ou PG ELGA) 0-based

    On reconstruit dans tous les cas un tableau dense (n_entities, n_comp)
    rempli de NaN, puis on place chaque valeur à sa position (entité,
    composante) réelle. Une "entité" est :
      - un nœud du maillage              pour un champ NOEU
      - un couple (maille, point local)  pour un champ ELNO ou ELGA

    Retourne
    --------
    values        : np.ndarray (n_entities, n_components), NaN si absent
    components    : list[str]  — composantes demandées (hors LAGR)
    n_components  : int
    n_entities    : int
    localization  : str  — 'NOEU' | 'ELGA' | 'ELNO'
    entity_cells  : np.ndarray (n_entities,) int  — maille 0-based par entité
                    (-1 partout pour NOEU ; utilisé pour reconstruire la
                    grille ELNO)
    entity_points : np.ndarray (n_entities,) int  — point local 0-based
                    (= nœud global pour NOEU)
    """
    components = [c for c in field.getComponents() if "LAGR" not in c]
    n_components = len(components)
    localization = field.getLocalization()

    values_flat, description = field.getValuesWithDescription(components)

    if len(description) == 2:
        # Champ NOEU : description = (nodes_idx, comp_names)
        nodes_idx, comp_names = description
        cells_idx = None  # pas de notion de maille pour NOEU
        points_idx = nodes_idx  # le "point" est directement le nœud global
    elif len(description) == 4:
        # Champ ELNO / ELGA : description = (cells_idx, comp_names, points_idx, _)
        cells_idx, comp_names, points_idx, _ = description
    else:
        raise ValueError(
            f"Format de description inattendu ({len(description)} éléments) "
            f"pour un champ de localisation '{localization}'."
        )

    n_values = len(values_flat)

    # --- Construction de la liste ordonnée des entités uniques ------------
    # Une entité = (maille, point) pour ELNO/ELGA, ou (-1, nœud) pour NOEU.
    # On préserve l'ordre de première apparition pour rester déterministe.
    entity_key_to_idx: dict = {}
    entity_cells_list = []
    entity_points_list = []

    for i in range(n_values):
        cell_i = cells_idx[i] if cells_idx is not None else -1
        point_i = points_idx[i]
        key = (cell_i, point_i)
        if key not in entity_key_to_idx:
            entity_key_to_idx[key] = len(entity_key_to_idx)
            entity_cells_list.append(cell_i)
            entity_points_list.append(point_i)

    n_entities = len(entity_key_to_idx)
    comp_to_idx = {c: j for j, c in enumerate(components)}

    # --- Remplissage du tableau dense, NaN par défaut ----------------------
    values = np.full((n_entities, n_components), np.nan, dtype=np.float64)

    for i in range(n_values):
        cell_i = cells_idx[i] if cells_idx is not None else -1
        point_i = points_idx[i]
        ent_idx = entity_key_to_idx[(cell_i, point_i)]
        comp_idx = comp_to_idx.get(comp_names[i])
        if comp_idx is not None:
            values[ent_idx, comp_idx] = values_flat[i]

    return {
        "values": values,
        "components": components,
        "n_components": n_components,
        "n_entities": n_entities,
        "localization": localization,
        "entity_cells": np.array(entity_cells_list, dtype=np.int64),
        "entity_points": np.array(entity_points_list, dtype=np.int64),
    }


def _write_field_to_hdf5(hf_group, field_name: str, field_values: dict, node_indices=None) -> list:
    """
    Écrit les datasets de valeurs dans un groupe HDF5 ouvert.

    Paramètres
    ----------
    node_indices : np.ndarray ou None
        Si fourni, sélectionne et réordonne les lignes de values selon ces
        indices (utilisé pour aligner le champ NOEU sur les nœuds locaux
        d'une sous-grille par dimension topologique).

    Gère :
      - scalaire (1 composante)
      - vecteur (2 ou 3 composantes DX/DY/DZ ou U/V/W) → vecteur 3D
      - tenseur Voigt 6 composantes (SIXX…) → Von Mises
        Le Von Mises n'est calculé que si les composantes correspondent à un
        tenseur de contraintes/déformations (noms contenant XX, YY, ZZ, XY,
        XZ, YZ), pas sur un champ de déplacements+rotations (DX…DRZ).

    Les NaN (composantes absentes sur certaines entités dans un modèle
    hétérogène) se propagent naturellement dans le vecteur et le Von Mises.
    """
    values = field_values["values"]
    if node_indices is not None:
        values = values[node_indices]

    components = field_values["components"]
    n_components = field_values["n_components"]
    n_entities = values.shape[0]
    created = []

    if n_components == 1:
        hf_group.create_dataset(field_name, data=values[:, 0], compression="gzip")
        created.append(field_name)
    else:
        for i, comp in enumerate(components):
            key = f"{field_name}_{comp}"
            hf_group.create_dataset(key, data=values[:, i], compression="gzip")
            created.append(key)

        if n_components in (2, 3):
            if n_components == 3:
                vec = values
            else:
                vec = np.hstack([values, np.full((n_entities, 1), np.nan)])
            key = f"{field_name}_vector"
            hf_group.create_dataset(key, data=vec, compression="gzip")
            created.append(key)

        # Von Mises uniquement pour un vrai tenseur Voigt symétrique :
        # les composantes doivent correspondre EXACTEMENT aux noms Aster Voigt
        # (SIXX/SIYY/SIZZ/SIXY/SIXZ/SIYZ ou EPXX/EPYY/EPZZ/EPXY/EPXZ/EPYZ).
        # Cela exclut sans ambiguïté DX/DY/DZ/DRX/DRY/DRZ et tout autre
        # champ accidentellement à 6 composantes.
        if n_components == 6:
            comp_set = frozenset(c.upper() for c in components)
            is_voigt = comp_set == _VOIGT_STRESS_COMPS or comp_set == _VOIGT_STRAIN_COMPS
            if is_voigt:
                with np.errstate(invalid="ignore"):
                    s = values
                    vm = np.sqrt(
                        0.5
                        * (
                            (s[:, 0] - s[:, 1]) ** 2
                            + (s[:, 1] - s[:, 2]) ** 2
                            + (s[:, 2] - s[:, 0]) ** 2
                            + 6.0 * (s[:, 3] ** 2 + s[:, 4] ** 2 + s[:, 5] ** 2)
                        )
                    )
                key = f"{field_name}_VonMises"
                hf_group.create_dataset(key, data=vm, compression="gzip")
                created.append(key)
        if n_components > 3:
            comp_upper = [c.upper() for c in components]
            is_depl = "DX" in comp_upper and "DY" in comp_upper
            if is_depl:
                # Recherche des indices par nom — pas de position codée en dur
                ix = comp_upper.index("DX")
                iy = comp_upper.index("DY")
                iz = comp_upper.index("DZ") if "DZ" in comp_upper else None
                if iz is not None:
                    vec = np.column_stack([values[:, ix], values[:, iy], values[:, iz]])
                else:
                    vec = np.column_stack(
                        [values[:, ix], values[:, iy], np.full(n_entities, np.nan)]
                    )
                key = f"{field_name}_vector"
                hf_group.create_dataset(key, data=vec, compression="gzip")
                created.append(key)

    return created


# ===========================================================================
# BLOC 5 — Construction XML des attributs XDMF (partagée)
# ===========================================================================


def _attributes_xml(
    field_name: str,
    field_values: dict,
    center: str,
    h5_name: str,
    h5_prefix: str,
    n_entities_override: int = None,
) -> str:
    """
    Construit le bloc XML <Attribute> pour tous les datasets d'un champ.

    n_entities_override : si fourni, remplace field_values['n_entities'] pour
        les dimensions déclarées (utile pour les sous-grilles NOEU où seul un
        sous-ensemble des nœuds est présent).
    """
    components = field_values["components"]
    n_components = field_values["n_components"]
    n_entities = (
        n_entities_override if n_entities_override is not None else field_values["n_entities"]
    )

    def _item(path: str, dims: str, ntype: str = "Float") -> str:
        return (
            f'      <DataItem Format="HDF" NumberType="{ntype}" '
            f'Precision="8" Dimensions="{dims}">\n'
            f"        {h5_name}:{path}\n"
            f"      </DataItem>\n"
        )

    xml = ""
    if n_components == 1:
        xml += (
            f'    <Attribute Name="{field_name}" '
            f'AttributeType="Scalar" Center="{center}">\n'
            + _item(f"{h5_prefix}/{field_name}", str(n_entities))
            + "    </Attribute>\n"
        )
    else:
        for comp in components:
            xml += (
                f'    <Attribute Name="{field_name}_{comp}" '
                f'AttributeType="Scalar" Center="{center}">\n'
                + _item(f"{h5_prefix}/{field_name}_{comp}", str(n_entities))
                + "    </Attribute>\n"
            )
        if n_components in (2, 3):
            xml += (
                f'    <Attribute Name="{field_name}_vector" '
                f'AttributeType="Vector" Center="{center}">\n'
                + _item(f"{h5_prefix}/{field_name}_vector", f"{n_entities} 3")
                + "    </Attribute>\n"
            )
        # Von Mises : même condition que dans _write_field_to_hdf5
        if n_components == 6:
            comp_set = frozenset(c.upper() for c in components)
            is_voigt = comp_set == _VOIGT_STRESS_COMPS or comp_set == _VOIGT_STRAIN_COMPS
            if is_voigt:
                xml += (
                    f'    <Attribute Name="{field_name}_VonMises" '
                    f'AttributeType="Scalar" Center="{center}">\n'
                    + _item(f"{h5_prefix}/{field_name}_VonMises", str(n_entities))
                    + "    </Attribute>\n"
                )
        if n_components > 3:
            comp_upper = [c.upper() for c in components]
            is_depl = "DX" in comp_upper and "DY" in comp_upper
            if is_depl:
                xml += (
                    f'    <Attribute Name="{field_name}_vector" '
                    f'AttributeType="Vector" Center="{center}">\n'
                    + _item(f"{h5_prefix}/{field_name}_vector", f"{n_entities} 3")
                    + "    </Attribute>\n"
                )
    return xml


# ===========================================================================
# BLOC 6 — Écriture XDMF : chemin NOEU (GridCollection par dimension)
# ===========================================================================


def _write_geometry_noeu(hf, mesh_data: dict) -> None:
    """
    Écrit les données géométriques NOEU (coordonnées + connectivité) dans
    le fichier HDF5 ouvert, sous /Mesh/<dim>/.
    Appelé UNE SEULE FOIS par XdmfWriter ; tous les instants partagent ces données.
    """
    hf_mesh = hf.require_group("Mesh")
    for dim, dim_data in mesh_data["dims"].items():
        dim_name = _DIM_NAMES[dim]
        coords_local = mesh_data["coordinates"][dim_data["global_node_ids"]]
        grp = hf_mesh.require_group(dim_name)
        grp.create_dataset("Coordinates", data=coords_local, compression="gzip")
        # Pour les sous-grilles purement 1D (SEG2/SEG3), la connectivité Mixed
        # [xdmf_id, n0, n1, xdmf_id', n0', n1', ...] n'est pas interprétée
        # correctement par le lecteur XDMF de VTK/ParaView 5.x (les éléments
        # 1D sont silencieusement ignorés).  On stocke donc la connectivité
        # PLATE [n0, n1, n0', n1', ...] sans préfixe xdmf_id, cohérente avec
        # TopologyType="Polyline" NodesPerElement="..." dans le XML.
        conn = dim_data["connectivity"]
        is_1d, _xid, n_nodes_1d = _conn_is_pure_1d(conn)
        if is_1d:
            conn = _conn_strip_1d_ids(conn, n_nodes_1d)
        grp.create_dataset("Connectivity", data=conn, compression="gzip")


def _write_field_noeu_step(
    hf, mesh_data: dict, field_values: dict, field_name: str, step: int
) -> None:
    """
    Écrit les valeurs du champ NOEU pour un instant donné dans /Fields/step{step}/<dim>/.

    Correspondance nœud global → rang dans field_values["values"] construite
    via entity_points. En contexte MPI, certains nœuds du maillage local peuvent
    être absents du champ local (portés par un autre rang) : leurs valeurs sont
    mises à NaN plutôt que de lever une KeyError.
    """
    # nœud_global → rang dans field_values["values"]
    global_to_value_rank = {
        int(node): rank for rank, node in enumerate(field_values["entity_points"])
    }
    n_comp = field_values["n_components"]

    for dim, dim_data in mesh_data["dims"].items():
        dim_name = _DIM_NAMES[dim]
        fgrp = hf.require_group(f"Fields/step{step:06d}/{dim_name}")

        n_local = dim_data["n_local_nodes"]

        # Construire le sous-tableau de valeurs aligné sur les nœuds locaux.
        # Les nœuds absents du champ (autres rangs MPI) reçoivent NaN.
        local_values = np.full((n_local, n_comp), np.nan, dtype=np.float64)
        for local_idx, g in enumerate(dim_data["global_node_ids"]):
            rank = global_to_value_rank.get(int(g))
            if rank is not None:
                local_values[local_idx] = field_values["values"][rank]

        # Construire un field_values local pour réutiliser _write_field_to_hdf5
        local_fv = dict(field_values)
        local_fv["values"] = local_values
        local_fv["n_entities"] = n_local
        _write_field_to_hdf5(fgrp, field_name, local_fv)


def _grid_xml_noeu(
    mesh_data: dict,
    field_values: dict,
    field_name: str,
    h5_name: str,
    time: Optional[float],
    step: int,
    groups_xml: dict = None,
) -> str:
    """
    Construit le XML d'une <Grid> NOEU (GridCollection Spatial) pour un instant.

    Structure produite (à insérer dans une GridCollection Temporal) :

      <Grid Name="step_000000" GridType="Collection" CollectionType="Spatial">
        <Time Value="..."/>          ← enfant direct de la grille temporelle
        <Grid Name="Lines" .../>
        <Grid Name="Surfaces" .../>
        <Grid Name="Volumes" .../>
      </Grid>

    La géométrie pointe vers /Mesh/<dim>/ (partagée entre tous les instants).
    Les attributs pointent vers /Fields/step{N:06d}/<dim>/.
    Les groupes (optionnels) sont insérés comme <Set> dans chaque sous-grille.

    Paramètres
    ----------
    groups_xml : dict {dim → xml_str} retourné par _groups_xml_noeu(), ou None.
    """

    def _item(path, shape_str, ntype="Float"):
        return (
            f'      <DataItem Format="HDF" NumberType="{ntype}" '
            f'Precision="8" Dimensions="{shape_str}">\n'
            f"        {h5_name}:{path}\n"
            f"      </DataItem>\n"
        )

    # <Time> est enfant direct de la Grid Spatial (pas d'une sous-grille)
    time_xml = f'  <Time Value="{time:.6g}"/>\n' if time is not None else ""
    subgrids_xml = ""

    for dim in sorted(mesh_data["dims"].keys()):
        dim_data = mesh_data["dims"][dim]
        dim_name = _DIM_NAMES[dim]
        n_cells = dim_data["n_cells"]
        n_local = dim_data["n_local_nodes"]
        conn = dim_data["connectivity"]
        h5_fields = f"/Fields/step{step:06d}/{dim_name}"

        # Détecter si la sous-grille est purement 1D pour choisir le bon
        # TopologyType : Mixed ne fonctionne pas pour les éléments 1D dans
        # VTK/ParaView ; on utilise Polyline avec connectivité plate.
        is_1d, xid, n_nodes_1d = _conn_is_pure_1d(conn)
        if is_1d:
            topo_name, npe = _XDMF_1D_NATIVE_TOPO[xid]
            # HDF5 contient déjà la connectivité plate (sans préfixes)
            conn_flat_size = n_cells * npe
            topo_xml = (
                f'    <Topology TopologyType="{topo_name}"'
                f' NodesPerElement="{npe}"'
                f' NumberOfElements="{n_cells}">\n'
                + _item(f"/Mesh/{dim_name}/Connectivity", str(conn_flat_size), "Int")
                + "    </Topology>\n"
            )
        else:
            topo_xml = (
                f'    <Topology TopologyType="Mixed" NumberOfElements="{n_cells}">\n'
                + _item(f"/Mesh/{dim_name}/Connectivity", str(conn.shape[0]), "Int")
                + "    </Topology>\n"
            )
        geom_xml = (
            '    <Geometry GeometryType="XYZ">\n'
            + _item(f"/Mesh/{dim_name}/Coordinates", f"{n_local} 3")
            + "    </Geometry>\n"
        )
        attr_xml = _attributes_xml(
            field_name, field_values, "Node", h5_name, h5_fields, n_entities_override=n_local
        )
        set_xml = (groups_xml or {}).get(dim, "")
        subgrids_xml += (
            f'  <Grid Name="{dim_name}" GridType="Uniform">\n'
            f"{topo_xml}{geom_xml}{attr_xml}{set_xml}"
            f"  </Grid>\n"
        )

    step_name = f"step_{step:06d}"
    return (
        f'<Grid Name="{step_name}" GridType="Collection" CollectionType="Spatial">\n'
        f"{time_xml}{subgrids_xml}"
        f"</Grid>\n"
    )


# ===========================================================================
# BLOC 6b — Écriture XDMF : chemin ELNO (grille à nœuds dupliqués)
# ===========================================================================


def _write_geometry_elno(hf, mesh_data: dict) -> None:
    """Écrit la géométrie ELNO (nœuds dupliqués) une seule fois dans /Mesh/."""
    grp = hf.require_group("Mesh")
    grp.create_dataset("Coordinates", data=mesh_data["coordinates"], compression="gzip")
    # Pour les maillages purement 1D, stocker la connectivité plate (Polyline)
    conn = mesh_data["connectivity"]
    is_1d, _xid, n_nodes_1d = _conn_is_pure_1d(conn)
    if is_1d:
        conn = _conn_strip_1d_ids(conn, n_nodes_1d)
    grp.create_dataset("Connectivity", data=conn, compression="gzip")


def _write_field_elno_step(hf, field_values: dict, field_name: str, step: int) -> None:
    """Écrit les valeurs ELNO pour un instant dans /Fields/step{step}/."""
    fgrp = hf.require_group(f"Fields/step{step:06d}")
    _write_field_to_hdf5(fgrp, field_name, field_values)


def _grid_xml_elno(
    mesh_data: dict,
    field_values: dict,
    field_name: str,
    h5_name: str,
    time: Optional[float],
    step: int,
    groups_xml: str = "",
) -> str:
    """
    Construit le XML d'une <Grid> ELNO pour un instant.

    Paramètres
    ----------
    groups_xml : fragment XML <Set> retourné par _groups_xml_elno(), ou "".
    """

    def _item(path, dims, ntype="Float"):
        return (
            f'      <DataItem Format="HDF" NumberType="{ntype}" '
            f'Precision="8" Dimensions="{dims}">\n'
            f"        {h5_name}:{path}\n"
            f"      </DataItem>\n"
        )

    n_dup = mesh_data["n_nodes"]
    n_cells = mesh_data["n_cells"]
    conn = mesh_data["connectivity"]
    # <Time> enfant direct de cette grille (reconnue par ParaView dans une
    # GridCollection Temporal)
    time_xml = f'  <Time Value="{time:.6g}"/>\n' if time is not None else ""
    h5_fields = f"/Fields/step{step:06d}"
    step_name = f"step_{step:06d}"

    # Maillage purement 1D → Polyline avec connectivité plate (sans préfixe)
    is_1d, xid, n_nodes_1d = _conn_is_pure_1d(conn)
    if is_1d:
        topo_name, npe = _XDMF_1D_NATIVE_TOPO[xid]
        conn_flat_size = n_cells * npe
        topo_xml = (
            f'    <Topology TopologyType="{topo_name}"'
            f' NodesPerElement="{npe}"'
            f' NumberOfElements="{n_cells}">\n'
            + _item("/Mesh/Connectivity", str(conn_flat_size), "Int")
            + "    </Topology>\n"
        )
    else:
        topo_xml = (
            f'    <Topology TopologyType="Mixed" NumberOfElements="{n_cells}">\n'
            + _item("/Mesh/Connectivity", str(conn.shape[0]), "Int")
            + "    </Topology>\n"
        )

    return (
        f'<Grid Name="{step_name}" GridType="Uniform">\n'
        f"{time_xml}"
        + topo_xml
        + '    <Geometry GeometryType="XYZ">\n'
        + _item("/Mesh/Coordinates", f"{n_dup} 3")
        + "    </Geometry>\n"
        + _attributes_xml(field_name, field_values, "Node", h5_name, h5_fields)
        + groups_xml
        + "</Grid>\n"
    )


# ===========================================================================
# BLOC 7 — Écriture XDMF : chemin ELGA (nuage PolyVertex)
# ===========================================================================


def _write_geometry_elga(hf, gauss_coords: dict) -> None:
    """Écrit les coordonnées des points de Gauss une seule fois dans /GaussCoords."""
    hf.require_group("/").create_dataset(
        "GaussCoords", data=gauss_coords["coords"], compression="gzip"
    )


def _write_field_elga_step(hf, field_values: dict, field_name: str, step: int) -> None:
    """Écrit les valeurs ELGA pour un instant dans /Fields/step{step}/."""
    fgrp = hf.require_group(f"Fields/step{step:06d}")
    _write_field_to_hdf5(fgrp, field_name, field_values)


def _grid_xml_elga(
    gauss_coords: dict,
    field_values: dict,
    field_name: str,
    h5_name: str,
    time: Optional[float],
    step: int,
) -> str:
    """Construit le XML d'une <Grid> ELGA PolyVertex pour un instant."""

    def _item(path, dims, ntype="Float"):
        return (
            f'      <DataItem Format="HDF" NumberType="{ntype}" '
            f'Precision="8" Dimensions="{dims}">\n'
            f"        {h5_name}:{path}\n"
            f"      </DataItem>\n"
        )

    n_pg = gauss_coords["n_pg"]
    # <Time> enfant direct de cette grille
    time_xml = f'  <Time Value="{time:.6g}"/>\n' if time is not None else ""
    h5_fields = f"/Fields/step{step:06d}"
    step_name = f"step_{step:06d}"

    return (
        f'<Grid Name="{step_name}" GridType="Uniform">\n'
        f"{time_xml}"
        f'    <Topology TopologyType="PolyVertex" NumberOfElements="{n_pg}"/>\n'
        '    <Geometry GeometryType="XYZ">\n'
        + _item("/GaussCoords", f"{n_pg} 3")
        + "    </Geometry>\n"
        + _attributes_xml(field_name, field_values, "Node", h5_name, h5_fields)
        + "</Grid>\n"
    )


# ===========================================================================
# BLOC 8b — Écriture HDF5 et XML par groupes (sous-grilles ParaView)
# ===========================================================================


# --- NOEU par groupes -------------------------------------------------------


def _write_geometry_noeu_groups(hf, groups_mesh: dict, coordinates: np.ndarray) -> None:
    """
    Écrit la géométrie (coordonnées + connectivité) de chaque groupe NOEU
    une seule fois dans /Groups/<group_name>/.
    """
    for gname, gdata in groups_mesh.items():
        grp = hf.require_group(f"Groups/{gname}")
        local_coords = coordinates[gdata["global_node_ids"]]
        grp.create_dataset("Coordinates", data=local_coords, compression="gzip")
        # Même correction que pour les sous-grilles dimensionnelles :
        # les groupes purement 1D doivent stocker la connectivité plate
        # (sans préfixe xdmf_id) pour être cohérents avec Polyline dans le XML.
        conn = gdata["connectivity"]
        is_1d, _xid, n_nodes_1d = _conn_is_pure_1d(conn)
        if is_1d:
            conn = _conn_strip_1d_ids(conn, n_nodes_1d)
        grp.create_dataset("Connectivity", data=conn, compression="gzip")


def _write_field_noeu_step_groups(
    hf, groups_mesh: dict, field_values: dict, field_name: str, step: int
) -> None:
    """
    Écrit les valeurs du champ NOEU pour chaque groupe dans
    /Fields/step{step}/Groups/<group_name>/.
    """
    global_to_value_rank = {
        int(node): rank for rank, node in enumerate(field_values["entity_points"])
    }
    n_comp = field_values["n_components"]
    for gname, gdata in groups_mesh.items():
        fgrp = hf.require_group(f"Fields/step{step:06d}/Groups/{gname}")
        n_local = gdata["n_local_nodes"]
        local_values = np.full((n_local, n_comp), np.nan, dtype=np.float64)
        for local_idx, g in enumerate(gdata["global_node_ids"]):
            rank = global_to_value_rank.get(int(g))
            if rank is not None:
                local_values[local_idx] = field_values["values"][rank]
        local_fv = dict(field_values)
        local_fv["values"] = local_values
        local_fv["n_entities"] = n_local
        _write_field_to_hdf5(fgrp, field_name, local_fv)


def _grid_xml_noeu_groups(
    groups_mesh: dict,
    field_values: dict,
    field_name: str,
    h5_name: str,
    time: Optional[float],
    step: int,
) -> str:
    """
    Construit le XML d'une GridCollection Spatial avec une <Grid> par groupe
    pour un champ NOEU.  Chaque groupe est un bloc indépendant dans ParaView.
    """

    def _item(path, shape_str, ntype="Float"):
        return (
            f'      <DataItem Format="HDF" NumberType="{ntype}" '
            f'Precision="8" Dimensions="{shape_str}">\n'
            f"        {h5_name}:{path}\n"
            f"      </DataItem>\n"
        )

    time_xml = f'  <Time Value="{time:.6g}"/>\n' if time is not None else ""
    subgrids_xml = ""
    for gname, gdata in groups_mesh.items():
        n_cells = gdata["n_cells"]
        n_local = gdata["n_local_nodes"]
        conn = gdata["connectivity"]
        h5_fields = f"/Fields/step{step:06d}/Groups/{gname}"
        # Groupe purement 1D → Polyline avec connectivité plate
        is_1d, xid, n_nodes_1d = _conn_is_pure_1d(conn)
        if is_1d:
            topo_name, npe = _XDMF_1D_NATIVE_TOPO[xid]
            conn_flat_size = n_cells * npe
            topo_xml = (
                f'    <Topology TopologyType="{topo_name}"'
                f' NodesPerElement="{npe}"'
                f' NumberOfElements="{n_cells}">\n'
                + _item(f"/Groups/{gname}/Connectivity", str(conn_flat_size), "Int")
                + "    </Topology>\n"
            )
        else:
            topo_xml = (
                f'    <Topology TopologyType="Mixed" NumberOfElements="{n_cells}">\n'
                + _item(f"/Groups/{gname}/Connectivity", str(conn.shape[0]), "Int")
                + "    </Topology>\n"
            )
        geom_xml = (
            '    <Geometry GeometryType="XYZ">\n'
            + _item(f"/Groups/{gname}/Coordinates", f"{n_local} 3")
            + "    </Geometry>\n"
        )
        attr_xml = _attributes_xml(
            field_name, field_values, "Node", h5_name, h5_fields, n_entities_override=n_local
        )
        subgrids_xml += (
            f'  <Grid Name="{gname}" GridType="Uniform">\n'
            f"{topo_xml}{geom_xml}{attr_xml}"
            f"  </Grid>\n"
        )
    step_name = f"step_{step:06d}"
    return (
        f'<Grid Name="{step_name}" GridType="Collection" CollectionType="Spatial">\n'
        f"{time_xml}{subgrids_xml}"
        f"</Grid>\n"
    )


# --- ELNO par groupes -------------------------------------------------------


def _write_geometry_elno_groups(hf, groups_elno: dict) -> None:
    """
    Écrit la géométrie ELNO (nœuds dupliqués + connectivité) de chaque groupe
    une seule fois dans /Groups/<group_name>/.
    """
    for gname, gdata in groups_elno.items():
        grp = hf.require_group(f"Groups/{gname}")
        grp.create_dataset("Coordinates", data=gdata["coordinates"], compression="gzip")
        # Groupes purement 1D ELNO : stocker la connectivité plate (Polyline)
        conn = gdata["connectivity"]
        is_1d, _xid, n_nodes_1d = _conn_is_pure_1d(conn)
        if is_1d:
            conn = _conn_strip_1d_ids(conn, n_nodes_1d)
        grp.create_dataset("Connectivity", data=conn, compression="gzip")


def _write_field_elno_step_groups(
    hf, groups_elno: dict, field_values: dict, field_name: str, step: int
) -> None:
    """
    Écrit les valeurs ELNO de chaque groupe dans
    /Fields/step{step}/Groups/<group_name>/.
    """
    for gname, gdata in groups_elno.items():
        fgrp = hf.require_group(f"Fields/step{step:06d}/Groups/{gname}")
        dup_idx = gdata["dup_indices"]
        local_fv = dict(field_values)
        local_fv["values"] = field_values["values"][dup_idx]
        local_fv["n_entities"] = len(dup_idx)
        _write_field_to_hdf5(fgrp, field_name, local_fv)


def _grid_xml_elno_groups(
    groups_elno: dict,
    field_values: dict,
    field_name: str,
    h5_name: str,
    time: Optional[float],
    step: int,
) -> str:
    """
    Construit le XML d'une GridCollection Spatial avec une <Grid> par groupe
    pour un champ ELNO (nœuds dupliqués, discontinu).
    """

    def _item(path, dims, ntype="Float"):
        return (
            f'      <DataItem Format="HDF" NumberType="{ntype}" '
            f'Precision="8" Dimensions="{dims}">\n'
            f"        {h5_name}:{path}\n"
            f"      </DataItem>\n"
        )

    time_xml = f'  <Time Value="{time:.6g}"/>\n' if time is not None else ""
    subgrids_xml = ""
    for gname, gdata in groups_elno.items():
        n_dup = gdata["n_nodes"]
        n_cells = gdata["n_cells"]
        conn = gdata["connectivity"]
        h5_fields = f"/Fields/step{step:06d}/Groups/{gname}"
        # Groupe purement 1D ELNO → Polyline avec connectivité plate
        is_1d, xid, n_nodes_1d = _conn_is_pure_1d(conn)
        if is_1d:
            topo_name, npe = _XDMF_1D_NATIVE_TOPO[xid]
            conn_flat_size = n_cells * npe
            topo_block = (
                f'    <Topology TopologyType="{topo_name}"'
                f' NodesPerElement="{npe}"'
                f' NumberOfElements="{n_cells}">\n'
                + _item(f"/Groups/{gname}/Connectivity", str(conn_flat_size), "Int")
                + "    </Topology>\n"
            )
        else:
            topo_block = (
                f'    <Topology TopologyType="Mixed" NumberOfElements="{n_cells}">\n'
                + _item(f"/Groups/{gname}/Connectivity", str(conn.shape[0]), "Int")
                + "    </Topology>\n"
            )
        subgrids_xml += (
            f'  <Grid Name="{gname}" GridType="Uniform">\n'
            + topo_block
            + '    <Geometry GeometryType="XYZ">\n'
            + _item(f"/Groups/{gname}/Coordinates", f"{n_dup} 3")
            + "    </Geometry>\n"
            + _attributes_xml(
                field_name, field_values, "Node", h5_name, h5_fields, n_entities_override=n_dup
            )
            + "  </Grid>\n"
        )
    step_name = f"step_{step:06d}"
    return (
        f'<Grid Name="{step_name}" GridType="Collection" CollectionType="Spatial">\n'
        f"{time_xml}{subgrids_xml}"
        f"</Grid>\n"
    )


# --- ELGA par groupes -------------------------------------------------------


def _write_geometry_elga_groups(hf, groups_elga: dict) -> None:
    """
    Écrit les coordonnées des PG de chaque groupe une seule fois dans
    /Groups/<group_name>/Coordinates.
    """
    for gname, gdata in groups_elga.items():
        grp = hf.require_group(f"Groups/{gname}")
        grp.create_dataset("Coordinates", data=gdata["coords"], compression="gzip")


def _write_field_elga_step_groups(
    hf, groups_elga: dict, field_values: dict, field_name: str, step: int
) -> None:
    """
    Écrit les valeurs ELGA de chaque groupe dans
    /Fields/step{step}/Groups/<group_name>/.
    """
    for gname, gdata in groups_elga.items():
        fgrp = hf.require_group(f"Fields/step{step:06d}/Groups/{gname}")
        pg_idx = gdata["pg_indices"]
        local_fv = dict(field_values)
        local_fv["values"] = field_values["values"][pg_idx]
        local_fv["n_entities"] = len(pg_idx)
        _write_field_to_hdf5(fgrp, field_name, local_fv)


def _grid_xml_elga_groups(
    groups_elga: dict,
    field_values: dict,
    field_name: str,
    h5_name: str,
    time: Optional[float],
    step: int,
) -> str:
    """
    Construit le XML d'une GridCollection Spatial avec une <Grid> PolyVertex
    par groupe pour un champ ELGA.
    """

    def _item(path, dims, ntype="Float"):
        return (
            f'      <DataItem Format="HDF" NumberType="{ntype}" '
            f'Precision="8" Dimensions="{dims}">\n'
            f"        {h5_name}:{path}\n"
            f"      </DataItem>\n"
        )

    time_xml = f'  <Time Value="{time:.6g}"/>\n' if time is not None else ""
    subgrids_xml = ""
    for gname, gdata in groups_elga.items():
        n_pg = gdata["n_pg"]
        h5_fields = f"/Fields/step{step:06d}/Groups/{gname}"
        subgrids_xml += (
            f'  <Grid Name="{gname}" GridType="Uniform">\n'
            f'    <Topology TopologyType="PolyVertex" NumberOfElements="{n_pg}"/>\n'
            + '    <Geometry GeometryType="XYZ">\n'
            + _item(f"/Groups/{gname}/Coordinates", f"{n_pg} 3")
            + "    </Geometry>\n"
            + _attributes_xml(
                field_name, field_values, "Node", h5_name, h5_fields, n_entities_override=n_pg
            )
            + "  </Grid>\n"
        )
    step_name = f"step_{step:06d}"
    return (
        f'<Grid Name="{step_name}" GridType="Collection" CollectionType="Spatial">\n'
        f"{time_xml}{subgrids_xml}"
        f"</Grid>\n"
    )


# ===========================================================================
# BLOC 8 — XdmfWriter : export multi-instants
# ===========================================================================


class XdmfWriter:
    """
    Écrit une série temporelle de champs Code_Aster dans un même fichier
    XDMF + HDF5.

    La géométrie (coordonnées, connectivité) est écrite une seule fois lors
    du premier appel à add_field(). Les instants suivants réutilisent cette
    géométrie et n'écrivent que les valeurs dans /Fields/step{N:06d}/.

    Les groupes de nœuds/mailles sont extraits lors du premier appel et écrits
    une seule fois. Les fragments XML <Set> correspondants sont injectés dans
    chaque instant (les groupes ne varient pas dans le temps).

    Utilisation
    -----------
    with XdmfWriter("/tmp/sigma", "Contraintes") as w:
        for step, t in enumerate(temps):
            champ = RESU.getField("SIEF_ELGA", step + 1)
            coor  = COOR_PG.getField("COOR_ELGA", step + 1)
            w.add_field(champ, time=t, coor_elga_field=coor)

    Paramètres du constructeur
    --------------------------
    output_stem    : préfixe des fichiers (sans extension)
    field_name     : nom affiché dans ParaView / VisIt
    topo_dims      : dimensions topologiques à exporter (défaut : {1,2,3}).
                     Inclut les éléments 1D (SEG2/SEG3), 2D (TRIA/QUAD) et
                     3D (HEXA/TETRA/PENTA/PYRAM) présents dans le maillage.
    export_groups  : si True (défaut), exporte les groupes de nœuds/mailles
                     comme <Set> XDMF si le maillage les expose

    Paramètres de add_field
    -----------------------
    field           : champ Code_Aster (NOEU, ELNO, ELGA)
    time            : instant de temps (float, ou None)
    coor_elga_field : obligatoire si et seulement si le champ est ELGA

    Contrainte
    ----------
    Tous les appels à add_field doivent concerner la même localisation
    (NOEU, ELNO ou ELGA) et le même maillage de support — la géométrie
    n'est écrite qu'une seule fois et n'est pas vérifiée à chaque instant.
    """

    def __init__(
        self, output_stem: str, field_name: str, topo_dims: set = None, export_groups: bool = True
    ):
        self._stem = output_stem
        self._field_name = field_name
        # Défaut {1,2,3} : toutes les dimensions topologiques.
        # Une GridCollection Spatial mêlant des dimensions différentes dans la
        # même <Grid> ferait planter vtkXdmfReader ; c'est évité ici car chaque
        # dimension (ou chaque groupe, en mode groupes) produit sa propre <Grid>.
        self._topo_dims = topo_dims if topo_dims is not None else {1, 2, 3}
        self._export_groups = export_groups
        self._h5_path = Path(output_stem + ".h5")
        self._xdmf_path = Path(output_stem + ".xdmf")
        self._h5_name = self._h5_path.name

        self._step = 0  # compteur d'instants
        self._loc = None  # localisation détectée au 1er appel
        self._mesh_data = None  # géométrie NOEU ou ELNO (fixe)
        self._gauss_data = None  # coordonnées PG ELGA (fixes)
        self._grids_xml = []  # un élément XML par instant
        self._hf = None  # fichier HDF5 ouvert
        self._groups = None  # groupes extraits du maillage (dict nodes/cells)
        self._groups_xml = None  # fragment XML des groupes (dict ou str selon loc)
        # Chemin par sous-grilles par groupe (ParaView block visibility)
        self._mesh_data_groups = None  # NOEU : dict group_name → group_data
        self._elno_groups = None  # ELNO : dict group_name → group_data
        self._elga_groups = None  # ELGA : dict group_name → group_data

    # --- Context manager ---------------------------------------------------

    def __enter__(self):
        h5py = _import_h5py()
        self._hf = h5py.File(self._h5_path, "w")
        return self

    def __exit__(self, *_):
        self._flush()
        if self._hf is not None:
            self._hf.close()

    # --- Méthode principale ------------------------------------------------

    def add_field(self, field, time: Optional[float] = None, coor_elga_field=None) -> None:
        """
        Ajoute un instant à la série temporelle.

        Le premier appel extrait et écrit la géométrie (et les groupes si
        export_groups=True) ; les suivants ne font qu'écrire les valeurs du
        champ pour le nouvel instant.
        """
        if self._hf is None:
            raise RuntimeError(
                "XdmfWriter doit être utilisé comme context manager :\n"
                "    with XdmfWriter(...) as w:\n"
                "        w.add_field(...)"
            )

        print(f"[INFO] Extraction du champ '{self._field_name}' (step {self._step})...")
        field_values = _extract_field_values(field)
        loc = field_values["localization"]

        if self._loc is None:
            self._loc = loc
        elif loc != self._loc:
            raise ValueError(
                f"Localisation incohérente entre les instants : "
                f"'{self._loc}' attendu, '{loc}' reçu au step {self._step}."
            )

        print(
            f"       → localisation : {loc}, "
            f"{field_values['n_entities']} entités, "
            f"{field_values['n_components']} composante(s) : "
            f"{field_values['components']}"
        )

        if loc == "ELGA":
            self._add_elga(field, field_values, time, coor_elga_field)
        elif loc == "ELNO":
            self._add_elno(field, field_values, time)
        else:
            self._add_noeu(field, field_values, time)

        self._step += 1

    # --- Implémentations par localisation ----------------------------------

    def _add_noeu(self, field, field_values, time):
        if self._mesh_data is None:
            print("[INFO] Extraction du maillage (géométrie, une seule fois)...")
            raw = _extract_mesh_data(field.getMesh())
            # Filtrer les dimensions non souhaitées (ex. exclure les 1D)
            raw["dims"] = {d: v for d, v in raw["dims"].items() if d in self._topo_dims}
            if not raw["dims"]:
                raise ValueError(
                    f"Aucune maille dans les dimensions {self._topo_dims} "
                    f"(dimensions présentes : {set(raw['dims'].keys())})."
                )
            self._mesh_data = raw
            dims_str = "+".join(_DIM_NAMES[d] for d in sorted(self._mesh_data["dims"]))
            print(f"       → {self._mesh_data['n_nodes']} nœuds ({dims_str})")

            # Extraction des groupes (une seule fois)
            if self._export_groups:
                mesh = field.getMesh()
                self._groups = _extract_groups(mesh)
                has_cell_groups = bool(self._groups["cells"])
                if has_cell_groups:
                    n_cg = len(self._groups["cells"])
                    print(f"[INFO] Groupes NOEU : {n_cg} groupe(s) de mailles → sous-grilles")
                    # Chemin par sous-grilles
                    self._mesh_data_groups = _extract_mesh_by_groups(
                        self._mesh_data, self._groups, self._topo_dims
                    )
                    _write_geometry_noeu_groups(
                        self._hf, self._mesh_data_groups, self._mesh_data["coordinates"]
                    )
                else:
                    # Pas de groupes de mailles → chemin classique par dimension
                    _write_geometry_noeu(self._hf, self._mesh_data)
                    self._groups_xml = {}
            else:
                _write_geometry_noeu(self._hf, self._mesh_data)
                self._groups_xml = {}

        if self._mesh_data_groups is not None:
            # Chemin par sous-grilles par groupe
            _write_field_noeu_step_groups(
                self._hf, self._mesh_data_groups, field_values, self._field_name, self._step
            )
            self._grids_xml.append(
                _grid_xml_noeu_groups(
                    self._mesh_data_groups,
                    field_values,
                    self._field_name,
                    self._h5_name,
                    time,
                    self._step,
                )
            )
        else:
            # Chemin classique par dimension topologique
            _write_field_noeu_step(
                self._hf, self._mesh_data, field_values, self._field_name, self._step
            )
            self._grids_xml.append(
                _grid_xml_noeu(
                    self._mesh_data,
                    field_values,
                    self._field_name,
                    self._h5_name,
                    time,
                    self._step,
                    groups_xml=self._groups_xml,
                )
            )

    def _add_elno(self, field, field_values, time):
        if self._mesh_data is None:
            print("[INFO] Extraction du maillage ELNO (géométrie, une seule fois)...")
            self._mesh_data = _extract_mesh_data_elno(field.getMesh(), field_values)
            print(
                f"       → {self._mesh_data['n_cells']} mailles, "
                f"{self._mesh_data['n_nodes']} nœuds dupliqués"
            )

            if self._export_groups:
                mesh = field.getMesh()
                self._groups = _extract_groups(mesh)
                has_cell_groups = bool(self._groups["cells"])
                if has_cell_groups:
                    n_cg = len(self._groups["cells"])
                    print(f"[INFO] Groupes ELNO : {n_cg} groupe(s) de mailles → sous-grilles")
                    self._elno_groups = _extract_elno_by_groups(self._mesh_data, self._groups)
                    _write_geometry_elno_groups(self._hf, self._elno_groups)
                else:
                    _write_geometry_elno(self._hf, self._mesh_data)
                    self._groups_xml = ""
            else:
                _write_geometry_elno(self._hf, self._mesh_data)
                self._groups_xml = ""

        if self._elno_groups is not None:
            # Chemin par sous-grilles par groupe
            _write_field_elno_step_groups(
                self._hf, self._elno_groups, field_values, self._field_name, self._step
            )
            self._grids_xml.append(
                _grid_xml_elno_groups(
                    self._elno_groups,
                    field_values,
                    self._field_name,
                    self._h5_name,
                    time,
                    self._step,
                )
            )
        else:
            # Chemin classique (grille unique à nœuds dupliqués)
            _write_field_elno_step(self._hf, field_values, self._field_name, self._step)
            self._grids_xml.append(
                _grid_xml_elno(
                    self._mesh_data,
                    field_values,
                    self._field_name,
                    self._h5_name,
                    time,
                    self._step,
                    groups_xml=self._groups_xml or "",
                )
            )

    def _add_elga(self, field, field_values, time, coor_elga_field):
        if coor_elga_field is None:
            raise ValueError(
                "Le champ est ELGA mais 'coor_elga_field' n'est pas fourni.\n"
                "Passez-le à add_field(coor_elga_field=...)."
            )
        if self._gauss_data is None:
            print("[INFO] Extraction des coordonnées ELGA (géométrie, une seule fois)...")
            self._gauss_data = _extract_gauss_coords(coor_elga_field, field)
            print(
                f"       → {self._gauss_data['n_pg']} points de Gauss "
                f"({'2D' if self._gauss_data['is_2d'] else '3D'})"
            )

            if self._export_groups:
                mesh = None
                try:
                    mesh = field.getMesh()
                except AttributeError:
                    pass
                if mesh is not None:
                    self._groups = _extract_groups(mesh)
                    has_cell_groups = bool(self._groups["cells"])
                    if has_cell_groups:
                        n_cg = len(self._groups["cells"])
                        print(f"[INFO] Groupes ELGA : {n_cg} groupe(s) de mailles → sous-grilles")
                        self._elga_groups = _extract_elga_by_groups(
                            self._gauss_data, field_values, self._groups
                        )
                        _write_geometry_elga_groups(self._hf, self._elga_groups)
                    else:
                        _write_geometry_elga(self._hf, self._gauss_data)
                else:
                    _write_geometry_elga(self._hf, self._gauss_data)
            else:
                _write_geometry_elga(self._hf, self._gauss_data)

        n_pg = self._gauss_data["n_pg"]
        if field_values["n_entities"] != n_pg:
            raise ValueError(
                f"Incohérence COOR_ELGA / champ ELGA au step {self._step} : "
                f"{n_pg} PG vs {field_values['n_entities']} entités."
            )

        if self._elga_groups is not None:
            # Chemin par sous-grilles par groupe
            _write_field_elga_step_groups(
                self._hf, self._elga_groups, field_values, self._field_name, self._step
            )
            self._grids_xml.append(
                _grid_xml_elga_groups(
                    self._elga_groups,
                    field_values,
                    self._field_name,
                    self._h5_name,
                    time,
                    self._step,
                )
            )
        else:
            # Chemin classique (nuage global de PG)
            _write_field_elga_step(self._hf, field_values, self._field_name, self._step)
            self._grids_xml.append(
                _grid_xml_elga(
                    self._gauss_data,
                    field_values,
                    self._field_name,
                    self._h5_name,
                    time,
                    self._step,
                )
            )

    # --- Écriture du fichier XDMF ------------------------------------------

    def _flush(self):
        """Écrit le fichier .xdmf avec la GridCollection Temporal."""
        if not self._grids_xml:
            return

        # Indentation des grilles dans la collection temporelle
        grids_indented = "\n".join(
            "    " + line for grid_xml in self._grids_xml for line in grid_xml.splitlines()
        )

        xdmf = f"""<?xml version="1.0" ?>
<!DOCTYPE Xdmf SYSTEM "Xdmf.dtd" []>
<Xdmf Version="2.0">
  <Domain>
    <Grid Name="{self._field_name}" GridType="Collection" CollectionType="Temporal">
{grids_indented}
    </Grid>
  </Domain>
</Xdmf>
"""
        self._xdmf_path.write_text(xdmf, encoding="utf-8")
        print(f"[OK] {self._step} instant(s) → " f"{self._xdmf_path}  +  {self._h5_path}")


# ===========================================================================
# POINT D'ENTRÉE UNIQUE (mono-instant)
# ===========================================================================


def export_field_to_xdmf(
    field,
    field_name: str = "Champ",
    output_stem: str = "export_aster",
    time: Optional[float] = None,
    coor_elga_field=None,
    topo_dims: set = None,
    export_groups: bool = True,
) -> None:
    """
    Exporte un champ Code_Aster au format XDMF + HDF5 (mono-instant).

    Pour une série temporelle, utilisez XdmfWriter :

        with XdmfWriter(output_stem, field_name) as w:
            for t, field_t in zip(times, fields):
                w.add_field(field_t, time=t, coor_elga_field=coor_t)

    Paramètres
    ----------
    field           : cham_no_sdaster ou cham_elem_sdaster
    field_name      : nom affiché dans ParaView / VisIt
    output_stem     : préfixe des fichiers de sortie (sans extension)
    time            : instant de temps (optionnel)
    coor_elga_field : champ COOR_ELGA — obligatoire pour les champs ELGA
    topo_dims       : dimensions topologiques à exporter (défaut : {1,2,3}).
                      Inclut 1D (SEG2/SEG3), 2D (TRIA/QUAD) et 3D (HEXA/…).
                      Passer {2,3} pour ignorer les éléments 1D si désiré.
    export_groups   : si True (défaut), exporte les groupes de nœuds/mailles
                      comme éléments <Set> XDMF, visibles dans ParaView.
                      Passer False pour désactiver.
    """
    with XdmfWriter(output_stem, field_name, topo_dims=topo_dims, export_groups=export_groups) as w:
        w.add_field(field, time=time, coor_elga_field=coor_elga_field)


# ===========================================================================
# Classes factices pour tests et démonstrations
# ===========================================================================

# Scénario : maillage mixte réaliste (poutre + coque + volume)
#   - 1 SEG2  (poutre, nœuds 0-1)
#   - 1 TRIA3 (coque,  nœuds 1-2-3)
#   - 1 HEXA8 (volume, nœuds 3-4-5-6-7-8-9-10)
#   → 11 nœuds au total, 3 dimensions topologiques → 3 sous-grilles XDMF
#
# Champ NOEU hétérogène :
#   - Nœuds de la poutre (0-1)  : DX, DY, DZ (pas de rotations)
#   - Nœuds de la coque  (1-3)  : DX, DY, DZ, DRX, DRY, DRZ
#   - Nœuds du volume    (3-10) : DX, DY, DZ (pas de rotations)
#   Nœuds partagés entre zones portent l'union de leurs composantes


class _FakeCoordField:
    def __init__(self, data):
        self._data = data

    def getValues(self):
        return self._data


class _FakeMixedMesh:
    """Maillage mixte : 1 SEG2 + 1 TRIA3 + 1 HEXA8, 11 nœuds.
    Groupes factices pour tester l'export :
      - Nœuds  : BORD_GAUCHE (0,1), BORD_DROIT (9,10)
      - Mailles : ZONE_VOLUME (maille 2 = HEXA8), COQUE (maille 1 = TRIA3),
                  POUTRE (maille 0 = SEG2)
    """

    def getCoordinates(self):
        pts = [
            # nœud 0 : extrémité poutre
            -1.0,
            0.5,
            0.5,
            # nœud 1 : jonction poutre-coque
            0.0,
            0.5,
            0.5,
            # nœuds 2-3 : autres coins TRIA3 (coque)
            0.0,
            0.0,
            0.5,
            0.0,
            0.0,
            0.0,
            # nœuds 4-10 : HEXA8 (volume) — partage le nœud 3
            1.0,
            0.0,
            0.0,
            1.0,
            1.0,
            0.0,
            0.0,
            1.0,
            0.0,
            0.0,
            0.0,
            1.0,
            1.0,
            0.0,
            1.0,
            1.0,
            1.0,
            1.0,
            0.0,
            1.0,
            1.0,
        ]
        return _FakeCoordField(pts)

    def getConnectivity(self):
        return [
            [0, 1],  # SEG2  : poutre  (idx global 0)
            [1, 2, 3],  # TRIA3 : coque   (idx global 1)
            [3, 4, 5, 6, 7, 8, 9, 10],  # HEXA8 : volume (idx global 2)
        ]

    def getCellTypeName(self, index):
        return ["SEG2", "TRIA3", "HEXA8"][index]

    def getGroupsOfNodes(self):
        return ["BORD_GAUCHE", "BORD_DROIT"]

    def getGroupsOfCells(self):
        return ["ZONE_VOLUME", "COQUE", "POUTRE"]

    def getNodes(self, group_name):
        return {"BORD_GAUCHE": [0, 1], "BORD_DROIT": [9, 10]}[group_name]

    def getCells(self, group_name):
        # indices globaux 0-based dans getConnectivity()
        return {"ZONE_VOLUME": [2], "COQUE": [1], "POUTRE": [0]}[group_name]


class _FakeMesh(_FakeMixedMesh):
    """Maillage simple : 2 HEXA8 côte à côte, 12 nœuds.
    Groupes factices :
      - Nœuds : FACE_GAUCHE (0,1,2,3), FACE_DROITE (8,9,10,11)
      - Mailles : HEXA_GAUCHE (0), HEXA_DROIT (1)
    """

    def getCoordinates(self):
        pts = [
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,
            0.0,
            0.0,
            0.0,
            1.0,
            0.0,
            1.0,
            1.0,
            1.0,
            0.0,
            0.0,
            1.0,
            1.0,
            0.0,
            1.0,
            0.0,
            1.0,
            1.0,
            1.0,
            1.0,
            2.0,
            0.0,
            0.0,
            2.0,
            1.0,
            0.0,
            2.0,
            0.0,
            1.0,
            2.0,
            1.0,
            1.0,
        ]
        return _FakeCoordField(pts)

    def getConnectivity(self):
        return [[0, 1, 5, 4, 2, 3, 7, 6], [4, 5, 9, 8, 6, 7, 11, 10]]

    def getCellTypeName(self, index):
        return "HEXA8"

    def getGroupsOfNodes(self):
        return ["FACE_GAUCHE", "FACE_DROITE"]

    def getGroupsOfCells(self):
        return ["HEXA_GAUCHE", "HEXA_DROIT"]

    def getNodes(self, group_name):
        return {"FACE_GAUCHE": [0, 1, 2, 3], "FACE_DROITE": [8, 9, 10, 11]}[group_name]

    def getCells(self, group_name):
        return {"HEXA_GAUCHE": [0], "HEXA_DROIT": [1]}[group_name]


class _FakeFieldNoeu:
    """
    Champ NOEU — déplacement sur maillage mixte (SEG2 + TRIA3 + HEXA8).
    Composantes hétérogènes :
      - Nœuds poutre (0-1) : DX, DY, DZ uniquement
      - Nœuds coque  (1-3) : DX, DY, DZ, DRX, DRY, DRZ
      - Nœuds volume (3-10): DX, DY, DZ uniquement
    """

    def getMesh(self):
        return _FakeMixedMesh()

    def getComponents(self):
        return ["DX", "DY", "DZ", "DRX", "DRY", "DRZ"]

    def getLocalization(self):
        return "NOEU"

    def getValuesWithDescription(self, components):
        rng = np.random.default_rng(42)
        # Nœuds 0-1 : poutre → DX/DY/DZ seulement
        # Nœuds 1-3 : coque  → toutes les composantes
        # Nœuds 3-10: volume → DX/DY/DZ seulement
        shell_nodes = {1, 2, 3}
        values, nodes_idx, names = [], [], []
        for node in range(11):
            comps_here = components if node in shell_nodes else ["DX", "DY", "DZ"]
            for comp in comps_here:
                if comp in components:
                    values.append(float(rng.uniform(0, 0.01)))
                    nodes_idx.append(node)
                    names.append(comp)
        return values, (nodes_idx, names)


class _FakeFieldElno:
    """
    Champ ELNO — contrainte scalaire SIXX sur les 2 HEXA8.
    Valeurs volontairement discontinues aux 4 nœuds géométriquement partagés
    (x=1) pour vérifier que la grille dupliquée préserve la discontinuité.
    """

    def getMesh(self):
        return _FakeMesh()

    def getComponents(self):
        return ["SIXX"]

    def getLocalization(self):
        return "ELNO"

    def getValuesWithDescription(self, components):
        # Champ ELNO réel : description = (cells_idx, comp_names, points_idx, _)
        # — 4 éléments, même forme que pour ELGA.
        sigma_gauche = [100e6, 100e6, 200e6, 200e6, 100e6, 100e6, 200e6, 200e6]
        sigma_droite = [300e6, 300e6, 400e6, 400e6, 300e6, 300e6, 400e6, 400e6]

        values, cells, points, names = [], [], [], []
        for cell_i, sigma_vals in enumerate([sigma_gauche, sigma_droite]):
            for point_i, val in enumerate(sigma_vals):
                values.append(val)
                cells.append(cell_i)
                points.append(point_i)
                names.append("SIXX")
        return values, (cells, names, points, None)


class _FakeSimpleFieldComponent:
    """Simule un accesseur de composante d'un SimpleFieldOnCells (ex. .X, .SIXX)."""

    def __init__(self, flat_values):
        self._flat_values = np.asarray(flat_values, dtype=np.float64)

    def onSupportOf(self, reference_component):
        # Dans la vraie API, onSupportOf réaligne sur le support (mailles,
        # points) de reference_component. Ici les deux champs factices
        # COOR_ELGA et SIEF_ELGA partagent déjà le même support (2 mailles
        # × 8 PG), donc on renvoie directement les valeurs.
        return self

    @property
    def values(self):
        # masked array factice : .compressed() retire les valeurs masquées
        return np.ma.array(self._flat_values, mask=False)


class _FakeSimpleFieldOnCells:
    """Simule un SimpleFieldOnCells avec accès aux composantes par attribut."""

    def __init__(self, components_dict):
        self._components_dict = components_dict
        for name, flat_values in components_dict.items():
            setattr(self, name, _FakeSimpleFieldComponent(flat_values))

    def getComponents(self):
        return list(self._components_dict.keys())


class _FakeCoorElga:
    """Champ COOR_ELGA — 8 PG (2×2×2) sur chacun des 2 HEXA8."""

    def getComponents(self):
        return ["X", "Y", "Z", "W"]

    def getLocalization(self):
        return "ELGA"

    def getValuesWithDescription(self, components):
        # Champ ELGA réel : description = (cells_idx, comp_names, points_idx, _)
        g = 1.0 / np.sqrt(3.0)
        values, cells, points, names = [], [], [], []
        for cell_i, x0 in enumerate([0.0, 1.0]):
            point_i = 0
            for xi in [-g, g]:
                for eta in [-g, g]:
                    for zeta in [-g, g]:
                        coords = {
                            "X": x0 + 0.5 * (1 + xi),
                            "Y": 0.5 * (1 + eta),
                            "Z": 0.5 * (1 + zeta),
                        }
                        for comp in components:
                            values.append(coords[comp])
                            cells.append(cell_i)
                            points.append(point_i)
                            names.append(comp)
                        point_i += 1
        return values, (cells, names, points, None)

    def toSimpleFieldOnCells(self):
        # 16 PG (2 mailles × 8), dans l'ordre maille puis point local
        g = 1.0 / np.sqrt(3.0)
        xs, ys, zs = [], [], []
        for x0 in [0.0, 1.0]:
            for xi in [-g, g]:
                for eta in [-g, g]:
                    for zeta in [-g, g]:
                        xs.append(x0 + 0.5 * (1 + xi))
                        ys.append(0.5 * (1 + eta))
                        zs.append(0.5 * (1 + zeta))
        return _FakeSimpleFieldOnCells({"X": xs, "Y": ys, "Z": zs})


class _FakeFieldElga:
    """Champ ELGA — contraintes SIEF (6 composantes Voigt) sur 16 PG (2×8).
    Défini sur _FakeMesh (2 HEXA8) qui expose des groupes HEXA_GAUCHE/HEXA_DROIT.
    """

    def getMesh(self):
        return _FakeMesh()

    def getComponents(self):
        return ["SIXX", "SIYY", "SIZZ", "SIXY", "SIXZ", "SIYZ"]

    def getLocalization(self):
        return "ELGA"

    def getValuesWithDescription(self, components):
        # Champ ELGA réel : description = (cells_idx, comp_names, points_idx, _)
        rng = np.random.default_rng(7)
        values, cells, points, names = [], [], [], []
        for cell_i in range(2):
            for point_i in range(8):
                for comp in components:
                    v = float(rng.uniform(-200e6, 200e6))
                    if comp in ("SIXX", "SIYY", "SIZZ"):
                        v *= 3
                    values.append(v)
                    cells.append(cell_i)
                    points.append(point_i)
                    names.append(comp)
        return values, (cells, names, points, None)

    def toSimpleFieldOnCells(self):
        sixx = [1.0] * 16  # peu importe les valeurs : sert juste de support
        return _FakeSimpleFieldOnCells({"SIXX": sixx})


class _FakeFieldElnoMixed:
    """
    Champ ELNO — contrainte SIXX sur maillage mixte (SEG2 + TRIA3 + HEXA8).
    Utilisé pour tester l'export d'éléments 1D (comportement par défaut).
      - SEG2  (maille 0) : 2 nœuds dupliqués
      - TRIA3 (maille 1) : 3 nœuds dupliqués
      - HEXA8 (maille 2) : 8 nœuds dupliqués
    """

    def getMesh(self):
        return _FakeMixedMesh()

    def getComponents(self):
        return ["SIXX"]

    def getLocalization(self):
        return "ELNO"

    def getValuesWithDescription(self, components):
        # SEG2 : 2 points locaux, TRIA3 : 3, HEXA8 : 8
        cell_nodes = {0: 2, 1: 3, 2: 8}
        rng = np.random.default_rng(99)
        values, cells, points, names = [], [], [], []
        for cell_i, n_pts in sorted(cell_nodes.items()):
            for point_i in range(n_pts):
                values.append(float(rng.uniform(0, 100e6)))
                cells.append(cell_i)
                points.append(point_i)
                names.append("SIXX")
        return values, (cells, names, points, None)


if __name__ == "__main__":
    import os

    os.makedirs("/tmp/demo_xdmf", exist_ok=True)

    print("=" * 60)
    print("Démo 1 (mono-instant) : NOEU maillage mixte, via export_field_to_xdmf")
    print("=" * 60)
    export_field_to_xdmf(
        field=_FakeFieldNoeu(),
        field_name="Deplacement",
        output_stem="/tmp/demo_xdmf/depl",
        time=0.0,
    )

    print()
    print("=" * 60)
    print("Démo 2 (multi-instants) : NOEU — 3 instants via XdmfWriter")
    print("=" * 60)
    temps = [0.0, 0.5, 1.0]
    with XdmfWriter("/tmp/demo_xdmf/depl_serie", "Deplacement") as w:
        for t in temps:
            w.add_field(_FakeFieldNoeu(), time=t)

    print()
    print("=" * 60)
    print("Démo 3 (multi-instants) : ELNO — 3 instants")
    print("=" * 60)
    with XdmfWriter("/tmp/demo_xdmf/sigma_elno_serie", "Sigma_ELNO") as w:
        for t in temps:
            w.add_field(_FakeFieldElno(), time=t)

    print()
    print("=" * 60)
    print("Démo 4 (multi-instants) : ELGA — 3 instants")
    print("=" * 60)
    with XdmfWriter("/tmp/demo_xdmf/sigma_elga_serie", "Contraintes") as w:
        for t in temps:
            w.add_field(_FakeFieldElga(), time=t, coor_elga_field=_FakeCoorElga())

    print()
    print("=" * 60)
    print("Démo 5 : erreur si ELGA sans coor_elga_field")
    print("=" * 60)
    try:
        with XdmfWriter("/tmp/demo_xdmf/erreur", "Contraintes") as w:
            w.add_field(_FakeFieldElga())
    except ValueError as e:
        print(f"[ValueError attendue] {e}")

    # --- Vérifications structurelles ----------------------------------------
    import h5py as _h5py

    print()
    print("=" * 60)
    print("Vérification : NOEU mono-instant — structure GridCollection par groupes")
    print("=" * 60)
    xdmf_txt = open("/tmp/demo_xdmf/depl.xdmf").read()
    assert 'CollectionType="Spatial"' in xdmf_txt or 'CollectionType="Temporal"' in xdmf_txt
    # Avec des groupes de mailles, la structure est par groupe (pas par dimension)
    assert '"Lines"' not in xdmf_txt, "Lines ne devrait pas apparaître"
    # Les sous-grilles sont maintenant nommées par groupe
    assert '<Grid Name="ZONE_VOLUME"' in xdmf_txt
    assert '<Grid Name="COQUE"' in xdmf_txt
    assert '<Grid Name="TOUT"' in xdmf_txt
    with _h5py.File("/tmp/demo_xdmf/depl.h5", "r") as hf:
        for gname in ("ZONE_VOLUME", "COQUE", "TOUT"):
            coords = hf[f"Groups/{gname}/Coordinates"][:]
            dx = hf[f"Fields/step000000/Groups/{gname}/Deplacement_DX"][:]
            assert dx.shape[0] == coords.shape[0], f"Incohérence {gname}"
            print(f"  {gname:12s} : {coords.shape[0]:2d} nœuds, DX shape={dx.shape}  ✓")
        # Von Mises ne doit pas être calculé pour un champ de déplacement
        assert "Deplacement_VonMises" not in hf[f"Fields/step000000/Groups/TOUT"]
        print("OK : Von Mises absent pour le champ Deplacement.")
    print("OK : structure NOEU mono-instant correcte (sous-grilles par groupe).")

    print()
    print("=" * 60)
    print("Vérification : NOEU — sous-grilles par groupe de mailles")
    print("=" * 60)
    # Les groupes de mailles doivent apparaître comme des <Grid> nommés
    assert '<Grid Name="ZONE_VOLUME"' in xdmf_txt, "Sous-grille ZONE_VOLUME absente du XDMF"
    assert '<Grid Name="COQUE"' in xdmf_txt, "Sous-grille COQUE absente du XDMF"
    assert '<Grid Name="TOUT"' in xdmf_txt, "Sous-grille synthétique TOUT absente du XDMF"
    # Les anciens <Set> ne doivent plus être présents
    assert (
        '<Set Name="ZONE_VOLUME"' not in xdmf_txt
    ), "<Set> ZONE_VOLUME ne devrait plus exister (remplacé par sous-grille)"
    print("  Sous-grilles ZONE_VOLUME, COQUE, TOUT présentes ✓")
    # Le HDF5 doit contenir /Groups/<group_name>/Coordinates et le champ
    with _h5py.File("/tmp/demo_xdmf/depl.h5", "r") as hf:
        for gname in ("ZONE_VOLUME", "COQUE", "TOUT"):
            assert (
                f"Groups/{gname}/Coordinates" in hf
            ), f"Géométrie du groupe '{gname}' absente du HDF5"
            assert (
                f"Fields/step000000/Groups/{gname}/Deplacement_DX" in hf
            ), f"Champ DX du groupe '{gname}' absent du HDF5"
            n_nodes = hf[f"Groups/{gname}/Coordinates"].shape[0]
            n_vals = hf[f"Fields/step000000/Groups/{gname}/Deplacement_DX"].shape[0]
            assert (
                n_nodes == n_vals
            ), f"Incohérence nœuds/valeurs pour groupe '{gname}' : {n_nodes} vs {n_vals}"
            print(f"  {gname:12s} : {n_nodes} nœuds, DX aligné ✓")
    print("OK : sous-grilles NOEU par groupe correctes.")

    print()
    print("=" * 60)
    print("Vérification : NOEU multi-instants — sous-grilles partagées, 3 steps")
    print("=" * 60)
    xdmf_txt = open("/tmp/demo_xdmf/depl_serie.xdmf").read()
    assert 'CollectionType="Temporal"' in xdmf_txt, "Collection Temporal absente !"
    # Chaque sous-grille par groupe doit apparaître une fois par step (3×)
    assert (
        xdmf_txt.count('<Grid Name="ZONE_VOLUME"') == 3
    ), "ZONE_VOLUME devrait apparaître dans les 3 steps"
    assert xdmf_txt.count('<Grid Name="TOUT"') == 3, "TOUT devrait apparaître dans les 3 steps"
    with _h5py.File("/tmp/demo_xdmf/depl_serie.h5", "r") as hf:
        # Géométrie écrite une seule fois dans /Groups/
        for gname in ("ZONE_VOLUME", "COQUE", "TOUT"):
            assert f"Groups/{gname}/Coordinates" in hf, f"Géométrie du groupe '{gname}' absente"
        print("  Géométrie partagée (Groups/*) : présente une seule fois ✓")
        # 3 steps de valeurs dans chaque groupe
        for step in range(3):
            for gname in ("ZONE_VOLUME", "COQUE", "TOUT"):
                key = f"Fields/step{step:06d}/Groups/{gname}/Deplacement_DX"
                assert key in hf, f"Dataset manquant : {key}"
        print(f"  {len(temps)} steps × groupes de valeurs (/Fields/step*/Groups/*/) ✓")
    print("OK : série temporelle NOEU avec sous-grilles par groupe correcte.")

    print()
    print("=" * 60)
    print("Vérification : ELNO multi-instants — sous-grilles + discontinuité")
    print("=" * 60)
    with _h5py.File("/tmp/demo_xdmf/sigma_elno_serie.h5", "r") as hf:
        # Géométrie par groupe (HEXA_GAUCHE=8 dup nœuds, HEXA_DROIT=8, TOUT=16)
        assert "Groups/HEXA_GAUCHE/Coordinates" in hf, "Géométrie HEXA_GAUCHE absente du HDF5 ELNO"
        assert "Groups/TOUT/Coordinates" in hf, "Géométrie TOUT absente du HDF5 ELNO"
        n_hg = hf["Groups/HEXA_GAUCHE/Coordinates"].shape[0]
        n_tot = hf["Groups/TOUT/Coordinates"].shape[0]
        assert n_hg == 8, f"HEXA_GAUCHE devrait avoir 8 nœuds dup, a {n_hg}"
        assert n_tot == 16, f"TOUT devrait avoir 16 nœuds dup, a {n_tot}"
        print(f"  Géométrie : HEXA_GAUCHE={n_hg}, TOUT={n_tot} nœuds dup ✓")
        for step in range(3):
            # Valeurs par groupe alignées sur les nœuds dup locaux
            sg_hg = hf[f"Fields/step{step:06d}/Groups/HEXA_GAUCHE/Sigma_ELNO"][:]
            sg_tot = hf[f"Fields/step{step:06d}/Groups/TOUT/Sigma_ELNO"][:]
            assert len(sg_hg) == 8, f"Step {step} HEXA_GAUCHE : {len(sg_hg)} (attendu 8)"
            assert len(sg_tot) == 16, f"Step {step} TOUT : {len(sg_tot)} (attendu 16)"
            assert sg_tot[0] != sg_tot[8], f"Step {step} : discontinuité non préservée"
        print(f"  3 steps, valeurs alignées, discontinuité préservée ✓")
    xdmf_elno = open("/tmp/demo_xdmf/sigma_elno_serie.xdmf").read()
    assert '<Grid Name="HEXA_GAUCHE"' in xdmf_elno, "Sous-grille HEXA_GAUCHE absente du XDMF ELNO"
    assert '<Grid Name="TOUT"' in xdmf_elno, "Sous-grille TOUT absente du XDMF ELNO"
    assert (
        '<Set Name="HEXA_GAUCHE"' not in xdmf_elno
    ), "<Set> HEXA_GAUCHE ne devrait plus exister (remplacé par sous-grille)"
    print("  Sous-grilles HEXA_GAUCHE, HEXA_DROIT, TOUT dans XDMF ELNO ✓")
    print("OK : série temporelle ELNO avec sous-grilles par groupe correcte.")

    print()
    print("=" * 60)
    print("Vérification : ELGA multi-instants — sous-grilles par groupe")
    print("=" * 60)
    with _h5py.File("/tmp/demo_xdmf/sigma_elga_serie.h5", "r") as hf:
        # Géométrie par groupe : HEXA_GAUCHE=8 PG, HEXA_DROIT=8 PG, TOUT=16 PG
        assert "Groups/HEXA_GAUCHE/Coordinates" in hf, "Géométrie HEXA_GAUCHE absente du HDF5 ELGA"
        assert "Groups/TOUT/Coordinates" in hf, "Géométrie TOUT absente du HDF5 ELGA"
        n_hg = hf["Groups/HEXA_GAUCHE/Coordinates"].shape[0]
        n_tot = hf["Groups/TOUT/Coordinates"].shape[0]
        assert n_hg == 8, f"HEXA_GAUCHE devrait avoir 8 PG, a {n_hg}"
        assert n_tot == 16, f"TOUT devrait avoir 16 PG, a {n_tot}"
        print(f"  Géométrie : HEXA_GAUCHE={n_hg}, TOUT={n_tot} PG ✓")
        for step in range(3):
            vm_hg = hf[f"Fields/step{step:06d}/Groups/HEXA_GAUCHE/Contraintes_VonMises"][:]
            vm_tot = hf[f"Fields/step{step:06d}/Groups/TOUT/Contraintes_VonMises"][:]
            assert len(vm_hg) == 8, f"Step {step} HEXA_GAUCHE : {len(vm_hg)} PG (attendu 8)"
            assert len(vm_tot) == 16, f"Step {step} TOUT : {len(vm_tot)} PG (attendu 16)"
        print(f"  3 steps × groupes, Von Mises présent ✓")
    xdmf_elga = open("/tmp/demo_xdmf/sigma_elga_serie.xdmf").read()
    assert '<Grid Name="HEXA_GAUCHE"' in xdmf_elga, "Sous-grille HEXA_GAUCHE absente du XDMF ELGA"
    assert '<Grid Name="TOUT"' in xdmf_elga, "Sous-grille TOUT absente du XDMF ELGA"
    print("  Sous-grilles HEXA_GAUCHE, HEXA_DROIT, TOUT dans XDMF ELGA ✓")
    print("OK : série temporelle ELGA avec sous-grilles par groupe correcte.")

    print()
    print("=" * 60)
    print("Démo 6 : NOEU + ELNO maillage mixte (SEG2 + TRIA3 + HEXA8)")
    print("=" * 60)
    # NOEU — maillage mixte, groupes de mailles présents
    # → sous-grilles POUTRE, COQUE, ZONE_VOLUME, TOUT
    export_field_to_xdmf(
        field=_FakeFieldNoeu(),
        field_name="Deplacement1D",
        output_stem="/tmp/demo_xdmf/depl_1d",
        time=0.0,
    )
    # ELNO — maillage mixte, groupes de mailles présents
    # → sous-grilles POUTRE (2 nœuds dup), COQUE (3), ZONE_VOLUME (8), TOUT (13)
    export_field_to_xdmf(
        field=_FakeFieldElnoMixed(),
        field_name="Sigma1D",
        output_stem="/tmp/demo_xdmf/sigma_elno_1d",
        time=0.0,
    )

    # --- Vérification 6 : NOEU avec 1D ----------------------------------------
    print()
    print("=" * 60)
    print("Vérification 6a : NOEU — sous-grille POUTRE (SEG2) présente")
    print("=" * 60)
    xdmf_1d = open("/tmp/demo_xdmf/depl_1d.xdmf").read()
    assert '<Grid Name="POUTRE"' in xdmf_1d, "Sous-grille POUTRE (SEG2) absente du XDMF NOEU 1D"
    assert '<Grid Name="COQUE"' in xdmf_1d, "Sous-grille COQUE (TRIA3) absente du XDMF NOEU 1D"
    assert (
        '<Grid Name="ZONE_VOLUME"' in xdmf_1d
    ), "Sous-grille ZONE_VOLUME (HEXA8) absente du XDMF NOEU 1D"
    assert '<Grid Name="TOUT"' in xdmf_1d, "Sous-grille TOUT absente du XDMF NOEU 1D"
    print("  Sous-grilles POUTRE, COQUE, ZONE_VOLUME, TOUT présentes ✓")
    with _h5py.File("/tmp/demo_xdmf/depl_1d.h5", "r") as hf:
        # POUTRE : SEG2 → 2 nœuds locaux (nœuds 0 et 1 du maillage global)
        n_poutre = hf["Groups/POUTRE/Coordinates"].shape[0]
        assert n_poutre == 2, f"POUTRE devrait avoir 2 nœuds, a {n_poutre}"
        dx_poutre = hf["Fields/step000000/Groups/POUTRE/Deplacement1D_DX"][:]
        assert len(dx_poutre) == 2, f"DX POUTRE devrait avoir 2 valeurs, a {len(dx_poutre)}"
        # TOUT : 11 nœuds (toutes dims confondues)
        n_tout = hf["Groups/TOUT/Coordinates"].shape[0]
        assert n_tout == 11, f"TOUT devrait avoir 11 nœuds, a {n_tout}"
        print(f"  POUTRE : {n_poutre} nœuds, DX aligné ✓")
        print(f"  TOUT   : {n_tout} nœuds ✓")
    print("OK : NOEU 1D — sous-grille POUTRE (SEG2) correcte.")

    # --- Vérification 6b : ELNO avec 1D ---------------------------------------
    print()
    print("=" * 60)
    print("Vérification 6b : ELNO — sous-grille POUTRE (SEG2) présente")
    print("=" * 60)
    xdmf_elno_1d = open("/tmp/demo_xdmf/sigma_elno_1d.xdmf").read()
    assert '<Grid Name="POUTRE"' in xdmf_elno_1d, "Sous-grille POUTRE absente du XDMF ELNO 1D"
    assert '<Grid Name="TOUT"' in xdmf_elno_1d, "Sous-grille TOUT absente du XDMF ELNO 1D"
    print("  Sous-grilles POUTRE, COQUE, ZONE_VOLUME, TOUT présentes ✓")
    with _h5py.File("/tmp/demo_xdmf/sigma_elno_1d.h5", "r") as hf:
        # SEG2 : 2 nœuds dupliqués, TRIA3 : 3, HEXA8 : 8
        n_poutre = hf["Groups/POUTRE/Coordinates"].shape[0]
        n_coque = hf["Groups/COQUE/Coordinates"].shape[0]
        n_vol = hf["Groups/ZONE_VOLUME/Coordinates"].shape[0]
        n_tout = hf["Groups/TOUT/Coordinates"].shape[0]
        assert n_poutre == 2, f"ELNO POUTRE : {n_poutre} nœuds dup (attendu 2)"
        assert n_coque == 3, f"ELNO COQUE  : {n_coque} nœuds dup (attendu 3)"
        assert n_vol == 8, f"ELNO ZONE_VOLUME : {n_vol} nœuds dup (attendu 8)"
        assert n_tout == 13, f"ELNO TOUT : {n_tout} nœuds dup (attendu 13)"
        # Valeurs alignées
        for gname, expected in [("POUTRE", 2), ("COQUE", 3), ("ZONE_VOLUME", 8), ("TOUT", 13)]:
            sig = hf[f"Fields/step000000/Groups/{gname}/Sigma1D"][:]
            assert len(sig) == expected, f"ELNO {gname} : {len(sig)} valeurs (attendu {expected})"
        print(
            f"  POUTRE={n_poutre}, COQUE={n_coque}, "
            f"ZONE_VOLUME={n_vol}, TOUT={n_tout} nœuds dup ✓"
        )
        print(f"  Valeurs alignées pour les 4 groupes ✓")
    print("OK : ELNO 1D — sous-grille POUTRE (SEG2) correcte.")

    print()
    print("=" * 60)
    print("Toutes les vérifications réussies ✓")
    print("=" * 60)
