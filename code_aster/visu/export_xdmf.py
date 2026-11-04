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

# aslint: disable=C4008

"""
Export de champs Code_Aster au format XDMF + HDF5.

Point d'entrée : printXdmfFile(Result ou champ, ...), une paire .xdmf/.h5
par champ ; XdmfWriter pour piloter soi-même une série temporelle.
  - Champ NOEU  → sous-maillages par groupe, nœuds partagés   (Center="Node")
  - Champ ELNO  → sous-maillages à nœuds dupliqués, discontinu (Center="Node")
  - Champ ELGA  → nuages PolyVertex, un point par PG           (Center="Node")
                  nécessite le champ COOR_ELGA (calculé par printXdmfFile)

Gestion des composantes hétérogènes (spécificité Code_Aster)
  Dans Code_Aster, les composantes d'un champ ne sont pas nécessairement
  définies sur tous les éléments/nœuds du modèle (ex. modèles mixtes coques
  + volumiques, conditions de contact avec multiplicateurs de Lagrange…).
  On utilise getValuesWithDescription() qui retourne, pour une liste de
  composantes cible, les valeurs homogénéisées sur toutes les entités,
  avec NaN là où la composante n'est pas définie.
  Les composantes LAGR (multiplicateurs de Lagrange) sont exclues.
  Vecteur <champ>_vector : une composante ABSENTE du champ (DZ d'un modèle
  2D) vaut 0, ce qui garde la Magnitude ParaView définie ; une composante du
  champ seulement non définie sur certaines entités reste NaN.

Champ ELNO — représentation discontinue
  Chaque élément dispose de ses propres copies des nœuds (coordonnées
  dupliquées). La connectivité est séquentielle et les valeurs du champ
  s'alignent directement sur ces nœuds dupliqués (Center="Node"), ce qui
  permet à ParaView / VisIt de visualiser la discontinuité aux interfaces.

Groupes de nœuds et de mailles (toujours exportés)
  Chaque instant est une GridCollection Spatial dont chaque sous-grille est
  un bloc indépendant dans ParaView :
    - une sous-grille par groupe de mailles (getGroupsOfCells / getCells) ;
    - une sous-grille synthétique "TOUT" (toutes les mailles, ou tous les PG
      en ELGA), présente même si le maillage n'a aucun groupe ;
    - champ NOEU uniquement : un bloc "GROUP_NO" contenant un nuage de points
      PolyVertex par groupe de nœuds (getGroupsOfNodes / getNodes).
  En ELNO (nœuds dupliqués) et ELGA (points de Gauss), les valeurs ne sont
  pas portées par les nœuds du maillage : seuls les groupes de mailles sont
  exportés. Toutes les sous-grilles de mailles utilisent une topologie Mixed,
  qui peut mêler mailles 1D, 2D et 3D (cf. _XDMF_MIXED_SIZED_IDS pour le
  codage des SEG2).

Numérotation locale des mailles
  La connectivité Aster est convertie dans l'ordre local VTK/XDMF
  (permutation node_perm de ASTER_TO_XDMF_TOPOLOGY : HEXA20, HEXA27, PENTA15).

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
                                       (cells_idx, comp_names, points_idx,
                                        subpoints_idx))
                                       4 éléments dans description
                      Dans les deux cas, les indices sont 0-based.
  COOR_ELGA       : même API — composantes X, Y, Z (W ignoré), associées
                    au champ ELGA par (maille, point, sous-point)

Sous-points (coques multicouches, poutres multifibres…)
  ELGA : chaque sous-point est un point du nuage, placé à la position que
         donne COOR_ELGA (dans l'épaisseur de la coque pour un multicouche).
  ELNO : non représentable sur le maillage (une valeur par sous-point en
         chaque nœud) → erreur explicite ; extraire une couche avec
         POST_CHAMP(EXTR_COQUE=...) ou exporter le champ ELGA.

Dépendances (hors environnement Code_Aster) :
  pip install h5py numpy
  (tests de relecture par ParaView/VTK : pip install vtk, facultatif)

Tests
  python export_xdmf.py            (ou : python -m unittest -v export_xdmf)
  Les tests TestRelectureVTK sont ignorés si vtk n'est pas installé.

Note MPI / conflit HDF5
  h5py n'est PAS importé au niveau du module mais à l'ouverture du fichier
  HDF5 (XdmfWriter.__enter__, via _import_h5py).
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

import contextlib
import importlib
import importlib.util
import io
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from typing import Optional

import numpy as np
import traceback

from ..CodeCommands import CALC_CHAM_ELEM
from ..Objects import Result, DataField
from ..Utilities import MPI
from ..Messages import UTMESS

# ---------------------------------------------------------------------------
# Correspondance types de mailles Code_Aster → XDMF topology (Mixed)
# topo_dim : dimension topologique de la maille (1D, 2D, 3D)
# node_perm : permutation locale Code_Aster → VTK/XDMF (None = identique)
#
# Numérotations locales vérifiées contre :
#   - Code_Aster R3.01.01 (éléments de référence)
#   - VTK cell types documentation (vtkQuadratic*)
#
# Éléments sans permutation (numérotation identique) :
#   SEG2, SEG3, TRIA3, TRIA6, QUAD4, QUAD8, TETRA4, TETRA10,
#   HEXA8, PENTA6, PYRAM5, PYRAM13
#
# Éléments avec permutation (nœuds milieu dans un ordre différent) :
#
#   HEXA20 : Code_Aster ordonne les nœuds milieu en
#     bas (N9-N12) → vertical (N13-N16) → haut (N17-N20)
#     VTK les ordonne en
#     bas (8-11)   → haut (12-15)      → vertical (16-19)
#     Permutation (0-based) :
#     [0..7, 8,9,10,11, 16,17,18,19, 12,13,14,15]
#
#   HEXA27 (VTK_TRIQUADRATIC_HEXAHEDRON, XDMF Hexahedron_27 = 50) :
#     sommets et nœuds milieu d'arête : même permutation que HEXA20.
#     Centres de faces, Code_Aster (N21-N26) :
#       z=-1, y=-1, x=+1, y=+1, x=-1, z=+1
#     Centres de faces, VTK (20-25) :
#       x=-1, x=+1, y=-1, y=+1, z=-1, z=+1
#     Centre du volume : N27 (Aster) = 26 (VTK).
#     Permutation (0-based) :
#     [0..7, 8,9,10,11, 16,17,18,19, 12,13,14,15, 24,22,21,23,20,25, 26]
#
#   PENTA15 : Code_Aster ordonne les nœuds milieu en
#     face1 tri (N7-N9) → longitudinal (N10-N12) → face2 tri (N13-N15)
#     VTK les ordonne en
#     face1 tri (6-8)   → face2 tri (9-11)       → longitudinal (12-14)
#     Permutation (0-based) :
#     [0,1,2,3,4,5, 6,7,8, 12,13,14, 9,10,11]
#
# Convention : node_perm[k] = indice local Aster du nœud placé en position k
# dans la connectivité XDMF/VTK (vtk_nodes = [aster_nodes[i] for i in perm]).
# ---------------------------------------------------------------------------
ASTER_TO_XDMF_TOPOLOGY = {
    "SEG2": {"xdmf_id": 2, "n_nodes": 2, "topo_dim": 1, "node_perm": None},
    "SEG3": {"xdmf_id": 34, "n_nodes": 3, "topo_dim": 1, "node_perm": None},
    "TRIA3": {"xdmf_id": 4, "n_nodes": 3, "topo_dim": 2, "node_perm": None},
    "TRIA6": {"xdmf_id": 36, "n_nodes": 6, "topo_dim": 2, "node_perm": None},
    "QUAD4": {"xdmf_id": 5, "n_nodes": 4, "topo_dim": 2, "node_perm": None},
    "QUAD8": {"xdmf_id": 37, "n_nodes": 8, "topo_dim": 2, "node_perm": None},
    "TETRA4": {"xdmf_id": 6, "n_nodes": 4, "topo_dim": 3, "node_perm": None},
    "TETRA10": {"xdmf_id": 38, "n_nodes": 10, "topo_dim": 3, "node_perm": None},
    "HEXA8": {"xdmf_id": 9, "n_nodes": 8, "topo_dim": 3, "node_perm": None},
    "HEXA20": {
        "xdmf_id": 48,
        "n_nodes": 20,
        "topo_dim": 3,
        "node_perm": [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 16, 17, 18, 19, 12, 13, 14, 15],
    },
    "HEXA27": {
        "xdmf_id": 50,
        "n_nodes": 27,
        "topo_dim": 3,
        "node_perm": [
            0,
            1,
            2,
            3,
            4,
            5,
            6,
            7,
            8,
            9,
            10,
            11,
            16,
            17,
            18,
            19,
            12,
            13,
            14,
            15,
            24,
            22,
            21,
            23,
            20,
            25,
            26,
        ],
    },
    "PENTA6": {"xdmf_id": 8, "n_nodes": 6, "topo_dim": 3, "node_perm": None},
    "PENTA15": {
        "xdmf_id": 40,
        "n_nodes": 15,
        "topo_dim": 3,
        "node_perm": [0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 13, 14, 9, 10, 11],
    },
    "PYRAM5": {"xdmf_id": 7, "n_nodes": 5, "topo_dim": 3, "node_perm": None},
    "PYRAM13": {"xdmf_id": 39, "n_nodes": 13, "topo_dim": 3, "node_perm": None},
}

# Noms des dimensions topologiques (messages d'information)
_DIM_NAMES = {1: "Lines", 2: "Surfaces", 3: "Volumes"}

# Topologie Mixed XDMF : chaque maille est codée [xdmf_id, n0, n1, ...].
# Les types à nombre de nœuds variable — Polyvertex (1), Polyline (2),
# Polygon (3) — doivent en plus porter leur nombre de nœuds juste après
# l'identifiant : un SEG2 s'écrit [2, 2, n0, n1]. Sans ce compteur, le
# lecteur VTK/ParaView décale toute la connectivité (SEG2 invisibles, voire
# plantage du lecteur). Les types à taille fixe (SEG3=34, TRIA3=4, …) n'ont
# pas de compteur. Avec ce codage, une même grille Mixed peut mêler des
# mailles 1D, 2D et 3D.
_XDMF_MIXED_SIZED_IDS = frozenset({1, 2, 3})


def _mixed_cell(xdmf_id: int, nodes) -> list:
    """Code une maille pour une topologie Mixed XDMF (cf. _XDMF_MIXED_SIZED_IDS)."""
    head = [xdmf_id, len(nodes)] if xdmf_id in _XDMF_MIXED_SIZED_IDS else [xdmf_id]
    return head + list(nodes)


# Composantes d'un tenseur Voigt contraintes/déformations (noms Aster)
# Von Mises n'est calculé QUE si les composantes correspondent exactement
# à l'un de ces deux ensembles — pas sur n'importe quel champ à 6 composantes
_VOIGT_STRESS_COMPS = frozenset({"SIXX", "SIYY", "SIZZ", "SIXY", "SIXZ", "SIYZ"})
_VOIGT_STRAIN_COMPS = frozenset({"EPXX", "EPYY", "EPZZ", "EPXY", "EPXZ", "EPYZ"})


def _remove_existing(*paths) -> None:
    """
    Supprime les fichiers de sortie s'ils existent déjà.

    h5py.File(path, "w") tronque un fichier existant, mais HDF5 refuse de
    tronquer un fichier encore ouvert (lecteur ParaView, export précédent
    interrompu dans le même process) : « unable to truncate a file which is
    already open ». Supprimer le fichier avant de le recréer évite l'erreur ;
    sous Linux, un processus qui l'avait ouvert garde l'ancienne version
    jusqu'à sa fermeture. Les anciens fichiers sont aussi supprimés pour ne
    pas laisser un .xdmf périmé à côté d'un .h5 neuf si l'export échoue.
    """
    for path in paths:
        Path(path).unlink(missing_ok=True)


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
            "    from export_xdmf import _export_field_to_xdmf\n"
        ) from exc
    return h5py


# ===========================================================================
# BLOC 1 — Extraction du maillage (NOEU / ELNO)
# ===========================================================================


def _extract_mesh_data(mesh) -> dict:
    """
    Extrait coordonnées et connectivité d'un maillage Code_Aster.

    La connectivité de chaque maille est convertie dans l'ordre local
    XDMF/VTK (permutation node_perm de ASTER_TO_XDMF_TOPOLOGY) et rangée
    dans un catalogue indexé par numéro global de maille. Les sous-maillages
    par groupe sont ensuite construits à partir de ce catalogue
    (_extract_mesh_by_groups).

    Retourne
    --------
    coordinates  : np.ndarray (n_nodes, 3) — coordonnées globales
    n_nodes      : int
    n_cells      : int — nombre de mailles de type supporté
    dims_present : set[int] — dimensions topologiques présentes
    cell_catalog : dict[int → (xdmf_id, [nœuds globaux ordre VTK], topo_dim)]
                   clé = indice global 0-based de la maille
    """
    coords = mesh.getCoordinates().toNumpy()

    cell_catalog: dict = {}
    dims_present: set = set()
    unknown_types: set = set()

    for global_cell_idx, nodes in enumerate(mesh.getConnectivity()):
        aster_type = mesh.getCellTypeName(global_cell_idx)
        topo = ASTER_TO_XDMF_TOPOLOGY.get(aster_type)
        if topo is None:
            unknown_types.add(aster_type)
            continue
        nodes_list = list(nodes)
        # Permutation nœuds Aster → VTK/XDMF si nécessaire
        perm = topo["node_perm"]
        if perm is not None:
            nodes_list = [nodes_list[i] for i in perm]
        cell_catalog[global_cell_idx] = (topo["xdmf_id"], nodes_list, topo["topo_dim"])
        dims_present.add(topo["topo_dim"])

    for aster_type in sorted(unknown_types):
        print(f"[WARN] Type de maille inconnu ignoré : {aster_type}")

    return {
        "coordinates": coords,
        "n_nodes": coords.shape[0],
        "n_cells": len(cell_catalog),
        "dims_present": dims_present,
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
    Les nœuds dupliqués de chaque maille sont rangés dans l'ordre local
    XDMF/VTK (permutation node_perm) ; les sous-maillages par groupe sont
    construits à partir de cell_to_dup_nodes (_extract_elno_by_groups).

    Paramètres
    ----------
    mesh         : maillage Code_Aster (pour les coordonnées + connectivité)
    field_values : dict retourné par _extract_field_values() pour CE champ
                   ELNO — fournit entity_cells et entity_points, alignés
                   ligne à ligne avec field_values['values'].

    Retourne
    --------
    coordinates       : np.ndarray (n_dup, 3)  — n_dup = field_values['n_entities']
    n_nodes           : int  = n_dup
    n_cells           : int  — nombre de mailles distinctes réellement présentes
                               dans le champ ELNO
    cell_to_dup_nodes : dict[int → list[int]] — maille globale 0-based →
                        indices de ses nœuds dupliqués, ordre local VTK
    cell_xdmf_ids     : dict[int → int] — maille globale 0-based → xdmf_id
    """
    if np.any(field_values["entity_subpoints"] != 0):
        raise ValueError(
            "Champ ELNO à sous-points (coque multicouche, poutre multifibre…) : "
            "un nœud porte une valeur par sous-point et ne peut pas être "
            "représenté sur le maillage. Extraire d'abord une couche, par ex. "
            "POST_CHAMP(EXTR_COQUE=_F(NOM_CHAM=..., NUME_COUCHE=..., "
            "NIVE_COUCHE='MOY')), ou exporter le champ ELGA correspondant."
        )
    coords_orig = mesh.getCoordinates().toNumpy()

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

    cell_to_dup_nodes: dict = {}  # global_cell_idx → [dup_idx, ...] ordre local VTK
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

        # Appliquer la permutation nœuds Aster → VTK/XDMF si nécessaire
        perm = topo["node_perm"]
        if perm is not None:
            ent_indices_sorted = [ent_indices_sorted[i] for i in perm]

        cell_to_dup_nodes[cell_i] = ent_indices_sorted
        cell_xdmf_ids_map[cell_i] = topo["xdmf_id"]
        n_cells += 1

    return {
        "coordinates": coordinates,
        "n_nodes": n_dup,
        "n_cells": n_cells,
        "cell_to_dup_nodes": cell_to_dup_nodes,
        "cell_xdmf_ids": cell_xdmf_ids_map,
    }


# ===========================================================================
# BLOC 1b — Extraction des groupes (nœuds et mailles)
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


# ===========================================================================
# BLOC 1c — Extraction par groupes (une sous-grille ParaView par groupe)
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

    Seules les mailles appartenant à topo_dims sont retenues dans chaque groupe.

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
            local_nodes = []
            for g in global_nodes:
                if g not in global_to_local:
                    global_to_local[g] = len(global_node_ids)
                    global_node_ids.append(g)
                local_nodes.append(global_to_local[g])
            conn_list.extend(_mixed_cell(xdmf_id, local_nodes))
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


def _extract_node_groups(mesh_data: dict, groups: dict) -> dict:
    """
    Prépare un nuage de points (PolyVertex) pour chaque groupe de nœuds.

    Les indices hors maillage sont ignorés et les doublons supprimés
    (ordre de première apparition conservé).

    Retourne
    --------
    dict {safe_group_name → group_data}
    group_data = {
        "global_node_ids" : np.ndarray (n_local_nodes,) — idx global 0-based
        "n_local_nodes"   : int
    }
    """
    n_nodes = mesh_data["n_nodes"]
    result = {}
    for gname, node_ids in groups["nodes"].items():
        ids = np.asarray(node_ids, dtype=np.int64)
        ids = ids[(ids >= 0) & (ids < n_nodes)]
        if ids.size == 0:
            continue
        _, first = np.unique(ids, return_index=True)
        ids = ids[np.sort(first)]
        result[_safe_h5_name(gname)] = {"global_node_ids": ids, "n_local_nodes": int(ids.size)}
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
            conn_list.extend(_mixed_cell(xdmf_id, range(local_base, local_base + len(orig_dups))))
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


def _description_entities(description) -> tuple:
    """
    (mailles, points, sous-points) d'une description ELNO / ELGA renvoyée par
    getValuesWithDescription : (cells_idx, comp_names, points_idx, subpoints_idx).
    Un sous-point absent (None) vaut 0 pour toutes les valeurs.
    """
    cells_idx, _, points_idx, subpoints_idx = description
    if subpoints_idx is None:
        subpoints_idx = [0] * len(cells_idx)
    return cells_idx, points_idx, subpoints_idx


def _extract_gauss_coords(coor_elga_field, field_values: dict) -> dict:
    """
    Coordonnées XYZ de chaque entité (maille, point de Gauss, sous-point) du
    champ ELGA field_values, lues dans le champ COOR_ELGA (CALC_CHAM_ELEM
    OPTION='COOR_ELGA'). Composantes Aster : X, Y, Z, W en 3D ; X, Y, W en
    2D (Z = 0). Le poids W est ignoré.

    Les coordonnées sont associées aux valeurs du champ par le triplet
    (maille, point, sous-point), sans supposer que les deux champs décrivent
    leurs entités dans le même ordre ni sur les mêmes mailles. Pour une coque
    multicouche, COOR_ELGA donne la position de chaque sous-point dans
    l'épaisseur (calculé avec CARA_ELEM) ; s'il n'a pas de sous-points alors
    que le champ en a, tous les sous-points d'un point de Gauss sont placés
    à la position de ce point (feuillet moyen), avec un avertissement.

    Retourne
    --------
    coords : np.ndarray (n_pg, 3), n_pg = field_values["n_entities"]
    n_pg   : int
    is_2d  : bool
    """
    all_components = [c.strip().upper() for c in coor_elga_field.getComponents()]
    is_2d = "Z" not in all_components
    axes = ["X", "Y"] if is_2d else ["X", "Y", "Z"]
    values, description = coor_elga_field.getValuesWithDescription(axes)
    cells_idx, points_idx, subpoints_idx = _description_entities(description)
    comp_names = description[1]

    xyz: dict = {}  # (maille, point, sous-point) → [x, y, z]
    for v, c, p, sp, comp in zip(values, cells_idx, points_idx, subpoints_idx, comp_names):
        xyz.setdefault((int(c), int(p), int(sp)), [0.0, 0.0, 0.0])[axes.index(comp)] = v
    coor_has_subpoints = any(key[2] != 0 for key in xyz)

    entities = zip(
        field_values["entity_cells"],
        field_values["entity_points"],
        field_values["entity_subpoints"],
    )
    coords = np.empty((field_values["n_entities"], 3), dtype=np.float64)
    missing, mid_surface = [], 0
    for i, (c, p, sp) in enumerate(entities):
        key = (int(c), int(p), int(sp))
        if key not in xyz and not coor_has_subpoints and (key[0], key[1], 0) in xyz:
            key = (key[0], key[1], 0)
            mid_surface += 1
        if key in xyz:
            coords[i] = xyz[key]
        else:
            missing.append(key)
    if missing:
        raise ValueError(
            f"COOR_ELGA ne donne pas la position de {len(missing)} point(s) de Gauss du "
            f"champ (maille, point, sous-point), par ex. {missing[:3]}. Les deux champs "
            "doivent être calculés sur la même famille de points de Gauss."
        )
    if mid_surface:
        print(
            f"[WARN] COOR_ELGA sans sous-points : {mid_surface} sous-point(s) du champ "
            "placés sur le feuillet moyen (positions superposées)."
        )
    return {"coords": coords, "n_pg": len(coords), "is_2d": is_2d}


# ===========================================================================
# BLOC 3 — Extraction des valeurs d'un champ (tous types)
# ===========================================================================


def _extract_field_values(field) -> dict:
    """
    Extrait composantes et valeurs d'un champ Code_Aster, en tenant compte
    de l'hétérogénéité des composantes.

    Spécificité Code_Aster
    -----------------------
    Toutes les entités (nœuds, ou points locaux des mailles pour ELNO/ELGA) n'ont
    pas forcément les mêmes composantes définies (ex. modèle mixte coque +
    3D, présence de DDL de Lagrange sur certains nœuds seulement, modes
    incompatibles...). field.getValuesWithDescription(components) renvoie
    des valeurs ET une description dont la FORME DÉPEND DE LA LOCALISATION :

      NOEU (FieldOnNodesReal)
        description = (nodes_idx, comp_names)            ← 2 éléments
        nodes_idx[i]  = numéro de nœud global 0-based associé à la valeur i

      ELNO / ELGA (FieldOnCellsReal)
        description = (cells_idx, comp_names, points_idx, subpoints_idx)
                                                           ← 4 éléments
        cells_idx[i]     = numéro de maille 0-based associé à la valeur i
        points_idx[i]    = numéro de point local (nœud ELNO ou PG ELGA) 0-based
        subpoints_idx[i] = numéro de sous-point 0-based (couches et points
                           dans l'épaisseur des coques multicouches, fibres
                           des poutres multifibres…) ; 0 s'il n'y en a pas

    On reconstruit dans tous les cas un tableau dense (n_entities, n_comp)
    rempli de NaN, puis on place chaque valeur à sa position (entité,
    composante) réelle. Une "entité" est :
      - un nœud du maillage                           pour un champ NOEU
      - un triplet (maille, point local, sous-point)  pour un champ ELNO/ELGA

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
    entity_subpoints : np.ndarray (n_entities,) int — sous-point 0-based
                    (0 partout pour NOEU ou un champ sans sous-points)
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
        subpoints_idx = [0] * len(nodes_idx)
    elif len(description) == 4:
        # Champ ELNO / ELGA : (cells_idx, comp_names, points_idx, subpoints_idx)
        comp_names = description[1]
        cells_idx, points_idx, subpoints_idx = _description_entities(description)
    else:
        raise ValueError(
            f"Format de description inattendu ({len(description)} éléments) "
            f"pour un champ de localisation '{localization}'."
        )

    n_values = len(values_flat)

    # --- Construction de la liste ordonnée des entités uniques ------------
    # Une entité = (maille, point, sous-point) pour ELNO/ELGA, ou
    # (-1, nœud, 0) pour NOEU. Ordre de première apparition (déterministe).
    entity_key_to_idx: dict = {}
    entity_cells_list = []
    entity_points_list = []
    entity_subpoints_list = []
    keys = []

    for i in range(n_values):
        cell_i = int(cells_idx[i]) if cells_idx is not None else -1
        key = (cell_i, int(points_idx[i]), int(subpoints_idx[i]))
        keys.append(key)
        if key not in entity_key_to_idx:
            entity_key_to_idx[key] = len(entity_key_to_idx)
            entity_cells_list.append(key[0])
            entity_points_list.append(key[1])
            entity_subpoints_list.append(key[2])

    n_entities = len(entity_key_to_idx)
    comp_to_idx = {c: j for j, c in enumerate(components)}

    # --- Remplissage du tableau dense, NaN par défaut ----------------------
    values = np.full((n_entities, n_components), np.nan, dtype=np.float64)

    for i in range(n_values):
        ent_idx = entity_key_to_idx[keys[i]]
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
        "entity_subpoints": np.array(entity_subpoints_list, dtype=np.int64),
    }


def _vector_columns(components) -> Optional[list]:
    """
    Colonnes du champ formant le vecteur 3D exporté (<champ>_vector), ou None
    si le champ n'a pas de vecteur. Chaque entrée est un indice de colonne,
    ou None pour une composante à compléter par 0.

      - DX et DY présents (déplacement, éventuellement avec rotations) :
        (DX, DY, DZ) ; si le champ n'a pas de DZ (modèle 2D), Z = 0.
        Les rotations (DRX, DRZ…) ne sont jamais prises comme composantes.
      - sinon, champ à 2 ou 3 composantes : ses composantes dans l'ordre,
        complétées par Z = 0 s'il n'y en a que 2.

    Le 0 ne concerne que la composante ABSENTE DU CHAMP (extension 2D → 3D,
    sans ambiguïté). Une composante du champ non définie sur certaines
    entités (modèle hétérogène) reste NaN.
    """
    upper = [c.upper() for c in components]
    if "DX" in upper and "DY" in upper:
        return [upper.index("DX"), upper.index("DY"), upper.index("DZ") if "DZ" in upper else None]
    if len(upper) == 3:
        return [0, 1, 2]
    if len(upper) == 2:
        return [0, 1, None]
    return None


def _voigt_columns(components) -> Optional[list]:
    """
    Colonnes (xx, yy, zz, xy, xz, yz) d'un tenseur de Voigt Aster, ou None.
    Les noms doivent correspondre EXACTEMENT à SIXX…SIYZ ou EPXX…EPYZ : cela
    exclut DX…DRZ et tout autre champ accidentellement à 6 composantes.
    """
    upper = [c.upper() for c in components]
    for prefix, comps in (("SI", _VOIGT_STRESS_COMPS), ("EP", _VOIGT_STRAIN_COMPS)):
        if frozenset(upper) == comps and len(upper) == 6:
            return [upper.index(prefix + s) for s in ("XX", "YY", "ZZ", "XY", "XZ", "YZ")]
    return None


def _write_field_to_hdf5(hf_group, field_name: str, field_values: dict) -> list:
    """
    Écrit les datasets de valeurs dans un groupe HDF5 ouvert :
      - une composante : <champ>
      - sinon une série <champ>_<composante>, plus
          <champ>_vector   (cf. _vector_columns)
          <champ>_VonMises (tenseur de Voigt uniquement, cf. _voigt_columns)

    Les NaN (composante non définie sur certaines entités d'un modèle
    hétérogène) se propagent dans le vecteur et le Von Mises.
    """
    values = field_values["values"]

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

        vec_cols = _vector_columns(components)
        if vec_cols is not None:
            vec = np.column_stack(
                [values[:, i] if i is not None else np.zeros(n_entities) for i in vec_cols]
            )
            key = f"{field_name}_vector"
            hf_group.create_dataset(key, data=vec, compression="gzip")
            created.append(key)

        voigt = _voigt_columns(components)
        if voigt is not None:
            xx, yy, zz, xy, xz, yz = (values[:, i] for i in voigt)
            with np.errstate(invalid="ignore"):
                vm = np.sqrt(
                    0.5 * ((xx - yy) ** 2 + (yy - zz) ** 2 + (zz - xx) ** 2)
                    + 3.0 * (xy**2 + xz**2 + yz**2)
                )
            key = f"{field_name}_VonMises"
            hf_group.create_dataset(key, data=vm, compression="gzip")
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
        if _vector_columns(components) is not None:
            xml += (
                f'    <Attribute Name="{field_name}_vector" '
                f'AttributeType="Vector" Center="{center}">\n'
                + _item(f"{h5_prefix}/{field_name}_vector", f"{n_entities} 3")
                + "    </Attribute>\n"
            )
        if _voigt_columns(components) is not None:
            xml += (
                f'    <Attribute Name="{field_name}_VonMises" '
                f'AttributeType="Scalar" Center="{center}">\n'
                + _item(f"{h5_prefix}/{field_name}_VonMises", str(n_entities))
                + "    </Attribute>\n"
            )
    return xml


# ===========================================================================
# BLOC 6 — Écriture HDF5 et XML par groupes (sous-grilles ParaView)
# ===========================================================================


# --- NOEU par groupes -------------------------------------------------------
#
# Arborescence HDF5 :
#   /Groups/<GROUP_MA>/Coordinates, Connectivity        (géométrie, une fois)
#   /NodeGroups/<GROUP_NO>/Coordinates                  (géométrie, une fois)
#   /Fields/stepNNNNNN/Groups/<GROUP_MA>/<datasets>     (valeurs, par instant)
#   /Fields/stepNNNNNN/NodeGroups/<GROUP_NO>/<datasets>
#
# Arborescence XDMF d'un instant :
#   <Grid step_NNNNNN  Collection Spatial>
#     <Grid GROUP_MA_1 Uniform/> ... <Grid TOUT Uniform/>
#     <Grid GROUP_NO   Collection Spatial>
#       <Grid GROUP_NO_1 Uniform PolyVertex/> ...
#     </Grid>
#   </Grid>
# Les groupes de nœuds sont regroupés dans un bloc "GROUP_NO" distinct pour
# éviter toute collision de nom avec un groupe de mailles homonyme (cas
# fréquent après CREA_GROUP_NO à partir d'un GROUP_MA).

_NODE_GROUPS_BLOCK = "GROUP_NO"


def _write_geometry_noeu_groups(
    hf, groups_mesh: dict, node_groups: dict, coordinates: np.ndarray
) -> None:
    """
    Écrit la géométrie de chaque groupe NOEU une seule fois :
      - groupes de mailles : /Groups/<name>/Coordinates + Connectivity
      - groupes de nœuds   : /NodeGroups/<name>/Coordinates
    """
    for gname, gdata in groups_mesh.items():
        grp = hf.require_group(f"Groups/{gname}")
        local_coords = coordinates[gdata["global_node_ids"]]
        grp.create_dataset("Coordinates", data=local_coords, compression="gzip")
        grp.create_dataset("Connectivity", data=gdata["connectivity"], compression="gzip")
    for gname, gdata in node_groups.items():
        grp = hf.require_group(f"NodeGroups/{gname}")
        local_coords = coordinates[gdata["global_node_ids"]]
        grp.create_dataset("Coordinates", data=local_coords, compression="gzip")


def _noeu_local_field_values(field_values: dict, global_node_ids, value_rank: dict) -> dict:
    """
    Restreint un champ NOEU aux nœuds global_node_ids (ordre local).
    Les nœuds sans valeur dans le champ reçoivent NaN.
    value_rank : dict nœud global → ligne de field_values["values"].
    """
    n_local = len(global_node_ids)
    local_values = np.full((n_local, field_values["n_components"]), np.nan, dtype=np.float64)
    for local_idx, g in enumerate(global_node_ids):
        rank = value_rank.get(int(g))
        if rank is not None:
            local_values[local_idx] = field_values["values"][rank]
    local_fv = dict(field_values)
    local_fv["values"] = local_values
    local_fv["n_entities"] = n_local
    return local_fv


def _write_field_noeu_step_groups(
    hf, groups_mesh: dict, node_groups: dict, field_values: dict, field_name: str, step: int
) -> None:
    """
    Écrit les valeurs du champ NOEU pour un instant :
      - groupes de mailles : /Fields/step{step}/Groups/<name>/
      - groupes de nœuds   : /Fields/step{step}/NodeGroups/<name>/
    """
    value_rank = {int(node): rank for rank, node in enumerate(field_values["entity_points"])}
    for subdir, groups in (("Groups", groups_mesh), ("NodeGroups", node_groups)):
        for gname, gdata in groups.items():
            fgrp = hf.require_group(f"Fields/step{step:06d}/{subdir}/{gname}")
            local_fv = _noeu_local_field_values(field_values, gdata["global_node_ids"], value_rank)
            _write_field_to_hdf5(fgrp, field_name, local_fv)


def _grid_xml_noeu_groups(
    groups_mesh: dict,
    node_groups: dict,
    field_values: dict,
    field_name: str,
    h5_name: str,
    time: Optional[float],
    step: int,
) -> str:
    """
    Construit le XML d'une GridCollection Spatial pour un champ NOEU :
    une <Grid> par groupe de mailles (+ TOUT), puis une sous-collection
    "GROUP_NO" contenant une <Grid> PolyVertex par groupe de nœuds.
    Chaque groupe est un bloc indépendant dans ParaView.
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

    if node_groups:
        node_grids_xml = ""
        for gname, gdata in node_groups.items():
            n_local = gdata["n_local_nodes"]
            h5_fields = f"/Fields/step{step:06d}/NodeGroups/{gname}"
            node_grids_xml += (
                f'  <Grid Name="{gname}" GridType="Uniform">\n'
                f'    <Topology TopologyType="PolyVertex" NumberOfElements="{n_local}"/>\n'
                '    <Geometry GeometryType="XYZ">\n'
                + _item(f"/NodeGroups/{gname}/Coordinates", f"{n_local} 3")
                + "    </Geometry>\n"
                + _attributes_xml(
                    field_name,
                    field_values,
                    "Node",
                    h5_name,
                    h5_fields,
                    n_entities_override=n_local,
                )
                + "  </Grid>\n"
            )
        subgrids_xml += (
            f'  <Grid Name="{_NODE_GROUPS_BLOCK}" GridType="Collection" '
            f'CollectionType="Spatial">\n'
            + "".join("  " + line + "\n" for line in node_grids_xml.splitlines())
            + "  </Grid>\n"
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
        grp.create_dataset("Connectivity", data=gdata["connectivity"], compression="gzip")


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
# BLOC 7 — XdmfWriter : export multi-instants
# ===========================================================================


class XdmfWriter:
    """
    Écrit une série temporelle de champs Code_Aster dans un même fichier
    XDMF + HDF5.

    La géométrie (coordonnées, connectivité) est écrite une seule fois lors
    du premier appel à add_field(). Les instants suivants réutilisent cette
    géométrie et n'écrivent que les valeurs dans /Fields/step{N:06d}/.

    Groupes
    -------
    L'export est toujours organisé par groupes, extraits du maillage lors du
    premier appel (ils ne varient pas dans le temps) :
      - une sous-grille par groupe de mailles (NOEU, ELNO, ELGA) ;
      - une sous-grille synthétique "TOUT" regroupant toutes les mailles
        (tous les PG en ELGA), présente même si le maillage n'a aucun groupe ;
      - pour un champ NOEU uniquement, un bloc "GROUP_NO" contenant un nuage
        de points PolyVertex par groupe de nœuds. En ELNO / ELGA, les valeurs
        ne sont pas portées par les nœuds du maillage : pas de groupe de nœuds.
    Chaque sous-grille est un bloc indépendant dans ParaView (visibilité,
    coloration et filtres par bloc).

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
    topo_dims      : dimensions topologiques à exporter pour un champ NOEU
                     (défaut : {1,2,3}) : 1D (SEG2/SEG3), 2D (TRIA/QUAD) et
                     3D (HEXA/TETRA/PENTA/PYRAM).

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

    def __init__(self, output_stem: str, field_name: str, topo_dims: set = None):
        self._stem = output_stem
        self._field_name = field_name
        self._topo_dims = topo_dims if topo_dims is not None else {1, 2, 3}
        self._h5_path = Path(output_stem + ".h5")
        self._xdmf_path = Path(output_stem + ".xdmf")
        self._h5_name = self._h5_path.name

        self._step = 0  # compteur d'instants
        self._loc = None  # localisation détectée au 1er appel
        self._grids_xml = []  # un élément XML par instant
        self._hf = None  # fichier HDF5 ouvert
        # Sous-grilles par groupe (construites au 1er appel)
        self._mesh_groups = None  # NOEU : groupes de mailles → sous-maillage
        self._node_groups = None  # NOEU : groupes de nœuds → nuage de points
        self._elno_groups = None  # ELNO : groupes de mailles → nœuds dupliqués
        self._elga_groups = None  # ELGA : groupes de mailles → points de Gauss
        self._n_pg = None  # ELGA : nombre total de PG (contrôle)

    # --- Context manager ---------------------------------------------------

    def __enter__(self):
        h5py = _import_h5py()
        _remove_existing(self._h5_path, self._xdmf_path)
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

        Le premier appel extrait et écrit la géométrie et les groupes ; les
        suivants ne font qu'écrire les valeurs du champ pour le nouvel instant.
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
        if self._mesh_groups is None:
            print("[INFO] Extraction du maillage et des groupes (une seule fois)...")
            mesh = field.getMesh()
            mesh_data = _extract_mesh_data(mesh)
            kept_dims = mesh_data["dims_present"] & set(self._topo_dims)
            if not kept_dims:
                raise ValueError(
                    f"Aucune maille dans les dimensions {self._topo_dims} "
                    f"(dimensions présentes : {mesh_data['dims_present']})."
                )
            groups = _extract_groups(mesh)
            self._mesh_groups = _extract_mesh_by_groups(mesh_data, groups, self._topo_dims)
            self._node_groups = _extract_node_groups(mesh_data, groups)
            dims_str = "+".join(_DIM_NAMES[d] for d in sorted(kept_dims))
            print(
                f"       → {mesh_data['n_nodes']} nœuds ({dims_str}), "
                f"{len(self._mesh_groups)} sous-grille(s) de mailles (dont TOUT), "
                f"{len(self._node_groups)} groupe(s) de nœuds"
            )
            _write_geometry_noeu_groups(
                self._hf, self._mesh_groups, self._node_groups, mesh_data["coordinates"]
            )

        _write_field_noeu_step_groups(
            self._hf,
            self._mesh_groups,
            self._node_groups,
            field_values,
            self._field_name,
            self._step,
        )
        self._grids_xml.append(
            _grid_xml_noeu_groups(
                self._mesh_groups,
                self._node_groups,
                field_values,
                self._field_name,
                self._h5_name,
                time,
                self._step,
            )
        )

    def _add_elno(self, field, field_values, time):
        if self._elno_groups is None:
            print("[INFO] Extraction du maillage ELNO et des groupes (une seule fois)...")
            mesh = field.getMesh()
            mesh_data = _extract_mesh_data_elno(mesh, field_values)
            groups = _extract_groups(mesh)
            self._elno_groups = _extract_elno_by_groups(mesh_data, groups)
            print(
                f"       → {mesh_data['n_cells']} mailles, "
                f"{mesh_data['n_nodes']} nœuds dupliqués, "
                f"{len(self._elno_groups)} sous-grille(s) (dont TOUT)"
            )
            _write_geometry_elno_groups(self._hf, self._elno_groups)

        _write_field_elno_step_groups(
            self._hf, self._elno_groups, field_values, self._field_name, self._step
        )
        self._grids_xml.append(
            _grid_xml_elno_groups(
                self._elno_groups, field_values, self._field_name, self._h5_name, time, self._step
            )
        )

    def _add_elga(self, field, field_values, time, coor_elga_field):
        if coor_elga_field is None:
            raise ValueError(
                "Le champ est ELGA mais 'coor_elga_field' n'est pas fourni.\n"
                "Passez-le à add_field(coor_elga_field=...)."
            )
        if self._elga_groups is None:
            print("[INFO] Extraction des coordonnées ELGA et des groupes (une seule fois)...")
            gauss_data = _extract_gauss_coords(coor_elga_field, field_values)
            self._n_pg = gauss_data["n_pg"]
            groups = _extract_groups(field.getMesh())
            self._elga_groups = _extract_elga_by_groups(gauss_data, field_values, groups)
            print(
                f"       → {self._n_pg} points de Gauss "
                f"({'2D' if gauss_data['is_2d'] else '3D'}), "
                f"{len(self._elga_groups)} sous-grille(s) (dont TOUT)"
            )
            _write_geometry_elga_groups(self._hf, self._elga_groups)

        if field_values["n_entities"] != self._n_pg:
            raise ValueError(
                f"Incohérence COOR_ELGA / champ ELGA au step {self._step} : "
                f"{self._n_pg} PG vs {field_values['n_entities']} entités."
            )

        _write_field_elga_step_groups(
            self._hf, self._elga_groups, field_values, self._field_name, self._step
        )
        self._grids_xml.append(
            _grid_xml_elga_groups(
                self._elga_groups, field_values, self._field_name, self._h5_name, time, self._step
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


def _export_field_to_xdmf(
    field,
    field_name: str = "Champ",
    output_stem: str = "export_aster",
    time: Optional[float] = None,
    coor_elga_field=None,
    topo_dims: set = None,
) -> None:
    """
    Exporte un champ Code_Aster au format XDMF + HDF5 (mono-instant).
    Les groupes de mailles et de nœuds sont toujours exportés (cf. XdmfWriter).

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
    topo_dims       : dimensions topologiques à exporter pour un champ NOEU
                      (défaut : {1,2,3}). Passer {2,3} pour ignorer les
                      éléments 1D.
    """
    with XdmfWriter(output_stem, field_name, topo_dims=topo_dims) as w:
        w.add_field(field, time=time, coor_elga_field=coor_elga_field)


def _fields_to_print(requested, available) -> list:
    """
    Liste des champs à exporter : ceux demandés (tous si aucun), hors carte
    COMPORTEMENT. Lève RuntimeError si un champ demandé n'existe pas.
    Ne modifie ni requested ni available.
    """
    available = list(available)
    missing = [name for name in (requested or []) if name not in available]
    if missing:
        raise RuntimeError(f"The required fields {missing} are not in {available}")
    names = list(requested) if requested else available
    return [name for name in names if name != "COMPORTEMENT"]


def _times_of_orders(access_params: dict, orders) -> list:
    """
    Instant de chaque numéro d'ordre de `orders` : paramètre INST, à défaut
    FREQ, à défaut None. La valeur est lue à la POSITION du numéro d'ordre
    dans access_params["NUME_ORDRE"] (et non au rang dans `orders`, qui peut
    n'être qu'un sous-ensemble des numéros d'ordre).
    """
    key = next((k for k in ("INST", "FREQ") if k in access_params), None)
    if key is None:
        return [None] * len(orders)
    position = {ordre: i for i, ordre in enumerate(access_params["NUME_ORDRE"])}
    return [access_params[key][position[ordre]] for ordre in orders]


def _print_result(writer_cls, data, fname, fields, coor_elga, value, para, crit, prec, topo_dims):
    """
    Corps commun à printXdmfFile et printVtkhdfFile (cf. leur docstring).
    writer_cls : classe d'écriture (XdmfWriter, VtkhdfWriter) utilisée comme
    context manager writer_cls(output_stem, field_name, topo_dims=...) et
    alimentée par add_field(field, time=..., coor_elga_field=...).
    """
    # Vérification du type de l'objet data
    is_result = isinstance(data, Result)
    is_field = isinstance(data, DataField)
    if not is_result and not is_field:
        raise TypeError(f"data must be a Result or a Field, got {type(data).__name__} instead.")

    # Champ unique : nom affiché = nom de base du fichier
    if is_field:
        with writer_cls(fname, os.path.basename(fname), topo_dims=topo_dims) as w:
            w.add_field(data, coor_elga_field=coor_elga)
        return True

    # Résultat : sélection des numéros d'ordre
    if crit not in ("ABSOLU", "RELATIF"):
        raise ValueError(f"crit must be 'ABSOLU' or 'RELATIF', got {crit!r}")

    access_params = data.getAccessParameters()
    if value is None:
        l_ordre = list(access_params["NUME_ORDRE"])
    else:
        values = value if isinstance(value, (list, tuple)) else [value]
        if para == "NUME_ORDRE":
            l_ordre = list(values)
        else:
            l_ordre = []
            for val in values:
                ordre = data.getIndexFromParameter(para, val, crit, prec, throw_except=True)
                if ordre == -1:
                    UTMESS("F", "RESULT1_9")
                l_ordre.append(ordre)
    times = _times_of_orders(access_params, l_ordre)

    fields = _fields_to_print(fields, data.getFieldsNames())

    suffix = f"_{MPI.ASTER_COMM_WORLD.rank}" if data.getMesh().isParallel() else ""
    for name in fields:
        with writer_cls(fname + "_" + name + suffix, name, topo_dims=topo_dims) as w:
            for ordre, inst in zip(l_ordre, times):
                try:
                    field = data.getField(name, ordre)
                    if field.getFieldType() == "ELGA":
                        # COOR_ELGA : géométrie fixe, calculée une seule fois
                        if coor_elga is None:
                            coor_elga = CALC_CHAM_ELEM(
                                MODELE=data.getModel(),
                                OPTION="COOR_ELGA",
                                CARA_ELEM=data.getElementaryCharacteristics(),
                            )
                        w.add_field(field, coor_elga_field=coor_elga, time=inst)
                    else:
                        w.add_field(field, time=inst)
                except Exception:
                    print(
                        f"Field {name} (NUME_ORDRE={ordre}) not printed due to error: "
                        f"{traceback.format_exc()}"
                    )
    return True


def printXdmfFile(
    data,
    fname,
    fields=None,
    coor_elga=None,
    value=None,
    para="NUME_ORDRE",
    crit="RELATIF",
    prec=1e-6,
    topo_dims=None,
):
    """
    Export the data to XDMF files (one .xdmf + .h5 pair per field).

    Arguments:
    data aster_object: Result or DataField containing the fields to export.
    fname str: output path without extension. For a Result, each field is
        written to <fname>_<FIELD>[_<rank>] (rank suffix for a ParallelMesh).
    fields [str]: names of the fields to print ('DEPL', 'SIEF_ELGA', ...);
        all fields of the Result if None or empty (COMPORTEMENT excluded).
    coor_elga DataField: COOR_ELGA field, required for ELGA fields. For a
        Result, it is computed once with CALC_CHAM_ELEM if not provided.
    value [float|int|str] or list: value(s) of the access parameter; all
        storage indexes if None.
    para str: name of the access parameter (NUME_ORDRE, INST, etc.)
    crit str: search criterion ABSOLU or RELATIF
    prec float: precision for the search criterion
    topo_dims [set]: topological dimensions of the elements to print for a
        nodal field (default {1, 2, 3})
    """
    return _print_result(
        XdmfWriter, data, fname, fields, coor_elga, value, para, crit, prec, topo_dims
    )


# ===========================================================================
# Classes factices pour les tests
# ===========================================================================

# Scénario : maillage mixte réaliste (poutre + coque + volume)
#   - 1 SEG2  (poutre, nœuds 0-1)
#   - 1 TRIA3 (coque,  nœuds 1-2-3)
#   - 1 HEXA8 (volume, nœuds 3-4-5-6-7-8-9-10)
#   → 11 nœuds au total ; sous-grilles POUTRE, COQUE, ZONE_VOLUME et TOUT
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

    def toNumpy(self):
        return np.array(self._data).reshape(-1, 3)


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
        # Champ ELNO réel : description = (cells_idx, comp_names, points_idx, subpoints)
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


class _FakeCoorElga:
    """Champ COOR_ELGA — 8 PG (2×2×2) sur chacun des 2 HEXA8."""

    def getComponents(self):
        return ["X", "Y", "Z", "W"]

    def getLocalization(self):
        return "ELGA"

    def getValuesWithDescription(self, components):
        # Champ ELGA réel : description = (cells_idx, comp_names, points_idx, subpoints)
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
        # Champ ELGA réel : description = (cells_idx, comp_names, points_idx, subpoints)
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


# Scénario coque multicouche : 2 QUAD4 (DKT) côte à côte dans le plan z=0,
# 4 PG par maille, 3 sous-points par PG (couches / niveaux dans l'épaisseur)
#   → 24 entités (maille, PG, sous-point), comme SIEF_ELGA sur 2 DKT


class _FakeShellMesh(_FakeMixedMesh):
    """2 QUAD4 : maille 0 (x ∈ [0,1]) = PLAQUE_G, maille 1 (x ∈ [1,2]) = PLAQUE_D."""

    def getCoordinates(self):
        return _FakeCoordField([0, 0, 0, 1, 0, 0, 2, 0, 0, 0, 1, 0, 1, 1, 0, 2, 1, 0])

    def getConnectivity(self):
        return [[0, 1, 4, 3], [1, 2, 5, 4]]

    def getCellTypeName(self, index):
        return "QUAD4"

    def getGroupsOfNodes(self):
        return []

    def getGroupsOfCells(self):
        return ["PLAQUE_G", "PLAQUE_D"]

    def getCells(self, group_name):
        return {"PLAQUE_G": [0], "PLAQUE_D": [1]}[group_name]


def _shell_value(cell, point, subpoint, comp_rank):
    """Valeur factice décodable : 1000·maille + 100·PG + 10·sous-point + composante."""
    return 1000.0 * cell + 100.0 * point + 10.0 * subpoint + comp_rank


def _shell_xyz(cell, point, subpoint):
    """Position factice d'un sous-point : PG dans la maille, z = niveau dans l'épaisseur."""
    return (cell + 0.25 + 0.5 * (point % 2), 0.25 + 0.5 * (point // 2), 0.01 * (subpoint - 1))


class _FakeFieldElgaCoque:
    """SIEF_ELGA factice sur _FakeShellMesh : 2 mailles × 4 PG × 3 sous-points."""

    LOCALIZATION = "ELGA"

    def getMesh(self):
        return _FakeShellMesh()

    def getComponents(self):
        return ["SIXX", "SIYY", "SIZZ", "SIXY", "SIXZ", "SIYZ"]

    def getLocalization(self):
        return self.LOCALIZATION

    def getValuesWithDescription(self, components):
        # Ordre maille → PG → sous-point → composante
        values, cells, names, points, subpoints = [], [], [], [], []
        for c in range(2):
            for p in range(4):
                for sp in range(3):
                    for j, comp in enumerate(components):
                        values.append(_shell_value(c, p, sp, j))
                        cells.append(c)
                        names.append(comp)
                        points.append(p)
                        subpoints.append(sp)
        return values, (cells, names, points, subpoints)


class _FakeFieldElnoCoque(_FakeFieldElgaCoque):
    """Même champ en ELNO (4 nœuds × 3 sous-points par maille)."""

    LOCALIZATION = "ELNO"


class _FakeCoorElgaCoque:
    """COOR_ELGA factice : positions des 24 sous-points, décrits dans un ordre
    différent du champ (sous-point → maille → PG) pour tester l'alignement.
    with_subpoints=False : COOR_ELGA sans sous-points (feuillet moyen)."""

    def __init__(self, with_subpoints=True):
        self._n_sp = 3 if with_subpoints else 1

    def getComponents(self):
        return ["X", "Y", "Z", "W"]

    def getLocalization(self):
        return "ELGA"

    def getValuesWithDescription(self, components):
        values, cells, names, points, subpoints = [], [], [], [], []
        for sp in range(self._n_sp):
            for c in range(2):
                for p in range(4):
                    xyz = _shell_xyz(c, p, sp if self._n_sp > 1 else 1)
                    for comp in components:
                        values.append(xyz["XYZ".index(comp)])
                        cells.append(c)
                        names.append(comp)
                        points.append(p)
                        subpoints.append(sp)
        return values, (cells, names, points, subpoints)


# ===========================================================================
# Tests unitaires
#   python export_xdmf.py          (ou : python -m unittest -v export_xdmf)
# Les tests de relecture par VTK (TestRelectureVTK) sont ignorés si le module
# vtk n'est pas installé (pip install vtk). vtk n'est importé qu'à l'exécution
# de ces tests : l'importer au chargement du module chargerait sa propre
# libhdf5 dans le process (cf. « Note MPI / conflit HDF5 »).
# ===========================================================================


def _quiet():
    """Masque les messages [INFO] de l'export pendant les tests."""
    return contextlib.redirect_stdout(io.StringIO())


class _XdmfTestCase(unittest.TestCase):
    """Base : un répertoire temporaire par classe, export dans setUpClass."""

    @classmethod
    def setUpClass(cls):
        cls.tmpdir = tempfile.mkdtemp(prefix="xdmf_test_")
        cls.h5py = _import_h5py()
        with _quiet():
            cls.export()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmpdir, ignore_errors=True)

    @classmethod
    def export(cls):
        """Exports à réaliser une fois pour toute la classe."""

    @classmethod
    def stem(cls, name):
        return os.path.join(cls.tmpdir, name)

    def xdmf(self, name):
        return Path(self.stem(name) + ".xdmf").read_text(encoding="utf-8")

    def h5(self, name):
        return self.h5py.File(self.stem(name) + ".h5", "r")


def _fake_noeu_values():
    """Valeurs de _FakeFieldNoeu : dict (nœud global, composante) → valeur."""
    field = _FakeFieldNoeu()
    vals, (nodes, names) = field.getValuesWithDescription(field.getComponents())
    return {(n, c): v for v, n, c in zip(vals, nodes, names)}


def _global_node_ids(coords_local, coords_global):
    """Retrouve l'indice global de chaque nœud local par ses coordonnées."""
    ids = []
    for x in coords_local:
        match = np.flatnonzero(np.all(np.isclose(coords_global, x), axis=1))
        if len(match) != 1:
            raise AssertionError(f"Nœud {x} : {len(match)} correspondance(s) globale(s)")
        ids.append(int(match[0]))
    return ids


class TestNoeuMonoInstant(_XdmfTestCase):
    """Champ NOEU hétérogène sur maillage mixte SEG2 + TRIA3 + HEXA8."""

    N_NODES = {"POUTRE": 2, "COQUE": 3, "ZONE_VOLUME": 8, "TOUT": 11}

    @classmethod
    def export(cls):
        _export_field_to_xdmf(_FakeFieldNoeu(), "Deplacement", cls.stem("depl"), time=0.0)
        cls.mesh_coords = np.array(
            _FakeMixedMesh().getCoordinates().getValues(), dtype=np.float64
        ).reshape(-1, 3)

    def test_une_sous_grille_par_groupe_de_mailles(self):
        txt = self.xdmf("depl")
        self.assertIn('CollectionType="Temporal"', txt)
        self.assertIn('CollectionType="Spatial"', txt)
        for gname in self.N_NODES:
            with self.subTest(groupe=gname):
                self.assertIn(f'<Grid Name="{gname}" GridType="Uniform">', txt)

    def test_nombre_de_noeuds_par_groupe(self):
        with self.h5("depl") as hf:
            for gname, n in self.N_NODES.items():
                with self.subTest(groupe=gname):
                    self.assertEqual(hf[f"Groups/{gname}/Coordinates"].shape, (n, 3))
                    dx = hf[f"Fields/step000000/Groups/{gname}/Deplacement_DX"]
                    self.assertEqual(dx.shape, (n,))

    def test_valeurs_alignees_sur_les_noeuds(self):
        ref = _fake_noeu_values()
        with self.h5("depl") as hf:
            for gname in self.N_NODES:
                coords = hf[f"Groups/{gname}/Coordinates"][:]
                ids = _global_node_ids(coords, self.mesh_coords)
                for comp in ("DX", "DY", "DZ", "DRX"):
                    vals = hf[f"Fields/step000000/Groups/{gname}/Deplacement_{comp}"][:]
                    for local, node in enumerate(ids):
                        with self.subTest(groupe=gname, composante=comp, noeud=node):
                            expected = ref.get((node, comp))
                            if expected is None:
                                # Composante absente sur ce nœud : NaN attendu
                                self.assertTrue(np.isnan(vals[local]))
                            else:
                                self.assertEqual(vals[local], expected)

    def test_vecteur_deplacement(self):
        with self.h5("depl") as hf:
            grp = hf["Fields/step000000/Groups/TOUT"]
            vec = grp["Deplacement_vector"][:]
            self.assertEqual(vec.shape, (11, 3))
            for i, comp in enumerate(("DX", "DY", "DZ")):
                np.testing.assert_array_equal(vec[:, i], grp[f"Deplacement_{comp}"][:])

    def test_pas_de_von_mises_pour_un_deplacement(self):
        with self.h5("depl") as hf:
            self.assertNotIn("Deplacement_VonMises", hf["Fields/step000000/Groups/TOUT"])

    def test_groupes_de_noeuds(self):
        txt = self.xdmf("depl")
        self.assertIn('<Grid Name="GROUP_NO" GridType="Collection" CollectionType="Spatial">', txt)
        self.assertEqual(txt.count('TopologyType="PolyVertex"'), 2)
        ref = _fake_noeu_values()
        with self.h5("depl") as hf:
            for gname, ids in (("BORD_GAUCHE", [0, 1]), ("BORD_DROIT", [9, 10])):
                with self.subTest(groupe=gname):
                    coords = hf[f"NodeGroups/{gname}/Coordinates"][:]
                    np.testing.assert_allclose(coords, self.mesh_coords[ids])
                    dx = hf[f"Fields/step000000/NodeGroups/{gname}/Deplacement_DX"][:]
                    np.testing.assert_array_equal(dx, [ref[(n, "DX")] for n in ids])

    def test_seg2_code_avec_compteur_de_noeuds(self):
        # Topologie Mixed : SEG2 = [2, 2, n0, n1] (compteur obligatoire)
        with self.h5("depl") as hf:
            self.assertEqual(hf["Groups/POUTRE/Connectivity"][:].tolist(), [2, 2, 0, 1])
            self.assertEqual(hf["Groups/TOUT/Connectivity"][:4].tolist(), [2, 2, 0, 1])


class _FakeFieldNoeuComps:
    """Champ NOEU sur _FakeMixedMesh : composantes définies par nœud.
    comps_of(node) → liste des composantes présentes ; valeur = 10*nœud + rang."""

    def __init__(self, components, comps_of):
        self._components = components
        self._comps_of = comps_of

    def getMesh(self):
        return _FakeMixedMesh()

    def getComponents(self):
        return list(self._components)

    def getLocalization(self):
        return "NOEU"

    def getValuesWithDescription(self, components):
        values, nodes, names = [], [], []
        for node in range(11):
            for comp in self._comps_of(node):
                values.append(10.0 * node + components.index(comp))
                nodes.append(node)
                names.append(comp)
        return values, (nodes, names)


class TestVecteurDeplacement(_XdmfTestCase):
    """Composante Z du vecteur : 0 si absente du champ, NaN si non définie."""

    @classmethod
    def export(cls):
        cases = {
            "plan": (["DX", "DY"], lambda n: ["DX", "DY"]),
            "plan_rot": (["DX", "DY", "DRZ"], lambda n: ["DX", "DY", "DRZ"]),
            # DZ n'existe que sur les nœuds du volume (3-10)
            "dz_partiel": (
                ["DX", "DY", "DZ"],
                lambda n: ["DX", "DY", "DZ"] if n >= 3 else ["DX", "DY"],
            ),
        }
        for name, (comps, comps_of) in cases.items():
            _export_field_to_xdmf(_FakeFieldNoeuComps(comps, comps_of), "U", cls.stem(name))

    def _vector(self, name):
        with self.h5(name) as hf:
            grp = hf["Fields/step000000/Groups/TOUT"]
            return grp["U_vector"][:], grp["U_DX"][:], grp["U_DY"][:]

    def test_champ_2d_etendu_en_3d_dz_nul(self):
        vec, dx, dy = self._vector("plan")
        np.testing.assert_array_equal(vec[:, 0], dx)
        np.testing.assert_array_equal(vec[:, 1], dy)
        np.testing.assert_array_equal(vec[:, 2], 0.0)
        self.assertTrue(np.all(np.isfinite(np.linalg.norm(vec, axis=1))))
        self.assertIn('<Attribute Name="U_vector" AttributeType="Vector"', self.xdmf("plan"))

    def test_rotation_jamais_prise_pour_dz(self):
        vec, dx, dy = self._vector("plan_rot")
        np.testing.assert_array_equal(vec, np.column_stack([dx, dy, np.zeros_like(dx)]))

    def test_dz_non_defini_reste_nan(self):
        vec, _, _ = self._vector("dz_partiel")
        with self.h5("dz_partiel") as hf:
            coords = hf["Groups/TOUT/Coordinates"][:]
        mesh_coords = np.array(
            _FakeMixedMesh().getCoordinates().getValues(), dtype=np.float64
        ).reshape(-1, 3)
        for local, node in enumerate(_global_node_ids(coords, mesh_coords)):
            with self.subTest(noeud=node):
                if node >= 3:
                    self.assertEqual(vec[local, 2], 10.0 * node + 2)
                else:
                    self.assertTrue(np.isnan(vec[local, 2]))


class TestNoeuSerieTemporelle(_XdmfTestCase):
    """Champ NOEU sur 3 instants via XdmfWriter."""

    TIMES = (0.0, 0.5, 1.0)
    GROUPS = ("POUTRE", "COQUE", "ZONE_VOLUME", "TOUT")

    @classmethod
    def export(cls):
        with XdmfWriter(cls.stem("serie"), "Deplacement") as w:
            for t in cls.TIMES:
                w.add_field(_FakeFieldNoeu(), time=t)

    def test_collection_temporelle(self):
        txt = self.xdmf("serie")
        self.assertIn('CollectionType="Temporal"', txt)
        self.assertEqual(txt.count("<Time Value="), len(self.TIMES))
        for t in self.TIMES:
            self.assertIn(f'<Time Value="{t:.6g}"/>', txt)
        for gname in self.GROUPS:
            with self.subTest(groupe=gname):
                self.assertEqual(txt.count(f'<Grid Name="{gname}"'), len(self.TIMES))

    def test_geometrie_ecrite_une_seule_fois(self):
        with self.h5("serie") as hf:
            self.assertEqual(set(hf.keys()), {"Groups", "NodeGroups", "Fields"})
            for gname in self.GROUPS:
                self.assertIn(f"Groups/{gname}/Coordinates", hf)
            for step in range(len(self.TIMES)):
                self.assertNotIn("Coordinates", hf[f"Fields/step{step:06d}/Groups/TOUT"])

    def test_valeurs_a_chaque_instant(self):
        with self.h5("serie") as hf:
            for step in range(len(self.TIMES)):
                for sub, gname in [("Groups", g) for g in self.GROUPS] + [
                    ("NodeGroups", "BORD_GAUCHE"),
                    ("NodeGroups", "BORD_DROIT"),
                ]:
                    with self.subTest(step=step, groupe=gname):
                        self.assertIn(f"Fields/step{step:06d}/{sub}/{gname}/Deplacement_DX", hf)


class TestElnoSerieTemporelle(_XdmfTestCase):
    """Champ ELNO discontinu sur 2 HEXA8, 3 instants."""

    N_STEPS = 3
    N_DUP = {"HEXA_GAUCHE": 8, "HEXA_DROIT": 8, "TOUT": 16}

    @classmethod
    def export(cls):
        with XdmfWriter(cls.stem("elno"), "Sigma_ELNO") as w:
            for step in range(cls.N_STEPS):
                w.add_field(_FakeFieldElno(), time=float(step))

    def test_noeuds_dupliques_par_groupe(self):
        with self.h5("elno") as hf:
            for gname, n in self.N_DUP.items():
                with self.subTest(groupe=gname):
                    self.assertEqual(hf[f"Groups/{gname}/Coordinates"].shape, (n, 3))
                    for step in range(self.N_STEPS):
                        sig = hf[f"Fields/step{step:06d}/Groups/{gname}/Sigma_ELNO"]
                        self.assertEqual(sig.shape, (n,))

    def test_discontinuite_preservee(self):
        # Les 4 nœuds de l'interface x=1 existent en double dans TOUT et
        # doivent porter des valeurs différentes (une par maille).
        with self.h5("elno") as hf:
            coords = hf["Groups/TOUT/Coordinates"][:]
            sig = hf["Fields/step000000/Groups/TOUT/Sigma_ELNO"][:]
        pairs = [
            (i, j)
            for i in range(len(coords))
            for j in range(i + 1, len(coords))
            if np.allclose(coords[i], coords[j])
        ]
        self.assertEqual(len(pairs), 4)
        for i, j in pairs:
            with self.subTest(noeuds=(i, j)):
                self.assertNotEqual(sig[i], sig[j])

    def test_sous_grilles_xdmf(self):
        txt = self.xdmf("elno")
        for gname in self.N_DUP:
            with self.subTest(groupe=gname):
                self.assertEqual(txt.count(f'<Grid Name="{gname}"'), self.N_STEPS)

    def test_pas_de_groupe_de_noeuds(self):
        self.assertNotIn("GROUP_NO", self.xdmf("elno"))
        with self.h5("elno") as hf:
            self.assertNotIn("NodeGroups", hf)


class TestElnoMixte1D(_XdmfTestCase):
    """Champ ELNO sur maillage mixte SEG2 + TRIA3 + HEXA8."""

    N_DUP = {"POUTRE": 2, "COQUE": 3, "ZONE_VOLUME": 8, "TOUT": 13}

    @classmethod
    def export(cls):
        _export_field_to_xdmf(_FakeFieldElnoMixed(), "Sigma1D", cls.stem("elno1d"), time=0.0)

    def test_noeuds_dupliques_et_valeurs_par_groupe(self):
        txt = self.xdmf("elno1d")
        with self.h5("elno1d") as hf:
            for gname, n in self.N_DUP.items():
                with self.subTest(groupe=gname):
                    self.assertIn(f'<Grid Name="{gname}"', txt)
                    self.assertEqual(hf[f"Groups/{gname}/Coordinates"].shape, (n, 3))
                    sig = hf[f"Fields/step000000/Groups/{gname}/Sigma1D"]
                    self.assertEqual(sig.shape, (n,))

    def test_seg2_code_avec_compteur_de_noeuds(self):
        with self.h5("elno1d") as hf:
            self.assertEqual(hf["Groups/POUTRE/Connectivity"][:].tolist(), [2, 2, 0, 1])


class TestElgaSerieTemporelle(_XdmfTestCase):
    """Champ ELGA (tenseur SIEF) sur 2 HEXA8 × 8 PG, 3 instants."""

    N_STEPS = 3
    N_PG = {"HEXA_GAUCHE": 8, "HEXA_DROIT": 8, "TOUT": 16}

    @classmethod
    def export(cls):
        with XdmfWriter(cls.stem("elga"), "Contraintes") as w:
            for step in range(cls.N_STEPS):
                w.add_field(_FakeFieldElga(), time=float(step), coor_elga_field=_FakeCoorElga())

    def test_points_de_gauss_par_groupe(self):
        with self.h5("elga") as hf:
            for gname, n in self.N_PG.items():
                with self.subTest(groupe=gname):
                    self.assertEqual(hf[f"Groups/{gname}/Coordinates"].shape, (n, 3))
            # Les PG de la maille de gauche sont dans x ∈ [0, 1]
            x_gauche = hf["Groups/HEXA_GAUCHE/Coordinates"][:, 0]
            self.assertTrue(np.all((x_gauche > 0.0) & (x_gauche < 1.0)))

    def test_von_mises(self):
        with self.h5("elga") as hf:
            for step in range(self.N_STEPS):
                grp = hf[f"Fields/step{step:06d}/Groups/TOUT"]
                s = {c: grp[f"Contraintes_{c}"][:] for c in _VOIGT_STRESS_COMPS}
                expected = np.sqrt(
                    0.5
                    * (
                        (s["SIXX"] - s["SIYY"]) ** 2
                        + (s["SIYY"] - s["SIZZ"]) ** 2
                        + (s["SIZZ"] - s["SIXX"]) ** 2
                    )
                    + 3.0 * (s["SIXY"] ** 2 + s["SIXZ"] ** 2 + s["SIYZ"] ** 2)
                )
                with self.subTest(step=step):
                    np.testing.assert_allclose(grp["Contraintes_VonMises"][:], expected)

    def test_topologie_polyvertex(self):
        txt = self.xdmf("elga")
        self.assertEqual(txt.count('TopologyType="PolyVertex"'), len(self.N_PG) * self.N_STEPS)
        self.assertNotIn("GROUP_NO", txt)


class TestSelectionPrintXdmfFile(unittest.TestCase):
    """Fonctions pures utilisées par printXdmfFile."""

    PARAMS = {"NUME_ORDRE": [0, 5, 10, 15], "INST": [0.0, 0.5, 1.0, 1.5]}

    def test_instants_d_un_sous_ensemble_de_numeros_d_ordre(self):
        # Instant lu à la position du numéro d'ordre, pas au rang dans la liste
        self.assertEqual(_times_of_orders(self.PARAMS, [10, 15]), [1.0, 1.5])
        self.assertEqual(_times_of_orders(self.PARAMS, [0]), [0.0])

    def test_freq_a_defaut_de_inst(self):
        params = {"NUME_ORDRE": [1, 2], "FREQ": [12.5, 40.0]}
        self.assertEqual(_times_of_orders(params, [2]), [40.0])

    def test_sans_parametre_temporel(self):
        self.assertEqual(_times_of_orders({"NUME_ORDRE": [1, 2]}, [1, 2]), [None, None])

    def test_tous_les_champs_hors_comportement(self):
        available = ["DEPL", "COMPORTEMENT", "SIEF_ELGA"]
        self.assertEqual(_fields_to_print(None, available), ["DEPL", "SIEF_ELGA"])
        self.assertEqual(_fields_to_print([], available), ["DEPL", "SIEF_ELGA"])
        self.assertEqual(available, ["DEPL", "COMPORTEMENT", "SIEF_ELGA"])

    def test_champs_demandes_non_modifies(self):
        requested = ["SIEF_ELGA", "COMPORTEMENT"]
        self.assertEqual(
            _fields_to_print(requested, ["DEPL", "SIEF_ELGA", "COMPORTEMENT"]), ["SIEF_ELGA"]
        )
        self.assertEqual(requested, ["SIEF_ELGA", "COMPORTEMENT"])

    def test_champ_inexistant(self):
        with self.assertRaises(RuntimeError):
            _fields_to_print(["SIGM_ELNO"], ["DEPL"])


class TestSousPoints(_XdmfTestCase):
    """Coque multicouche : SIEF_ELGA à sous-points (2 DKT × 4 PG × 3 couches)."""

    @classmethod
    def export(cls):
        with XdmfWriter(cls.stem("coque"), "SIEF") as w:
            w.add_field(_FakeFieldElgaCoque(), coor_elga_field=_FakeCoorElgaCoque())

    def test_une_entite_par_sous_point(self):
        fv = _extract_field_values(_FakeFieldElgaCoque())
        self.assertEqual(fv["n_entities"], 24)
        self.assertEqual(set(fv["entity_subpoints"].tolist()), {0, 1, 2})
        for i, (c, p, sp) in enumerate(
            zip(fv["entity_cells"], fv["entity_points"], fv["entity_subpoints"])
        ):
            with self.subTest(entite=(c, p, sp)):
                np.testing.assert_array_equal(
                    fv["values"][i], [_shell_value(c, p, sp, j) for j in range(6)]
                )

    def test_coor_elga_aligne_par_maille_point_sous_point(self):
        fv = _extract_field_values(_FakeFieldElgaCoque())
        coords = _extract_gauss_coords(_FakeCoorElgaCoque(), fv)["coords"]
        expected = [
            _shell_xyz(c, p, sp)
            for c, p, sp in zip(fv["entity_cells"], fv["entity_points"], fv["entity_subpoints"])
        ]
        np.testing.assert_allclose(coords, expected)

    def test_coor_elga_sans_sous_points(self):
        fv = _extract_field_values(_FakeFieldElgaCoque())
        with contextlib.redirect_stdout(io.StringIO()) as out:
            coords = _extract_gauss_coords(_FakeCoorElgaCoque(with_subpoints=False), fv)["coords"]
        self.assertIn("feuillet moyen", out.getvalue())
        np.testing.assert_allclose(coords[:, 2], 0.0)

    def test_export_elga(self):
        with self.h5("coque") as hf:
            for gname, n in (("TOUT", 24), ("PLAQUE_G", 12), ("PLAQUE_D", 12)):
                with self.subTest(groupe=gname):
                    xyz = hf[f"Groups/{gname}/Coordinates"][:]
                    sixx = hf[f"Fields/step000000/Groups/{gname}/SIEF_SIXX"][:]
                    self.assertEqual(xyz.shape, (n, 3))
                    # la valeur de chaque point correspond à sa position
                    for x, v in zip(xyz, sixx):
                        c, p, sp = int(v // 1000), int(v % 1000 // 100), int(v % 100 // 10)
                        np.testing.assert_allclose(x, _shell_xyz(c, p, sp))

    def test_elno_a_sous_points_refuse(self):
        with self.assertRaisesRegex(ValueError, "EXTR_COQUE"), _quiet():
            with XdmfWriter(self.stem("elno_coque"), "SIEF") as w:
                w.add_field(_FakeFieldElnoCoque())


class TestCasParticuliers(_XdmfTestCase):
    """Erreurs attendues et filtre topo_dims."""

    def test_elga_sans_coor_elga(self):
        with self.assertRaises(ValueError), _quiet():
            with XdmfWriter(self.stem("err_elga"), "Contraintes") as w:
                w.add_field(_FakeFieldElga())

    def test_add_field_hors_context_manager(self):
        with self.assertRaises(RuntimeError):
            XdmfWriter(self.stem("err_ctx"), "Deplacement").add_field(_FakeFieldNoeu())

    def test_localisation_incoherente(self):
        with self.assertRaises(ValueError), _quiet():
            with XdmfWriter(self.stem("err_loc"), "Champ") as w:
                w.add_field(_FakeFieldNoeu())
                w.add_field(_FakeFieldElno())

    def test_topo_dims_sans_maille(self):
        with self.assertRaises(ValueError), _quiet():
            _export_field_to_xdmf(_FakeFieldNoeu(), "D", self.stem("err_dims"), topo_dims=set())

    def test_fichiers_existants_remplaces(self):
        # Fichiers déjà présents : l'un illisible, l'autre encore ouvert
        stem = self.stem("existant")
        Path(stem + ".xdmf").write_text("périmé")
        with self.h5py.File(stem + ".h5", "w") as hf:
            hf["ancien"] = [1]
        still_open = self.h5py.File(stem + ".h5", "r")
        try:
            with _quiet():
                _export_field_to_xdmf(_FakeFieldNoeu(), "D", stem)
        finally:
            still_open.close()
        self.assertIn('<Grid Name="TOUT"', self.xdmf("existant"))
        with self.h5("existant") as hf:
            self.assertNotIn("ancien", hf)
            self.assertIn("Groups/TOUT/Coordinates", hf)

    def test_filtre_topo_dims(self):
        with _quiet():
            _export_field_to_xdmf(_FakeFieldNoeu(), "D", self.stem("vol"), topo_dims={3})
        txt = self.xdmf("vol")
        self.assertIn('<Grid Name="ZONE_VOLUME"', txt)
        self.assertNotIn('<Grid Name="POUTRE"', txt)
        self.assertNotIn('<Grid Name="COQUE"', txt)
        with self.h5("vol") as hf:
            self.assertEqual(hf["Groups/TOUT/Coordinates"].shape, (8, 3))


# --- Relecture par le lecteur VTK Xdmf2 (celui de ParaView) -----------------
#
# Un exemplaire de chaque type de maille, construit avec les coordonnées de
# RÉFÉRENCE Code_Aster (R3.01.01) dans l'ordre local Aster, est exporté puis
# relu par vtkXdmfReader. Pour chaque cellule VTK, on vérifie :
#   - le type VTK ;
#   - la position de chaque nœud : elle doit coïncider avec celle que donnent
#     les fonctions de forme de la maille LINÉAIRE VTK (construite sur les
#     sommets lus), évaluées en la coordonnée paramétrique VTK du même rang
#     (milieu d'arête, centre de face, centre du volume) ;
#   - l'orientation (jacobien > 0) des mailles 2D/3D ;
#   - l'alignement des valeurs du champ sur les nœuds.

_REF_H27 = [
    (-1, -1, -1),
    (1, -1, -1),
    (1, 1, -1),
    (-1, 1, -1),
    (-1, -1, 1),
    (1, -1, 1),
    (1, 1, 1),
    (-1, 1, 1),
    (0, -1, -1),
    (1, 0, -1),
    (0, 1, -1),
    (-1, 0, -1),
    (-1, -1, 0),
    (1, -1, 0),
    (1, 1, 0),
    (-1, 1, 0),
    (0, -1, 1),
    (1, 0, 1),
    (0, 1, 1),
    (-1, 0, 1),
    (0, 0, -1),
    (0, -1, 0),
    (1, 0, 0),
    (0, 1, 0),
    (-1, 0, 0),
    (0, 0, 1),
    (0, 0, 0),
]
_REF_P15 = [
    (-1, 1, 0),
    (-1, 0, 1),
    (-1, 0, 0),
    (1, 1, 0),
    (1, 0, 1),
    (1, 0, 0),
    (-1, 0.5, 0.5),
    (-1, 0, 0.5),
    (-1, 0.5, 0),
    (0, 1, 0),
    (0, 0, 1),
    (0, 0, 0),
    (1, 0.5, 0.5),
    (1, 0, 0.5),
    (1, 0.5, 0),
]
_REF_P13 = [
    (1, 0, 0),
    (0, 1, 0),
    (-1, 0, 0),
    (0, -1, 0),
    (0, 0, 1),
    (0.5, 0.5, 0),
    (-0.5, 0.5, 0),
    (-0.5, -0.5, 0),
    (0.5, -0.5, 0),
    (0.5, 0, 0.5),
    (0, 0.5, 0.5),
    (-0.5, 0, 0.5),
    (0, -0.5, 0.5),
]
_REF_T10 = [
    (0, 1, 0),
    (0, 0, 1),
    (0, 0, 0),
    (1, 0, 0),
    (0, 0.5, 0.5),
    (0, 0, 0.5),
    (0, 0.5, 0),
    (0.5, 0.5, 0),
    (0.5, 0, 0.5),
    (0.5, 0, 0),
]
_REF_Q8 = [
    (-1, -1, 0),
    (1, -1, 0),
    (1, 1, 0),
    (-1, 1, 0),
    (0, -1, 0),
    (1, 0, 0),
    (0, 1, 0),
    (-1, 0, 0),
]
_REF_T6 = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0.5, 0, 0), (0.5, 0.5, 0), (0, 0.5, 0)]
_REF_S3 = [(-1, 0, 0), (1, 0, 0), (0, 0, 0)]

# Identifiants vtkCellType.h (valeurs stables), pour ne pas importer vtk ici
_VTK_LINE, _VTK_POLY_LINE, _VTK_TRIANGLE, _VTK_QUAD = 3, 4, 5, 9
_VTK_TETRA, _VTK_HEXAHEDRON, _VTK_WEDGE, _VTK_PYRAMID = 10, 12, 13, 14
_VTK_QUADRATIC_EDGE, _VTK_QUADRATIC_TRIANGLE, _VTK_QUADRATIC_QUAD = 21, 22, 23
_VTK_QUADRATIC_TETRA, _VTK_QUADRATIC_HEXAHEDRON = 24, 25
_VTK_QUADRATIC_WEDGE, _VTK_QUADRATIC_PYRAMID, _VTK_TRIQUADRATIC_HEXAHEDRON = 26, 27, 29

# Type Aster → (coordonnées de référence Aster, type VTK attendu, dimension)
_REF_CELLS = {
    "SEG2": (_REF_S3[:2], _VTK_POLY_LINE, 1),  # SEG2 Mixed lu en Polyline 2 nœuds
    "SEG3": (_REF_S3, _VTK_QUADRATIC_EDGE, 1),
    "TRIA3": (_REF_T6[:3], _VTK_TRIANGLE, 2),
    "TRIA6": (_REF_T6, _VTK_QUADRATIC_TRIANGLE, 2),
    "QUAD4": (_REF_Q8[:4], _VTK_QUAD, 2),
    "QUAD8": (_REF_Q8, _VTK_QUADRATIC_QUAD, 2),
    "TETRA4": (_REF_T10[:4], _VTK_TETRA, 3),
    "TETRA10": (_REF_T10, _VTK_QUADRATIC_TETRA, 3),
    "HEXA8": (_REF_H27[:8], _VTK_HEXAHEDRON, 3),
    "HEXA20": (_REF_H27[:20], _VTK_QUADRATIC_HEXAHEDRON, 3),
    "HEXA27": (_REF_H27, _VTK_TRIQUADRATIC_HEXAHEDRON, 3),
    "PENTA6": (_REF_P15[:6], _VTK_WEDGE, 3),
    "PENTA15": (_REF_P15, _VTK_QUADRATIC_WEDGE, 3),
    "PYRAM5": (_REF_P13[:5], _VTK_PYRAMID, 3),
    "PYRAM13": (_REF_P13, _VTK_QUADRATIC_PYRAMID, 3),
}

# Type VTK → (type linéaire de même forme, nombre de sommets)
_VTK_LINEAR = {
    _VTK_LINE: (_VTK_LINE, 2),
    _VTK_QUADRATIC_EDGE: (_VTK_LINE, 2),
    _VTK_TRIANGLE: (_VTK_TRIANGLE, 3),
    _VTK_QUADRATIC_TRIANGLE: (_VTK_TRIANGLE, 3),
    _VTK_QUAD: (_VTK_QUAD, 4),
    _VTK_QUADRATIC_QUAD: (_VTK_QUAD, 4),
    _VTK_TETRA: (_VTK_TETRA, 4),
    _VTK_QUADRATIC_TETRA: (_VTK_TETRA, 4),
    _VTK_HEXAHEDRON: (_VTK_HEXAHEDRON, 8),
    _VTK_QUADRATIC_HEXAHEDRON: (_VTK_HEXAHEDRON, 8),
    _VTK_TRIQUADRATIC_HEXAHEDRON: (_VTK_HEXAHEDRON, 8),
    _VTK_WEDGE: (_VTK_WEDGE, 6),
    _VTK_QUADRATIC_WEDGE: (_VTK_WEDGE, 6),
    _VTK_PYRAMID: (_VTK_PYRAMID, 5),
    _VTK_QUADRATIC_PYRAMID: (_VTK_PYRAMID, 5),
}


class _FakeRefMesh:
    """Une maille par type de _REF_CELLS, translatée de 4 en x (nœuds propres).
    Groupes : M_<type> (la maille), N_<type> (ses nœuds) et un groupe de
    nœuds M_HEXA27 homonyme du groupe de mailles."""

    def __init__(self):
        self.types = list(_REF_CELLS)
        self.conn, xyz = [], []
        for k, t in enumerate(self.types):
            pts = np.array(_REF_CELLS[t][0], dtype=np.float64) + [4.0 * k, 0.0, 0.0]
            self.conn.append(list(range(len(xyz), len(xyz) + len(pts))))
            xyz.extend(pts)
        self.xyz = np.array(xyz)

    def getCoordinates(self):
        return _FakeCoordField(list(self.xyz.ravel()))

    def getConnectivity(self):
        return self.conn

    def getCellTypeName(self, index):
        return self.types[index]

    def getGroupsOfCells(self):
        return [f"M_{t}" for t in self.types]

    def getCells(self, group_name):
        return [self.types.index(group_name[2:])]

    def getGroupsOfNodes(self):
        return [f"N_{t}" for t in self.types] + ["M_HEXA27"]

    def getNodes(self, group_name):
        return self.conn[self.types.index(group_name[2:])]


class _FakeRefFieldNoeu:
    """Scalaire NOEU : valeur = n° global (0-based) du nœud Aster."""

    def __init__(self, mesh):
        self._mesh = mesh

    def getMesh(self):
        return self._mesh

    def getComponents(self):
        return ["TEMP"]

    def getLocalization(self):
        return "NOEU"

    def getValuesWithDescription(self, components):
        n = len(self._mesh.xyz)
        return [float(i) for i in range(n)], (list(range(n)), ["TEMP"] * n)


class _FakeRefFieldElno:
    """Scalaire ELNO : valeur = 1000 × n° de maille + n° de point local Aster."""

    def __init__(self, mesh):
        self._mesh = mesh

    def getMesh(self):
        return self._mesh

    def getComponents(self):
        return ["SIXX"]

    def getLocalization(self):
        return "ELNO"

    def getValuesWithDescription(self, components):
        values, cells, points = [], [], []
        for cell_i, nodes in enumerate(self._mesh.conn):
            for point_i in range(len(nodes)):
                values.append(1000.0 * cell_i + point_i)
                cells.append(cell_i)
                points.append(point_i)
        return values, (cells, ["SIXX"] * len(values), points, None)


@unittest.skipUnless(
    importlib.util.find_spec("vtk") is not None, "module vtk non installé (pip install vtk)"
)
class TestRelectureVTK(_XdmfTestCase):
    """Ordre local des nœuds, orientation et valeurs, relus par vtkXdmfReader."""

    # Type Aster → (coordonnées de référence, type VTK attendu, dimension)
    REF_CELLS = _REF_CELLS

    @classmethod
    def export(cls):
        cls.vtk = importlib.import_module("vtk")
        cls.mesh = _FakeRefMesh()
        _export_field_to_xdmf(_FakeRefFieldNoeu(cls.mesh), "T", cls.stem("noeu"), time=0.0)
        _export_field_to_xdmf(_FakeRefFieldElno(cls.mesh), "S", cls.stem("elno"), time=0.0)
        cls.blocks_noeu = cls._read_blocks(cls.stem("noeu") + ".xdmf")
        cls.blocks_elno = cls._read_blocks(cls.stem("elno") + ".xdmf")

    @classmethod
    def _read_blocks(cls, path):
        """Lit un XDMF et renvoie {chemin du bloc ("GROUP_NO/N_SEG2"…) → grille}."""
        vtk = cls.vtk
        reader = vtk.vtkXdmfReader()
        reader.SetFileName(path)
        reader.Update()
        blocks = {}

        def walk(multiblock, prefix):
            for i in range(multiblock.GetNumberOfBlocks()):
                name = multiblock.GetMetaData(i).Get(vtk.vtkCompositeDataSet.NAME())
                block = multiblock.GetBlock(i)
                if isinstance(block, vtk.vtkMultiBlockDataSet):
                    walk(block, f"{prefix}{name}/")
                else:
                    blocks[f"{prefix}{name}"] = block

        walk(reader.GetOutputDataObject(0), "")
        return blocks

    def _check_cell(self, grid, aster_type, value_ok):
        """Contrôle la cellule unique de grid ; value_ok(valeur, x) → bool."""
        vtk = self.vtk
        _, vtk_type, dim = self.REF_CELLS[aster_type]
        self.assertEqual(grid.GetNumberOfCells(), 1)
        cell = grid.GetCell(0)
        self.assertEqual(cell.GetCellType(), vtk_type)
        n = cell.GetNumberOfPoints()
        self.assertEqual(n, len(self.REF_CELLS[aster_type][0]))
        X = np.array([grid.GetPoint(cell.GetPointId(k)) for k in range(n)])

        if vtk_type != _VTK_POLY_LINE:
            generic = vtk.vtkGenericCell()
            generic.SetCellType(vtk_type)
            P = np.array(generic.GetParametricCoords()).reshape(-1, 3)[:n]
            lin_type, n_corners = _VTK_LINEAR[vtk_type]
            lin = vtk.vtkGenericCell()
            lin.SetCellType(lin_type)
            lin.GetPointIds().SetNumberOfIds(n_corners)
            lin.GetPoints().SetNumberOfPoints(n_corners)
            for k in range(n_corners):
                lin.GetPointIds().SetId(k, k)
                lin.GetPoints().SetPoint(k, X[k])
            weights = [0.0] * n_corners

            def location(pcoords):
                x = [0.0, 0.0, 0.0]
                lin.EvaluateLocation(vtk.reference(0), list(pcoords), x, weights)
                return np.array(x)

            predicted = np.array([location(P[k]) for k in range(n)])
            np.testing.assert_allclose(
                predicted,
                X,
                atol=1e-12,
                err_msg=f"{aster_type} : nœuds mal ordonnés (écart prédit − lu)",
            )
            if dim >= 2:
                center = [0.0, 0.0, 0.0]
                lin.GetParametricCenter(center)
                h = 1e-6
                jac = np.column_stack(
                    [
                        (location(np.add(center, h * e)) - location(np.subtract(center, h * e)))
                        / (2 * h)
                        for e in np.eye(3)[:dim]
                    ]
                )
                self.assertGreater(
                    np.linalg.det(jac[:dim, :dim]), 0.0, f"{aster_type} : orientation inversée"
                )

        values = grid.GetPointData().GetArray(0)
        for k in range(n):
            val = values.GetValue(cell.GetPointId(k))
            self.assertTrue(value_ok(val, X[k]), f"{aster_type} : valeur mal alignée au nœud {k}")

    def test_noeu_ordre_orientation_valeurs(self):
        for aster_type in self.REF_CELLS:
            with self.subTest(maille=aster_type):
                # valeur = n° global du nœud Aster → mêmes coordonnées attendues
                self._check_cell(
                    self.blocks_noeu[f"M_{aster_type}"],
                    aster_type,
                    lambda val, x: np.allclose(self.mesh.xyz[int(val)], x),
                )

    def test_elno_ordre_orientation_valeurs(self):
        for cell_i, aster_type in enumerate(self.REF_CELLS):
            ref_pts = np.array(self.REF_CELLS[aster_type][0], dtype=np.float64) + [
                4.0 * cell_i,
                0,
                0,
            ]
            with self.subTest(maille=aster_type):
                # valeur = 1000 × maille + point local Aster → coordonnées de ce point
                self._check_cell(
                    self.blocks_elno[f"M_{aster_type}"],
                    aster_type,
                    lambda val, x, c=cell_i, ref=ref_pts: int(val) // 1000 == c
                    and np.allclose(ref[int(val) % 1000], x),
                )

    def test_elno_groupes_de_noeuds(self):
        # XDMF : pas de groupe de nœuds pour un champ ELNO
        self.assertFalse(any(k.startswith("GROUP_NO") for k in self.blocks_elno))

    def test_groupes_de_noeuds(self):
        for aster_type in self.REF_CELLS:
            with self.subTest(groupe=f"N_{aster_type}"):
                grid = self.blocks_noeu[f"GROUP_NO/N_{aster_type}"]
                n = len(self.REF_CELLS[aster_type][0])
                self.assertEqual(grid.GetNumberOfPoints(), n)
                self.assertEqual(grid.GetNumberOfCells(), n)
                values = grid.GetPointData().GetArray(0)
                for i in range(n):
                    np.testing.assert_allclose(
                        self.mesh.xyz[int(values.GetValue(i))], grid.GetPoint(i)
                    )

    def test_groupe_de_noeuds_homonyme(self):
        # Le GROUP_NO M_HEXA27 ne masque pas le GROUP_MA M_HEXA27 (VTK suffixe
        # le second nom, ex. "M_HEXA27[1]", dans le bloc GROUP_NO).
        self.assertEqual(self.blocks_noeu["M_HEXA27"].GetNumberOfCells(), 1)
        homonymes = [k for k in self.blocks_noeu if k.startswith("GROUP_NO/M_HEXA27")]
        self.assertEqual(len(homonymes), 1)
        self.assertEqual(self.blocks_noeu[homonymes[0]].GetNumberOfCells(), 27)

    def test_tout_melange_1d_2d_3d(self):
        tout = self.blocks_noeu["TOUT"]
        types_lus = sorted(tout.GetCellType(i) for i in range(tout.GetNumberOfCells()))
        self.assertEqual(types_lus, sorted(ref[1] for ref in self.REF_CELLS.values()))


if __name__ == "__main__":
    unittest.main(verbosity=2)
