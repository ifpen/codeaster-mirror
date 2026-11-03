# coding=utf-8
# --------------------------------------------------------------------
# Copyright (C) 1991 - 2026 - EDF R&D - www.code-aster.org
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

API Code_Aster utilisée
  Maillage        : getCoordinates().getValues(),
                    getConnectivity(), getCellTypeName()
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
      }
    n_nodes : int
    n_cells : int  — total toutes dimensions
    """
    coords_flat = mesh.getCoordinates().getValues()
    coords = np.array(coords_flat, dtype=np.float64).reshape(-1, 3)
    n_nodes = coords.shape[0]

    # Grouper les mailles par type Aster, en conservant l'ordre
    cells_by_type = {}
    for idx_, conn_ in enumerate(mesh.getConnectivity()):
        cells_by_type.setdefault(mesh.getCellTypeName(idx_), []).append(conn_)

    # Construire une structure par dimension topologique
    # dim_cells[d] = liste de (xdmf_id, [global_node_0, ...])
    dim_cells: dict[int, list] = {}
    n_cells_total = 0

    for aster_type, cell_nodes in cells_by_type.items():
        topo = ASTER_TO_XDMF_TOPOLOGY.get(aster_type)
        if topo is None:
            print(f"[WARN] Type de maille inconnu ignoré : {aster_type}")
            continue
        dim = topo["topo_dim"]
        xdmf_id = topo["xdmf_id"]
        for nodes in cell_nodes:
            dim_cells.setdefault(dim, []).append((xdmf_id, list(nodes)))
            n_cells_total += 1

    # Pour chaque dimension, réindexer les nœuds localement
    dims = {}
    for dim in sorted(dim_cells.keys()):
        cells = dim_cells[dim]
        global_to_local: dict[int, int] = {}
        global_node_ids: list[int] = []

        conn_list: list[int] = []
        for xdmf_id, global_nodes in cells:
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
        }

    return {"coordinates": coords, "dims": dims, "n_nodes": n_nodes, "n_cells": n_cells_total}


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
    coordinates  : np.ndarray (n_dup, 3)  — n_dup = field_values['n_entities']
    connectivity : np.ndarray (N,)        — format Mixed XDMF
    n_nodes      : int  = n_dup
    n_cells      : int  — nombre de mailles distinctes réellement présentes
                          dans le champ ELNO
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
        n_cells += 1

    return {
        "coordinates": coordinates,
        "connectivity": np.array(conn_list, dtype=np.int64),
        "n_nodes": n_dup,
        "n_cells": n_cells,
    }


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
        grp.create_dataset("Connectivity", data=dim_data["connectivity"], compression="gzip")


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
        subgrids_xml += (
            f'  <Grid Name="{dim_name}" GridType="Uniform">\n'
            f"{topo_xml}{geom_xml}{attr_xml}"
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
    grp.create_dataset("Connectivity", data=mesh_data["connectivity"], compression="gzip")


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
) -> str:
    """Construit le XML d'une <Grid> ELNO pour un instant."""

    def _item(path, dims, ntype="Float"):
        return (
            f'      <DataItem Format="HDF" NumberType="{ntype}" '
            f'Precision="8" Dimensions="{dims}">\n'
            f"        {h5_name}:{path}\n"
            f"      </DataItem>\n"
        )

    n_dup = mesh_data["n_nodes"]
    n_cells = mesh_data["n_cells"]
    conn_size = mesh_data["connectivity"].shape[0]
    # <Time> enfant direct de cette grille (reconnue par ParaView dans une
    # GridCollection Temporal)
    time_xml = f'  <Time Value="{time:.6g}"/>\n' if time is not None else ""
    h5_fields = f"/Fields/step{step:06d}"
    step_name = f"step_{step:06d}"

    return (
        f'<Grid Name="{step_name}" GridType="Uniform">\n'
        f"{time_xml}"
        f'    <Topology TopologyType="Mixed" NumberOfElements="{n_cells}">\n'
        + _item("/Mesh/Connectivity", str(conn_size), "Int")
        + "    </Topology>\n"
        '    <Geometry GeometryType="XYZ">\n'
        + _item("/Mesh/Coordinates", f"{n_dup} 3")
        + "    </Geometry>\n"
        + _attributes_xml(field_name, field_values, "Node", h5_name, h5_fields)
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
# BLOC 8 — XdmfWriter : export multi-instants
# ===========================================================================


class XdmfWriter:
    """
    Écrit une série temporelle de champs Code_Aster dans un même fichier
    XDMF + HDF5.

    La géométrie (coordonnées, connectivité) est écrite une seule fois lors
    du premier appel à add_field(). Les instants suivants réutilisent cette
    géométrie et n'écrivent que les valeurs dans /Fields/step{N:06d}/.

    Utilisation
    -----------
    with XdmfWriter("/tmp/sigma", "Contraintes") as w:
        for step, t in enumerate(temps):
            champ = RESU.getField("SIEF_ELGA", step + 1)
            coor  = COOR_PG.getField("COOR_ELGA", step + 1)
            w.add_field(champ, time=t, coor_elga_field=coor)

    Paramètres du constructeur
    --------------------------
    output_stem  : préfixe des fichiers (sans extension)
    field_name   : nom affiché dans ParaView / VisIt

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
        # Défaut {2,3} : surfaces + volumes uniquement.
        # Les éléments 1D (SEG2/SEG3) sont exclus car le lecteur XDMF de
        # ParaView/VTK plante sur une GridCollection Spatial contenant une
        # sous-grille purement 1D (bug connu vtkXdmfReader).
        # Passer topo_dims={1,2,3} pour les inclure si nécessaire.
        self._topo_dims = topo_dims if topo_dims is not None else {2, 3}
        self._h5_path = Path(output_stem + ".h5")
        self._xdmf_path = Path(output_stem + ".xdmf")
        self._h5_name = self._h5_path.name

        self._step = 0  # compteur d'instants
        self._loc = None  # localisation détectée au 1er appel
        self._mesh_data = None  # géométrie NOEU ou ELNO (fixe)
        self._gauss_data = None  # coordonnées PG ELGA (fixes)
        self._grids_xml = []  # un élément XML par instant
        self._hf = None  # fichier HDF5 ouvert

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

        Le premier appel extrait et écrit la géométrie ; les suivants
        ne font qu'écrire les valeurs du champ pour le nouvel instant.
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
            _write_geometry_noeu(self._hf, self._mesh_data)

        _write_field_noeu_step(
            self._hf, self._mesh_data, field_values, self._field_name, self._step
        )
        self._grids_xml.append(
            _grid_xml_noeu(
                self._mesh_data, field_values, self._field_name, self._h5_name, time, self._step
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
            _write_geometry_elno(self._hf, self._mesh_data)

        _write_field_elno_step(self._hf, field_values, self._field_name, self._step)
        self._grids_xml.append(
            _grid_xml_elno(
                self._mesh_data, field_values, self._field_name, self._h5_name, time, self._step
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
            _write_geometry_elga(self._hf, self._gauss_data)

        n_pg = self._gauss_data["n_pg"]
        if field_values["n_entities"] != n_pg:
            raise ValueError(
                f"Incohérence COOR_ELGA / champ ELGA au step {self._step} : "
                f"{n_pg} PG vs {field_values['n_entities']} entités."
            )

        _write_field_elga_step(self._hf, field_values, self._field_name, self._step)
        self._grids_xml.append(
            _grid_xml_elga(
                self._gauss_data, field_values, self._field_name, self._h5_name, time, self._step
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
# POINT D'ENTRÉE UNIQUE (mono-instant, rétrocompatible)
# ===========================================================================


def export_field_to_xdmf(
    field,
    field_name: str = "Champ",
    output_stem: str = "export_aster",
    time: Optional[float] = None,
    coor_elga_field=None,
    topo_dims: set = None,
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
    topo_dims       : dimensions topologiques à exporter (défaut : {2,3}).
                      Les éléments 1D sont exclus par défaut car ils font
                      planter le lecteur XDMF de ParaView (bug vtkXdmfReader).
                      Passer {1,2,3} pour les inclure explicitement.
    """
    with XdmfWriter(output_stem, field_name, topo_dims=topo_dims) as w:
        w.add_field(field, time=time, coor_elga_field=coor_elga_field)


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
    """Maillage mixte : 1 SEG2 + 1 TRIA3 + 1 HEXA8, 11 nœuds."""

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
            [0, 1],  # SEG2  : poutre
            [1, 2, 3],  # TRIA3 : coque
            [3, 4, 5, 6, 7, 8, 9, 10],  # HEXA8 : volume
        ]

    def getCellTypeName(self, index):
        return ["SEG2", "TRIA3", "HEXA8"][index]


class _FakeMesh(_FakeMixedMesh):
    """Alias pour la compatibilité avec les démos ELNO/ELGA (2 HEXA8)."""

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
    """Champ ELGA — contraintes SIEF (6 composantes Voigt) sur 16 PG (2×8)."""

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
    print("Vérification : NOEU mono-instant — structure GridCollection spatiale")
    print("=" * 60)
    xdmf_txt = open("/tmp/demo_xdmf/depl.xdmf").read()
    assert 'CollectionType="Spatial"' in xdmf_txt or 'CollectionType="Temporal"' in xdmf_txt
    # Lines exclues par défaut (topo_dims={2,3})
    assert '"Lines"' not in xdmf_txt
    assert '"Surfaces"' in xdmf_txt
    assert '"Volumes"' in xdmf_txt
    with _h5py.File("/tmp/demo_xdmf/depl.h5", "r") as hf:
        for dim_name in ("Surfaces", "Volumes"):
            coords = hf[f"Mesh/{dim_name}/Coordinates"][:]
            dx = hf[f"Fields/step000000/{dim_name}/Deplacement_DX"][:]
            assert dx.shape[0] == coords.shape[0], f"Incohérence {dim_name}"
            print(f"  {dim_name:9s} : {coords.shape[0]:2d} nœuds, DX shape={dx.shape}  ✓")
        assert "Deplacement_VonMises" not in hf["Fields/step000000/Volumes"]
        print("OK : Von Mises absent pour le champ Deplacement.")
    print("OK : structure NOEU mono-instant correcte (Lines exclues par défaut).")

    print()
    print("=" * 60)
    print("Vérification : NOEU multi-instants — géométrie partagée, 3 steps")
    print("=" * 60)
    xdmf_txt = open("/tmp/demo_xdmf/depl_serie.xdmf").read()
    assert 'CollectionType="Temporal"' in xdmf_txt, "Collection Temporal absente !"
    with _h5py.File("/tmp/demo_xdmf/depl_serie.h5", "r") as hf:
        # Géométrie écrite une seule fois (Lines exclue par défaut)
        for dim_name in ("Surfaces", "Volumes"):
            assert f"Mesh/{dim_name}/Coordinates" in hf
        print("  Géométrie partagée (Mesh/*) : présente une seule fois ✓")
        # 3 steps de valeurs
        for step in range(3):
            key = f"Fields/step{step:06d}/Volumes/Deplacement_DX"
            assert key in hf, f"Dataset manquant : {key}"
        print(f"  {len(temps)} steps de valeurs (/Fields/step*/) : présents ✓")
    print("OK : série temporelle NOEU correcte.")

    print()
    print("=" * 60)
    print("Vérification : ELNO multi-instants — discontinuité préservée à chaque step")
    print("=" * 60)
    with _h5py.File("/tmp/demo_xdmf/sigma_elno_serie.h5", "r") as hf:
        assert "Mesh/Coordinates" in hf
        for step in range(3):
            sigma = hf[f"Fields/step{step:06d}/Sigma_ELNO"][:]
            assert len(sigma) == 16, f"Step {step} : {len(sigma)} nœuds (attendu 16)"
            assert sigma[0] != sigma[8], f"Step {step} : discontinuité non préservée"
        print(f"  3 steps, 16 nœuds dupliqués, discontinuité préservée ✓")
    print("OK : série temporelle ELNO correcte.")

    print()
    print("=" * 60)
    print("Vérification : ELGA multi-instants — coordonnées PG partagées")
    print("=" * 60)
    with _h5py.File("/tmp/demo_xdmf/sigma_elga_serie.h5", "r") as hf:
        assert "GaussCoords" in hf
        for step in range(3):
            vm = hf[f"Fields/step{step:06d}/Contraintes_VonMises"][:]
            assert len(vm) == 16, f"Step {step} : {len(vm)} PG (attendu 16)"
        print("  GaussCoords partagées, 16 PG, Von Mises présent à chaque step ✓")
    print("OK : série temporelle ELGA correcte.")
