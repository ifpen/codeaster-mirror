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
Export de champs Code_Aster au format natif VTKHDF (fichier .vtkhdf unique).

Point d'entrée : printVtkhdfFile(Result ou champ, ...), un fichier .vtkhdf
par champ ; VtkhdfWriter pour piloter soi-même une série temporelle.
Même organisation et mêmes conventions que export_xdmf, dont ce module
réutilise toute l'extraction (maillage, groupes, permutations des nœuds
Aster → VTK, composantes hétérogènes, COOR_ELGA) :
  - Champ NOEU  → sous-maillages par groupe, nœuds partagés
  - Champ ELNO  → sous-maillages à nœuds dupliqués, discontinu ; un groupe
                  de nœuds donne un point par maille adjacente à chaque nœud
  - Champ ELGA  → nuages de points (cellules VTK_VERTEX), un point par PG
Les tableaux portés par les points sont les mêmes qu'en XDMF :
<champ>_<composante>, <champ>_vector, <champ>_VonMises.

Organisation du fichier (VTKHDF 2.x, MultiBlockDataSet)
  /VTKHDF                         Type="MultiBlockDataSet"
    TOUT/                         un bloc UnstructuredGrid par sous-grille :
    <groupe de mailles>/            Points, Types, Connectivity, Offsets,
    <groupe de nœuds>/              NumberOf*, PointData/<tableau>, Steps/
    Assembly/                     arborescence des blocs (vue Hierarchy de
      TOUT                          ParaView), liens vers les blocs :
      GROUP_MA/<groupe>
      GROUP_NO/<groupe>             (champs NOEU et ELNO)
  Chaque bloc a son groupe Steps : la géométrie est écrite une seule fois
  (PointOffsets = CellOffsets = ConnectivityIdOffsets = 0 à chaque pas) et
  seules les valeurs sont ajoutées à chaque instant (PointDataOffsets).
  Le nom affiché est le nom du lien, c'est-à-dire le nom du groupe Aster.
  Un groupe de nœuds homonyme d'un groupe de mailles s'affiche sous le même
  nom dans GROUP_NO ; seul son bloc HDF5 est renommé "<groupe> (GROUP_NO)".

  Pourquoi MultiBlockDataSet plutôt que PartitionedDataSetCollection : avec
  une PartitionedDataSetCollection, le vtkHDFReader de VTK 9.4 / 9.5
  (ParaView 5.13 / 6.0) ne transmet pas le nom des blocs, qui apparaissent
  comme Block0, Block1… dans Extract Block. Avec MultiBlockDataSet, les
  noms et l'arborescence GROUP_MA / GROUP_NO sont lus par VTK 9.4 à 9.7.

Différences avec XDMF
  - Un seul fichier (pas de paire .xdmf + .h5).
  - Types de cellules VTK natifs : pas de topologie Mixed (le SEG2 est un
    VTK_LINE), connectivité directement dans l'ordre local VTK.
  - Pas d'instant (INST/FREQ) : la valeur de temps est le rang du pas.

Compatibilité
  Relecture vérifiée (noms des blocs, instants, ordre des nœuds) avec le
  vtkHDFReader de VTK 9.4, 9.5 et 9.7, soit ParaView 5.13 et suivants.
  VTK 9.3 ne lit pas les fichiers VTKHDF composites : utiliser export_xdmf.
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

from . import export_xdmf as _xdmf
from .export_xdmf import (
    _DIM_NAMES,
    _extract_elga_by_groups,
    _extract_field_values,
    _extract_gauss_coords,
    _extract_groups,
    _extract_mesh_data,
    _extract_mesh_data_elno,
    _extract_node_groups,
    _import_h5py,
    _noeu_local_field_values,
    _remove_existing,
    _safe_h5_name,
    _vector_columns,
    _voigt_columns,
)

# Version du format écrite dans /VTKHDF : 2.1 = types composites (MultiBlockDataSet)
_VTKHDF_VERSION = np.array([2, 1], dtype=np.int64)

# Identifiant de topologie XDMF (ASTER_TO_XDMF_TOPOLOGY) → type de cellule VTK
# (vtkCellType.h). La numérotation locale XDMF est celle de VTK.
_XDMF_TO_VTK_CELL = {
    2: 3,  # SEG2    → VTK_LINE
    34: 21,  # SEG3    → VTK_QUADRATIC_EDGE
    4: 5,  # TRIA3   → VTK_TRIANGLE
    36: 22,  # TRIA6   → VTK_QUADRATIC_TRIANGLE
    5: 9,  # QUAD4   → VTK_QUAD
    37: 23,  # QUAD8   → VTK_QUADRATIC_QUAD
    6: 10,  # TETRA4  → VTK_TETRA
    38: 24,  # TETRA10 → VTK_QUADRATIC_TETRA
    9: 12,  # HEXA8   → VTK_HEXAHEDRON
    48: 25,  # HEXA20  → VTK_QUADRATIC_HEXAHEDRON
    50: 29,  # HEXA27  → VTK_TRIQUADRATIC_HEXAHEDRON
    8: 13,  # PENTA6  → VTK_WEDGE
    40: 26,  # PENTA15 → VTK_QUADRATIC_WEDGE
    7: 14,  # PYRAM5  → VTK_PYRAMID
    39: 27,  # PYRAM13 → VTK_QUADRATIC_PYRAMID
}
_VTK_VERTEX = 1

# Nœuds de l'assemblage (arborescence ParaView)
_ASM_CELL_GROUPS = "GROUP_MA"
_ASM_NODE_GROUPS = "GROUP_NO"
_TOUT = "TOUT"


# ===========================================================================
# BLOC 1 — Construction des blocs (une sous-grille par groupe)
# ===========================================================================
#
# Un bloc est un dict :
#   "points"       : np.ndarray (n_points, 3)
#   "types"        : np.ndarray (n_cells,) uint8 — types VTK
#   "connectivity" : np.ndarray int64 — indices locaux, ordre VTK
#   "offsets"      : np.ndarray (n_cells + 1,) int64
#   "asm"          : (nœud d'assemblage ou None pour la racine, nom affiché)
#   et, pour aligner les valeurs du champ sur les points du bloc :
#   "global_node_ids" (NOEU : nœud Aster de chaque point) ou
#   "rows" (ELNO / ELGA : ligne de field_values["values"] de chaque point).


def _ug_block(points, cells, asm) -> dict:
    """Bloc à partir de cellules [(type VTK, [indices locaux]), ...]."""
    sizes = [len(nodes) for _, nodes in cells]
    offsets = np.zeros(len(cells) + 1, dtype=np.int64)
    offsets[1:] = np.cumsum(sizes)
    return {
        "points": np.asarray(points, dtype=np.float64).reshape(-1, 3),
        "types": np.array([t for t, _ in cells], dtype=np.uint8),
        "connectivity": np.array([n for _, nodes in cells for n in nodes], dtype=np.int64),
        "offsets": offsets,
        "asm": asm,
    }


def _vertex_block(points, asm) -> dict:
    """Nuage de points : une cellule VTK_VERTEX par point."""
    n = len(points)
    return _ug_block(points, [(_VTK_VERTEX, [i]) for i in range(n)], asm)


def _noeu_blocks(mesh_data: dict, groups: dict, topo_dims: set) -> list:
    """
    Blocs d'un champ NOEU : TOUT, un bloc par groupe de mailles (mailles de
    topo_dims seulement, nœuds renumérotés localement) et un nuage de points
    par groupe de nœuds.
    """
    coords = mesh_data["coordinates"]
    catalog = mesh_data["cell_catalog"]

    def build(cell_ids, asm):
        global_to_local, global_ids, cells = {}, [], []
        for gci in cell_ids:
            entry = catalog.get(int(gci))
            if entry is None or entry[2] not in topo_dims:
                continue
            xdmf_id, nodes, _ = entry
            local = []
            for g in nodes:
                if g not in global_to_local:
                    global_to_local[g] = len(global_ids)
                    global_ids.append(g)
                local.append(global_to_local[g])
            cells.append((_XDMF_TO_VTK_CELL[xdmf_id], local))
        if not cells:
            return None
        block = _ug_block(coords[global_ids], cells, asm)
        block["global_node_ids"] = np.array(global_ids, dtype=np.int64)
        return block

    blocks = [build(list(catalog), (None, _TOUT))]
    for gname, cell_ids in groups["cells"].items():
        blocks.append(build(cell_ids, (_ASM_CELL_GROUPS, _safe_h5_name(gname))))
    for gname, gdata in _extract_node_groups(mesh_data, groups).items():
        block = _vertex_block(coords[gdata["global_node_ids"]], (_ASM_NODE_GROUPS, gname))
        block["global_node_ids"] = gdata["global_node_ids"]
        blocks.append(block)
    return [b for b in blocks if b is not None]


def _elno_blocks(mesh_data_elno: dict, groups: dict, mesh, field_values: dict) -> list:
    """
    Blocs d'un champ ELNO : TOUT, un bloc par groupe de mailles et un nuage
    de points par groupe de nœuds.

    Groupe de nœuds : chaque nœud dupliqué provient d'un nœud Aster (nœud
    du point local de sa maille). Le nuage d'un groupe contient les nœuds
    dupliqués issus de ses nœuds, soit un point par maille adjacente : la
    valeur ELNO de chaque maille en ce nœud, discontinuité comprise.
    Seules les mailles retenues dans le champ (cf. _extract_mesh_data_elno)
    sont prises en compte.
    """
    coords = mesh_data_elno["coordinates"]
    cell_to_dup = mesh_data_elno["cell_to_dup_nodes"]
    cell_xdmf = mesh_data_elno["cell_xdmf_ids"]

    def build(cell_ids, asm):
        rows, cells = [], []
        for gci in cell_ids:
            gci = int(gci)
            if gci not in cell_to_dup:
                continue
            dups = cell_to_dup[gci]
            cells.append(
                (_XDMF_TO_VTK_CELL[cell_xdmf[gci]], list(range(len(rows), len(rows) + len(dups))))
            )
            rows.extend(dups)
        if not cells:
            return None
        block = _ug_block(coords[rows], cells, asm)
        block["rows"] = np.array(rows, dtype=np.int64)
        return block

    blocks = [build(list(cell_to_dup), (None, _TOUT))]
    for gname, cell_ids in groups["cells"].items():
        blocks.append(build(cell_ids, (_ASM_CELL_GROUPS, _safe_h5_name(gname))))

    # Groupes de nœuds : nœud Aster d'origine de chaque nœud dupliqué retenu
    connectivity = mesh.getConnectivity()
    entity_cells = field_values["entity_cells"]
    entity_points = field_values["entity_points"]
    dups_of_node: dict = {}  # nœud Aster → [nœuds dupliqués], ordre des mailles
    for dups in cell_to_dup.values():
        for d in dups:
            node = int(connectivity[int(entity_cells[d])][int(entity_points[d])])
            dups_of_node.setdefault(node, []).append(d)
    for gname, gdata in _extract_node_groups(
        {"n_nodes": len(mesh.getCoordinates().toNumpy())}, groups
    ).items():
        rows = [d for node in gdata["global_node_ids"] for d in dups_of_node.get(int(node), [])]
        if rows:
            block = _vertex_block(coords[rows], (_ASM_NODE_GROUPS, gname))
            block["rows"] = np.array(rows, dtype=np.int64)
            blocks.append(block)
    return [b for b in blocks if b is not None]


def _elga_blocks(gauss_data: dict, field_values: dict, groups: dict) -> list:
    """Blocs d'un champ ELGA : nuages de PG, TOUT et un par groupe de mailles."""
    blocks = []
    for gname, gdata in _extract_elga_by_groups(gauss_data, field_values, groups).items():
        asm = (None, _TOUT) if gname == "TOUT" else (_ASM_CELL_GROUPS, gname)
        block = _vertex_block(gdata["coords"], asm)
        block["rows"] = gdata["pg_indices"]
        blocks.append(block)
    blocks.sort(key=lambda b: b["asm"][0] is not None)  # TOUT en tête
    return blocks


# ===========================================================================
# BLOC 2 — Tableaux d'un champ sur un bloc
# ===========================================================================


def _point_arrays(field_name: str, field_values: dict) -> dict:
    """
    Tableaux portés par les points (mêmes noms et mêmes règles qu'en XDMF) :
      - une composante : <champ>
      - sinon <champ>_<composante>, <champ>_vector (cf. _vector_columns :
        composante absente du champ = 0, non définie = NaN) et
        <champ>_VonMises (tenseur de Voigt, cf. _voigt_columns).
    """
    values = field_values["values"]
    components = field_values["components"]
    n = values.shape[0]
    if len(components) == 1:
        return {field_name: values[:, 0]}
    arrays = {f"{field_name}_{comp}": values[:, i] for i, comp in enumerate(components)}
    vec_cols = _vector_columns(components)
    if vec_cols is not None:
        arrays[f"{field_name}_vector"] = np.column_stack(
            [values[:, i] if i is not None else np.zeros(n) for i in vec_cols]
        )
    voigt = _voigt_columns(components)
    if voigt is not None:
        xx, yy, zz, xy, xz, yz = (values[:, i] for i in voigt)
        with np.errstate(invalid="ignore"):
            arrays[f"{field_name}_VonMises"] = np.sqrt(
                0.5 * ((xx - yy) ** 2 + (yy - zz) ** 2 + (zz - xx) ** 2)
                + 3.0 * (xy**2 + xz**2 + yz**2)
            )
    return arrays


def _block_field_values(block: dict, field_values: dict, value_rank: dict) -> dict:
    """Restreint field_values aux points du bloc (ordre des points)."""
    if "global_node_ids" in block:
        return _noeu_local_field_values(field_values, block["global_node_ids"], value_rank)
    local = dict(field_values)
    local["values"] = field_values["values"][block["rows"]]
    local["n_entities"] = len(block["rows"])
    return local


# ===========================================================================
# BLOC 3 — VtkhdfWriter : export multi-instants
# ===========================================================================


class VtkhdfWriter:
    """
    Écrit une série temporelle de champs Code_Aster dans un fichier .vtkhdf.

    Même interface que XdmfWriter :

        with VtkhdfWriter("/tmp/sigma", "Contraintes") as w:
            for t, champ in zip(temps, champs):
                w.add_field(champ, time=t, coor_elga_field=coor)

    La géométrie et les groupes sont extraits et écrits au premier appel à
    add_field() ; les appels suivants ajoutent les valeurs du nouvel instant.
    Tous les instants doivent porter sur la même localisation et le même
    support. topo_dims : dimensions topologiques exportées pour un champ
    NOEU (défaut {1, 2, 3}).
    """

    def __init__(self, output_stem: str, field_name: str, topo_dims: set = None):
        self._field_name = field_name
        self._topo_dims = topo_dims if topo_dims is not None else {1, 2, 3}
        self._path = Path(output_stem + ".vtkhdf")
        self._hf = None
        self._root = None
        self._loc = None
        self._blocks = None  # liste de blocs (cf. BLOC 1)
        self._n_pg = None  # ELGA : nombre total de PG (contrôle)
        self._times = []  # une valeur par instant (None si non fournie)
        self._offsets = []  # par bloc : {tableau: [offset à chaque instant]}

    # --- Context manager ---------------------------------------------------

    def __enter__(self):
        h5py = _import_h5py()
        _remove_existing(self._path)  # cf. export_xdmf._remove_existing
        self._hf = h5py.File(self._path, "w")
        # VTKHDF et Assembly doivent suivre l'ordre de création (ordre des blocs)
        self._root = self._hf.create_group("VTKHDF", track_order=True)
        self._root.attrs["Version"] = _VTKHDF_VERSION
        self._root.attrs["Type"] = np.bytes_("MultiBlockDataSet")
        return self

    def __exit__(self, *_):
        try:
            if self._blocks:
                self._write_steps_and_assembly()
                print(f"[OK] {len(self._times)} instant(s) → {self._path}")
        finally:
            if self._hf is not None:
                self._hf.close()

    # --- Méthode principale ------------------------------------------------

    def add_field(self, field, time: Optional[float] = None, coor_elga_field=None) -> None:
        """Ajoute un instant (cf. XdmfWriter.add_field)."""
        if self._hf is None:
            raise RuntimeError(
                "VtkhdfWriter doit être utilisé comme context manager :\n"
                "    with VtkhdfWriter(...) as w:\n"
                "        w.add_field(...)"
            )
        step = len(self._times)
        print(f"[INFO] Extraction du champ '{self._field_name}' (step {step})...")
        field_values = _extract_field_values(field)
        loc = field_values["localization"]
        if self._loc is None:
            self._loc = loc
        elif loc != self._loc:
            raise ValueError(
                f"Localisation incohérente entre les instants : "
                f"'{self._loc}' attendu, '{loc}' reçu au step {step}."
            )

        if self._blocks is None:
            self._build_blocks(field, field_values, coor_elga_field)
            self._write_geometry()
        if loc == "ELGA" and field_values["n_entities"] != self._n_pg:
            raise ValueError(
                f"Incohérence COOR_ELGA / champ ELGA au step {step} : "
                f"{self._n_pg} PG vs {field_values['n_entities']} entités."
            )

        # Tous les tableaux sont calculés avant d'écrire : une erreur ne
        # laisse pas un instant à moitié écrit.
        value_rank = (
            {int(node): rank for rank, node in enumerate(field_values["entity_points"])}
            if loc not in ("ELNO", "ELGA")
            else None
        )
        step_arrays = [
            _point_arrays(self._field_name, _block_field_values(b, field_values, value_rank))
            for b in self._blocks
        ]
        for block, arrays, offsets in zip(self._blocks, step_arrays, self._offsets):
            pdata = self._hf[block["h5_path"]]["PointData"]
            for name, data in arrays.items():
                offsets.setdefault(name, []).append(self._append(pdata, name, data))
        self._times.append(time)

    # --- Implémentation ----------------------------------------------------

    def _build_blocks(self, field, field_values, coor_elga_field):
        loc = field_values["localization"]
        mesh = field.getMesh()
        groups = _extract_groups(mesh)
        if loc == "ELGA":
            if coor_elga_field is None:
                raise ValueError(
                    "Le champ est ELGA mais 'coor_elga_field' n'est pas fourni.\n"
                    "Passez-le à add_field(coor_elga_field=...)."
                )
            gauss_data = _extract_gauss_coords(coor_elga_field, field_values)
            self._n_pg = gauss_data["n_pg"]
            blocks = _elga_blocks(gauss_data, field_values, groups)
        elif loc == "ELNO":
            blocks = _elno_blocks(
                _extract_mesh_data_elno(mesh, field_values), groups, mesh, field_values
            )
        else:
            mesh_data = _extract_mesh_data(mesh)
            kept = mesh_data["dims_present"] & set(self._topo_dims)
            if not kept:
                raise ValueError(
                    f"Aucune maille dans les dimensions {self._topo_dims} "
                    f"(dimensions présentes : {mesh_data['dims_present']})."
                )
            print(
                f"       → {mesh_data['n_nodes']} nœuds "
                f"({'+'.join(_DIM_NAMES[d] for d in sorted(kept))})"
            )
            blocks = _noeu_blocks(mesh_data, groups, self._topo_dims)
        print(f"       → {len(blocks)} bloc(s) (dont {_TOUT})")
        self._blocks = blocks
        self._offsets = [{} for _ in blocks]

    def _write_geometry(self):
        """Écrit une fois la géométrie de chaque bloc UnstructuredGrid."""
        used = set()
        for block in self._blocks:
            parent, name = block["asm"]
            # Nom HDF5 unique (homonymie GROUP_MA / GROUP_NO) ; le nom affiché
            # est celui du lien d'assemblage (cf. _write_steps_and_assembly)
            h5_name = name
            while h5_name in used:
                h5_name = f"{h5_name} ({parent})"
            used.add(h5_name)
            grp = self._root.create_group(h5_name)
            block["h5_path"] = grp.name
            grp.attrs["Version"] = _VTKHDF_VERSION
            grp.attrs["Type"] = np.bytes_("UnstructuredGrid")
            grp["NumberOfPoints"] = np.array([len(block["points"])], dtype=np.int64)
            grp["NumberOfCells"] = np.array([len(block["types"])], dtype=np.int64)
            grp["NumberOfConnectivityIds"] = np.array([len(block["connectivity"])], dtype=np.int64)
            grp.create_dataset("Points", data=block["points"], compression="gzip")
            grp.create_dataset("Types", data=block["types"], compression="gzip")
            grp.create_dataset("Connectivity", data=block["connectivity"], compression="gzip")
            grp.create_dataset("Offsets", data=block["offsets"], compression="gzip")
            for sub in ("PointData", "CellData", "FieldData"):
                grp.create_group(sub)

    @staticmethod
    def _append(group, name, data) -> int:
        """Ajoute data au tableau extensible group[name] ; renvoie l'offset."""
        if name not in group:
            group.create_dataset(
                name, data=data, maxshape=(None,) + data.shape[1:], chunks=True, compression="gzip"
            )
            return 0
        dset = group[name]
        offset = dset.shape[0]
        dset.resize(offset + data.shape[0], axis=0)
        dset[offset:] = data
        return offset

    def _write_steps_and_assembly(self):
        n_steps = len(self._times)
        values = np.array([float(k) if t is None else float(t) for k, t in enumerate(self._times)])
        zeros = np.zeros(n_steps, dtype=np.int64)
        for block, offsets in zip(self._blocks, self._offsets):
            steps = self._hf[block["h5_path"]].create_group("Steps")
            steps.attrs["NSteps"] = np.int64(n_steps)
            steps["Values"] = values
            steps["NumberOfParts"] = np.ones(n_steps, dtype=np.int64)
            # Géométrie statique : même partition et mêmes points à chaque pas
            for name in ("PartOffsets", "PointOffsets", "CellOffsets", "ConnectivityIdOffsets"):
                steps[name] = zeros
            pdo = steps.create_group("PointDataOffsets")
            for name, offs in offsets.items():
                pdo[name] = np.array(offs, dtype=np.int64)
            for sub in ("CellDataOffsets", "FieldDataOffsets"):
                steps.create_group(sub)

        h5py = _import_h5py()
        assembly = self._root.create_group("Assembly", track_order=True)
        for block in self._blocks:
            parent, name = block["asm"]
            node = assembly
            if parent is not None:
                node = assembly.get(parent) or assembly.create_group(parent, track_order=True)
            node[name] = h5py.SoftLink(block["h5_path"])  # nom affiché = groupe Aster


# ===========================================================================
# POINT D'ENTRÉE
# ===========================================================================


def printVtkhdfFile(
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
    Export the data to VTKHDF files (one .vtkhdf file per field).

    Same arguments as printXdmfFile:
    data aster_object: Result or DataField containing the fields to export.
    fname str: output path without extension. For a Result, each field is
        written to <fname>_<FIELD>[_<rank>].vtkhdf (rank suffix for a
        ParallelMesh).
    fields [str]: names of the fields to print; all fields of the Result if
        None or empty (COMPORTEMENT excluded).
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
    return _xdmf._print_result(
        VtkhdfWriter, data, fname, fields, coor_elga, value, para, crit, prec, topo_dims
    )


# ===========================================================================
# Tests unitaires
#   python -m unittest -v <paquet>.export_vtkhdf
# Mêmes jeux de données factices qu'export_xdmf. TestRelectureVTKHDF relit
# les fichiers avec vtkHDFReader et est ignoré si vtk n'est pas installé ;
# vtk n'est importé qu'à l'exécution de ces tests (cf. export_xdmf, « Note
# MPI / conflit HDF5 »).
# ===========================================================================


def _quiet():
    """Masque les messages [INFO] de l'export pendant les tests."""
    return contextlib.redirect_stdout(io.StringIO())


class _VtkhdfTestCase(unittest.TestCase):
    """Base : un répertoire temporaire par classe, export dans setUpClass."""

    @classmethod
    def setUpClass(cls):
        cls.tmpdir = tempfile.mkdtemp(prefix="vtkhdf_test_")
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

    @classmethod
    def write(cls, name, fields, field_name="F", times=None, **kwargs):
        """Écrit les champs `fields` (un par instant) dans <name>.vtkhdf."""
        times = times if times is not None else [None] * len(fields)
        with VtkhdfWriter(cls.stem(name), field_name, **kwargs.pop("writer_kw", {})) as w:
            for field, t in zip(fields, times):
                w.add_field(field, time=t, **kwargs)

    def h5(self, name):
        return self.h5py.File(self.stem(name) + ".vtkhdf", "r")


class TestStructureVTKHDF(_VtkhdfTestCase):
    """Champ NOEU sur maillage mixte SEG2 + TRIA3 + HEXA8, 3 instants."""

    TIMES = (0.0, 0.5, 1.0)
    N_POINTS = {
        "TOUT": 11,
        "POUTRE": 2,
        "COQUE": 3,
        "ZONE_VOLUME": 8,
        "BORD_GAUCHE": 2,
        "BORD_DROIT": 2,
    }

    @classmethod
    def export(cls):
        cls.write("depl", [_xdmf._FakeFieldNoeu()] * 3, "Deplacement", times=cls.TIMES)

    def test_racine(self):
        with self.h5("depl") as hf:
            root = hf["VTKHDF"]
            self.assertEqual(root.attrs["Type"], b"MultiBlockDataSet")
            self.assertEqual(list(root.attrs["Version"]), [2, 1])
            self.assertEqual(set(root) - {"Assembly"}, set(self.N_POINTS))

    def test_blocs_unstructured_grid(self):
        with self.h5("depl") as hf:
            for name, n in self.N_POINTS.items():
                with self.subTest(bloc=name):
                    b = hf[f"VTKHDF/{name}"]
                    self.assertEqual(b.attrs["Type"], b"UnstructuredGrid")
                    self.assertEqual(b["Points"].shape, (n, 3))
                    self.assertEqual(list(b["NumberOfPoints"]), [n])
                    n_cells = int(b["NumberOfCells"][0])
                    self.assertEqual(b["Types"].shape, (n_cells,))
                    self.assertEqual(b["Offsets"].shape, (n_cells + 1,))
                    self.assertEqual(b["Offsets"][-1], b["Connectivity"].shape[0])

    def test_types_de_cellules_natifs(self):
        with self.h5("depl") as hf:
            self.assertEqual(hf["VTKHDF/POUTRE/Types"][:].tolist(), [3])  # VTK_LINE
            self.assertEqual(hf["VTKHDF/POUTRE/Connectivity"][:].tolist(), [0, 1])
            self.assertEqual(sorted(hf["VTKHDF/TOUT/Types"][:].tolist()), [3, 5, 12])
            self.assertEqual(hf["VTKHDF/BORD_DROIT/Types"][:].tolist(), [1, 1])

    def test_geometrie_statique_et_valeurs_par_instant(self):
        n_steps = len(self.TIMES)
        with self.h5("depl") as hf:
            for name, n in self.N_POINTS.items():
                with self.subTest(bloc=name):
                    b = hf[f"VTKHDF/{name}"]
                    steps = b["Steps"]
                    self.assertEqual(int(steps.attrs["NSteps"]), n_steps)
                    np.testing.assert_array_equal(steps["Values"][:], self.TIMES)
                    for key in (
                        "PartOffsets",
                        "PointOffsets",
                        "CellOffsets",
                        "ConnectivityIdOffsets",
                    ):
                        np.testing.assert_array_equal(steps[key][:], 0)
                    self.assertEqual(b["Points"].shape[0], n)  # géométrie écrite une fois
                    self.assertEqual(b["PointData/Deplacement_DX"].shape, (n * n_steps,))
                    np.testing.assert_array_equal(
                        steps["PointDataOffsets/Deplacement_DX"][:], [0, n, 2 * n]
                    )
                    self.assertEqual(b["PointData/Deplacement_vector"].shape, (n * n_steps, 3))

    def test_valeurs_alignees_sur_les_noeuds(self):
        ref = _xdmf._fake_noeu_values()
        mesh_coords = _xdmf._FakeMixedMesh().getCoordinates().toNumpy()
        with self.h5("depl") as hf:
            for name, n in self.N_POINTS.items():
                b = hf[f"VTKHDF/{name}"]
                ids = _xdmf._global_node_ids(b["Points"][:], mesh_coords)
                for comp in ("DX", "DRX"):
                    vals = b[f"PointData/Deplacement_{comp}"][:n]
                    for local, node in enumerate(ids):
                        with self.subTest(bloc=name, composante=comp, noeud=node):
                            expected = ref.get((node, comp))
                            if expected is None:
                                self.assertTrue(np.isnan(vals[local]))
                            else:
                                self.assertEqual(vals[local], expected)

    def test_assemblage(self):
        with self.h5("depl") as hf:
            asm = hf["VTKHDF/Assembly"]
            self.assertEqual(list(asm), ["TOUT", "GROUP_MA", "GROUP_NO"])
            self.assertEqual(list(asm["GROUP_MA"]), ["ZONE_VOLUME", "COQUE", "POUTRE"])
            self.assertEqual(list(asm["GROUP_NO"]), ["BORD_GAUCHE", "BORD_DROIT"])
            link = asm.get("GROUP_NO/BORD_DROIT", getlink=True)
            self.assertEqual(link.path, "/VTKHDF/BORD_DROIT")


class TestLocalisationsVTKHDF(_VtkhdfTestCase):
    """ELNO, ELGA, extension 2D → 3D et cas d'erreur."""

    @classmethod
    def export(cls):
        cls.write("elno", [_xdmf._FakeFieldElno()] * 2, "Sigma_ELNO")
        cls.write("elno1d", [_xdmf._FakeFieldElnoMixed()], "Sigma")
        cls.write(
            "elga", [_xdmf._FakeFieldElga()], "Contraintes", coor_elga_field=_xdmf._FakeCoorElga()
        )
        plan = _xdmf._FakeFieldNoeuComps(["DX", "DY"], lambda n: ["DX", "DY"])
        cls.write("plan", [plan], "U")

    def test_elno_noeuds_dupliques_et_discontinuite(self):
        with self.h5("elno") as hf:
            tout = hf["VTKHDF/TOUT"]
            self.assertEqual(tout["Points"].shape, (16, 3))
            self.assertEqual(hf["VTKHDF/HEXA_GAUCHE/Points"].shape, (8, 3))
            self.assertEqual(hf["VTKHDF/FACE_GAUCHE/Points"].shape, (4, 3))
            coords, sig = tout["Points"][:], tout["PointData/Sigma_ELNO"][:16]
        pairs = [
            (i, j) for i in range(16) for j in range(i + 1, 16) if np.allclose(coords[i], coords[j])
        ]
        self.assertEqual(len(pairs), 4)
        for i, j in pairs:
            self.assertNotEqual(sig[i], sig[j])

    def test_elno_groupes_de_noeuds(self):
        # _FakeFieldElnoMixed : SEG2 (nœuds 0-1), TRIA3 (1-2-3), HEXA8 (3-10).
        # BORD_GAUCHE = nœuds 0, 1 → 3 points (le nœud 1 est dans 2 mailles) ;
        # BORD_DROIT = nœuds 9, 10 → 2 points (HEXA8 seul).
        field = _xdmf._FakeFieldElnoMixed()
        vals, (cells, _, points, _) = field.getValuesWithDescription(["SIXX"])
        value_of = {(c, p): v for v, c, p in zip(vals, cells, points)}
        mesh = _xdmf._FakeMixedMesh()
        conn, xyz = mesh.getConnectivity(), mesh.getCoordinates().toNumpy()
        expected = {
            "BORD_GAUCHE": sorted([value_of[(0, 0)], value_of[(0, 1)], value_of[(1, 0)]]),
            "BORD_DROIT": sorted([value_of[(2, 6)], value_of[(2, 7)]]),
        }
        with self.h5("elno1d") as hf:
            self.assertEqual(list(hf["VTKHDF/Assembly/GROUP_NO"]), ["BORD_GAUCHE", "BORD_DROIT"])
            for gname, ids in (("BORD_GAUCHE", [0, 1]), ("BORD_DROIT", [9, 10])):
                with self.subTest(groupe=gname):
                    b = hf[f"VTKHDF/{gname}"]
                    n = len(expected[gname])
                    self.assertEqual(b["Points"].shape, (n, 3))
                    self.assertEqual(b["Types"][:].tolist(), [1] * n)  # VTK_VERTEX
                    sig = b["PointData/Sigma"][:]
                    self.assertEqual(sorted(sig.tolist()), expected[gname])
                    # chaque point est sur un nœud du groupe, avec la valeur de
                    # la maille dont il provient
                    for x, v in zip(b["Points"][:], sig):
                        c, p = next(k for k, val in value_of.items() if val == v)
                        np.testing.assert_allclose(x, xyz[conn[c][p]])
                        self.assertIn(conn[c][p], ids)

    def test_elga_nuages_et_von_mises(self):
        with self.h5("elga") as hf:
            for name, n in (("TOUT", 16), ("HEXA_GAUCHE", 8), ("HEXA_DROIT", 8)):
                with self.subTest(bloc=name):
                    b = hf[f"VTKHDF/{name}"]
                    self.assertEqual(b["Points"].shape, (n, 3))
                    self.assertEqual(b["Types"][:].tolist(), [1] * n)  # VTK_VERTEX
                    self.assertEqual(b["PointData/Contraintes_VonMises"].shape, (n,))

    def test_dz_absent_vaut_zero(self):
        with self.h5("plan") as hf:
            vec = hf["VTKHDF/TOUT/PointData/U_vector"][:]
        np.testing.assert_array_equal(vec[:, 2], 0.0)
        self.assertTrue(np.all(np.isfinite(vec)))

    def test_elga_sans_coor_elga(self):
        with self.assertRaises(ValueError), _quiet():
            self.write("err_elga", [_xdmf._FakeFieldElga()])

    def test_localisation_incoherente(self):
        with self.assertRaises(ValueError), _quiet():
            self.write("err_loc", [_xdmf._FakeFieldNoeu(), _xdmf._FakeFieldElno()])

    def test_hors_context_manager(self):
        with self.assertRaises(RuntimeError):
            VtkhdfWriter(self.stem("err_ctx"), "F").add_field(_xdmf._FakeFieldNoeu())

    def test_fichier_existant_remplace(self):
        # Fichier déjà présent et encore ouvert (ParaView, export interrompu)
        path = self.stem("existant") + ".vtkhdf"
        with self.h5py.File(path, "w") as hf:
            hf["ancien"] = [1]
        still_open = self.h5py.File(path, "r")
        try:
            with _quiet():
                self.write("existant", [_xdmf._FakeFieldNoeu()])
        finally:
            still_open.close()
        with self.h5("existant") as hf:
            self.assertNotIn("ancien", hf)
            self.assertEqual(hf["VTKHDF"].attrs["Type"], b"MultiBlockDataSet")

    def test_filtre_topo_dims(self):
        with _quiet():
            self.write("vol", [_xdmf._FakeFieldNoeu()], writer_kw={"topo_dims": {3}})
        with self.h5("vol") as hf:
            self.assertEqual(set(hf["VTKHDF/Assembly/GROUP_MA"]), {"ZONE_VOLUME"})
            self.assertEqual(hf["VTKHDF/TOUT/Points"].shape, (8, 3))


class TestSousPointsVTKHDF(_VtkhdfTestCase):
    """Coque multicouche : SIEF_ELGA à sous-points (2 DKT × 4 PG × 3 couches)."""

    @classmethod
    def export(cls):
        cls.write(
            "coque",
            [_xdmf._FakeFieldElgaCoque()],
            "SIEF",
            coor_elga_field=_xdmf._FakeCoorElgaCoque(),
        )

    def test_export_elga(self):
        with self.h5("coque") as hf:
            for name, n in (("TOUT", 24), ("PLAQUE_G", 12), ("PLAQUE_D", 12)):
                with self.subTest(bloc=name):
                    b = hf[f"VTKHDF/{name}"]
                    xyz, sixx = b["Points"][:], b["PointData/SIEF_SIXX"][:]
                    self.assertEqual(xyz.shape, (n, 3))
                    for x, val in zip(xyz, sixx):
                        c, p, sp = int(val // 1000), int(val % 1000 // 100), int(val % 100 // 10)
                        np.testing.assert_allclose(x, _xdmf._shell_xyz(c, p, sp))

    def test_elno_a_sous_points_refuse(self):
        with self.assertRaisesRegex(ValueError, "EXTR_COQUE"), _quiet():
            self.write("elno_coque", [_xdmf._FakeFieldElnoCoque()])


@unittest.skipUnless(
    importlib.util.find_spec("vtk") is not None, "module vtk non installé (pip install vtk)"
)
class TestRelectureVTKHDF(_xdmf.TestRelectureVTK):
    """
    Mêmes contrôles que la relecture XDMF (ordre local des nœuds des 15 types
    de mailles, orientation, valeurs, groupes de nœuds, TOUT), via
    vtkHDFReader, plus la dimension temporelle.
    """

    # En VTKHDF, le SEG2 est un VTK_LINE natif (pas de Polyline Mixed)
    REF_CELLS = {**_xdmf._REF_CELLS, "SEG2": (_xdmf._REF_CELLS["SEG2"][0], _xdmf._VTK_LINE, 1)}

    @classmethod
    def setUpClass(cls):
        cls.tmpdir = tempfile.mkdtemp(prefix="vtkhdf_vtk_")
        cls.h5py = _import_h5py()
        with _quiet():
            cls.export()

    @classmethod
    def export(cls):
        cls.vtk = importlib.import_module("vtk")
        cls.mesh = _xdmf._FakeRefMesh()
        for name, field in (
            ("noeu", _xdmf._FakeRefFieldNoeu(cls.mesh)),
            ("elno", _xdmf._FakeRefFieldElno(cls.mesh)),
        ):
            with VtkhdfWriter(cls.stem(name), "V") as w:
                w.add_field(field, time=0.0)
        cls.blocks_noeu = cls._read_blocks(cls.stem("noeu") + ".vtkhdf")
        cls.blocks_elno = cls._read_blocks(cls.stem("elno") + ".vtkhdf")
        # Série temporelle : 3 instants, champ NOEU
        with VtkhdfWriter(cls.stem("serie"), "Deplacement") as w:
            for t in (0.0, 0.5, 1.0):
                w.add_field(_xdmf._FakeFieldNoeu(), time=t)

    @classmethod
    def _read_blocks(cls, path, time=None):
        """
        Lit un .vtkhdf et renvoie {chemin → grille} avec les mêmes clés que
        la relecture XDMF : "<groupe de mailles>", "GROUP_NO/<groupe>", "TOUT".
        """
        vtk = cls.vtk
        reader = vtk.vtkHDFReader()
        reader.SetFileName(path)
        if time is None:
            reader.Update()
        else:
            reader.UpdateInformation()
            reader.UpdateTimeStep(time)
        blocks = {}

        def walk(multiblock, prefix):
            for i in range(multiblock.GetNumberOfBlocks()):
                name = multiblock.GetMetaData(i).Get(vtk.vtkCompositeDataSet.NAME())
                block = multiblock.GetBlock(i)
                if isinstance(block, vtk.vtkMultiBlockDataSet):
                    walk(block, "" if name == _ASM_CELL_GROUPS else f"{prefix}{name}/")
                else:
                    blocks[f"{prefix}{name}"] = block

        walk(reader.GetOutputDataObject(0), "")
        return blocks

    def test_noms_dans_la_vue_hierarchy(self):
        # Arborescence affichée par ParaView (Extract Block, vue Hierarchy)
        vtk = self.vtk
        reader = vtk.vtkHDFReader()
        reader.SetFileName(self.stem("noeu") + ".vtkhdf")
        reader.Update()
        hierarchy = vtk.vtkDataAssembly()
        vtk.vtkDataAssemblyUtilities.GenerateHierarchy(reader.GetOutputDataObject(0), hierarchy)

        def labels(node):
            return [
                hierarchy.GetAttributeOrDefault(c, "label", "")
                for c in hierarchy.GetChildNodes(node, False)
            ]

        root = hierarchy.GetRootNode()
        self.assertEqual(labels(root), [_TOUT, _ASM_CELL_GROUPS, _ASM_NODE_GROUPS])
        groups = dict(zip(labels(root), hierarchy.GetChildNodes(root, False)))
        self.assertEqual(labels(groups[_ASM_CELL_GROUPS]), [f"M_{t}" for t in self.REF_CELLS])
        self.assertEqual(
            labels(groups[_ASM_NODE_GROUPS]), [f"N_{t}" for t in self.REF_CELLS] + ["M_HEXA27"]
        )

    def test_extract_block_par_nom(self):
        vtk = self.vtk
        reader = vtk.vtkHDFReader()
        reader.SetFileName(self.stem("noeu") + ".vtkhdf")
        extract = vtk.vtkExtractBlockUsingDataAssembly()
        extract.SetInputConnection(reader.GetOutputPort())
        extract.SetAssemblyName("Hierarchy")
        extract.AddSelector("/Root/GROUP_MA/M_HEXA27")
        extract.Update()
        it = extract.GetOutputDataObject(0).NewIterator()
        it.InitTraversal()
        grids = []
        while not it.IsDoneWithTraversal():
            grids.append(it.GetCurrentDataObject())
            it.GoToNextItem()
        self.assertEqual([g.GetCellType(0) for g in grids], [_xdmf._VTK_TRIQUADRATIC_HEXAHEDRON])

    def test_elno_groupes_de_noeuds(self):
        # N_<type> = tous les nœuds de la maille <type>, qui n'appartiennent
        # qu'à elle : un point par nœud, valeur ELNO de cette maille en ce nœud
        for cell_i, aster_type in enumerate(self.REF_CELLS):
            ref_pts = np.array(self.REF_CELLS[aster_type][0], dtype=np.float64) + [
                4.0 * cell_i,
                0,
                0,
            ]
            with self.subTest(groupe=f"N_{aster_type}"):
                grid = self.blocks_elno[f"GROUP_NO/N_{aster_type}"]
                self.assertEqual(grid.GetNumberOfPoints(), len(ref_pts))
                values = grid.GetPointData().GetArray(0)
                for i in range(grid.GetNumberOfPoints()):
                    val = int(values.GetValue(i))
                    self.assertEqual(val // 1000, cell_i)
                    np.testing.assert_allclose(grid.GetPoint(i), ref_pts[val % 1000])

    def test_homonyme(self):
        # Même nom affiché dans GROUP_MA et GROUP_NO ; blocs HDF5 distincts
        with self.h5py.File(self.stem("noeu") + ".vtkhdf", "r") as hf:
            link = hf["VTKHDF/Assembly/GROUP_NO"].get("M_HEXA27", getlink=True)
            self.assertEqual(link.path, "/VTKHDF/M_HEXA27 (GROUP_NO)")
        self.assertEqual(self.blocks_noeu["M_HEXA27"].GetNumberOfCells(), 1)
        self.assertEqual(self.blocks_noeu["GROUP_NO/M_HEXA27"].GetNumberOfCells(), 27)

    def test_instants(self):
        vtk = self.vtk
        path = self.stem("serie") + ".vtkhdf"
        reader = vtk.vtkHDFReader()
        reader.SetFileName(path)
        reader.UpdateInformation()
        steps = reader.GetOutputInformation(0).Get(
            vtk.vtkStreamingDemandDrivenPipeline.TIME_STEPS()
        )
        self.assertEqual(list(steps), [0.0, 0.5, 1.0])
        ref = _xdmf._fake_noeu_values()
        mesh_coords = _xdmf._FakeMixedMesh().getCoordinates().toNumpy()
        for t in steps:
            with self.subTest(instant=t):
                tout = self._read_blocks(path, time=t)["TOUT"]
                pts = np.array([tout.GetPoint(i) for i in range(tout.GetNumberOfPoints())])
                dx = tout.GetPointData().GetArray("Deplacement_DX")
                for i, node in enumerate(_xdmf._global_node_ids(pts, mesh_coords)):
                    self.assertEqual(dx.GetValue(i), ref[(node, "DX")])
                magnitude = tout.GetPointData().GetArray("Deplacement_vector")
                self.assertEqual(magnitude.GetNumberOfComponents(), 3)
