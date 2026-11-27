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
PROJ_POINT : projection des champs aux noeuds d'un résultat sur une liste de points.

En calcul distribué, PROJ_CHAMP ne sait localiser de façon fiable qu'un seul point à la fois,
grâce à DISTANCE_MAX : chaque point est donc projeté séparément, sur tous les processus, puis
les valeurs sont diffusées depuis le processus qui l'a localisé. Le même algorithme est utilisé
en séquentiel.
"""

import numpy as np

from ..Cata.Syntax import _F
from ..CodeCommands import AFFE_MODELE, PROJ_CHAMP
from ..Messages import UTMESS
from ..Objects import FieldOnNodesReal, Mesh, SimpleFieldOnNodesReal
from ..Utilities import MPI, force_list

# Mots-clés de sélection des numéros d'ordre
_SELECTION_KEYWORDS = ("TOUT_ORDRE", "NUME_ORDRE", "LIST_ORDRE", "INST", "LIST_INST")


def _select_indexes(result, keywords):
    """Renvoie les numéros d'ordre sélectionnés (tous par défaut)."""
    selection = {key: keywords[key] for key in _SELECTION_KEYWORDS if key in keywords}
    if not selection:
        selection["TOUT_ORDRE"] = "OUI"
    for key in ("CRITERE", "PRECISION"):
        if key in keywords:
            selection[key] = keywords[key]
    params = result.getAccessParameters()
    indexes = result.getIndexesFromKeywords(params, selection)
    if not indexes:
        UTMESS("F", "PROJPOINT_5", valk=result.getName())
    return list(indexes)


def _check_fields(result, names, indexes):
    """Vérifie que les champs existent et sont aux noeuds pour tous les numéros d'ordre."""
    for name in names:
        available = set(result.getIndexesForFieldName(name))
        ok = set(indexes).issubset(available)
        if ok:
            ok = isinstance(result.getField(name, indexes[0]), FieldOnNodesReal)
        if not ok:
            UTMESS("F", "PROJPOINT_4", valk=(name, result.getName()))


def _corner_point(model, dim):
    """Renvoie les coordonnées d'un noeud sommet d'une maille affectée du modèle.

    C'est le premier noeud de la première maille du LIGREL : les sommets précèdent les noeuds
    milieux dans la connectivité, il est donc toujours localisé par PROJ_CHAMP (qui découpe les
    mailles en simplexes), même si le maillage n'est que partiellement affecté. Il est ajouté au
    point cherché pour que la projection ne soit jamais vide sur un sous-domaine.
    """
    mesh = model.getMesh()
    liel = model.getFiniteElementDescriptor().getListOfGroupsOfElements()
    first_cell = next(cell for igr in range(len(liel)) for cell in liel[igr][:-1] if cell > 0)
    node = mesh.getConnectivity()[first_cell - 1][0]
    return mesh.getCoordinates().toNumpy()[node][:dim].tolist()


def _projection_support(result, model):
    """Renvoie le support de la projection et les noeuds auxiliaires à ajouter au point cherché.

    Avec un modèle (MODELE ou celui du résultat), la localisation par sous-domaine se fait par
    MODELE_1 avec un noeud sommet auxiliaire. Sans modèle, la projection se fait sur le maillage,
    ce qui n'est possible qu'en séquentiel.
    """
    model = model or result.getModel()
    mesh = result.getMesh()
    if model is not None:
        dim = mesh.getDimension()
        return {"MODELE_1": model}, [_corner_point(model, dim)]
    if mesh.isParallel():
        UTMESS("F", "PROJPOINT_6", valk=result.getName())
    return {"MAILLAGE_1": mesh}, []


def _project_one_point(result, support, extra, point, names, indexes, dist_max):
    """Projette les champs sur un seul point.

    Arguments:
        support (dict): MODELE_1 ou MAILLAGE_1 pour PROJ_CHAMP.
        extra (list): noeuds auxiliaires ajoutés au point cherché.

    Returns:
        bool: *True* si le point est localisé sur ce processus.
        dict: par champ, (grandeur, composantes, {indice: (valeurs, masque)}) au point.
    """
    dim = len(point)
    cloud = Mesh.buildPointCloud([point] + extra, info=0)
    model_0d = AFFE_MODELE(
        MAILLAGE=cloud,
        DISTRIBUTION=_F(METHODE="CENTRALISE"),
        AFFE=_F(
            TOUT="OUI", PHENOMENE="MECANIQUE", MODELISATION="DIS_T" if dim == 3 else "2D_DIS_T"
        ),
    )
    proj = PROJ_CHAMP(
        RESULTAT=result,
        METHODE="COLLOCATION",
        MODELE_2=model_0d,
        NOM_CHAM=names,
        NUME_ORDRE=indexes,
        TYPE_CHAM="NOEU",
        DISTANCE_MAX=dist_max,
        ALARME="NON",
        **support,
    )

    found = True
    data = {}
    for name in names:
        field = proj.getField(name, indexes[0])
        quantity = field.getPhysicalQuantity()
        sfield = field.toSimpleFieldOnNodes()
        cmps = list(sfield.getComponents())
        values = {}
        for idx in indexes:
            # Le point cherché est le noeud 0 du nuage
            vals, mask = proj.getField(name, idx).toSimpleFieldOnNodes().getValues()
            found = found and bool(mask[0].any())
            values[idx] = (vals[0].tolist(), mask[0].tolist())
        data[name] = (quantity, cmps, values)
    return found, data


def proj_point_ops(self, **args):
    """Exécute la commande PROJ_POINT."""
    result = args["RESULTAT"]
    names = force_list(args["NOM_CHAM"])
    dist_max = args["DISTANCE_MAX"]
    info = args["INFO"]

    # POINT n'est pas vérifié par le catalogue : tableau (nombre de points, dimension) attendu
    try:
        points = np.array(args["POINT"], dtype=float)
    except (TypeError, ValueError):
        points = None
    if points is None or points.ndim != 2 or points.size == 0:
        UTMESS("F", "PROJPOINT_7")
    dim = result.getMesh().getDimension()
    if points.shape[1] != dim:
        UTMESS("F", "PROJPOINT_3", vali=(points.shape[1], dim))
    points = points.tolist()

    indexes = _select_indexes(result, args)
    _check_fields(result, names, indexes)

    comm = MPI.ASTER_COMM_WORLD
    rank = comm.Get_rank()
    support, extra = _projection_support(result, args.get("MODELE"))

    # Projection point par point, valeurs diffusées depuis le processus qui a localisé le point
    pt_data = []
    for ipt, point in enumerate(points, 1):
        found, data = _project_one_point(result, support, extra, point, names, indexes, dist_max)
        roots = comm.allreduce([rank if found else -1], MPI.SUM)
        found_ranks = [r for r in roots if r != -1]
        if not found_ranks:
            coor = point + [0.0] * (3 - dim)
            UTMESS("F", "PROJPOINT_1", vali=ipt, valr=coor + [dist_max])
        if len(found_ranks) > 1:
            UTMESS("A", "PROJPOINT_2", vali=(ipt, len(found_ranks)))
        pt_data.append(comm.bcast(data, root=max(found_ranks)))

    # Résultat porté par le nuage de points, identique sur tous les processus
    cloud = Mesh.buildPointCloud(points, groups=True, info=info - 1)
    resu = type(result)()
    resu.allocate(len(indexes))
    resu.setMesh(cloud)
    for idx in indexes:
        for name in names:
            quantity, cmps = pt_data[0][name][:2]
            sfield = SimpleFieldOnNodesReal(cloud, quantity, cmps, True)
            values, mask = sfield.toNumpy()
            for ipt, data in enumerate(pt_data):
                vals, msk = data[name][2][idx]
                values[ipt, :] = vals
                mask[ipt, :] = msk
            resu.setField(sfield.toFieldOnNodes(), name, idx)
        resu.setTime(result.getTime(idx), idx)

    return resu
