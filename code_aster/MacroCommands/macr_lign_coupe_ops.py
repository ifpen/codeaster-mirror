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
from pathlib import Path
import copy
from typing import Dict, Tuple, Union

from math import atan2, cos, pi, sin, sqrt
import numpy as np
from scipy import interpolate
from scipy.stats import norm

from ..Cata.Syntax import _F
from ..CodeCommands import (
    COPIER,
    CREA_CHAMP,
    CREA_RESU,
    CREA_TABLE,
    DEFI_GROUP,
    MODI_REPERE,
    POST_RELEVE_T,
    PROJ_CHAMP,
)

from ..Messages import UTMESS
from ..Utilities import force_list, medcoupling as mc
from ..Helpers import LogicalUnitFile
from ..visu.visu_builders import VisuCutBuilder

from ..Objects import Mesh, DataStructureDict
from .crea_coupe_ops import TableCoupes

# TODO : pour améliorer la programation ici :
# sortir de LIGN_COUPE (Catalogue MACR_LIGN_COUPE) les mots clés suivants:
#               REPERE
#               OPERATION
#               NOM_CMP
#               TRAC_NOR
#               TRAC_DIR
#               INVARIANT
#               RESULTANTE
#               MOMENT
#               POINT
#               ELEM_PRINCIPAUX
#               DIRECTION
#               DISTANCE_MAX
#               DISTANCE_ALARME


class InputResult:
    """
    Store information concerning the input result
    """

    def __init__(self, RESULTAT, CHAM_GD, MODELE, NOM_CHAM, VIS_A_VIS, **args):
        self._proj_champ_args = {}

        model = MODELE
        mesh = None
        l_mode_meca_sans_modele = False

        if RESULTAT:
            if "NUME_ORDRE" in args:
                self._proj_champ_args["NUME_ORDRE"] = args["NUME_ORDRE"]
            elif "NUME_MODE" in args:
                self._proj_champ_args["NUME_MODE"] = args["NUME_MODE"]
            elif "LIST_ORDRE" in args:
                self._proj_champ_args["LIST_ORDRE"] = args["LIST_ORDRE"]
            elif "INST" in args:
                self._proj_champ_args["INST"] = args["INST"]
                self._proj_champ_args["CRITERE"] = args["CRITERE"]
                self._proj_champ_args["PRECISION"] = args["PRECISION"]
            elif "LIST_INST" in args:
                self._proj_champ_args["LIST_INST"] = args["LIST_INST"]
                self._proj_champ_args["CRITERE"] = args["CRITERE"]
                self._proj_champ_args["PRECISION"] = args["PRECISION"]
            else:
                self._proj_champ_args["TOUT_ORDRE"] = "OUI"

            if issubclass(type(RESULTAT), DataStructureDict):
                result = {}
                for result_name in RESULTAT.keys():
                    result[result_name] = RESULTAT[result_name]
                    if mesh is not None:
                        assert mesh == result[result_name].getMesh()
                    else:
                        mesh = result[result_name].getMesh()
                        self._proj_champ_args["MAILLAGE_1"] = mesh
            else:
                result = RESULTAT
                if result.getType() not in (
                    "EVOL_THER",
                    "EVOL_SECH",
                    "EVOL_ELAS",
                    "EVOL_NOLI",
                    "MODE_MECA",
                    "EVOL_VARC",
                    "COMB_FOURIER",
                    "MULT_ELAS",
                    "FOURIER_ELAS",
                    "DYNA_TRANS",
                ):
                    assert 0

                type_resu = result.getType()
                model_resu = result.getModel()

                if (not model_resu) or (model_resu.getName() in ("", "#AUCUN")):
                    if not MODELE:
                        if type_resu != "MODE_MECA":
                            UTMESS("F", "POST0_9", valk=result.getName())
                        # si le résultat en entrée est un mode_meca et qu'il ne contient pas de modèle (il est obtenu par sous-structuration, par exemple)
                        # on passe le message fatal et on récupérera directement le
                        # maillage (ou squelette)
                        else:
                            l_mode_meca_sans_modele = True
                            mesh = result.getMesh()
                            UTMESS("I", "POST0_23", valk=result.getName())
                    else:
                        mesh = MODELE.getMesh()
                else:
                    mesh = model_resu.getMesh()
                    if not MODELE:
                        model = model_resu

            if not mesh:
                raise Exception("Empty mesh")

        elif CHAM_GD:
            self._proj_champ_args["TOUT_ORDRE"] = "OUI"
            if not MODELE:
                UTMESS("F", "POST0_10")

            # récupération de la grandeur du champ
            nomgd = CHAM_GD.getPhysicalQuantity()

            # détermination du type de résultat à créer
            if nomgd[:6] == "TEMP_R":
                TYPE_RESU = "EVOL_THER"
                if not NOM_CHAM:
                    NOM_CHAM = "TEMP"
            elif nomgd[:6] == "DEPL_R":
                TYPE_RESU = "EVOL_ELAS"
                if not NOM_CHAM:
                    NOM_CHAM = "DEPL"
            elif nomgd[:6] == "NEUT_R":
                TYPE_RESU = "EVOL_VARC"
                if not NOM_CHAM:
                    NOM_CHAM = "NEUT"
            elif nomgd[:6] == "EPSI_R":
                TYPE_RESU = "EVOL_ELAS"
            elif nomgd[:6] == "VAR2_R":
                TYPE_RESU = "EVOL_NOLI"
            elif nomgd[:6] == "VARI_R":
                TYPE_RESU = "EVOL_NOLI"
            elif nomgd[:6] == "SIEF_R":
                if not NOM_CHAM:
                    TYPE_RESU = "EVOL_ELAS"
                    NOM_CHAM = "DEPL"
                elif NOM_CHAM[:4] == "SIGM":
                    TYPE_RESU = "EVOL_ELAS"
                elif NOM_CHAM[:4] == "SIEF":
                    TYPE_RESU = "EVOL_NOLI"
            else:
                assert 0, "grandeur imprevue : " + nomgd

            # création d'un concept résultat à partir du champ CHAM_GD
            result = CREA_RESU(
                OPERATION="AFFE",
                TYPE_RESU=TYPE_RESU,
                AFFE=_F(NOM_CHAM=NOM_CHAM, CHAM_GD=CHAM_GD, INST=0.0, MODELE=MODELE),
            )

        if l_mode_meca_sans_modele:
            self._proj_champ_args["MAILLAGE_1"] = mesh
        else:
            self._proj_champ_args["MODELE_1"] = model

        # Maillage sur lequel s'appuie le résultat à projeter
        if not mesh:
            mesh = model.getMesh()

        # issue27543 : l'utilisation d'un modèle n'est pas utile et elle
        # engendrait dans le cas thermique l'émission des alarmes MODELE1_3 et MODELE1_53
        # Dans le cas où il y aurait besoin de réintroduire les modèles, j'ai remplacé
        # la modélisation PLAN par COQUE (laissée en commentaire) ce qui permet également
        # de supprimer les alarmes.

        self._proj_champ_args["VIS_A_VIS"] = []
        if VIS_A_VIS is not None:
            for v in VIS_A_VIS:
                if v["GROUP_MA_1"]:
                    self._proj_champ_args["VIS_A_VIS"].append(
                        _F(GROUP_MA_1=v["GROUP_MA_1"], TOUT_2="OUI")
                    )
                elif v["MAILLE_1"]:
                    self._proj_champ_args["VIS_A_VIS"].append(
                        _F(MAILLE_1=v["MAILLE_1"], TOUT_2="OUI")
                    )

        if NOM_CHAM:
            for field_name in force_list(NOM_CHAM):
                if field_name[5:9] == "ELGA":
                    UTMESS("A", "POST0_18", valk=[field_name])

                if field_name.endswith("ELGA") or field_name.endswith("ELEM"):
                    assert 0

        self._result = result
        self._mesh = mesh
        self._field_name = NOM_CHAM

    @property
    def mesh(self):
        return self._mesh

    @property
    def field_name(self):
        return self._field_name

    def _proj_champ(self, args, mesh, result):
        if type(result) == dict:
            return {name: self._proj_champ(args, mesh, value) for name, value in result.items()}

        return PROJ_CHAMP(
            METHODE="COLLOCATION",
            RESULTAT=result,
            # issue27543 #MODELE_2=__mocou,
            MAILLAGE_2=mesh,
            TYPE_CHAM="NOEU",
            **args,
        )

    def extract(self, mesh, distance_max=None, distance_alarme=None):
        """
        Extract the result on given mesh
        """

        proj_champ_args = self._proj_champ_args.copy()
        if self._field_name:
            proj_champ_args["NOM_CHAM"] = self._field_name
        else:
            proj_champ_args["TOUT_CHAM"] = "OUI"
        if distance_max is not None:
            proj_champ_args["DISTANCE_MAX"] = distance_max
        if distance_alarme is not None:
            proj_champ_args["DISTANCE_ALARME"] = distance_alarme

        return self._proj_champ(proj_champ_args, mesh, self._result)


def get_coords_from_group(mesh, coords, group):
    """
    Extrait les coordonnées du noeud du groupe ne contenant qu'un seul noeud.
    """
    if not mesh.hasGroupOfNodes(group):
        UTMESS("F", "POST0_13", valk=[group, mesh.getName()])
    nodes = mesh.getNodes(group, localNumbering=True)
    if len(nodes) != 1:
        UTMESS("F", "POST0_27", valk=group, vali=len(nodes))
    node = coords.getNode(nodes[0])
    return node.x(), node.y(), node.z()


class CuttingSpline:
    """
    create a mesh that contains cutting splines
    """

    _epsi = 0.00000001

    def add_groups_to_mesh(self, mesh):
        """add groups to mesh"""
        names_by_group = {}
        for name in self._path_names:
            for group in self._path_groups[name]:
                if group in names_by_group:
                    names_by_group[group].append(name)
                else:
                    names_by_group[group] = [name]

        for group, names in names_by_group.items():
            mesh.setGroupOfNodes(group, mesh.getNodes(names))
            mesh.setGroupOfCells(group, mesh.getCells(names))

        nodes_in = []
        nodes_out = []
        for name in self._path_names:
            nodes = mesh.getNodes(name)
            nodes_in.append(nodes[0])
            nodes_out.append(nodes[-1])
        mesh.setGroupOfNodes("NODES_IN", nodes_in)
        mesh.setGroupOfNodes("NODES_OUT", nodes_out)

    @staticmethod
    def _compute_coords(point_in, point_out, nb_point):
        """Computing coordinates of points from paths for uniform discretisation

        Arguments:
            point_in [float] : list of coordinates from first points
            point_out [float] : list of coordinates from last points
            nb_point [int] : number of points in path

        Returns:
            list_coords [float] : list of coordinates from all points in each path
        """

        return np.linspace(point_in, point_out, nb_point).flatten().tolist()

    @staticmethod
    def _compute_coords_func(point_in, point_out, nb_point, function):
        """Computing coordinates of points from paths for general discretisation

        Arguments:
            point_in [float] : list of coordinates from first points
            point_out [float] : list of coordinates from last points
            nb_point [int] : number of points in path
            function : dico with parameters to create function of discretisation

        Returns:
            list_coords [float] : list of coordinates from all points in each path
        """

        epsilon = 0.000000000001
        x = np.arange(nb_point - 1) / (nb_point - 2)
        if "GAUSSIENNE" in function.keys():
            f = norm.pdf(x, loc=function["GAUSSIENNE"][0], scale=function["GAUSSIENNE"][1])
        else:
            i = 0
            f = np.zeros(nb_point - 1)
            for val in x:
                f[i] = function["UTILISATEUR"](val)
                i += 1
            f -= np.min(f)
        f = f.reshape((nb_point - 1, 1))

        y = np.zeros((nb_point - 1))

        for i in range(nb_point - 2):
            y[i + 1] = y[i] + (1 / 2) * ((f[i] + f[i + 1]) * (x[i + 1] - x[i])) + epsilon

        y /= y[-1]

        p_first = np.array(point_in).reshape((1, 3))
        p_last = np.array(point_out).reshape((1, 3))

        inter = interpolate.interp1d(y, x, fill_value="extrapolate", bounds_error=False)

        list_point = (p_first * (1 - inter(x.reshape(nb_point - 1, 1)))) + (
            p_last * inter(x.reshape(nb_point - 1, 1))
        )

        list_coord = sum(list_point.tolist(), [])

        list_coord += point_out

        return list_coord

    @staticmethod
    def _get_point_on_arc(coor_orig, coor_centre, anglj, dnor):
        """return point coordinates on arc"""

        a = coor_orig[0] - coor_centre[0]
        b = coor_orig[1] - coor_centre[1]
        anglr = anglj * pi / 180.0
        if dnor:
            c = coor_orig[2] - coor_centre[2]
            r = sqrt(a**2 + b**2 + c**2)
            if abs(r) < CuttingSpline._epsi:
                UTMESS("F", "POST0_6")
            d1 = dnor[0]
            d2 = dnor[1]
            d3 = dnor[2]
            d = sqrt(d1**2 + d2**2 + d3**2)
            if abs(r) < CuttingSpline._epsi:
                UTMESS("F", "POST0_7")
            x = coor_centre[0] + a * cos(anglr) + sin(anglr) * (c * d2 - b * d3) / d
            y = coor_centre[1] + b * cos(anglr) + sin(anglr) * (a * d3 - c * d1) / d
            z = coor_centre[2] + c * cos(anglr) + sin(anglr) * (b * d1 - a * d2) / d
        else:
            r = sqrt(a**2 + b**2)
            if abs(r) < CuttingSpline._epsi:
                UTMESS("F", "POST0_6")
            x = coor_centre[0] + a * cos(anglr) - b * sin(anglr)
            y = coor_centre[1] + b * cos(anglr) + a * sin(anglr)
            z = 0
        return x, y, z

    def __init__(
        self,
        input_mesh,
        LIGN_COUPE,
        COUPE,
        REPARTITION,
        LINEARISATION,
        MOYENNE,
        ECART_TYPE,
        FORMULE,
    ):
        dime = input_mesh.getDimension()
        input_coords = input_mesh.getCoordinates()
        coords_by_path = {}
        self._angles = []
        self._path_names = []
        self._path_groups = {}
        self._points_in = None
        self._points_out = None
        self._points_repere = None

        if COUPE:
            table_coupe = COUPE.EXTR_TABLE()

            points_in = []
            points_out = []
            points_repere = []
            nb_points = []

            # Reading table path informations
            for row in table_coupe.rows:
                name = row[TableCoupes.ALL_KEYWORDS[TableCoupes.NAMES_ID]]
                points_in.append(
                    [
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.FIRST_POINT_ID]]),
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.FIRST_POINT_ID + 1]]),
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.FIRST_POINT_ID + 2]]),
                    ]
                )
                points_out.append(
                    [
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.SECOND_POINT_ID]]),
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.SECOND_POINT_ID + 1]]),
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.SECOND_POINT_ID + 2]]),
                    ]
                )
                points_repere.append(
                    [
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.THIRD_POINT_ID]]),
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.THIRD_POINT_ID + 1]]),
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.THIRD_POINT_ID + 2]]),
                    ]
                )
                self._path_names.append(name)

                nb_points.append(int(row[TableCoupes.ALL_KEYWORDS[TableCoupes.NUMBER_OF_NODES_ID]]))
                self._path_groups[name] = row[
                    TableCoupes.ALL_KEYWORDS[TableCoupes.GROUPS_ID]
                ].split(" ")

            function_param = {}
            if REPARTITION == "UNIFORME":
                function_param[REPARTITION] = None
            elif REPARTITION == "GAUSSIENNE":
                function_param[REPARTITION] = [MOYENNE, ECART_TYPE]
            elif REPARTITION == "UTILISATEUR":
                function_param[REPARTITION] = FORMULE
            elif LINEARISATION == "OUI":
                function_param["UNIFORME"] = None

            for path_name, point_in, point_out, nb_point in zip(
                self._path_names, points_in, points_out, nb_points
            ):
                if "UNIFORME" in function_param.keys() or nb_point == 2:
                    coords_by_path[path_name] = self._compute_coords(point_in, point_out, nb_point)
                else:
                    coords_by_path[path_name] = self._compute_coords_func(
                        point_in, point_out, nb_point, function_param
                    )
            self._mesh = Mesh.buildMultiSpline1D(coords_by_path)
            self.add_groups_to_mesh(self._mesh)

            self._points_in = points_in
            self._points_out = points_out
            self._points_repere = points_repere

        else:
            cut_types = set([m["TYPE"] for m in LIGN_COUPE])
            if "ARC" in cut_types and len(cut_types) > 1:
                UTMESS("F", "POST0_16")

            i_coupe = 0
            for iocc, m in enumerate(LIGN_COUPE):
                cut_type = m["TYPE"]
                if m["INTITULE"]:
                    path_name = m["INTITULE"]
                    if len(path_name) > 24:
                        UTMESS("A", "POST0_28")
                        path_name = path_name[:24]
                elif cut_type in ("GROUP_NO", "GROUP_MA"):
                    path_name = m[cut_type]
                else:
                    i_coupe += 1
                    path_name = f"l.coupe{i_coupe}"
                if path_name in self._path_names:
                    UTMESS("F", "POST0_29")
                self._path_names.append(path_name)

                l_coords = []
                if cut_type == "SEGMENT":
                    coor_orig = m.get("COOR_ORIG") or get_coords_from_group(
                        input_mesh, input_coords, m.get("GROUP_NO_ORIG")
                    )

                    coor_extr = m.get("COOR_EXTR") or get_coords_from_group(
                        input_mesh, input_coords, m.get("GROUP_NO_EXTR")
                    )

                    if len(coor_orig) < dime or len(coor_extr) < dime:
                        UTMESS("F", "POST0_11")

                    if dime == 2:
                        coor_orig = [coor_orig[0], coor_orig[1], 0.0]
                        coor_extr = [coor_extr[0], coor_extr[1], 0.0]

                    nbp_lig_coupe = m["NB_POINTS"]
                    l_coords = self._compute_coords(coor_orig, coor_extr, nbp_lig_coupe)

                elif cut_type == "ARC":
                    coor_orig = m["COOR_ORIG"]
                    coor_centre = m["CENTRE"]
                    if len(coor_orig) < dime or len(coor_centre) < dime:
                        UTMESS("F", "POST0_11")

                    nbp_lig_coupe = m["NB_POINTS"]
                    angle = m["ANGLE"]

                    nbpt = nbp_lig_coupe
                    if abs(angle - 360.0) < self._epsi:
                        nbpt += 1

                    if dime == 3:
                        if m["DNOR"] is None:
                            UTMESS("F", "POST0_12")
                        dnor = m["DNOR"]
                    else:
                        dnor = []
                    angles = []
                    for j in range(nbp_lig_coupe):
                        anglj = j * angle / (nbpt - 1)
                        angles.append(anglj)
                        l_coords.extend(self._get_point_on_arc(coor_orig, coor_centre, anglj, dnor))

                    self._angles.append(angles)

                elif cut_type == "GROUP_NO":
                    group_name = m["GROUP_NO"]
                    if not input_mesh.hasGroupOfNodes(group_name):
                        UTMESS("F", "POST0_13", valk=[group_name, input_mesh.getName()])

                    for node in input_mesh.getNodes(group_name, localNumbering=True):
                        node = input_coords.getNode(node)
                        l_coords.extend([node.x(), node.y(), node.z()])

                elif cut_type == "GROUP_MA":
                    group_name = m["GROUP_MA"]
                    if not input_mesh.hasGroupOfCells(group_name):
                        UTMESS("F", "POST0_14", valk=[group_name, input_mesh.getName()])
                    for cell in input_mesh.getCells(group_name):
                        if input_mesh.getCellTypeName(cell)[:3] != "SEG":
                            UTMESS("F", "POST0_15", valk=[group_name, str(cell + 1)])

                    mesh = COPIER(CONCEPT=m["MAILLAGE"])

                    argsup = {}
                    if m.get("GROUP_NO_ORIG"):
                        argsup["GROUP_NO_ORIG"] = m.get("GROUP_NO_ORIG")
                    if m.get("GROUP_NO_EXTR"):
                        argsup["GROUP_NO_EXTR"] = m.get("GROUP_NO_EXTR")
                    if m.get("VECT_ORIE"):
                        argsup["VECT_ORIE"] = m.get("VECT_ORIE")
                    DEFI_GROUP(
                        reuse=mesh,
                        MAILLAGE=mesh,
                        DETR_GROUP_NO=_F(NOM=group_name),
                        CREA_GROUP_NO=_F(
                            OPTION="NOEUD_ORDO",
                            NOM=group_name,
                            GROUP_MA=group_name,
                            ORIGINE="SANS",
                            **argsup,
                        ),
                    )
                    for node in mesh.getNodes(group_name, localNumbering=True):
                        node = input_coords.getNode(node)
                        l_coords.extend([node.x(), node.y(), node.z()])

                coords_by_path[path_name] = l_coords

            self._mesh = Mesh.buildMultiSpline1D(coords_by_path)

    @property
    def mesh(self):
        return self._mesh

    @property
    def angles(self):
        return self._angles

    @property
    def path_names(self):
        return self._path_names

    @property
    def points_in(self):
        return self._points_in

    @property
    def points_out(self):
        return self._points_out

    @property
    def points_repere(self):
        return self._points_repere

    def add_groupes_matiere(self, result, field_name, components):
        """
        modification des groupes de noeud
        on supprime si besoin les noeuds qui sont hors matière
        """
        for group in self._path_names:
            mesh_nodes = self.mesh.getNodes(group)
            index = result.getIndexesForFieldName(field_name)[0]
            field = result.getField(field_name, index)
            _, (field_nodes, _) = field.getValuesWithDescription(
                components=components, groups=[group]
            )
            field_nodes = list(dict.fromkeys(field_nodes))

            if mesh_nodes != field_nodes:
                coord = self.mesh.getCoordinates()
                indent = os.linesep + " " * 12
                l_surlig = []
                reste = len(mesh_nodes) - len(field_nodes)
                for node in mesh_nodes:
                    text_coordo = "(%f, %f, %f)" % (
                        coord.getNode(node).x(),
                        coord.getNode(node).y(),
                        coord.getNode(node).z(),
                    )
                    l_surlig.append(text_coordo)
                UTMESS("A", "POST0_24", vali=[reste], valk=[group, indent.join(l_surlig)])

                DEFI_GROUP(reuse=self._mesh, MAILLAGE=self._mesh, DETR_GROUP_NO=_F(NOM=group))

                self._mesh.setGroupOfNodes(group, field_nodes)


def get_distances(LIGN_COUPE):
    """
    On récupère les minimum des DISTANCE_MAX et DISTANCE_ALARME, ces valeurs
    serviront pour le PROJ_CHAMP pour toutes les coupes
    """

    if not LIGN_COUPE:
        return None, None

    all_distance_max = [m.get("DISTANCE_MAX") for m in LIGN_COUPE if m.get("DISTANCE_MAX")]
    all_distance_alarme = [m.get("DISTANCE_ALARME") for m in LIGN_COUPE if m.get("DISTANCE_ALARME")]

    distance_max = min(all_distance_max, default=0.0)
    distance_alarme = min(all_distance_alarme, default=0.0)

    # On émet une alarme dès qu'au moins une des valeurs des DISTANCE_MAX
    # ou DISTANCE_ALARME est différente de la valeur retenue

    if not all(dist == distance_max for dist in all_distance_max):
        UTMESS("A", "POST0_53", valr=[distance_max])

    if not all(dist == distance_alarme for dist in all_distance_alarme):
        UTMESS("A", "POST0_54", valr=[distance_alarme])

    return distance_max, distance_alarme


class AxisSystem:
    """
    Store axis system information
    """

    INITIAL: str = "INITIAL"
    LOCAL: str = "LOCAL"
    CYLINDRIC: str = "CYLINDRIQUE"
    POLAR: str = "POLAIRE"
    USER: str = "UTILISATEUR"

    _epsi = 0.00000001

    _authorized_fields = ("DEPL", "SIEF_ELNO", "SIGM_NOEU", "SIGM_ELNO", "FLUX_ELNO", "FLUX_NOEU")

    @staticmethod
    def get_axis_config_for_dimension(
        dimension: int,
    ) -> Union[
        Tuple[Dict[str, Tuple[float, float]], Tuple[str, str]],
        Tuple[Dict[str, Tuple[float, float, float]], Tuple[str, str, str]],
    ]:
        if dimension == 2:
            return {"X": (1.0, 0.0), "Y": (0.0, 1.0)}, ("DX", "DY")
        return {"X": (1.0, 0.0, 0.0), "Y": (0.0, 1.0, 0.0), "Z": (0.0, 0.0, 1.0)}, (
            "DX",
            "DY",
            "DZ",
        )

    def __init__(self, input_mesh, field_name, LIGN_COUPE, REPERE, cutting_spline):
        input_coords = input_mesh.getCoordinates()
        self._dime = input_mesh.getDimension()
        self._field_name = field_name

        if LIGN_COUPE:
            repere = [m["REPERE"] for m in LIGN_COUPE]
            if len(set(repere)) != 1:
                UTMESS("F", "POST0_4", valk="REPERE")
            self._repere_cut = repere[0]
        else:
            self._repere_cut = REPERE if REPERE == "LOCAL" else "INITIAL"

        if self._repere_cut != self.INITIAL:
            if self._field_name is not None:
                for field_name in force_list(self._field_name):
                    if field_name not in self._authorized_fields:
                        UTMESS("A", "POST0_17", valk=[field_name, self._repere_cut])
                        self._repere_cut = AxisSystem.INITIAL

        if self.has_to_transfer():
            self._affe = []
            if REPERE:
                for group, coor_orig, coor_extr, point_repere in zip(
                    cutting_spline.path_names,
                    cutting_spline.points_in,
                    cutting_spline.points_out,
                    cutting_spline.points_repere,
                ):
                    vect_x = np.array(coor_extr) - np.array(coor_orig)
                    vect_y = np.array(point_repere) - np.array(coor_orig)
                    self._affe.append(_F(GROUP_NO=group, **self._get_local(vect_x, vect_y)))
            else:
                for m, group in zip(LIGN_COUPE, cutting_spline.path_names):
                    type_cut = m["TYPE"]

                    if type_cut == "ARC" and self._repere_cut != AxisSystem.CYLINDRIC:
                        UTMESS("F", "POST0_5", valk=[type_cut, self._repere_cut])

                    if type_cut[:5] == "GROUP" and self._repere_cut == AxisSystem.LOCAL:
                        # disabled in #35098 because of a lack of test coverage
                        UTMESS("F", "POST0_57")

                    if self._repere_cut == AxisSystem.LOCAL:
                        if self._dime == 3 and not m["VECT_Y"]:
                            UTMESS("F", "POST0_50")
                        elif self._dime == 2 and m["VECT_Y"]:
                            UTMESS("A", "POST0_58")

                        coor_extr = m.get("COOR_EXTR") or get_coords_from_group(
                            input_mesh, input_coords, m.get("GROUP_NO_EXTR")
                        )
                        coor_orig = m.get("COOR_ORIG") or get_coords_from_group(
                            input_mesh, input_coords, m.get("GROUP_NO_ORIG")
                        )
                        vect_x = np.array(coor_extr) - np.array(coor_orig)
                        self._affe.append(
                            _F(GROUP_NO=group, **self._get_local(vect_x, m["VECT_Y"]))
                        )

                    elif self._repere_cut == AxisSystem.USER:
                        alpha = m["ANGL_NAUT"][0]
                        beta = m["ANGL_NAUT"][1]
                        gamma = m["ANGL_NAUT"][2]
                        ANGL_NAUT = []
                        ANGL_NAUT.append(alpha)
                        if self._dime == 3:
                            ANGL_NAUT.append(beta)
                            ANGL_NAUT.append(gamma)
                        self._affe.append(_F(ANGL_NAUT=ANGL_NAUT, GROUP_NO=group))

                    elif self._repere_cut == AxisSystem.CYLINDRIC:
                        if type_cut[:5] == "GROUP" or type_cut == "SEGMENT":
                            if self._dime == 3:
                                self._affe.append(
                                    _F(ORIGINE=m["ORIGINE"], AXE_Z=m["AXE_Z"], GROUP_NO=group)
                                )
                            elif self._dime == 2:
                                self._affe.append(_F(ORIGINE=m["ORIGINE"], GROUP_NO=group))
                            repere = AxisSystem.CYLINDRIC
                        elif type_cut == "ARC":
                            ORIGINE = [m["CENTRE"][0], m["CENTRE"][1]]
                            if self._dime == 3:
                                ORIGINE.append(m["CENTRE"][2])
                                self._affe.append(
                                    _F(
                                        ORIGINE=ORIGINE,
                                        AXE_Z=[m["DNOR"][0], m["DNOR"][1], m["DNOR"][2]],
                                        GROUP_NO=group,
                                    )
                                )
                            elif self._dime == 2:
                                self._affe.append(_F(ORIGINE=ORIGINE, GROUP_NO=group))

                    elif self._repere_cut == AxisSystem.POLAR:
                        self._affe.append(_F(ORIGINE=(0.0, 0.0), GROUP_NO=group))

    def _get_local(self, vect_x, vect_y):
        """return local keywords according to vect_x and vect_y"""
        norm = np.linalg.norm(vect_x)
        if abs(norm) < self._epsi:
            UTMESS("F", "POST0_1")
        vect_x /= norm
        if self._dime == 3:
            vect_y = np.array(vect_y)
            norm = np.linalg.norm(vect_y)
            if abs(norm) < self._epsi:
                UTMESS("F", "POST0_2")
            vect_y /= norm
            if np.linalg.norm(np.cross(vect_x, vect_y)) < self._epsi:
                UTMESS("F", "POST0_3")

            return {"VECT_X": vect_x.tolist(), "VECT_Y": vect_y.tolist()}

        else:
            # MODI_REPERE can't handle VECT_Y for 2d results -> convert to ANGL_NAUT
            alpha = atan2(vect_x[1], vect_x[0]) * 180 / pi
            return {"ANGL_NAUT": [alpha]}

    def has_to_transfer(self) -> bool:
        """return True if axis system should transfer fields"""
        return self._repere_cut != self.INITIAL

    def transfer(self, result, field_name=None):
        """tranfert result according to axis system"""

        if not self.has_to_transfer():
            return result

        if type(result) == dict:
            for name in result.keys():
                result[name] = self.transfer(result[name])
            return result

        if field_name is None:
            field_name = self._field_name
        else:
            assert field_name == "DEPL"

        modi_cham = []
        if field_name is None:
            field_names = []
            for name in result.getFieldsNames():
                if name not in self._authorized_fields:
                    UTMESS("A", "POST0_8", valk=name)
                else:
                    field_names.append(name)
        else:
            field_names = force_list(field_name)

        for name in result.getFieldsNames():
            if name in ("DEPL", "FLUX_ELNO", "FLUX_NOEU"):
                field_typ = f"VECT_{self._dime}D"
            elif name in ("SIGM_NOEU", "SIEF_ELNO", "SIGM_ELNO"):
                field_typ = f"TENS_{self._dime}D"
            else:
                assert False

            modi_cham.append(_F(TYPE_CHAM=field_typ, NOM_CHAM=name))

        if self._repere_cut in (self.CYLINDRIC, self.POLAR):
            repere = self.CYLINDRIC
        elif self._repere_cut in (self.LOCAL, self.USER):
            repere = self.USER

        result = MODI_REPERE(RESULTAT=result, REPERE=repere, AFFE=self._affe, MODI_CHAM=modi_cham)

        if self._repere_cut == AxisSystem.POLAR and field_typ == "TENS_2D":
            # on inverse les composantes z et theta
            for index in result.getIndexesForFieldName(field_name):
                field = result.getField(field_name, index)
                values, (nodes, components) = field.getValuesWithDescription()
                values = np.array(values)
                components = np.array(components)
                idx_siyy = np.argwhere(components == "SIYY")[:, 0]
                idx_sizz = np.argwhere(components == "SIZZ")[:, 0]
                idx_sixy = np.argwhere(components == "SIXY")[:, 0]

                values_siyy = values[idx_siyy]
                values[idx_siyy] = values[idx_sizz]
                values[idx_sizz] = values_siyy
                values[idx_sixy] *= -1
                field.setValues(values)
                result.setField(field, field_name, index)

        return result


class Operation:
    """
    Add of operations to the result (post_releve_t)
    """

    _epsi = 0.0000001

    def __init__(self, LIGN_COUPE, LINEARISATION, cutting_spline):
        self._path_names = cutting_spline.path_names
        self._points_in = cutting_spline.points_in
        self._points_out = cutting_spline.points_out
        self._angles = cutting_spline.angles
        self._mesh = None
        self._action = {}
        if LIGN_COUPE:
            for mc in (
                "OPERATION",
                "NOM_CMP",
                "TRAC_NOR",
                "TRAC_DIR",
                "INVARIANT",
                "RESULTANTE",
                "MOMENT",
                "POINT",
                "ELEM_PRINCIPAUX",
                "DIRECTION",
            ):
                values = [m[mc] for m in LIGN_COUPE]
                values = [tuple(x) if type(x) == list else x for x in values]
                if len(set(values)) != 1:
                    UTMESS("F", "POST0_4", valk=mc)
                if values[0] is not None:
                    self._action[mc] = values[0]

            if (
                "NOM_CMP" not in self._action
                and "INVARIANT" not in self._action
                and "ELEM_PRINCIPAUX" not in self._action
                and "RESULTANTE" not in self._action
            ):
                self._action["TOUT_CMP"] = "OUI"

        else:
            if LINEARISATION == "OUI":
                self._action["OPERATION"] = ("MOYENNE",)
                self._action["TOUT_CMP"] = ("OUI",)
                self._action["TOUT_ORDRE"] = "OUI"
            else:
                self._action["OPERATION"] = "EXTRACTION"
                self._action["TOUT_CMP"] = ("OUI",)

    def get_table(self, result):
        """extract in a table using POST_RELEVE_T"""

        action = []

        for field_name in result.getFieldsNames():
            for group in self._path_names:
                action.append(
                    _F(
                        RESULTAT=result,
                        INTITULE=group,
                        GROUP_NO=group,
                        NOM_CHAM=field_name,
                        **self._action,
                    )
                )

        table = POST_RELEVE_T(ACTION=action).EXTR_TABLE()

        # Ajout de la colonne theta
        if len(self._angles) > 0 and "ABSC_CURV" in table.para:
            absc_curv = table["ABSC_CURV"].values()["ABSC_CURV"]
            nbi = len(absc_curv) // result.getMesh().getNumberOfNodes()
            tmp = []
            for angles in self._angles:
                tmp.extend(nbi * angles)
            table["ANGLE"] = tmp

        # remove useless parameters : NOEUD (propre au maillage de la ligne) and RESU
        if "RESU" in table.para:
            del table["RESU"]
        if "NOEUD" in table.para:
            del table["NOEUD"]

        dprod = table.dict_CREA_TABLE()
        # remove TITRE, the newly created table uses the user-given concept name in its title
        dprod.pop("TITRE")

        return CREA_TABLE(**dprod)

    def extract(self, result, cutting_spline):
        """extract in Result format"""

        if self._action["OPERATION"] == "EXTRACTION":
            return result

        if type(result) == dict:
            for name in result.keys():
                result[name] = self.extract(result[name], cutting_spline)
            return result

        mesh = self._get_mesh()
        cutting_spline.add_groups_to_mesh(mesh)
        table = self.get_table(result)

        mc_mesh = mesh.createMedCouplingMesh()
        numeOrdr = result.getAccessParameters()["NUME_ORDRE"]
        fields_names = result.getFieldsNames()

        test_releve = {}
        field_cmp = {}
        dico = {}
        moment_0 = {}
        moye_int = {}
        moye_ext = {}

        for field_name in fields_names:
            field = result.getField(field_name, 1)
            field_cmp[field_name] = field.getComponents()
            dico[field_name] = [0] * len(numeOrdr)

            for path in self._path_names:
                moment_0[path] = copy.deepcopy(dico)
                moye_int[path] = copy.deepcopy(dico)
                moye_ext[path] = copy.deepcopy(dico)

        table = table.EXTR_TABLE()

        for row in table.rows:
            path = row["INTITULE"]
            field = row["NOM_CHAM"]
            nume = row["NUME_ORDRE"]
            if row["QUANTITE"] == "MOMENT_0":
                moment_0[path][field][nume - 1] = [row[c] for c in field_cmp[field]]
            elif row["QUANTITE"] == "MOYE_INT":
                moye_int[path][field][nume - 1] = [row[c] for c in field_cmp[field]]
            elif row["QUANTITE"] == "MOYE_EXT":
                moye_ext[path][field][nume - 1] = [row[c] for c in field_cmp[field]]
            else:
                pass

        medresult = mc.MEDFileData()
        meshes = mc.MEDFileMeshes()

        med_fields = mc.MEDFileFields()
        nb_path = len(moment_0.keys())
        iField = 0

        mesh_field = mc_mesh.getMeshAtLevel(0)

        # Create field with linearise fields
        for field_name in fields_names:
            nb_cmp = len(field_cmp[field_name])
            field_file = mc.MEDFileFieldMultiTS()
            for no in numeOrdr:
                sigm_noeu = result.getField(field_name, no)
                sigm_in = np.zeros((nb_cmp, nb_path))
                sigm_out = np.zeros((nb_cmp, nb_path))

                for iCmp in range(nb_cmp):
                    sigm_in[iCmp], _ = sigm_noeu.getValuesWithDescription(
                        field_cmp[field_name][iCmp], groups=["NODES_IN"]
                    )
                    sigm_out[iCmp], _ = sigm_noeu.getValuesWithDescription(
                        field_cmp[field_name][iCmp], groups=["NODES_OUT"]
                    )

                iPath = 0
                sigm = []
                for path in moment_0.keys():
                    sigm1 = sigm_in[:, iPath]
                    sigm2 = moye_int[path][field_name][no - 1]
                    sigm3 = moment_0[path][field_name][no - 1]
                    sigm4 = moye_ext[path][field_name][no - 1]
                    sigm5 = sigm_out[:, iPath]
                    sigm += sigm1.tolist() + sigm2 + sigm3 + sigm4 + sigm5.tolist()
                    iPath += 1

                field = mc.MEDCouplingFieldDouble(mc.ON_NODES, mc.ONE_TIME)
                field.setName("Line-" + field_name)
                field.setMesh(mesh_field)
                internal_desc = "-".join((sigm_noeu.getPhysicalQuantity(), field_name))
                field.setDescription(internal_desc)
                ctime = result.getTime(no)
                field.setTime(ctime, no, no)
                fieldArray = mc.DataArrayDouble(sigm, mesh_field.getNumberOfNodes(), nb_cmp)
                fieldArray.setName(field_name + "_" + str(no))
                for iCmp in range(nb_cmp):
                    fieldArray.setInfoOnComponent(iCmp, field_cmp[field_name][iCmp])
                field.setArray(fieldArray)

                field.checkConsistencyLight()

                field_file.appendFieldNoProfileSBT(field)

            med_fields.setFieldAtPos(iField, field_file)
            iField += 1

        meshes.pushMesh(mc_mesh)
        medresult.setMeshes(meshes)
        medresult.setFields(med_fields)

        resu_coupe = result.__class__.fromMedCouplingResult(medresult, mesh)

        return resu_coupe

    def _get_mesh(self):
        """An artificial mesh to store the result"""
        if self._mesh:
            return self._mesh

        coords_by_path = {}
        for path_name, point_in, point_out in zip(
            self._path_names, self._points_in, self._points_out
        ):
            p_first = np.array(point_in)
            p_last = np.array(point_out)

            direction = p_last - p_first
            norm = np.linalg.norm(direction)
            delta = direction * self._epsi / norm

            mid_point = (p_first + p_last) / 2

            point_line_in = p_first + delta
            point_line_out = p_last - delta

            coords_by_path[path_name] = (
                point_in
                + point_line_in.tolist()
                + mid_point.tolist()
                + point_line_out.tolist()
                + point_out
            )

        self._mesh = Mesh.buildMultiSpline1D(coords_by_path)
        return self._mesh


def macr_lign_coupe_ops(
    self,
    LIGN_COUPE=None,
    COUPE=None,
    REPERE=None,
    LINEARISATION=None,
    REPERE_INIT=None,
    RESULTAT=None,
    CHAM_GD=None,
    NOM_CHAM=None,
    MODELE=None,
    VIS_A_VIS=None,
    UNITE_RESU=None,
    REPARTITION=None,
    FORMULE=None,
    MOYENNE=None,
    ECART_TYPE=None,
    **args,
):
    """
    Ecriture de la macro MACR_LIGN_COUPE

    Aguments:
        RESULTAT (sd_resutls) : resutls from global model
        COUPE (sd_table) : table with path description
        NOM_CHAM [string] : list of field to project
        REPERE (string) : define if coordinal system is local or global
        LINEARISATION (string) : define if stress are linearise
        REPARTITION (string) : define space discretisation
        FORMULE (sd_formula) : define user space discretisation
        MOYENNE [float] : define mean of normal distribution
        ECART_TYPE [float] : define std deviation of normal distribution

    """

    # ====================
    # Prepare input result
    # ====================

    input_result = InputResult(RESULTAT, CHAM_GD, MODELE, NOM_CHAM, VIS_A_VIS, **args)
    input_mesh = input_result.mesh

    # ===================
    # Create cutting mesh
    # ===================

    cutting_spline = CuttingSpline(
        input_mesh, LIGN_COUPE, COUPE, REPARTITION, LINEARISATION, MOYENNE, ECART_TYPE, FORMULE
    )
    mesh = cutting_spline.mesh

    # ================================
    # Project result into cutting mesh
    # ================================

    distance_max, distance_alarme = get_distances(LIGN_COUPE)
    result = input_result.extract(mesh, distance_max, distance_alarme)

    if LIGN_COUPE:
        nom_cmp = LIGN_COUPE[0].get("NOM_CMP", [])
        cutting_spline.add_groupes_matiere(result, input_result.field_name, nom_cmp)

    # ==================================
    # Change coordinate system if needed
    # ==================================

    axis_system = AxisSystem(
        input_mesh, input_result.field_name, LIGN_COUPE, REPERE, cutting_spline
    )

    result = axis_system.transfer(result)

    # ====================================
    # Extract operation in table or result
    # ====================================

    operation = Operation(LIGN_COUPE, LINEARISATION, cutting_spline)
    if COUPE is not None:
        nomres = operation.extract(result, cutting_spline)
    else:
        nomres = operation.get_table(result)

    # ============================
    # Print for visu with paraview
    # ============================

    if UNITE_RESU is not None:
        dime = input_mesh.getDimension()
        unit_depl_configs, compo_depl_unit = AxisSystem.get_axis_config_for_dimension(
            dimension=dime
        )

        resu_unit_depl = {}
        for direction, vect_unit in unit_depl_configs.items():
            FIELD_DEPL_1 = CREA_CHAMP(
                MAILLAGE=mesh,
                MODELE=result.getModel(),
                OPERATION="AFFE",
                TYPE_CHAM="NOEU_DEPL_R",
                AFFE=(_F(TOUT="OUI", NOM_CMP=compo_depl_unit, VALE=vect_unit),),
            )
            resu_unit_depl[direction] = CREA_RESU(
                OPERATION="AFFE",
                TYPE_RESU="EVOL_ELAS",
                AFFE=_F(NOM_CHAM="DEPL", INST=0.0, CHAM_GD=FIELD_DEPL_1),
            )
        visu_cut = VisuCutBuilder.from_aster_mesh(mesh=mesh, prefix_output_field_name="CUT")

        # ATTENTION si CHANGEMENT DE REPERE les noms de CHAMP PEUVENT CHANGER

        fields_names = result.getFieldsNames()
        assert len(fields_names) == 1
        field_name = fields_names[0]

        node_ids = mesh.getNodes()

        visu_cut.add_field_on_nodes_from_aster_result_all_timesteps(
            aster_result=result, field_name=field_name, nodes=node_ids
        )

        same_axes_for_all_cut = True
        add_axe_mask = True
        if not axis_system.has_to_transfer():
            for axis_name, vect in unit_depl_configs.items():
                visu_cut.add_field_on_nodes(
                    field_name=f"AXE_{axis_name}",
                    nodes=node_ids,
                    values=np.array([vect] * len(node_ids)),
                    components=compo_depl_unit,
                )
        else:
            # transfer matrix from local to global system
            transfer_matrix: np.ndarray = np.full((len(node_ids), dime, dime), fill_value=np.nan)
            for axis_name, resu_in_unit_direction in resu_unit_depl.items():
                axis_index = compo_depl_unit.index(f"D{axis_name}")
                axis_glob_in_local_system_tmp = axis_system.transfer(resu_in_unit_direction, "DEPL")

                field = axis_glob_in_local_system_tmp.getField("DEPL", 1).toSimpleFieldOnNodes()
                transfer_matrix[:, axis_index] = field.getValues()[0][node_ids]

            # evaluate local axis in global coordinate system
            for axis_name, vect_unit in unit_depl_configs.items():
                if (
                    dime == 2
                    and resu_in_unit_direction == AxisSystem.CYLINDRIC
                    and axis_name == "Y"
                ):
                    # it's not possible to acces to Y axis field in 2d results for cylindric
                    # axis system because theta axis is mapped to Z
                    continue
                unit_axis = np.array(vect_unit)
                local_axis_in_global_system = transfer_matrix @ unit_axis
                visu_cut.add_field_on_nodes(
                    field_name=f"AXE_{axis_name}",
                    nodes=node_ids,
                    values=local_axis_in_global_system,
                    components=compo_depl_unit,
                )

                same_axes_for_all_cut = (
                    same_axes_for_all_cut
                    and np.unique(local_axis_in_global_system, axis=0).shape[0] == 1
                )

        # Add mask to only display one node in paraview when every axes are the same
        if add_axe_mask:
            if same_axes_for_all_cut:
                # mask every node except last one
                axis_base_mask = np.full(shape=(len(node_ids), 1), fill_value=0, dtype=int)
                axis_base_mask[-1, 0] = 1
            else:
                # show every node
                axis_base_mask = np.full(shape=(len(node_ids), 1), fill_value=1, dtype=int)
            visu_cut.add_field_on_nodes(
                field_name="AXE_MASK", nodes=node_ids, values=axis_base_mask, components=("SHOW",)
            )

        for group in cutting_spline.path_names:
            node_ids = mesh.getNodes(group)
            group_name = f"CUT_{group}"
            visu_cut.add_group(name=group_name, ids=node_ids, geo_type=VisuCutBuilder.NODE)

        visu_filepath = Path(LogicalUnitFile.filename_from_unit(unit=UNITE_RESU))
        visu_cut.write(filepath=visu_filepath)

    return nomres
