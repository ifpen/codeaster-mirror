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
from math import atan2, cos, pi, sin, sqrt
from pathlib import Path
from typing import Dict, Tuple, Union
import numpy as np

from ..Utilities import force_list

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
from ..Objects import Mesh
from ..Helpers import LogicalUnitFile
from ..Messages import UTMESS, MasquerAlarme, RetablirAlarme
from ..visu.visu_builders import VisuCutBuilder

import copy

from scipy import interpolate
from scipy.stats import norm

#from ..Objects import ElasticResult,NonLinearResult, ThermalResult, TransientResult
from ..Objects import DataStructureDict#, ElasticResultDict, NonLinearResultDict, ThermalResultDict
from ..Utilities import medcoupling as mc
from .crea_coupe_ops import TableCoupes


#CORR_TYPE_CLASS = {
#    "EVOL_ELAS": ElasticResult,
#    "EVOL_NOLI": NonLinearResult,
#    "EVOL_THER": ThermalResult,
#    "EVOL": TransientResult,
#}

class InputResult:
    def __init__(self, RESULTAT, CHAM_GD, MODELE, NOM_CHAM, VIS_A_VIS, **args):

        mcf = {}

        model = MODELE
        mesh = None
        l_mode_meca_sans_modele = False

        if RESULTAT:

            if "NUME_ORDRE" in args:
                mcf["NUME_ORDRE"] = args["NUME_ORDRE"]
            elif "NUME_MODE" in args:
                mcf["NUME_MODE"] = args["NUME_MODE"]
            elif "LIST_ORDRE" in args:
                mcf["LIST_ORDRE"] = args["LIST_ORDRE"]
            elif "INST" in args:
                mcf["INST"] = args["INST"]
                mcf["CRITERE"] = args["CRITERE"]
                mcf["PRECISION"] = args["PRECISION"]
            elif "LIST_INST" in args:
                mcf["LIST_INST"] = args["LIST_INST"]
                mcf["CRITERE"] = args["CRITERE"]
                mcf["PRECISION"] = args["PRECISION"]
            else:
                mcf["TOUT_ORDRE"] = "OUI"

            if issubclass(type(RESULTAT), DataStructureDict):
                result = {}
                for result_name in RESULTAT.keys():
                    result[result_name] = RESULTAT[result_name]
                    if mesh is not None:
                        assert mesh == result[result_name].getMesh()
                    else:
                        mesh = result[result_name].getMesh()
                        mcf["MAILLAGE_1"] = mesh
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
            mcf["TOUT_ORDRE"] = "OUI"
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
            mcf["MAILLAGE_1"] = mesh
        else:
            mcf["MODELE_1"] = model
    
        # Maillage sur lequel s'appuie le résultat à projeter
        if not mesh:
            mesh = model.getMesh()
    
        # issue27543 : l'utilisation d'un modèle n'est pas utile et elle
        # engendrait dans le cas thermique l'émission des alarmes MODELE1_3 et MODELE1_53
        # Dans le cas où il y aurait besoin de réintroduire les modèles, j'ai remplacé
        # la modélisation PLAN par COQUE (laissée en commentaire) ce qui permet également
        # de supprimer les alarmes.
    
        mcf["VIS_A_VIS"] = []
        if VIS_A_VIS is not None:
            for v in VIS_A_VIS:
                if v["GROUP_MA_1"]:
                    mcf["VIS_A_VIS"].append(_F(GROUP_MA_1=v["GROUP_MA_1"], TOUT_2="OUI"))
                elif v["MAILLE_1"]:
                    mcf["VIS_A_VIS"].append(_F(MAILLE_1=v["MAILLE_1"], TOUT_2="OUI"))
    
        if NOM_CHAM:
            for field_name in force_list(NOM_CHAM):
                if field_name[5:9] == "ELGA":
                    UTMESS("A", "POST0_18", valk=[field_name])
            
                if field_name.endswith("ELGA") or field_name.endswith("ELEM"):
                    assert 0

        self._result = result
        self._mcf = mcf
        self._mesh = mesh
        self._field_name = NOM_CHAM

    @property
    def mesh(self):
        return self._mesh

    @property
    def field_name(self):
        return self._field_name

    def extract(self, mesh, distance_max=None, distance_alarme=None):

        proj_champ = self._mcf.copy()
        if self._field_name:
            proj_champ["NOM_CHAM"] = self._field_name
        else:
            proj_champ["TOUT_CHAM"] = "OUI"
        if distance_max is not None:
            proj_champ["DISTANCE_MAX"] = distance_max
        if distance_alarme is not None:
            proj_champ["DISTANCE_ALARME"] = distance_alarme
        
        if type(self._result)==dict:
            output = {}
            for result_name, result in self._result.items():
                output[result_name] = PROJ_CHAMP(
                                         METHODE="COLLOCATION",
                                         RESULTAT=result,
                                         # issue27543 #MODELE_2=__mocou,
                                         MAILLAGE_2=mesh,
                                         TYPE_CHAM="NOEU",
                                         **proj_champ,
                                         )
            return output
        else:
            return PROJ_CHAMP(
                              METHODE="COLLOCATION",
                              RESULTAT=self._result,
                              # issue27543 #MODELE_2=__mocou,
                              MAILLAGE_2=mesh,
                              TYPE_CHAM="NOEU",
                              **proj_champ,
                              )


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

    @staticmethod
    def add_groups_to_mesh(mesh, path_name, path_group):
        """add groups to mesh"""
        names_by_group = {}
        for name in path_name:
            for group in path_group[name]:
                if group in names_by_group:
                    names_by_group[group].append(name)
                else:
                    names_by_group[group] = [name]
    
        for group, names in names_by_group.items():
            mesh.setGroupOfNodes(group, mesh.getNodes(names))
            mesh.setGroupOfCells(group, mesh.getCells(names))
    
        nodes_in = []
        nodes_out = []
        for name in path_name:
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
    
        p_first = np.array(point_in).reshape((1, 3))
        p_last = np.array(point_out).reshape((1, 3))
    
        delta = (p_last - p_first) / (nb_point - 1)
    
        points = np.zeros((nb_point - 1, 3))
        points += np.arange(nb_point - 1).reshape((nb_point - 1, 1))
        list_point = p_first + delta * points
    
        list_coord = sum(list_point.tolist(), [])
    
        list_coord += point_out
    
        return list_coord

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

    def __init__(self, input_mesh, LIGN_COUPE, COUPE, REPARTITION, LINEARISATION, MOYENNE, ECART_TYPE, FORMULE):
        dime = input_mesh.getDimension()
        input_coords = input_mesh.getCoordinates()
        coords_by_path = {}
        self._angles = []

        if COUPE:
            table_coupe = COUPE.EXTR_TABLE()
            path_group = {}
        
            proj_champ = {}
        
            point_in = []
            point_out = []
            point_repere = []
            path_name = []
            nb_point = []
        
            # Reading table path informations
            for row in table_coupe.rows:
                name = row[TableCoupes.ALL_KEYWORDS[TableCoupes.NAMES_ID]]
                point_in.append(
                    [
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.FIRST_POINT_ID]]),
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.FIRST_POINT_ID + 1]]),
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.FIRST_POINT_ID + 2]]),
                    ]
                )
                point_out.append(
                    [
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.SECOND_POINT_ID]]),
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.SECOND_POINT_ID + 1]]),
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.SECOND_POINT_ID + 2]]),
                    ]
                )
                point_repere.append(
                    [
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.THIRD_POINT_ID]]),
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.THIRD_POINT_ID + 1]]),
                        float(row[TableCoupes.ALL_KEYWORDS[TableCoupes.THIRD_POINT_ID + 2]]),
                    ]
                )
                path_name.append(name)
                nb_point.append(int(row[TableCoupes.ALL_KEYWORDS[TableCoupes.NUMBER_OF_NODES_ID]]))
                path_group[name] = row[TableCoupes.ALL_KEYWORDS[TableCoupes.GROUPS_ID]].split(" ")

            function_param = {}
            if REPARTITION == "UNIFORME":
                function_param[REPARTITION] = None
            elif REPARTITION == "GAUSSIENNE":
                function_param[REPARTITION] = [MOYENNE, ECART_TYPE]
            elif REPARTITION == "UTILISATEUR":
                function_param[REPARTITION] = FORMULE
            elif LINEARISATION == "OUI":
                function_param["UNIFORME"] = None

            for j, path in enumerate(path_name):
                if "UNIFORME" in function_param.keys() or nb_point[j] == 2:
                    coords_by_path[path] =  self._compute_coords(point_in[j], point_out[j], nb_point[j])
                else:
                    coords_by_path[path] = self._compute_coords_func(point_in[j], point_out[j], nb_point[j], function_param)
            self._mesh = Mesh.buildMultiSpline1D(coords_by_path)
            CuttingSpline.add_groups_to_mesh(self._mesh, path_name, path_group)

            self._point_in = point_in
            self._point_out = point_out
            self._nb_point = nb_point
            self._path_name = path_name
            self._path_group = path_group
            self._point_repere = point_repere
            self._function_param = function_param

        else:

            cut_types = set([m["TYPE"] for m in LIGN_COUPE])
            if "ARC" in cut_types and len(cut_types) > 1:
                UTMESS("F", "POST0_16")
    
            for iocc, m in enumerate(LIGN_COUPE):
                cut_type = m["TYPE"]
    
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
    
                    nbp_lig_coupe = m["NB_POINTS"]
    
                    for j in range(nbp_lig_coupe):
                        x = coor_orig[0] + j * (coor_extr[0] - coor_orig[0]) / (nbp_lig_coupe - 1)
                        y = coor_orig[1] + j * (coor_extr[1] - coor_orig[1]) / (nbp_lig_coupe - 1)
                        if dime == 3:
                            z = coor_orig[2] + j * (coor_extr[2] - coor_orig[2]) / (nbp_lig_coupe - 1)
                        else:
                            z = 0.0
                        l_coords.extend([x, y, z])
    
                elif cut_type == "ARC":
                    coor_orig = m["COOR_ORIG"]
                    coor_centre = m["CENTRE"]
                    if len(coor_orig) < dime or len(coor_centre) < dime:
                        UTMESS("F", "POST0_11")
    
                    nbp_lig_coupe = m["NB_POINTS"]
                    angle = m["ANGLE"]
                    if abs(angle - 360.0) < self._epsi:
                        nbpt = nbp_lig_coupe + 1
                    else:
                        nbpt = nbp_lig_coupe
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
    
                coords_by_path[f"LICOU{iocc}"] = l_coords

            self._mesh = Mesh.buildMultiSpline1D(coords_by_path)

    @property
    def mesh(self):
        return self._mesh

    @property
    def angles(self):
        return self._angles

    def add_group_matiere(self, iocc, result, field_name, components):
        group_in = f"LICOU{iocc}"
        group_out = f"LICOF{iocc}"
        mesh_nodes = self.mesh.getNodes(group_in)
        index = result.getIndexesForFieldName(field_name)[0]
        field = result.getField(field_name, index)
        _, (field_nodes, _) = field.getValuesWithDescription(
            components=components, groups=[group_in]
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
            UTMESS("A", "POST0_24", vali=[iocc, reste], valk=[indent.join(l_surlig)])

        self.mesh.setGroupOfNodes(group_out, field_nodes)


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
    INITIAL: str = "INITIAL"
    LOCAL: str = "LOCAL"
    CYLINDRIC: str = "CYLINDRIQUE"
    POLAR: str = "POLAIRE"
    USER: str = "UTILISATEUR"

    _epsi = 0.00000001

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


    @staticmethod
    def modify_coordinate_system(
        resu_coupe, path_name, point_in, point_out, point_repere, mesh
    ):
        """Compute local coordinate system
    
        Aguments:
            resu_coupe (sd_resutls) : resutls on path
            path_name [string] : list of path name
            point_in [float] : first point coordinates for each path
            point_out [float] : last point coordinates for each path
            point_repere [float] : third point coordinates for each path
            mesh (sd_mesh) : path mesh
    
        Retruns :
            resu_coupe : sd_resutls with fields from RESULTAT on local coordiante system
        """
    
        modi_repere = {}
    
        dim = resu_coupe.getMesh().getDimension()
    
        typeCham = {2: "VECT_2D", 3: "VECT_3D", 4: "TENS_2D", 6: "TENS_3D"}
    
        modi_repere["AFFE"] = []
        modi_repere["MODI_CHAM"] = []
    
        fieldNames = resu_coupe.getFieldsNames()
        for name in fieldNames:
            field = resu_coupe._getFieldOnNodesReal(name, 1)
            field_cmp = field.getComponents()
            order_cmp = PostReleveT.reorder_cmp(field_cmp)
            modi_repere["MODI_CHAM"].append(_F(TYPE_CHAM=typeCham[len(field_cmp)], NOM_CHAM=name))
    
        if dim == 2:
            for iPath in range(len(point_in)):
                angle = AxisSystem.compute_nautile_angle(point_in[iPath], point_out[iPath], point_repere[iPath])
                modi_repere["AFFE"].append(_F(ANGL_NAUT=angle, GROUP_NO=path_name[iPath]))
        else:
            for iPath in range(len(point_in)):
                vect_x, vect_y = AxisSystem.compute_repere(point_in[iPath], point_out[iPath], point_repere[iPath])
                modi_repere["AFFE"].append(_F(VECT_X=vect_x, VECT_Y=vect_y, GROUP_NO=path_name[iPath]))
    
        resu_local = MODI_REPERE(
            RESULTAT=resu_coupe, TOUT_ORDRE="OUI", REPERE="UTILISATEUR", **modi_repere
        )
    
        resu_local.setMesh(mesh)
        resu_local.build()
    
        resu_coupe = resu_local
    
        return resu_coupe

    @staticmethod
    def compute_repere(x, y, z):
        """Computing vector to define local coordinate system in 3D space
    
        Arguments :
            x [float] : coordinates from first point to define new system
            y [float] : coordinates from second point to define new system
            z [float] : coordinates from third point to define new system
    
        Returns:
            vect_1 [float] : first vector to create new coordinate system
            vect_2 [float] : second vector to create new coordinate system
        """
    
        vect_1 = [y[0] - x[0], y[1] - x[1], y[2] - x[2]]
        vect_2 = [z[0] - x[0], z[1] - x[1], z[2] - x[2]]
    
        return vect_1, vect_2

    @staticmethod
    def compute_nautile_angle(point_in, point_out, third_point):
        """Compute angle to pass from global coordinate system to a local one in 2D space
    
        Arguments :
            point_in [float] : coordinates from first point of path
            point_out [float] : coordinates from last point of path
    
        Returns :
            angle (float) : angles for rotation of 2D coordinate system
        """
    
        p_in = np.array(point_in)
        p_out = np.array(point_out)
    
        vect_path = p_out - p_in
        x_axis = np.array([1, 0, 0])
    
        angle = np.degrees(
            np.arccos(np.dot(x_axis, vect_path) / (np.linalg.norm(x_axis) * np.linalg.norm(vect_path)))
        )
    
        return angle

    def __init__(self, input_mesh, field_name, LIGN_COUPE):
        input_coords = input_mesh.getCoordinates()
        self._dime = input_mesh.getDimension()
        self._field_name = field_name
        repere = [m["REPERE"] for m in LIGN_COUPE]
        if len(set(repere)) != 1:
            raise Exception(
                "Il faut que toutes les occurences du mot clé facteur LIGN_COUPE utilisent le même type de repère"
                "les mots clés REPERE doivent tous avoir la même valeur"
            )

        self._repere_cut = repere[0]

        if self._field_name not in (
            "DEPL",
            "SIEF_ELNO",
            "SIGM_NOEU",
            "SIGM_ELNO",
            "FLUX_ELNO",
            "FLUX_NOEU",
        ):
            if self._repere_cut != self.INITIAL:
                UTMESS("A", "POST0_17", valk=[self._field_name, self._repere_cut])
                self._repere_cut = AxisSystem.INITIAL

        if self.has_to_transfer():
            self._affe = []
            for iocc, m in enumerate(LIGN_COUPE):
                group = f"LICOF{iocc}"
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

                    # --- determination des angles nautiques
                    coor_extr = m.get("COOR_EXTR") or get_coords_from_group(
                        input_mesh, input_coords, m.get("GROUP_NO_EXTR")
                    )
                    coor_orig = m.get("COOR_ORIG") or get_coords_from_group(
                        input_mesh, input_coords, m.get("GROUP_NO_ORIG")
                    )
                    cx1 = coor_extr[0] - coor_orig[0]
                    cx2 = coor_extr[1] - coor_orig[1]
                    cx3 = 0.0
                    if self._dime == 3:
                        cx3 = coor_extr[2] - coor_orig[2]
                    nvx = sqrt(cx1**2 + cx2**2 + cx3**2)
                    if abs(nvx) < self._epsi:
                        UTMESS("F", "POST0_1")
                    cx1 = cx1 / nvx
                    cx2 = cx2 / nvx
                    cx3 = cx3 / nvx
                    if self._dime == 3:
                        cy1 = m["VECT_Y"][0]
                        cy2 = m["VECT_Y"][1]
                        cy3 = m["VECT_Y"][2]
                        nvy = sqrt(cy1**2 + cy2**2 + cy3**2)
                        if abs(nvy) < self._epsi:
                            UTMESS("F", "POST0_2")
                        cy1 = cy1 / nvy
                        cy2 = cy2 / nvy
                        cy3 = cy3 / nvy

                        if (
                            abs(cx1 - cy1) < self._epsi
                            and abs(cx2 - cy2) < self._epsi
                            and abs(cx3 - cy3) < self._epsi
                        ) or (
                            abs(cx1 + cy1) < self._epsi
                            and abs(cx2 + cy2) < self._epsi
                            and abs(cx3 + cy3) < self._epsi
                        ):
                            UTMESS("F", "POST0_3")
                        self._affe.append(
                            _F(VECT_X=(cx1, cx2, cx3), VECT_Y=(cy1, cy2, cy3), GROUP_NO=group)
                        )
                    else:
                        # MODI_REPERE can't handle VECT_Y for 2d results -> convert to ANGL_NAUT
                        alpha = atan2(cx2, cx1) * 180 / pi
                        self._affe.append(_F(ANGL_NAUT=[alpha], GROUP_NO=group))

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

    def has_to_transfer(self) -> bool:
        """return True if axis system should transfer fields"""
        return self._repere_cut != self.INITIAL

    def transfer(self, result, field_name=None):
        """tranfert result according to axis system"""

        if not self.has_to_transfer():
            return result

        if field_name is None:
            field_name = self._field_name
        else:
            assert field_name == "DEPL"

        if field_name in ("DEPL", "FLUX_ELNO", "FLUX_NOEU"):
            field_typ = f"VECT_{self._dime}D"
        elif field_name in ("SIGM_NOEU", "SIEF_ELNO", "SIGM_ELNO"):
            field_typ = f"TENS_{self._dime}D"
        else:
            assert False

        if self._repere_cut in (self.CYLINDRIC, self.POLAR):
            repere = self.CYLINDRIC
        elif self._repere_cut in (self.LOCAL, self.USER):
            repere = self.USER

        result = MODI_REPERE(
            RESULTAT=result,
            REPERE=repere,
            AFFE=self._affe,
            MODI_CHAM=_F(NOM_CHAM=field_name, TYPE_CHAM=field_typ),
        )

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

    from_extr_coupe = COUPE is not None

    # ====================================

    MasquerAlarme("ALGORITH12_43")
    MasquerAlarme("MODELISA5_53")
    MasquerAlarme("MODELE1_58")
    MasquerAlarme("MODELE1_63")
    MasquerAlarme("MODELE1_64")

    # ====================================

    input_result = InputResult(RESULTAT, CHAM_GD, MODELE, NOM_CHAM, VIS_A_VIS, **args)
    input_mesh = input_result.mesh
    dime = input_mesh.getDimension()

    # ====================================

    cutting_spline = CuttingSpline(input_mesh, LIGN_COUPE, COUPE, REPARTITION, LINEARISATION, MOYENNE, ECART_TYPE, FORMULE)
    mesh = cutting_spline.mesh
    angles = cutting_spline.angles
    nbno = mesh.getNumberOfNodes()

    # ====================================

    distance_max, distance_alarme = get_distances(LIGN_COUPE)
    result = input_result.extract(mesh, distance_max, distance_alarme)

    # ====================================

    if from_extr_coupe:

        if type(result)==dict:
            
            for result_name in result.keys():
                if REPERE == "LOCAL":
                    result[result_name] = AxisSystem.modify_coordinate_system(
                        result[result_name],
                        cutting_spline._path_name,
                        cutting_spline._point_in,
                        cutting_spline._point_out,
                        cutting_spline._point_repere,
                        mesh,
                    )
    
        else:
            if REPERE == "LOCAL":
                result = AxisSystem.modify_coordinate_system(
                    result,
                    cutting_spline._path_name,
                    cutting_spline._point_in,
                    cutting_spline._point_out,
                    cutting_spline._point_repere,
                    mesh
                )
    
        # Linearise stress
        if LINEARISATION == "OUI":
            mesh_line = PostReleveT.get_mesh(cutting_spline._path_name, cutting_spline._point_in, cutting_spline._point_out)
            CuttingSpline.add_groups_to_mesh(mesh_line, cutting_spline._path_name, cutting_spline._path_group)
            if type(result)==dict:
                for result_name in result.keys():
                    result[result_name] = PostReleveT.line_coupe(result[result_name], cutting_spline._path_name, mesh_line)
            else:
                result = PostReleveT.line_coupe(result, cutting_spline._path_name, mesh_line)

        return result



    # ====================================

    # modify mesh before loading VisuCutBuilder

    NOM_CHAM = input_result.field_name
    for iocc, m in enumerate(LIGN_COUPE):
        cutting_spline.add_group_matiere(iocc, result, NOM_CHAM, m.get("NOM_CMP", []))

    axis_system = AxisSystem(input_mesh, NOM_CHAM, LIGN_COUPE)

    result = axis_system.transfer(result)

    # ====================================

    # calcul proprement dit des post-traitements, voir comment fusionner avec EXTR_COUPE

    mcACTION = []
    i_coupe = 0
    for iocc, m in enumerate(LIGN_COUPE):
        cut_type = m["TYPE"]
        groupe = f"LICOF{iocc}"
        if m["INTITULE"]:
            intitl = m["INTITULE"]
        elif cut_type in ("GROUP_NO", "GROUP_MA"):
            intitl = m[cut_type]
        else:
            i_coupe += 1
            intitl = f"l.coupe{i_coupe}"
        motscles = {}
        motscles["OPERATION"] = m["OPERATION"]
        if m["NOM_CMP"]:
            motscles["NOM_CMP"] = m["NOM_CMP"]
            if m["TRAC_NOR"]:
                motscles["TRAC_NOR"] = m["TRAC_NOR"]
            elif m["TRAC_DIR"]:
                motscles["TRAC_DIR"] = m["TRAC_DIR"]
                motscles["DIRECTION"] = m["DIRECTION"]
        elif m["INVARIANT"]:
            motscles["INVARIANT"] = m["INVARIANT"]
        elif m["RESULTANTE"]:
            motscles["RESULTANTE"] = m["RESULTANTE"]
            if m["MOMENT"]:
                motscles["MOMENT"] = m["MOMENT"]
                motscles["POINT"] = m["POINT"]
        elif m["ELEM_PRINCIPAUX"]:
            motscles["ELEM_PRINCIPAUX"] = m["ELEM_PRINCIPAUX"]
        else:
            motscles["TOUT_CMP"] = "OUI"

        mcACTION.append(
            _F(INTITULE=intitl, RESULTAT=result, GROUP_NO=groupe, NOM_CHAM=NOM_CHAM, **motscles)
        )

    __tabitm = POST_RELEVE_T(ACTION=mcACTION)

    # on repasse par les tables python pour supprimer les paramètres inutiles
    # NOEUD (car il est propre au maillage de la ligne) et RESU

    dictab = __tabitm.EXTR_TABLE()
    # Ajout de la colonne theta
    if len(angles) > 0 and "ABSC_CURV" in dictab.para:
        val = dictab["ABSC_CURV"].values()["ABSC_CURV"]
        nbi = len(val) // nbno
        nba = len(angles)
        tmp = []
        for k in range(nba):
            for j in range(nbi):
                for i in range(len(angles[k])):
                    tmp.append(angles[k][i])
        dictab["ANGLE"] = tmp

    if "RESU" in dictab.para:
        del dictab["RESU"]
    if "NOEUD" in dictab.para:
        del dictab["NOEUD"]
    dprod = dictab.dict_CREA_TABLE()
    # Remove TITRE key from the dictionary so that the newly created table uses
    # the user-given concept name in its title
    dprod.pop("TITRE")

    nomres = CREA_TABLE(**dprod)

    # ====================================

    if UNITE_RESU is not None:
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

        i_coupe = 0
        for iocc, m in enumerate(LIGN_COUPE):
            cut_type = m["TYPE"]
            groupe = f"LICOF{iocc}"
            if m["INTITULE"]:
                intitl = m["INTITULE"]
            elif cut_type in ("GROUP_NO", "GROUP_MA"):
                intitl = m[cut_type]
            else:
                i_coupe += 1
                intitl = f"l.coupe{i_coupe}"

            node_ids = mesh.getNodes(groupe)

            group_name = f"CUT_{intitl}"
            visu_cut.add_group(name=group_name, ids=node_ids, geo_type=VisuCutBuilder.NODE)

        visu_filepath = Path(LogicalUnitFile.filename_from_unit(unit=UNITE_RESU))
        visu_cut.write(filepath=visu_filepath)

    RetablirAlarme("ALGORITH12_43")
    RetablirAlarme("MODELISA5_53")
    RetablirAlarme("MODELE1_58")
    RetablirAlarme("MODELE1_63")
    RetablirAlarme("MODELE1_64")
    return nomres

class PostReleveT:
    EPSILON = 0.0000001
    
    @staticmethod
    def get_mesh(path_name, point_in, point_out):

        coords_by_path = {}
        for j, path in enumerate(path_name):

            p_first = np.array(point_in[j])
            p_last = np.array(point_out[j])

            direction = p_last - p_first
            norm = np.linalg.norm(direction)
            delta = direction * PostReleveT.EPSILON / norm

            mid_point = (p_first + p_last) / 2

            point_line_in = p_first + delta
            point_line_out = p_last - delta

            coords_by_path[path] = point_in[j] + point_line_in.tolist() + mid_point.tolist() + point_line_out.tolist() + point_out[j]

        mesh = Mesh.buildMultiSpline1D(coords_by_path)
        return mesh

    @staticmethod
    def reorder_cmp(field_cmp):
        tmp_cmp = copy.deepcopy(field_cmp)
    
        order_dict = {
            2: ["X", "Y"],
            3: ["X", "Y", "Z"],
            4: ["XX", "YY", "ZZ", "XY"],
            6: ["XX", "YY", "ZZ", "XY", "XZ", "YZ"],
            8: ["XX", "YY", "XY", "XX", "YY", "XY", "X", "Y"],
        }
    
        ref_order = order_dict[len(field_cmp)]
        cmp_order = []
        for ref_cmp in ref_order:
            ocmp = list(filter(lambda x: x.endswith(ref_cmp), tmp_cmp))[0]
            tmp_cmp.remove(ocmp)
            cmp_order.append(ocmp)
    
        return cmp_order


    @staticmethod
    def line_coupe(resu, path_name, mesh):
        """Linearise fields
    
        Arguments:
            resu (*DataStructure*) : sd_results from aster
            path_name [string] : list of path names
            mesh (*DataStructure*) : aster mesh with path
    
        Returns :
            resu_coupe : sd_results with linearise fields
        """
    
        
        mc_mesh = mesh.createMedCouplingMesh()
        numeOrdr = resu.getAccessParameters()["NUME_ORDRE"]
        fields_names = resu.getFieldsNames()
    
        post_releve = {}
        post_releve["ACTION"] = []
        test_releve = {}
        test_releve["ACTION"] = []
        field_cmp = {}
        dico = {}
        moment_0 = {}
        moye_int = {}
        moye_ext = {}
    
        for field_name in fields_names:
            field = resu.getField(field_name, 1)
            field_cmp[field_name] = field.getComponents()
            dico[field_name] = [0] * len(numeOrdr)
    
            for path in path_name:
                post_releve["ACTION"].append(
                    _F(
                        INTITULE=path,
                        OPERATION="MOYENNE",
                        GROUP_NO=path,
                        RESULTAT=resu,
                        NOM_CHAM=field_name,
                        TOUT_ORDRE="OUI",
                        TOUT_CMP="OUI",
                    )
                )
    
                moment_0[path] = copy.deepcopy(dico)
                moye_int[path] = copy.deepcopy(dico)
                moye_ext[path] = copy.deepcopy(dico)
    
        table_post = POST_RELEVE_T(**post_releve)
        table = table_post.EXTR_TABLE()
    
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
                sigm_noeu = resu.getField(field_name, no)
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
                ctime = resu.getTime(no)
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
    
        resu_coupe = resu.__class__.fromMedCouplingResult(medresult, mesh)
    
        return resu_coupe


