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

from ..Cata.Syntax import _F
from ..CodeCommands import (
    COPIER,
    CREA_CHAMP,
    CREA_RESU,
    CREA_TABLE,
    DEFI_GROUP,
    LIRE_MAILLAGE,
    MODI_REPERE,
    POST_RELEVE_T,
    PROJ_CHAMP,
)
from ..Objects import Mesh
from ..Helpers import LogicalUnitFile
from ..Messages import UTMESS, MasquerAlarme, RetablirAlarme
from ..visu.visu_builders import VisuCutBuilder


class AxisSystem:
    INITIAL: str = "INITIAL"
    GLOBAL: str = "GLOBAL"
    LOCAL: str = "LOCAL"
    CYLINDRIC: str = "CYLINDRIQUE"
    POLAR: str = "POLAIRE"
    USER: str = "UTILISATEUR"
    UNKNOWN: str = "UNKNOWN"

    @staticmethod
    def get_cut_axis_system(LIGN_COUPE):
        repere = [m["REPERE"] for m in LIGN_COUPE]
        if len(set(repere)) != 1:
            raise Exception("Il faut que toutes les occurences du mot clé facteur LIGN_COUPE utilisent le même type de repère"
                        "les mots clé REPERE doivent tous avoir la même valeur")
        return repere[0]

    @staticmethod
    def is_handled_by_modi_repere(axis: str) -> bool:
        return axis in (AxisSystem.LOCAL, AxisSystem.USER, AxisSystem.CYLINDRIC, AxisSystem.POLAR)

    @staticmethod
    def get_result_axis_system(
        initial_axis_system: str, cut_axis_system: str, field_name: str
    ) -> str:

        if initial_axis_system is None and not field_name.endswith("ELNO"):
            initial_axis_system = AxisSystem.GLOBAL

        origin_field_in_global_axis = initial_axis_system == AxisSystem.GLOBAL
        if not origin_field_in_global_axis and cut_axis_system != AxisSystem.INITIAL:
            if initial_axis_system is None:
                UTMESS("F", "POST0_55", valk=[NOM_CHAM])

            # This field may be defined in a local axis system, currently we cannot access
            # to this information, results will be expressed in the same axis system
            UTMESS("F", "POST0_56", valk=[NOM_CHAM, initial_axis_system])

        if not origin_field_in_global_axis:
            return AxisSystem.UNKNOWN
        if cut_axis_system == AxisSystem.INITIAL:
            return AxisSystem.GLOBAL
        if AxisSystem.is_handled_by_modi_repere(axis=cut_axis_system):
            # only few fields are handled for axis modifications
            if field_name in ("DEPL", "SIEF_ELNO", "SIGM_NOEU", "SIGM_ELNO", "FLUX_ELNO", "FLUX_NOEU"):
                return cut_axis_system
            UTMESS("A", "POST0_17", valk=[field_name, cut_axis_system])
            return AxisSystem.GLOBAL
        raise NotImplementedError(f"{cut_axis_system} is not implemented")

    @staticmethod
    def get_axis_config_for_dimension(
        dimension: int,
    ) -> Union[
        Tuple[Dict[str, Tuple[float, float]], Tuple[str, str]],
        Tuple[Dict[str, Tuple[float, float, float]], Tuple[str, str, str]],
    ]:
        if dimension == 2:
            return {"X": (1.0, 0.0), "Y": (0.0, 1.0)}, ("DX", "DY")
        return {"X": (1.0, 0.0, 0.0), "Y": (0.0, 1.0, 0.0), "Z": (0.0, 0.0, 1.0)}, ("DX", "DY", "DZ")


def crea_resu_local(dime, NOM_CHAM, m, resin):
    epsi = 0.00000001

    if NOM_CHAM == "DEPL":
        if dime == 2:
            TYPE_CHAM = "VECT_2D"
        elif dime == 3:
            TYPE_CHAM = "VECT_3D"
    elif NOM_CHAM in ("SIGM_NOEU", "SIEF_ELNO", "SIGM_ELNO"):
        if dime == 2:
            TYPE_CHAM = "TENS_2D"
        elif dime == 3:
            TYPE_CHAM = "TENS_3D"
    elif NOM_CHAM in ("FLUX_ELNO", "FLUX_NOEU"):
        if dime == 2:
            TYPE_CHAM = "VECT_2D"
        elif dime == 3:
            TYPE_CHAM = "VECT_3D"
        else:
            assert 0
    else:
        assert 0

    modi_champ_args = [_F(NOM_CHAM=NOM_CHAM, TYPE_CHAM=TYPE_CHAM)]

    repere_cut = m["REPERE"]
    type_cut = m["TYPE"]

    if type_cut == "SEGMENT" and repere_cut == AxisSystem.LOCAL:
        if dime == 3 and not m["VECT_Y"]:
            UTMESS("F", "POST0_50")
        elif dime == 2 and m["VECT_Y"]:
            UTMESS("A", "POST0_58")

        # --- determination des angles nautiques
        cx1 = m["COOR_EXTR"][0] - m["COOR_ORIG"][0]
        cx2 = m["COOR_EXTR"][1] - m["COOR_ORIG"][1]
        cx3 = 0.0
        if dime == 3:
            cx3 = m["COOR_EXTR"][2] - m["COOR_ORIG"][2]
        nvx = sqrt(cx1**2 + cx2**2 + cx3**2)
        if abs(nvx) < epsi:
            UTMESS("F", "POST0_1")
        cx1 = cx1 / nvx
        cx2 = cx2 / nvx
        cx3 = cx3 / nvx
        if dime == 3:
            cy1 = m["VECT_Y"][0]
            cy2 = m["VECT_Y"][1]
            cy3 = m["VECT_Y"][2]
            nvy = sqrt(cy1**2 + cy2**2 + cy3**2)
            if abs(nvy) < epsi:
                UTMESS("F", "POST0_2")
            cy1 = cy1 / nvy
            cy2 = cy2 / nvy
            cy3 = cy3 / nvy

            if (abs(cx1 - cy1) < epsi and abs(cx2 - cy2) < epsi and abs(cx3 - cy3) < epsi) or (
                abs(cx1 + cy1) < epsi and abs(cx2 + cy2) < epsi and abs(cx3 + cy3) < epsi
            ):
                UTMESS("F", "POST0_3")

            args_affe = [_F(VECT_X=(cx1, cx2, cx3), VECT_Y=(cy1, cy2, cy3), TOUT="OUI")]
        else:
            # MODI_REPERE can't handle VECT_Y for 2d results -> convert to ANGL_NAUT
            alpha = atan2(cx2, cx1) * 180 / pi
            args_affe = [_F(ANGL_NAUT=[alpha], TOUT="OUI")]

        __remodr = MODI_REPERE(
            RESULTAT=resin, REPERE=AxisSystem.USER, AFFE=args_affe, MODI_CHAM=modi_champ_args
        )

    elif type_cut == "SEGMENT" and repere_cut == AxisSystem.USER:
        alpha = m["ANGL_NAUT"][0]
        beta = m["ANGL_NAUT"][1]
        gamma = m["ANGL_NAUT"][2]
        ANGL_NAUT = []
        ANGL_NAUT.append(alpha)
        if dime == 3:
            ANGL_NAUT.append(beta)
            ANGL_NAUT.append(gamma)
        __remodr = MODI_REPERE(
            RESULTAT=resin,
            REPERE=AxisSystem.USER,
            AFFE=[_F(ANGL_NAUT=ANGL_NAUT, TOUT="OUI")],
            MODI_CHAM=modi_champ_args,
        )
    elif type_cut == "ARC" and repere_cut != AxisSystem.CYLINDRIC:
        UTMESS("F", "POST0_5", valk=[type_cut, repere_cut])
    elif type_cut == "ARC":
        ORIGINE = [m["CENTRE"][0], m["CENTRE"][1]]
        if dime == 3:
            ORIGINE.append(m["CENTRE"][2])
            affe_args = [
                _F(ORIGINE=ORIGINE, AXE_Z=[m["DNOR"][0], m["DNOR"][1], m["DNOR"][2]], TOUT="OUI")
            ]
        elif dime == 2:
            affe_args = [_F(ORIGINE=ORIGINE, TOUT="OUI")]
        __remodr = MODI_REPERE(
            RESULTAT=resin, REPERE=AxisSystem.CYLINDRIC, MODI_CHAM=modi_champ_args, AFFE=affe_args
        )

    elif type_cut[:5] == "GROUP" and repere_cut == AxisSystem.LOCAL:
        # disabled in #35098 because of a lack of test coverage
        UTMESS("F", "POST0_57")

    elif (type_cut[:5] == "GROUP" or type_cut == "SEGMENT") and repere_cut == AxisSystem.CYLINDRIC:
        if dime == 3:
            affe_args = [_F(ORIGINE=m["ORIGINE"], AXE_Z=m["AXE_Z"], TOUT="OUI")]
        elif dime == 2:
            affe_args = [_F(ORIGINE=m["ORIGINE"], TOUT="OUI")]
        __remodr = MODI_REPERE(
            RESULTAT=resin, REPERE=AxisSystem.CYLINDRIC, MODI_CHAM=modi_champ_args, AFFE=affe_args
        )
    elif (type_cut[:5] == "GROUP" or type_cut == "SEGMENT") and repere_cut == AxisSystem.USER:
        alpha = m["ANGL_NAUT"][0]
        beta = m["ANGL_NAUT"][1]
        gamma = m["ANGL_NAUT"][2]
        ANGL_NAUT = []
        ANGL_NAUT.append(alpha)
        if dime == 3:
            ANGL_NAUT.append(beta)
            ANGL_NAUT.append(gamma)

        __remodr = MODI_REPERE(
            RESULTAT=resin,
            REPERE=AxisSystem.USER,
            MODI_CHAM=modi_champ_args,
            AFFE=[_F(ANGL_NAUT=ANGL_NAUT, TOUT="OUI")],
        )
    elif repere_cut == AxisSystem.POLAR:
        affe_args = [_F(ORIGINE=(0.,0.), TOUT="OUI")]
        __remodr = MODI_REPERE(
            RESULTAT=resin, REPERE=AxisSystem.CYLINDRIC, MODI_CHAM=modi_champ_args, AFFE=affe_args
        )
        if TYPE_CHAM == "TENS_2D":
            # on inverse les composantes z et theta
            for index in __remodr.getIndexesForFieldName(NOM_CHAM):
                field = __remodr.getField(NOM_CHAM, index)
                values, (nodes, components) = field.getValuesWithDescription()
                values = np.array(values)
                components = np.array(components)
                idx_siyy = np.argwhere(components == "SIYY")[:, 0]
                idx_sizz = np.argwhere(components == "SIZZ")[:, 0]
                idx_sixy = np.argwhere(components == "SIXY")[:, 0]

                values_siyy = values[idx_siyy]
                values[idx_siyy] = values[idx_sizz]
                values[idx_sizz] = values_siyy
                values[idx_sixy]*=-1
                field.setValues(values)
                __remodr.setField(field, NOM_CHAM, index)
    else:
        raise ValueError(f"{type_cut} using {repere_cut} not handled")

    return __remodr



class LineMesh:
    """
    Script PYTHON de creation des noeuds d'une ligne de coupe 'arc'
    """
    def __init__(self, input_mesh, LIGN_COUPE):

        # le maillage est-il 2D ou 3D ?
        dime = input_mesh.getDimension()
        coord = input_mesh.getCoordinates()
        lignes = []
        groups = []
        arcs = []
        minidim = dime
    
        for m in LIGN_COUPE:
            cut_type = m["TYPE"]
            if cut_type == "SEGMENT":
                coor_orig = self._get_coor(m, "ORIG", coord, input_mesh)
                coor_extr = self._get_coor(m, "EXTR", coord, input_mesh)
                lignes.append((coor_orig, coor_extr, m["NB_POINTS"]))
                minidim = min(minidim, len(coor_orig), len(coor_extr))
                if minidim != dime:
                    UTMESS("F", "POST0_11")
    
            elif cut_type == "ARC":
                minidim = min(minidim, len(m["COOR_ORIG"]), len(m["CENTRE"]))
                if minidim != dime:
                    UTMESS("F", "POST0_11")
                if dime == 2:
                    arcs.append((m["COOR_ORIG"], m["CENTRE"], m["NB_POINTS"], m["ANGLE"]))
                elif dime == 3:
                    if str(m["DNOR"]) == "None":
                        UTMESS("F", "POST0_12")
                    arcs.append((m["COOR_ORIG"], m["CENTRE"], m["NB_POINTS"], m["ANGLE"], m["DNOR"]))
    
            elif cut_type == "GROUP_NO":
                group = m["GROUP_NO"]
                if not input_mesh.hasGroupOfNodes(group):
                    UTMESS("F", "POST0_13", valk=[group, input_mesh.getName()])
                l_coor_group = [group]
                for node in input_mesh.getNodes(group, localNumbering=True):
                    l_coor_group.append(
                        [coord.getNode(node).x(), coord.getNode(node).y(), coord.getNode(node).z()]
                    )
                groups.append(l_coor_group)
    
            elif cut_type == "GROUP_MA":
                group = m["GROUP_MA"]
                if not input_mesh.hasGroupOfCells(group):
                    UTMESS("F", "POST0_14", valk=[group, input_mesh.getName()])
                for cell in input_mesh.getCells(group):
                    if input_mesh.getCellTypeName(cell)[:3] != "SEG":
                        UTMESS("F", "POST0_15", valk=[group, str(cell + 1)])
                __mailla = COPIER(CONCEPT=m["MAILLAGE"])
    
                m2 = m
                argsup = {}
                if m2.get("GROUP_NO_ORIG"):
                    argsup["GROUP_NO_ORIG"] = m2.get("GROUP_NO_ORIG")
                if m2.get("GROUP_NO_EXTR"):
                    argsup["GROUP_NO_EXTR"] = m2.get("GROUP_NO_EXTR")
                if m2.get("VECT_ORIE"):
                    argsup["VECT_ORIE"] = m2.get("VECT_ORIE")
    
                __mailla = DEFI_GROUP(
                    reuse=__mailla,
                    MAILLAGE=__mailla,
                    DETR_GROUP_NO=_F(NOM=str(m["GROUP_MA"])),
                    CREA_GROUP_NO=_F(
                        OPTION="NOEUD_ORDO",
                        NOM=str(m["GROUP_MA"]),
                        GROUP_MA=m["GROUP_MA"],
                        ORIGINE="SANS",
                        **argsup,
                    ),
                )
    
                l_coor_group = [group]
                for node in __mailla.getNodes(group, localNumbering=True):
                    l_coor_group.append(
                        [coord.getNode(node).x(), coord.getNode(node).y(), coord.getNode(node).z()]
                    )
                groups.append(l_coor_group)
    
        if arcs and (lignes or groups):
            UTMESS("F", "POST0_16")

        # Création du maillage des NB_POINTS segments entre COOR_ORIG et COOR_EXTR
        # ainsi que des segments reliant les noeuds issus des group_no demandés
        # par appel au script python crea_mcmesh_lig_coup

        mcmesh, angles = self._crea_mcmesh_lig_coup(dime, lignes, groups, arcs)
    
        __macou = Mesh()
        __macou.buildFromMedCouplingMesh(mcmesh)
        self._macou = __macou
        self._angles = angles

    @property
    def macou(self):
        return self._macou

    @property
    def angles(self):
        return self._angles

    @staticmethod
    def _crea_noeu_lig_coup(dimension, pt1, pt2, anglj, dnor):
        a = pt1[0] - pt2[0]
        b = pt1[1] - pt2[1]
        eps = 0.00000001
        anglr = anglj * pi / 180.0
        if dimension == 2:
            r = sqrt(a**2 + b**2)
            if abs(r) < eps:
                UTMESS("F", "POST0_6")
            x = pt2[0] + a * cos(anglr) - b * sin(anglr)
            y = pt2[1] + b * cos(anglr) + a * sin(anglr)
            return x, y
        elif dimension == 3:
            c = pt1[2] - pt2[2]
            r = sqrt(a**2 + b**2 + c**2)
            if abs(r) < eps:
                UTMESS("F", "POST0_6")
            d1 = dnor[0]
            d2 = dnor[1]
            d3 = dnor[2]
            d = sqrt(d1**2 + d2**2 + d3**2)
            if abs(r) < eps:
                UTMESS("F", "POST0_7")
            x = pt2[0] + a * cos(anglr) + sin(anglr) * (c * d2 - b * d3) / d
            y = pt2[1] + b * cos(anglr) + sin(anglr) * (a * d3 - c * d1) / d
            z = pt2[2] + c * cos(anglr) + sin(anglr) * (b * d1 - a * d2) / d
            return x, y, z
    
    @staticmethod
    def _get_coords_by_path(dimension, lignes, groups, arcs):
        nblig = len(lignes)
        nbngr = len(groups)
        nbarc = len(arcs)
        epsi = 0.00000001
    
        coords_by_path = {}
        for i in range(nblig):
            name = "LICOU%d" % (i + 1)
            pt1 = lignes[i][0]
            pt2 = lignes[i][1]
            nbp_lig_coupe = lignes[i][2]
            coords = []
            for j in range(nbp_lig_coupe):
                x = pt1[0] + j * (pt2[0] - pt1[0]) / (nbp_lig_coupe - 1)
                y = pt1[1] + j * (pt2[1] - pt1[1]) / (nbp_lig_coupe - 1)
                if dimension == 3:
                    z = pt1[2] + j * (pt2[2] - pt1[2]) / (nbp_lig_coupe - 1)
                else:
                    z = 0.
                coords.extend([x, y, z])
            coords_by_path[name] = coords
    
        for i in range(nbngr):
            coords = []
            name = groups[i][0]
            for pt in groups[i][1:]:
                if len(pt)==2:
                    pt.append(0.)
                coords.extend([pt[0], pt[1], pt[2]])
            coords_by_path[name] = coords
    
        angles = [[]] * nbarc
        for i in range(nbarc):
            k = nblig + i
            name = "LICOU%d" % (k + 1)
            pt1 = arcs[i][0]
            pt2 = arcs[i][1]
            nbp_lig_coupe = arcs[i][2]
            angle = arcs[i][3]
            if abs(angle - 360.0) < epsi:
                nbpt = nbp_lig_coupe + 1
            else:
                nbpt = nbp_lig_coupe
            if dimension == 3:
                dnor = arcs[i][4]
            coords = []
            for j in range(nbp_lig_coupe):
                anglj = j * angle / (nbpt - 1)
                angles[i].append(anglj)
                if dimension == 2:
                    x, y = LineMesh._crea_noeu_lig_coup(dimension, pt1, pt2, anglj, dnor=[])
                    z = 0.
                elif dimension == 3:
                    x, y, z = LineMesh._crea_noeu_lig_coup(dimension, pt1, pt2, anglj, dnor)
                coords.extend([x, y, z])
            coords_by_path[name] = coords
        return coords_by_path, angles
    
    @staticmethod
    def _crea_mcmesh_lig_coup(dimension, lignes, groups, arcs):
        """
        script PYTHON de creation d un maillage de ligne de coupe
        """
        coords_by_path, angles = LineMesh._get_coords_by_path(dimension, lignes, groups, arcs)
        
        from .extr_coupe_ops import create_meshes_from_coords
    
        mcmesh = create_meshes_from_coords(coords_by_path)

        return mcmesh, angles

    @staticmethod
    def _get_coor(LIGN_COUPE, position, coord, mesh):
        """
        Extrait les coordonnées du noeud ORIG ou EXTR à partir des coordonnées
        ou bien d'un groupe de noeuds ne contenant qu'un seul noeud.
        """
        assert position in ("ORIG", "EXTR")
        if "GROUP_NO_" + position in LIGN_COUPE:
            group = LIGN_COUPE["GROUP_NO_" + position]
            if not mesh.hasGroupOfNodes(group):
                UTMESS("F", "POST0_13", valk=[group, mesh.getName()])
            nodes = mesh.getNodes(group, localNumbering=True)
            if len(nodes) != 1:
                UTMESS("F", "POST0_27", valk=group, vali=len(nodes))
            node = nodes[0]
            coor = [coord.getNode(node).x(), coord.getNode(node).y(), coord.getNode(node).z()]
            # only COOR_xxxx can be used further
            LIGN_COUPE["COOR_" + position] = coor
        elif "COOR_" + position in LIGN_COUPE:
            coor = LIGN_COUPE["COOR_" + position]
        else:
            # Utilisation impossible d'après le catalogue
            assert False
        return coor

    def add_group_matiere(self, group, newgrp, iocc, result, field_name, components):

        mesh_nodes = self._macou.getNodes(group)
        index = result.getIndexesForFieldName(field_name)[0]
        field = result.getField(field_name, index)
        _, (field_nodes, _) = field.getValuesWithDescription(components=components, groups=[group])
        field_nodes = list(dict.fromkeys(field_nodes))
    
        if mesh_nodes != field_nodes:
            coord = self._macou.getCoordinates()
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
    
        self._macou.setGroupOfNodes(newgrp, field_nodes)


class InputResult:
    def __init__(self, RESULTAT, CHAM_GD, MODELE, NOM_CHAM, VIS_A_VIS, **args):

        model = MODELE
        mesh = None
        l_mode_meca_sans_modele = False
        mcORDR = {}
        if RESULTAT:
            if "NUME_ORDRE" in args:
                mcORDR["NUME_ORDRE"] = args["NUME_ORDRE"]
            elif "NUME_MODE" in args:
                mcORDR["NUME_MODE"] = args["NUME_MODE"]
            elif "LIST_ORDRE" in args:
                mcORDR["LIST_ORDRE"] = args["LIST_ORDRE"]
            elif "INST" in args:
                mcORDR["INST"] = args["INST"]
                mcORDR["CRITERE"] = args["CRITERE"]
                mcORDR["PRECISION"] = args["PRECISION"]
            elif "LIST_INST" in args:
                mcORDR["LIST_INST"] = args["LIST_INST"]
                mcORDR["CRITERE"] = args["CRITERE"]
                mcORDR["PRECISION"] = args["PRECISION"]
            else:
                mcORDR["TOUT_ORDRE"] = "OUI"
    
            type_resu = RESULTAT.getType().lower()
            model_resu = RESULTAT.getModel()
    
            if (not model_resu) or (model_resu.getName() in ("", "#AUCUN")):
                if not MODELE:
                    if type_resu != "mode_meca":
                        UTMESS("F", "POST0_9", valk=RESULTAT.getName())
                    # si le résultat en entrée est un mode_meca et qu'il ne contient pas de modèle (il est obtenu par sous-structuration, par exemple)
                    # on passe le message fatal et on récupérera directement le
                    # maillage (ou squelette)
                    else:
                        l_mode_meca_sans_modele = True
                        mesh = RESULTAT.getMesh()
                        UTMESS("I", "POST0_23", valk=RESULTAT.getName())
                else:
                    mesh = MODELE.getMesh()
            else:
                mesh = model_resu.getMesh()
                if not MODELE:
                    model = model_resu
    
            if not mesh:
                raise Exception("Empty mesh")
    
        elif CHAM_GD:
            mcORDR["TOUT_ORDRE"] = "OUI"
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
            __resuch = CREA_RESU(
                OPERATION="AFFE",
                TYPE_RESU=TYPE_RESU,
                AFFE=_F(NOM_CHAM=NOM_CHAM, CHAM_GD=CHAM_GD, INST=0.0, MODELE=MODELE),
            )
            RESULTAT = __resuch
    
        assert NOM_CHAM is not None
    
        if l_mode_meca_sans_modele:
            mcORDR["MAILLAGE_1"] = mesh
        else:
            mcORDR["MODELE_1"] = model
    
        # Maillage sur lequel s'appuie le résultat à projeter
        if not mesh:
            mesh = model.getMesh()

        # issue27543 : l'utilisation d'un modèle n'est pas utile et elle
        # engendrait dans le cas thermique l'émission des alarmes MODELE1_3 et MODELE1_53
        # Dans le cas où il y aurait besoin de réintroduire les modèles, j'ai remplacé
        # la modélisation PLAN par COQUE (laissée en commentaire) ce qui permet également
        # de supprimer les alarmes.

        mcORDR["VIS_A_VIS"] = []
        if VIS_A_VIS is not None:
            for v in VIS_A_VIS:
                if v["GROUP_MA_1"]:
                    mcORDR["VIS_A_VIS"].append(_F(GROUP_MA_1=v["GROUP_MA_1"], TOUT_2="OUI"))
                elif v["MAILLE_1"]:
                    mcORDR["VIS_A_VIS"].append(_F(MAILLE_1=v["MAILLE_1"], TOUT_2="OUI"))
    
        if NOM_CHAM[5:9] == "ELGA":
            UTMESS("A", "POST0_18", valk=[NOM_CHAM])

        if NOM_CHAM.endswith("ELGA") or NOM_CHAM.endswith("ELEM"):
            assert 0

        if RESULTAT.getType().lower() not in (
            "evol_ther",
            "evol_sech",
            "evol_elas",
            "evol_noli",
            "mode_meca",
            "evol_varc",
            "comb_fourier",
            "mult_elas",
            "fourier_elas",
            "dyna_trans",
        ):
            assert 0

        self._result = RESULTAT
        self._mcf = mcORDR
        self._mesh = mesh
        self._field_name = NOM_CHAM

    @property
    def mesh(self):
        return self._mesh

    @property
    def field_name(self):
        return self._field_name

    def extract(self, mesh, distance_max, distance_alarme):
        return PROJ_CHAMP(METHODE="COLLOCATION",
                          RESULTAT=self._result,
                          DISTANCE_MAX=distance_max,
                          DISTANCE_ALARME=distance_alarme,
                          # issue27543 #MODELE_2=__mocou,
                          MAILLAGE_2=mesh,
                          TYPE_CHAM="NOEU",
                          NOM_CHAM=self._field_name,
                          **self._mcf,
                        )


def get_distances(LIGN_COUPE):
    """
    On récupère les minimum des DISTANCE_MAX et DISTANCE_ALARME, ces valeurs
    serviront pour le PROJ_CHAMP pour toutes les coupes
    """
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



def macr_lign_coupe_ops(
    self,
    LIGN_COUPE,
    REPERE_INIT=None,
    RESULTAT=None,
    CHAM_GD=None,
    NOM_CHAM=None,
    MODELE=None,
    VIS_A_VIS=None,
    UNITE_RESU=None,
    **args,
):
    """
    Ecriture de la macro MACR_LIGN_COUPE
    """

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
    NOM_CHAM = input_result.field_name

    # ====================================

    line_mesh = LineMesh(input_mesh, LIGN_COUPE)
    __macou = line_mesh.macou
    angles = line_mesh.angles
    nbno = __macou.getNumberOfNodes()

    # ====================================

    distance_max, distance_alarme = get_distances(LIGN_COUPE)
    __recou = input_result.extract(__macou, distance_max, distance_alarme)

    # ====================================


    # TODO : il faudrait faire un MODI_REPERE avec AFFE pour chaque occurence de LINE_COUPE
    # comme c'est fait dans extr_coupe.
    # Pour ça il faut ajouter le cas POLAIRE avec MODI_REPERE :
    # Pour ça il suffit de faire un MODI_REPERE cylindrique puis de faire une rotation de -pi/2 autour de X ?

    ioc2 = 0
    mcACTION = []

    cut_axis_system = AxisSystem.get_cut_axis_system(LIGN_COUPE)

    result_axis_system = AxisSystem.get_result_axis_system(
        initial_axis_system=REPERE_INIT,
        cut_axis_system=cut_axis_system,
        field_name=NOM_CHAM,
    )

    # modify mesh before loading VisuCutBuilder
    cut_to_group: Dict[int, Tuple[str, str]] = {}

    for iocc, m in enumerate(LIGN_COUPE):
        cut_type = m["TYPE"]
        if cut_type in ("GROUP_NO", "GROUP_MA"):
            groupe = m[cut_type].ljust(8)
        else:
            ioc2 += 1
            groupe = f"LICOF{ioc2}"
            line_mesh.add_group_matiere(f"LICOU{ioc2}", groupe, iocc, __recou, NOM_CHAM, m.get("NOM_CMP", []))
        # on definit l'intitulé
        if m["INTITULE"]:
            intitl = m["INTITULE"]
        elif cut_type in ("GROUP_NO", "GROUP_MA"):
            intitl = groupe
        else:
            intitl = f"l.coupe{ioc2}"
        cut_to_group[iocc] = groupe, intitl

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

        if result_axis_system in (AxisSystem.GLOBAL, AxisSystem.UNKNOWN):
            # Expression des contraintes aux noeuds ou des déplacements dans le
            # repere d'origine du champ
            mcACTION.append(
                _F(
                    INTITULE=intitl,
                    RESULTAT=__recou,
                    GROUP_NO=groupe,
                    NOM_CHAM=NOM_CHAM,
                    **motscles,
                )
            )
        elif AxisSystem.is_handled_by_modi_repere(axis=result_axis_system):
            __remodr = crea_resu_local(dime, NOM_CHAM, m, __recou)
            mcACTION.append(
                _F(
                    INTITULE=intitl,
                    RESULTAT=__remodr,
                    GROUP_NO=groupe,
                    NOM_CHAM=NOM_CHAM,
                    **motscles,
                )
            )

        else:
            raise ValueError(f"{result_axis_system} not handled")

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

        unit_depl_configs, compo_depl_unit = AxisSystem.get_axis_config_for_dimension(dimension=dime)

        resu_unit_depl = {}
        for direction, vect_unit in unit_depl_configs.items():
            FIELD_DEPL_1 = CREA_CHAMP(
                MAILLAGE=__macou,
                MODELE=__recou.getModel(),
                OPERATION="AFFE",
                TYPE_CHAM="NOEU_DEPL_R",
                AFFE=(_F(TOUT="OUI", NOM_CMP=compo_depl_unit, VALE=vect_unit),),
            )
            resu_unit_depl[direction] = CREA_RESU(
                OPERATION="AFFE",
                TYPE_RESU="EVOL_ELAS",
                AFFE=_F(NOM_CHAM="DEPL", INST=0.0, CHAM_GD=FIELD_DEPL_1),
            )
        visu_cut = VisuCutBuilder.from_aster_mesh(mesh=__macou, prefix_output_field_name="CUT")

        for iocc, m in enumerate(LIGN_COUPE):

            groupe, intitl = cut_to_group[iocc]

            if result_axis_system in (AxisSystem.GLOBAL, AxisSystem.UNKNOWN):
                current_resu = __recou
            elif result_axis_system == AxisSystem.POLAR:
                current_resu = __recou
            elif AxisSystem.is_handled_by_modi_repere(axis=result_axis_system):
                current_resu = crea_resu_local(dime, NOM_CHAM, m, __recou)
            else:
                raise ValueError(f"{result_axis_system} not handled")

            # ATTENTION si CHANGEMENT DE REPERE les noms de CHAMP PEUVENT CHANGER
            fields_names = current_resu.getFieldsNames()
            assert len(fields_names) == 1

            field_name = fields_names[0]

            node_ids = __macou.getNodes(groupe)

            visu_cut.add_field_on_nodes_from_aster_result_all_timesteps(
                aster_result=current_resu, field_name=field_name, nodes=node_ids
            )

            same_axes_for_all_cut = True
            add_axe_mask = True
            if result_axis_system == AxisSystem.GLOBAL:
                for axis_name, vect in unit_depl_configs.items():
                    visu_cut.add_field_on_nodes(
                        field_name=f"AXE_{axis_name}",
                        nodes=node_ids,
                        values=np.array([vect] * len(node_ids)),
                        components=compo_depl_unit,
                    )
            elif AxisSystem.is_handled_by_modi_repere(axis=result_axis_system):
                # transfer matrix from local to global system
                transfer_matrix: np.ndarray = np.full(
                    (len(node_ids), dime, dime), fill_value=np.nan
                )
                for axis_name, resu_in_unit_direction in resu_unit_depl.items():
                    axis_index = compo_depl_unit.index(f"D{axis_name}")
                    axis_glob_in_local_system_tmp = crea_resu_local(
                        dime=dime, NOM_CHAM="DEPL", m=m, resin=resu_in_unit_direction
                    )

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
            else:
                add_axe_mask = False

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
                    field_name="AXE_MASK",
                    nodes=node_ids,
                    values=axis_base_mask,
                    components=("SHOW",),
                )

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
