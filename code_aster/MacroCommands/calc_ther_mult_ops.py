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

from ..CodeCommands import (
    THER_NON_LINE,
    DEFI_FONCTION,
    DEFI_CONSTANTE,
    AFFE_CHAR_THER_F,
    CALC_FONCTION,
)
from ..Messages import UTMESS
from ..Cata.Syntax import _F
from ..Objects import ThermalResultDict
from ..Utilities.mpi_utils import MPI


def check_intersection(mesh, kw, kw_name):
    """
    Check if there is intersection between different groups of mesh elements
    argument : dict with GROUP_MA as key access
    sortie : bool
    """
    err_intersec = 0

    grma_id = [
        list(set(mesh.getCells(grma)))
        for cas in kw
        if cas.get(kw_name) is not None
        for grma in cas[kw_name]
    ]

    grma_id_flat = sum(grma_id, [])
    if len(set(grma_id_flat)) - len(grma_id_flat) < 0:
        err_intersec = 1
    return err_intersec


def calc_ther_mult_ops(self, **args):
    """
    MACRO for multiple thermal analysis
    """
    args = _F(args)

    MODELE = args.get("MODELE")
    CARA_ELEM = args.get("CARA_ELEM")
    CHAM_MATER = args.get("CHAM_MATER")
    CHAR_THER_GLOBAL = args.get("CHAR_THER_GLOBAL")
    PARM_THETA = args.get("PARM_THETA")
    CAS_CHARGE = args.get("CAS_CHARGE")
    ECHANGE_UNIT = args.get("ECHANGE_UNIT")

    CONVERGENCE = args.get("CONVERGENCE")
    SOLVEUR = args.get("SOLVEUR")
    NEWTON = args.get("NEWTON")

    # ------------------------------------------------
    #        Resolution
    # ------------------------------------------------
    # ------------------------------------ Mesh verification ---------------------------------
    # if mesh is quadratic, raise an alarm about the possibility of getting false results
    mesh = MODELE.getMesh()
    if mesh.isQuadratic():
        UTMESS("A", "CALCTHERMULT_1", valk=mesh.getName())

    # ------------------------------------ ECHANGE_UNIT group_ma verification ---------------------------------
    # if elements are common between two case of ECHANGE_UNIT, raise an error
    if ECHANGE_UNIT is not None:
        err_surf_intersec = check_intersection(mesh, ECHANGE_UNIT, "GROUP_MA_SURF")
        err_volu_intersec = check_intersection(mesh, ECHANGE_UNIT, "GROUP_MA_VOLU")

        err_surf_intersec = MPI.ASTER_COMM_WORLD.allreduce(err_surf_intersec, MPI.MAX)
        err_volu_intersec = MPI.ASTER_COMM_WORLD.allreduce(err_volu_intersec, MPI.MAX)

        if err_surf_intersec > 0 or err_volu_intersec > 0:
            UTMESS("F", "CALCTHERMULT_2")

    # ------------------------------------ Thermal resolution ---------------------------------
    ther_dict = ThermalResultDict()

    fonction_zero = DEFI_FONCTION(
        NOM_PARA="INST", VALE=(0.0, 0.0, 1.0, 0.0), PROL_DROITE="CONSTANT"
    )

    # common thermal load
    common_charge = []
    if CHAR_THER_GLOBAL is not None:
        for charge in CHAR_THER_GLOBAL:
            common_charge.append({"CHARGE": charge})

    # Classical loading
    if CAS_CHARGE is not None:

        for cas in CAS_CHARGE:
            case_charge = common_charge.copy()

            if cas["CHARGE"] is not None:
                case_charge.append({"CHARGE": cas["CHARGE"]})

                ther_dict[cas["NOM_CAS"]] = THER_NON_LINE(
                    CHAM_MATER=CHAM_MATER,
                    CARA_ELEM=CARA_ELEM,
                    EXCIT=case_charge,
                    INCREMENT=_F(LIST_INST=cas["LIST_INST"]),
                    ETAT_INIT=_F(VALE=0),
                    SCHEMA_TEMPS=_F(SCHEMA="THETA", THETA=PARM_THETA),
                    MODELE=MODELE,
                    CONVERGENCE=CONVERGENCE,
                    SOLVEUR=SOLVEUR,
                    NEWTON=NEWTON,
                    METHODE="NEWTON",
                )

    # Echange unit loading
    elif ECHANGE_UNIT is not None:

        for cas in ECHANGE_UNIT:

            case_charge = common_charge.copy()

            fonction_choc = DEFI_FONCTION(
                NOM_PARA="INST", VALE=(0.0, 0.0, cas["DUREE_CHOC"], 1.0), PROL_DROITE="CONSTANT"
            )

            if cas["GROUP_MA_SURF"]:
                coefh = DEFI_CONSTANTE(VALE=cas["COEF_H_SURF"])
                charge = AFFE_CHAR_THER_F(
                    MODELE=MODELE,
                    ECHANGE=_F(COEF_H=coefh, GROUP_MA=cas["GROUP_MA_SURF"], TEMP_EXT=fonction_choc),
                )

                case_charge.append({"CHARGE": charge})

            if cas["GROUP_MA_VOLU"]:

                coef_vol = cas["COEF_H_VOLU"]

                Tf_vol = CALC_FONCTION(
                    COMB=_F(COEF=coef_vol, FONCTION=fonction_choc),
                    NOM_PARA_FONC="INST",
                    PROL_DROITE="CONSTANT",
                    PROL_GAUCHE="CONSTANT",
                )

                Tm_vol = DEFI_FONCTION(
                    NOM_PARA="TEMP",
                    PROL_DROITE="LINEAIRE",
                    PROL_GAUCHE="LINEAIRE",
                    VALE=(0.0, 0.0, 1.0, -coef_vol),
                )

                charge = AFFE_CHAR_THER_F(
                    MODELE=MODELE,
                    SOURCE=(_F(GROUP_MA=cas["GROUP_MA_VOLU"], SOUR=Tf_vol)),
                    SOUR_NL=(_F(GROUP_MA=cas["GROUP_MA_VOLU"], SOUR=Tm_vol)),
                )

                case_charge.append({"CHARGE": charge})

            # on other group_ma temperature has to be zero
            for other_cas in ECHANGE_UNIT:
                if other_cas["NOM_CAS"] != cas["NOM_CAS"]:
                    if other_cas.get("GROUP_MA_SURF") is not None:
                        coefh = DEFI_CONSTANTE(VALE=other_cas["COEF_H_SURF"])
                        charge = AFFE_CHAR_THER_F(
                            MODELE=MODELE,
                            ECHANGE=_F(
                                COEF_H=coefh,
                                GROUP_MA=other_cas["GROUP_MA_SURF"],
                                TEMP_EXT=fonction_zero,
                            ),
                        )

                        case_charge.append({"CHARGE": charge})

                    if other_cas.get("GROUP_MA_VOLU") is not None:
                        coef_vol = other_cas["COEF_H_VOLU"]

                        Tm_vol = DEFI_FONCTION(
                            NOM_PARA="TEMP",
                            PROL_DROITE="LINEAIRE",
                            PROL_GAUCHE="LINEAIRE",
                            VALE=(0.0, 0.0, 1.0, -coef_vol),
                        )

                        charge = AFFE_CHAR_THER_F(
                            MODELE=MODELE,
                            SOUR_NL=(_F(GROUP_MA=other_cas["GROUP_MA_VOLU"], SOUR=Tm_vol),),
                        )

                        case_charge.append({"CHARGE": charge})

            # thermal resolution
            ther_dict[cas["NOM_CAS"]] = THER_NON_LINE(
                CHAM_MATER=CHAM_MATER,
                CARA_ELEM=CARA_ELEM,
                EXCIT=case_charge,
                INCREMENT=_F(LIST_INST=cas["LIST_INST"]),
                ETAT_INIT=_F(VALE=0),
                SCHEMA_TEMPS=_F(SCHEMA="THETA", THETA=PARM_THETA),
                MODELE=MODELE,
                CONVERGENCE=CONVERGENCE,
                SOLVEUR=SOLVEUR,
                NEWTON=NEWTON,
                METHODE="NEWTON",
            )
    return ther_dict
