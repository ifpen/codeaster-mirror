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


from code_aster.Commands import *
from code_aster import CA
from code_aster.Utilities import medcoupling as MEDC


def proj_ma1(cpl, UNITE_MA, vale_noeu_proj, vale_elem_proj):
    """Run prpjection MA_SRC.

    Arguments:
        cpl (ExternalCoupling): mesh 1
    """
    ################################################################################
    # setup the simulation
    ################################################################################
    # send signal 6 (abort) to produce a traceback

    test = CA.TestCase()

    CA.init("--test", comm=cpl.MPI.ASTER_COMM_WORLD, debug=False, ERREUR=_F(ERREUR_F="ABORT"))

    # Read the  mesh - 2 cases : 1 or several procs
    if CA.MPI.ASTER_COMM_WORLD.size > 1:
        MA_SRC = LIRE_MAILLAGE(FORMAT="MED", UNITE=UNITE_MA, PARTITIONNEUR="PTSCOTCH")
    else:
        MA_SRC = LIRE_MAILLAGE(FORMAT="MED", UNITE=UNITE_MA)

    MA_SRC = MODI_MAILLAGE(reuse=MA_SRC, MAILLAGE=MA_SRC, ORIE_PEAU=_F(GROUP_MA_PEAU=("SURFACE",)))

    MO_SRC = AFFE_MODELE(
        MAILLAGE=MA_SRC, AFFE=_F(TOUT="OUI", PHENOMENE="MECANIQUE", MODELISATION="3D")
    )

    # ============================================================
    # 2) Définition de la fonction analytique f = X + Y + Z
    # ============================================================

    F_XYZ = FORMULE(NOM_PARA=("X", "Y", "Z"), VALE="X + Y + Z")

    CHXN_SRC = CREA_CHAMP(
        OPERATION="EXTR", TYPE_CHAM="NOEU_GEOM_R", NOM_CHAM="GEOMETRIE", MAILLAGE=MA_SRC, INFO=1
    )

    CHAM_F_SRC = CREA_CHAMP(
        OPERATION="AFFE",
        TYPE_CHAM="NOEU_NEUT_F",
        MAILLAGE=MA_SRC,
        AFFE=_F(TOUT="OUI", NOM_CMP="X1", VALE_F=F_XYZ),
    )

    # ============================================================
    # 3) Création du CHAM_NOEU sur le maillage source
    #    (champ scalaire par élément)
    # ============================================================

    CHAM_NOEU_SRC = CREA_CHAMP(
        TYPE_CHAM="NOEU_NEUT_R", OPERATION="EVAL", CHAM_F=CHAM_F_SRC, CHAM_PARA=CHXN_SRC
    )

    # workaround - use PRES to make NOEU->ELEM
    CHAM_ELEM_SRC = CHAM_NOEU_SRC.asPhysicalQuantity("PRES_R", {"X1": "PRES"}).toFieldOnCells(
        MO_SRC.getFiniteElementDescriptor(), "ELEM"
    )

    # ============================================================
    # 4) Projection du champ ELEM entre maillages disjoints
    # ============================================================

    cpl.setup(
        interface=(MA_SRC, ["SURFACE"]),
        input_fields=[("NEUT_NOEU_DS", ["X1"], "NODES_FE"), ("PRES_ELEM_DS", ["PRES"], "CELLS")],
        output_fields=[("NEUT_NOEU_SD", ["X1"], "NODES_FE"), ("PRES_ELEM_SD", ["PRES"], "CELLS")],
    )

    # pfield = cpl._medcpl.get_field("PRES_ELEM_DS")
    # pfield.setNature(MEDC.ExtensiveMaximum)
    # pfield = cpl._medcpl.get_field("PRES_ELEM_SD")
    # pfield.setNature(MEDC.ExtensiveMaximum)

    cpl._medcpl.set_field("NEUT_NOEU_SD", CHAM_NOEU_SRC)
    cpl._medcpl.set_field("PRES_ELEM_SD", CHAM_ELEM_SRC)

    cpl.send_output_fields()

    cpl.recv_input_fields()

    cham_noeu_medc = cpl._medcpl.get_field("NEUT_NOEU_DS")
    CHAM_NOEU_PROJ = cpl._medcpl.import_field(cham_noeu_medc, "NEUT_R", "NEUT")
    cham_elem_medc = cpl._medcpl.get_field("PRES_ELEM_DS")
    CHAM_ELEM_PROJ = cpl._medcpl.import_field(cham_elem_medc, "PRES_R", "PRES", MO_SRC)

    # ============================================================
    # 6) Calcul de l'intégrale
    # ============================================================

    RESU_NOEU_SRC = POST_ELEM(
        CHAM_GD=CHAM_NOEU_SRC, INTEGRALE=_F(TYPE_MAILLE="2D", NOM_CMP="X1"), MODELE=MO_SRC
    )

    RESU_ELEM_SRC = POST_ELEM(
        CHAM_GD=CHAM_ELEM_SRC,
        INTEGRALE=_F(TYPE_MAILLE="2D", NOM_CMP="PRES", DEJA_INTEGRE="NON"),
        MODELE=MO_SRC,
    )

    RESU_NOEU_PROJ = POST_ELEM(
        CHAM_GD=CHAM_NOEU_PROJ, INTEGRALE=_F(TYPE_MAILLE="2D", NOM_CMP="X1"), MODELE=MO_SRC
    )

    RESU_ELEM_PROJ = POST_ELEM(
        CHAM_GD=CHAM_ELEM_PROJ,
        INTEGRALE=_F(TYPE_MAILLE="2D", NOM_CMP="PRES", DEJA_INTEGRE="NON"),
        MODELE=MO_SRC,
    )

    # ============================================================
    # 7) Impression de la norme globale
    # ============================================================

    IMPR_TABLE(TABLE=RESU_NOEU_SRC, UNITE=6)

    # nook on reference values
    TEST_TABLE(TABLE=RESU_NOEU_SRC, NOM_PARA="INTE_X1", VALE_CALC=6115.716563899579)
    # different of zzzz217a since projection is a bit different
    TEST_TABLE(TABLE=RESU_NOEU_PROJ, NOM_PARA="INTE_X1", VALE_CALC=vale_noeu_proj)
    TEST_TABLE(TABLE=RESU_ELEM_SRC, NOM_PARA="INTE_PRES", VALE_CALC=6115.716563899578)
    TEST_TABLE(TABLE=RESU_ELEM_PROJ, NOM_PARA="INTE_PRES", VALE_CALC=vale_elem_proj)

    ################################################################################
    # Finalize the coupled study
    ################################################################################
    cpl.finalize()

    test.printSummary()

    CA.close()
