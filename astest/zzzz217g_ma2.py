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


def proj_ma2(cpl, UNITE_MA):
    """Run prpjection MA_TRG.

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
        MA_TRG = LIRE_MAILLAGE(FORMAT="MED", UNITE=UNITE_MA, PARTITIONNEUR="PTSCOTCH")
    else:
        MA_TRG = LIRE_MAILLAGE(FORMAT="MED", UNITE=UNITE_MA)

    MA_TRG = MODI_MAILLAGE(
        reuse=MA_TRG,
        MAILLAGE=MA_TRG,
        ORIE_PEAU=_F(GROUP_MA_PEAU=("Face2", "Face3", "Face4", "Face5", "Face6")),
    )

    cpl.setup(
        interface=(MA_TRG, ["Face2", "Face3", "Face4", "Face5", "Face6"]),
        input_fields=[("PRES_NOEU", ["PRES"], "NODES_FE")],
        output_fields=[],
    )

    MA_CPL = cpl._medcpl.mesh_interf

    # ============================================================
    # 2) Définition de la fonction analytique f = X + Y + Z
    # ============================================================

    F_XYZ = FORMULE(VALE="1.E-4*(X+Y+Z)", NOM_PARA=["X", "Y", "Z", "INST"])

    CHXN_TRG = CREA_CHAMP(
        OPERATION="EXTR", TYPE_CHAM="NOEU_GEOM_R", NOM_CHAM="GEOMETRIE", MAILLAGE=MA_CPL, INFO=1
    )

    CHAM_F_TRG = CREA_CHAMP(
        OPERATION="AFFE",
        TYPE_CHAM="NOEU_NEUT_F",
        MAILLAGE=MA_CPL,
        AFFE=_F(TOUT="OUI", NOM_CMP="X1", VALE_F=F_XYZ),
    )

    # ============================================================
    # 3) Création du CHAM_NOEU sur le maillage source
    #    (champ scalaire par élément)
    # ============================================================

    CHAM_NOEU_TRG = CREA_CHAMP(
        TYPE_CHAM="NOEU_NEUT_R", OPERATION="EVAL", CHAM_F=CHAM_F_TRG, CHAM_PARA=CHXN_TRG
    )

    pres_ref = CREA_CHAMP(
        OPERATION="ASSE",
        TYPE_CHAM="NOEU_PRES_R",
        MAILLAGE=MA_CPL,
        ASSE=_F(TOUT="OUI", CHAM_GD=CHAM_NOEU_TRG, NOM_CMP=("X1",), NOM_CMP_RESU=("PRES",)),
    )
    # ============================================================
    # 4) Projection du champ ELEM entre maillages disjoints
    # ============================================================

    cpl.recv_input_fields()

    pres_mc = cpl._medcpl.get_field("PRES_NOEU")
    internal_desc = "-".join(("PRES_R", "PRES_NOEU"))
    pres_mc.setDescription(internal_desc)
    spres = cpl._medcpl._medcfield2aster(pres_mc)

    # ============================================================
    # 6) Calcul de l'intégrale
    # ============================================================

    test.assertAlmostEqual(pres_ref.norm("NORM_1"), 8.82092802847896)
    test.assertAlmostEqual(spres.norm("NORM_1"), pres_ref.norm("NORM_1"))

    ################################################################################
    # Finalize the coupled study
    ################################################################################
    cpl.finalize()

    test.printSummary()

    CA.close()
