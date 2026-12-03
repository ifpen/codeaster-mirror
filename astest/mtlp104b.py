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

import numpy
import math
from code_aster.Commands import *
from code_aster import CA

####################################################################################################
#
#### Paramètres
#
####################################################################################################

# parametres du modele (cf note EC2M RAP-EDF-CQN02549CE2_05/12/09)
bainCoefB = 0.064380728515158
bainCoefN = 0.216028726635953
#
b_martensite = 0.22414091
n_martensite = 0.14349531
#
R = 2.0
delta_H = 100000.0
C0 = (math.log(10) * R) / delta_H

ac3 = 802.60
tempTemperingBegin = 700.0
tempTemperingEnd = 550.0
tempHold = 610.0

####################################################################################################
#
#### Calcul
#
####################################################################################################

CA.init("--test")

test = CA.TestCase()

# Get mesh
meshMeca = LIRE_MAILLAGE(FORMAT="MED")

# Material
INCLUDE(UNITE=12)

materialField = AFFE_MATERIAU(MAILLAGE=meshMeca, AFFE=(_F(TOUT="OUI", MATER=steel),))

# FE model
thermalModel = AFFE_MODELE(
    MAILLAGE=meshMeca, AFFE=_F(TOUT="OUI", PHENOMENE="THERMIQUE", MODELISATION=("3D",))
)

# Création artificielle d'un résultat thermique
temp0 = 20.0
temp1 = 150
temp2 = tempTemperingEnd
temp3 = tempTemperingBegin

fieldTemp0 = CREA_CHAMP(
    TYPE_CHAM="NOEU_TEMP_R",
    OPERATION="AFFE",
    MAILLAGE=meshMeca,
    AFFE=_F(TOUT="OUI", NOM_CMP=("TEMP"), VALE=(temp0)),
)
fieldTemp1 = CREA_CHAMP(
    TYPE_CHAM="NOEU_TEMP_R",
    OPERATION="AFFE",
    MAILLAGE=meshMeca,
    AFFE=_F(TOUT="OUI", NOM_CMP=("TEMP"), VALE=(temp1,)),
)

fieldTemp2 = CREA_CHAMP(
    TYPE_CHAM="NOEU_TEMP_R",
    OPERATION="AFFE",
    MAILLAGE=meshMeca,
    AFFE=_F(TOUT="OUI", NOM_CMP=("TEMP"), VALE=(temp2)),
)

fieldTemp3 = CREA_CHAMP(
    TYPE_CHAM="NOEU_TEMP_R",
    OPERATION="AFFE",
    MAILLAGE=meshMeca,
    AFFE=_F(TOUT="OUI", NOM_CMP=("TEMP"), VALE=(temp3)),
)

result = CREA_RESU(
    OPERATION="AFFE",
    TYPE_RESU="EVOL_THER",
    AFFE=(
        _F(
            NOM_CHAM="TEMP",
            CHAM_GD=fieldTemp0,
            INST=0.0,
            MODELE=thermalModel,
            CHAM_MATER=materialField,
        ),
        _F(
            NOM_CHAM="TEMP",
            CHAM_GD=fieldTemp1,
            INST=1.0,
            MODELE=thermalModel,
            CHAM_MATER=materialField,
        ),
        _F(
            NOM_CHAM="TEMP",
            CHAM_GD=fieldTemp2,
            INST=2.0,
            MODELE=thermalModel,
            CHAM_MATER=materialField,
        ),
        _F(
            NOM_CHAM="TEMP",
            CHAM_GD=fieldTemp3,
            INST=3.0,
            MODELE=thermalModel,
            CHAM_MATER=materialField,
        ),
    ),
)

########################################################################

result_reprise = CREA_RESU(
    OPERATION="AFFE",
    TYPE_RESU="EVOL_THER",
    AFFE=(
        _F(
            NOM_CHAM="TEMP",
            CHAM_GD=fieldTemp0,
            INST=4.0,
            MODELE=thermalModel,
            CHAM_MATER=materialField,
        ),
        _F(
            NOM_CHAM="TEMP",
            CHAM_GD=fieldTemp1,
            INST=5.0,
            MODELE=thermalModel,
            CHAM_MATER=materialField,
        ),
        _F(
            NOM_CHAM="TEMP",
            CHAM_GD=fieldTemp2,
            INST=6.0,
            MODELE=thermalModel,
            CHAM_MATER=materialField,
        ),
        _F(
            NOM_CHAM="TEMP",
            CHAM_GD=fieldTemp3,
            INST=7.0,
            MODELE=thermalModel,
            CHAM_MATER=materialField,
        ),
    ),
)

L_inst0 = result.getAccessParameters()["INST"]

####################################################################################################
#
#### Calcul métallurgique avec revenu
#
####################################################################################################
PHASINIT = CREA_CHAMP(
    TYPE_CHAM="CART_VAR2_R",
    OPERATION="AFFE",
    MAILLAGE=meshMeca,
    AFFE=_F(
        TOUT="OUI",
        NOM_CMP=("V1", "V2", "V3", "V4", "V5", "V6", "V7"),
        VALE=(0.7, 0.0, 0.3, 0.0, 0.0, 1.0, 10.0),
    ),
)
####################################################################################
#                     CALCUL MÉTALLURGIQUE SUR TOUS LES INSTANTS
####################################################################################
# 1 - CALC_META() sur tout les instants (0.0 à 7.0)
result_full = CREA_RESU(
    OPERATION="AFFE",
    TYPE_RESU="EVOL_THER",
    AFFE=[
        _F(
            NOM_CHAM="TEMP",
            CHAM_GD=field,
            INST=float(i),
            MODELE=thermalModel,
            CHAM_MATER=materialField,
        )
        for i, field in enumerate([fieldTemp0, fieldTemp1, fieldTemp2, fieldTemp3] * 2)
    ],
)
#
result_full = CALC_META(
    reuse=result_full,
    RESULTAT=result_full,
    MODELE=thermalModel,
    CHAM_MATER=materialField,
    ETAT_INIT=_F(META_INIT_ELNO=PHASINIT),
    COMPORTEMENT=_F(RELATION="ACIER", TOUT="OUI", LOI_META="WAECKEL"),
    REVENU=_F(RELATION="ACIER_REVENU", TOUT="OUI", LOI_META="JMA"),
    OPTION=("META_ELNO", "DURT_ELNO"),
)

####################################################################################
#                           CALCUL MÉTALLURGIQUE AVEC REPRISE
####################################################################################
# 2 - CALC_META() de 0.0 à 3.0
#     Reprise de 3.0 à 7.0
#     Vérification du résultat vis-à-vis de 1
#
# V1 : FERRITE
# V2 : PERLITE
# V3 : BAINITE
# V4 : BAIN_REVENU
# V5 : MARTENSITE
# V6 : MARTENSITE_REVEN
# V7 : AUSTENITE
# V8 : SUMCOLD
# V9 : TAILLE_GRAIN
# V10 : TEMP
# V11 : TEMP_MARTENSITE
# V12 : CYCL_THER
#
# Calcul métallurgique de 0.0 à 3.0
result = CALC_META(
    reuse=result,
    MODELE=thermalModel,
    CHAM_MATER=materialField,
    RESULTAT=result,
    ETAT_INIT=_F(META_INIT_ELNO=PHASINIT),
    COMPORTEMENT=_F(RELATION="ACIER", TOUT="OUI", LOI_META="WAECKEL"),
    REVENU=_F(RELATION="ACIER_REVENU", TOUT="OUI", LOI_META="JMA"),
    OPTION=("META_ELNO", "DURT_ELNO"),
)

# Prépartion de l'état initial du prochain CALC_META()
tempField0 = result.getField("TEMP", para="INST", value=2.0)
metaField0 = result.getField("META_ELNO", para="INST", value=2.0)

result_reprise0 = CREA_RESU(
    OPERATION="AFFE",
    TYPE_RESU="EVOL_THER",
    AFFE=_F(CHAM_GD=tempField0, MODELE=thermalModel, INST=2.0, NOM_CHAM="TEMP"),
)
result_reprise0 = CREA_RESU(
    reuse=result_reprise0,
    RESULTAT=result_reprise0,
    OPERATION="AFFE",
    TYPE_RESU="EVOL_THER",
    AFFE=_F(CHAM_GD=metaField0, MODELE=thermalModel, INST=2.0, NOM_CHAM="META_ELNO"),
)

tempField1 = result.getField("TEMP", para="INST", value=3.0)
metaField1 = result.getField("META_ELNO", para="INST", value=3.0)
result_reprise1 = CREA_RESU(
    OPERATION="AFFE",
    TYPE_RESU="EVOL_THER",
    AFFE=_F(CHAM_GD=tempField1, MODELE=thermalModel, INST=3.0, NOM_CHAM="TEMP"),
)
result_reprise1 = CREA_RESU(
    reuse=result_reprise1,
    RESULTAT=result_reprise1,
    OPERATION="AFFE",
    TYPE_RESU="EVOL_THER",
    AFFE=_F(CHAM_GD=metaField1, MODELE=thermalModel, INST=3.0, NOM_CHAM="META_ELNO"),
)
#
# Creation d'un resultat pour la reprise avec CALC_META(), resultat contenant les instants 2.0 et 3.0
result_restart = CREA_RESU(
    OPERATION="ASSE",
    TYPE_RESU="EVOL_THER",
    ASSE=(_F(RESULTAT=result_reprise0), _F(RESULTAT=result_reprise1), _F(RESULTAT=result_reprise)),
)
#
# Reprise de 3.0 à 7.0
result_restart = CALC_META(
    reuse=result_restart,
    RESULTAT=result_restart,
    MODELE=thermalModel,
    CHAM_MATER=materialField,
    ETAT_INIT=_F(EVOL_THER=result_restart, INST_INIT=3.0),
    COMPORTEMENT=_F(RELATION="ACIER", TOUT="OUI", LOI_META="WAECKEL"),
    REVENU=_F(RELATION="ACIER_REVENU", TOUT="OUI", LOI_META="JMA"),
    OPTION=("META_ELNO", "DURT_ELNO"),
)
#
####################################################################################
#                                   Vérification
####################################################################################
phases_restart = result_restart.getField("META_ELNO", para="INST", value=7.0)
phases_full = result_full.getField("META_ELNO", para="INST", value=7.0)
#
# Pour la reprise
#
l_V1_restart = phases_restart.getValuesWithDescription("V1")[0]
value_V1_restart = l_V1_restart[1]
#
l_V2_restart = phases_restart.getValuesWithDescription("V2")[0]
value_V2_restart = l_V2_restart[1]
#
l_V3_restart = phases_restart.getValuesWithDescription("V3")[0]
value_V3_restart = l_V3_restart[1]
#
l_V4_restart = phases_restart.getValuesWithDescription("V4")[0]
value_V4_restart = l_V4_restart[1]
#
l_V5_restart = phases_restart.getValuesWithDescription("V5")[0]
value_V5_restart = l_V5_restart[1]
#
l_V6_restart = phases_restart.getValuesWithDescription("V6")[0]
value_V6_restart = l_V6_restart[1]
#
l_V7_restart = phases_restart.getValuesWithDescription("V7")[0]
value_V7_restart = l_V7_restart[1]
#
l_V8_restart = phases_restart.getValuesWithDescription("V8")[0]
value_V8_restart = l_V8_restart[1]
#
l_V9_restart = phases_restart.getValuesWithDescription("V9")[0]
value_V9_restart = l_V9_restart[1]
#
l_V10_restart = phases_restart.getValuesWithDescription("V10")[0]
value_V10_restart = l_V10_restart[1]
#
l_V11_restart = phases_restart.getValuesWithDescription("V11")[0]
value_V11_restart = l_V11_restart[1]
#
l_V12_restart = phases_restart.getValuesWithDescription("V12")[0]
value_V12_restart = l_V12_restart[1]
#
# Pour le calcul entier
#
l_V1_full = phases_full.getValuesWithDescription("V1")[0]
value_V1_full = l_V1_full[1]
#
l_V2_full = phases_full.getValuesWithDescription("V2")[0]
value_V2_full = l_V2_full[1]
#
l_V3_full = phases_full.getValuesWithDescription("V3")[0]
value_V3_full = l_V3_full[1]
#
l_V4_full = phases_full.getValuesWithDescription("V4")[0]
value_V4_full = l_V4_full[1]
#
l_V5_full = phases_full.getValuesWithDescription("V5")[0]
value_V5_full = l_V5_full[1]
#
l_V6_full = phases_full.getValuesWithDescription("V6")[0]
value_V6_full = l_V6_full[1]
#
l_V7_full = phases_full.getValuesWithDescription("V7")[0]
value_V7_full = l_V7_full[1]
#
l_V8_full = phases_full.getValuesWithDescription("V8")[0]
value_V8_full = l_V8_full[1]
#
l_V9_full = phases_full.getValuesWithDescription("V9")[0]
value_V9_full = l_V9_full[1]
#
l_V10_full = phases_full.getValuesWithDescription("V10")[0]
value_V10_full = l_V10_full[1]
#
l_V11_full = phases_full.getValuesWithDescription("V11")[0]
value_V11_full = l_V11_full[1]
#
l_V12_full = phases_full.getValuesWithDescription("V12")[0]
value_V12_full = l_V12_full[1]
#
#   TEST
#
test.assertEqual(abs(value_V1_restart - value_V1_full), 0.0)
test.assertEqual(abs(value_V2_restart - value_V2_full), 0.0)
test.assertEqual(abs(value_V3_restart - value_V3_full), 0.0)
test.assertEqual(abs(value_V4_restart - value_V4_full), 0.0)
test.assertEqual(abs(value_V5_restart - value_V5_full), 0.0)
test.assertEqual(abs(value_V6_restart - value_V6_full), 0.0)
test.assertEqual(abs(value_V7_restart - value_V7_full), 0.0)
test.assertEqual(abs(value_V8_restart - value_V8_full), 0.0)
test.assertEqual(abs(value_V9_restart - value_V9_full), 0.0)
test.assertEqual(abs(value_V10_restart - value_V10_full), 0.0)
test.assertEqual(abs(value_V11_restart - value_V11_full), 0.0)
test.assertEqual(abs(value_V12_restart - value_V12_full), 0.0)
#
test.printSummary()
#
####################################################################################################
#
#### Tests avec revenu
#
####################################################################################################

metaWithTempering = result_full.getField("META_ELNO", para="INST", value=L_inst0[-1])

ferriteWith = 0.7
bainiteBaseWith = 0.2700333803022067
martensiteBaseWith = 0.0
bainiteTemperWith = 0.029966619697793316
martensiteTemperWith = 0.0
austeniteWith = 0.0

TEST_RESU(
    CHAM_ELEM=(
        _F(
            CHAM_GD=metaWithTempering,
            GROUP_MA="CellToTest",
            NOM_CMP="V1",
            POINT=1,
            VALE_CALC=ferriteWith,
        ),
        _F(
            CHAM_GD=metaWithTempering,
            GROUP_MA="CellToTest",
            NOM_CMP="V3",
            POINT=1,
            VALE_CALC=bainiteBaseWith,
        ),
        _F(
            CHAM_GD=metaWithTempering,
            GROUP_MA="CellToTest",
            NOM_CMP="V3",
            POINT=2,
            VALE_CALC=bainiteBaseWith,
        ),
        _F(
            CHAM_GD=metaWithTempering,
            GROUP_MA="CellToTest",
            NOM_CMP="V3",
            POINT=3,
            VALE_CALC=bainiteBaseWith,
        ),
        _F(
            CHAM_GD=metaWithTempering,
            GROUP_MA="CellToTest",
            NOM_CMP="V3",
            POINT=4,
            VALE_CALC=bainiteBaseWith,
        ),
        _F(
            CHAM_GD=metaWithTempering,
            GROUP_MA="CellToTest",
            NOM_CMP="V3",
            POINT=5,
            VALE_CALC=bainiteBaseWith,
        ),
        _F(
            CHAM_GD=metaWithTempering,
            GROUP_MA="CellToTest",
            NOM_CMP="V3",
            POINT=6,
            VALE_CALC=bainiteBaseWith,
        ),
        _F(
            CHAM_GD=metaWithTempering,
            GROUP_MA="CellToTest",
            NOM_CMP="V3",
            POINT=7,
            VALE_CALC=bainiteBaseWith,
        ),
        _F(
            CHAM_GD=metaWithTempering,
            GROUP_MA="CellToTest",
            NOM_CMP="V3",
            POINT=8,
            VALE_CALC=bainiteBaseWith,
        ),
        _F(
            CHAM_GD=metaWithTempering,
            GROUP_MA="CellToTest",
            NOM_CMP="V5",
            POINT=1,
            VALE_CALC=martensiteBaseWith,
        ),
        _F(
            CHAM_GD=metaWithTempering,
            GROUP_MA="CellToTest",
            NOM_CMP="V7",
            POINT=1,
            VALE_CALC=austeniteWith,
        ),
        _F(
            CHAM_GD=metaWithTempering,
            GROUP_MA="CellToTest",
            NOM_CMP="V4",
            POINT=1,
            VALE_CALC=bainiteTemperWith,
        ),
        _F(
            CHAM_GD=metaWithTempering,
            GROUP_MA="CellToTest",
            NOM_CMP="V6",
            POINT=1,
            VALE_CALC=martensiteTemperWith,
        ),
    )
)

hardness = 230.0

hardnessField = result.getField("DURT_ELNO", para="INST", value=L_inst0[-1])
TEST_RESU(
    CHAM_ELEM=(
        _F(CHAM_GD=hardnessField, GROUP_MA="CellToTest", NOM_CMP="HV", POINT=1, VALE_CALC=hardness),
    )
)

FIN()
