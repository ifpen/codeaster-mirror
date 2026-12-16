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

from ..Commons import *
from ..Language.DataStructure import *
from ..Language.Syntax import *


def proj_point_prod(self, RESULTAT, **args):
    if args.get("__all__"):
        return (evol_elas, evol_noli, evol_ther)

    if AsType(RESULTAT) is not None:
        return AsType(RESULTAT)
    raise CataError("type de concept resultat non prevu")


PROJ_POINT = MACRO(
    nom="PROJ_POINT",
    op=OPS("code_aster.MacroCommands.proj_point_ops.proj_point_ops"),
    sd_prod=proj_point_prod,
    reentrant="n",
    fr=tr("Projeter les champs aux noeuds d'un résultat sur une liste de points"),
    regles=(EXCLUS("TOUT_ORDRE", "NUME_ORDRE", "LIST_ORDRE", "INST", "LIST_INST"),),
    RESULTAT=SIMP(statut="o", typ=(evol_elas, evol_noli, evol_ther)),
    MODELE=SIMP(statut="f", typ=modele_sdaster),
    NOM_CHAM=SIMP(statut="o", typ="TXM", validators=NoRepeat(), max="**", into=C_NOM_CHAM_INTO()),
    POINT=SIMP(statut="o", typ=not_checked, max="**"),
    TOUT_ORDRE=SIMP(statut="f", typ="TXM", into=("OUI",)),
    NUME_ORDRE=SIMP(statut="f", typ="I", validators=NoRepeat(), max="**"),
    LIST_ORDRE=SIMP(statut="f", typ=listis_sdaster),
    INST=SIMP(statut="f", typ="R", validators=NoRepeat(), max="**"),
    LIST_INST=SIMP(statut="f", typ=listr8_sdaster),
    b_acce_reel=BLOC(
        condition="""(exists("INST"))or(exists("LIST_INST"))""",
        CRITERE=SIMP(statut="f", typ="TXM", defaut="RELATIF", into=("RELATIF", "ABSOLU")),
        b_prec_rela=BLOC(
            condition="""(equal_to("CRITERE", 'RELATIF'))""",
            PRECISION=SIMP(statut="f", typ="R", defaut=1.0e-6),
        ),
        b_prec_abso=BLOC(
            condition="""(equal_to("CRITERE", 'ABSOLU'))""", PRECISION=SIMP(statut="o", typ="R")
        ),
    ),
    DISTANCE_MAX=SIMP(statut="f", typ="R", defaut=1.0e-6, val_min=0.0),
    INFO=SIMP(statut="f", typ="I", defaut=1, into=(1, 2)),
)
