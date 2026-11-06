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

from ..Utilities import _

cata_msg = {
    1: _(
        """
Le nom de cas %(k1)s n'est pas unique dans la commande CALC_MECA_MULT.\n
Si vous utilisez un concept qui contient plusieurs résultats thermiques (provenant par exemple de CALC_THER_MULT), 
vérifiez qu'il n'y a pas de doublon dans les noms de cas utilisés.
"""
    ),
    2: _(
        """
En l'absence de champ thermique (mot-clés EVOL_THER_GLOBAL ou EVOL_THER) il est nécessaire de renseigner une liste d'instants de calcul (mots-clés LIST_INST_GLOBAL ou LIST_INST).
"""
    ),
    3: _(
        """
Le mot-clé VALE_REF est obligatoire en présence du mot-clé EVOL_THER et en l'absence du mot-clé VALE_REF_GLOBAL.
"""
    ),
}
