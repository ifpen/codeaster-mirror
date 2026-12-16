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
Le point %(i1)d de coordonnées (%(r1)g, %(r2)g, %(r3)g) n'a été localisé dans aucune maille
du modèle (distance maximale : %(r4)g).

Conseil :
Vérifiez les coordonnées du point ou augmentez DISTANCE_MAX.
"""
    ),
    2: _(
        """
Le point %(i1)d est localisé dans plusieurs (%(i2)d) sous-domaines du calcul distribué.
Les valeurs retenues sont celles du sous-domaine de rang le plus élevé, ce qui peut avoir une
influence sur les valeurs interpolées.

Conseil :
Vous pouvez sauvegarder le résultat dans un fichier unique puis le recharger en séquentiel.
"""
    ),
    3: _(
        """
Les points ont %(i1)d coordonnées alors que le maillage du modèle est de dimension %(i2)d.
"""
    ),
    4: _(
        """
Le champ %(k1)s n'est pas un champ aux noeuds dans le résultat %(k2)s ou n'existe pas pour les
numéros d'ordre demandés.
"""
    ),
    5: _(
        """
Aucun numéro d'ordre du résultat %(k1)s ne correspond aux critères de sélection.
"""
    ),
    6: _(
        """
Le résultat %(k1)s ne contient pas de modèle et son maillage est parallèle : la localisation
des points nécessite un modèle. Renseignez le mot-clé MODELE.
"""
    ),
    7: _(
        """
Le mot-clé POINT attend un tableau ou une liste de listes de réels, une ligne par point,
tous les points ayant le même nombre de coordonnées.
"""
    ),
}
