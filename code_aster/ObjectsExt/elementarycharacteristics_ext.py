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

"""
:py:class:`ElementaryCharacteristics` --- Assignment of elementary characteristics
**********************************************************************************
"""

import aster
import libaster
from libaster import ElementaryCharacteristics

from ..Utilities import injector


@injector(ElementaryCharacteristics)
class ExtendedElementaryCharacteristics:
    cata_sdj = "SD.sd_cara_elem.sd_cara_elem"

    def __getinitargs__(self):
        """Returns the argument required to reinitialize a
        ElementaryCharacteristics object during unpickling.
        """
        return (self.getName(), self.getModel())

    def getSubPointsCoordinates(self, localization="ELGA", cells=None):
        """Return the positions of the points and of the sub-points of the elements.

        The sub-points are placed with the elementary characteristics: thickness, offset
        and orientation of shells (layers from the bottom to the top along the normal of
        the cell), fibers of beams, layers and sectors of pipes.

        Arguments:
            localization (str): "ELGA" for the Gauss points and sub-points (option
                COOR_ELGA), "ELNO" for the sub-points at the nodes of the cells, where
                the ELNO fields are defined (extrapolated from the Gauss points sub-point
                by sub-point, as the ELNO fields).
            cells (list[int], optional): code_aster ids (1-based) of the cells, all the
                cells of the model by default. All their elements must compute COOR_ELGA
                (the elements of boundaries do not).

        Returns:
            SimpleFieldOnCellsReal: The positions, components X, Y, Z and W (integration
            weight, meaningless for "ELNO").
        """
        model = self.getModel()
        fed = model.getFiniteElementDescriptor()
        if cells is not None:
            fed = fed.restrict([cell - 1 for cell in cells])
        return libaster.getSubPointsCoordinates(model, fed, self, localization)
