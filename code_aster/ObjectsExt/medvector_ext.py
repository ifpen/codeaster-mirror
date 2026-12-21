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
:py:class:`MedVector` --- Interface to Med vector
*************************************************
"""

from .. import _core
from ..Objects import MedVector
from ..Utilities import deprecate, injector


@injector(MedVector)
class ExtendedMedVector:
    def toNumpy(self):
        """Returns the vector values as numpy arrays.

        Returns:
            ndarray (float): read-only values.
        """
        return _core._medVectorToNumpy(self)

    def getValues(self):
        deprecate("getValues", 3, help="Use 'toNumpy()' instead.", level=3)
        return self.toNumpy()
