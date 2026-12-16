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

import numpy as np

from ...Messages import ASSERT
from ...Objects import SimpleFieldOnNodesReal, ElasticResult


def createLocalPlateResult(rmanager, resuglob):
    """Create the local relocalised elastic solution of a plate on the VER mesh.

    The local result is built by combining the global (homogeneous) plate solution at point P0
    (POSITION) with the corrector fields: displacement and rotation of P0, membrane strains,
    curvatures and, for PLAQUE_CT, transverse shear forces. The VER mesh is translated to P0 if
    TRANSLATION='OUI'. The coordinate z of the VER is measured from the mid-plane.

    Arguments:
        rmanager (RelocManager): Object containing user's settings and correctors.
        resuglob (ElasticResult): The global plate solution.

    Returns:
        ElasticResult: The local elastic solution.
    """
    ASSERT(resuglob is not None)
    ASSERT(isinstance(resuglob, ElasticResult))
    ASSERT(rmanager.corr_meca is not None)

    xyz_ver = rmanager.ver_mesh.getCoordinates().toNumpy().copy()
    x, y, z = (xyz_ver - rmanager.shift).T
    zero = np.zeros(shape=x.shape)

    evol_dp0, evol_degep0, evol_efgep0 = rmanager.getP0PlateGlobalEvol(resuglob)

    indexes = rmanager.getReducedIndexes(resuglob)

    resuloc = ElasticResult()
    resuloc.allocate(len(indexes))
    shiftidx = 1
    for i, no in enumerate(indexes):
        time = resuglob.getTime(no)
        idxresu = i + shiftidx

        tp0 = rmanager.evalTP0(time)

        arrays = rmanager.getElasticPlateArrays(tp0)
        chi_11_mm, chi_22_mm, chi_12_mm, chi_11_ff, chi_22_ff, chi_12_ff, chi_31_ct, chi_23_ct = (
            arrays
        )

        dx0, dy0, dz0, drx0, dry0 = evol_dp0[no][:5]
        exx0, eyy0, exy0, kxx0, kyy0, kxy0 = evol_degep0[no][:6]
        qx0, qy0 = evol_efgep0[no][6:8]

        dot_p_rot = np.column_stack([dry0 * z, -drx0 * z, drx0 * y - dry0 * x])
        dot_p_m11 = exx0 * (np.column_stack([x, zero, zero]) + chi_11_mm)
        dot_p_m22 = eyy0 * (np.column_stack([zero, y, zero]) + chi_22_mm)
        # Le coefficient 2.0 car la déformation imposée dans CALC_MATE_HOMO est 0.5
        dot_p_m12 = 2.0 * exy0 * (np.column_stack([0.5 * y, 0.5 * x, zero]) + chi_12_mm)
        # La courbure des éléments de plaque est de signe opposé à celle de CALC_MATE_HOMO
        dot_p_f11 = kxx0 * (np.column_stack([x * z, zero, -0.5 * x * x]) - chi_11_ff)
        dot_p_f22 = kyy0 * (np.column_stack([zero, y * z, -0.5 * y * y]) - chi_22_ff)
        dot_p_f12 = (
            2.0 * kxy0 * (np.column_stack([0.5 * y * z, 0.5 * x * z, -0.5 * x * y]) - chi_12_ff)
        )
        # Le correcteur de cisaillement transverse est la réponse à un effort tranchant -1
        dot_p_c31 = -1.0 * qx0 * chi_31_ct
        dot_p_c23 = -1.0 * qy0 * chi_23_ct

        dreloc = (
            np.array([dx0, dy0, dz0])
            + dot_p_rot
            + dot_p_m11
            + dot_p_m22
            + dot_p_m12
            + dot_p_f11
            + dot_p_f22
            + dot_p_f12
            + dot_p_c31
            + dot_p_c23
        )

        sfreloc = SimpleFieldOnNodesReal(rmanager.ver_mesh, "DEPL_R", ["DX", "DY", "DZ"], True)
        values, mask = sfreloc.toNumpy()
        mask[:, :] = True
        values[:, :] = dreloc
        freloc = sfreloc.toFieldOnNodes()
        resuloc.setField(freloc, "DEPL", idxresu)
        resuloc.setTime(time, idxresu)

    return resuloc
