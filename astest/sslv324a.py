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

"""Auxiliary functions of the tests sslv324a, sslv324b and sslv324c."""

import numpy as np

from code_aster import CA


def nodalValues(resu, fieldName):
    """Values of a nodal field, displacement restricted to DX, DY, DZ: with Lagrange
    multipliers, LIAISON_MASSIF adds the components LAGS_* to the displacement field."""
    field = resu.getField(fieldName, 1).toSimpleFieldOnNodes()
    values = np.array(field.getValues()[0])
    if fieldName == "DEPL":
        cmps = list(field.getComponents())
        values = values[:, [cmps.index(cmp) for cmp in ("DX", "DY", "DZ")]]
    return values


def maxDiff(val, ref):
    """Maximum absolute difference between two arrays of the same shape (0 if empty)."""
    val = np.asarray(val)
    ref = np.asarray(ref)
    assert val.shape == ref.shape, (val.shape, ref.shape)
    return float(np.max(np.abs(val - ref))) if val.size else 0.0


def nodeMapping(meshRef, mesh):
    """Index of the node of meshRef that has the same coordinates as each node of mesh."""
    coorRef = np.array(meshRef.getCoordinates().getValues()).reshape((-1, 3))
    coor = np.array(mesh.getCoordinates().getValues()).reshape((-1, 3))
    refId = {tuple(xyz): nId for nId, xyz in enumerate(np.round(coorRef, 9))}
    return np.array([refId[tuple(xyz)] for xyz in np.round(coor, 9)])


def testFused(test, resuSeq, resuFus, seqToFused, atolDepl, atolSief, label):
    """Matching meshes: the linked result must be equal to the fused one."""
    deplFus = nodalValues(resuFus, "DEPL")
    deplSeq = nodalValues(resuSeq, "DEPL")

    # both sides of the interface must have the displacement of the fused node
    test.assertLessEqual(maxDiff(deplSeq, deplFus[seqToFused]), atolDepl, f"{label}: DEPL")

    # stresses at Gauss points, cell by cell, including the cells along the interface
    # (values of the volume cells, which are numbered in the same order in both meshes)
    siefFus = resuFus.getField("SIEF_ELGA", 1).toSimpleFieldOnCells().getValues()[0]
    siefSeq = resuSeq.getField("SIEF_ELGA", 1).toSimpleFieldOnCells().getValues()[0]
    test.assertLessEqual(maxDiff(siefSeq, siefFus), atolSief, f"{label}: SIEF_ELGA")


def meanDZ(resu, mesh, group):
    """Mean vertical displacement of the nodes of a group of cells."""
    nodes = mesh.getNodesFromCells(group)
    return nodalValues(resu, "DEPL")[nodes, 2].mean()


def testMeanDZ(test, resuSeq, meshSeq, resuFus, meshFus, group, rtol, label):
    """Non-matching meshes: relative difference of the mean DZ on a group of cells."""
    dzRef = meanDZ(resuFus, meshFus, group)
    dzSeq = meanDZ(resuSeq, meshSeq, group)
    test.assertLessEqual(abs(dzSeq - dzRef) / abs(dzRef), rtol, f"{label}: mean DZ on {group}")


def testField(test, resuSeq, resuPar, meshPar, fieldName, atol, label, ownedOnly=False):
    """Compare a nodal field of a parallel result to the sequential one on the local nodes."""
    valPar = nodalValues(resuPar, fieldName)
    valSeq = nodalValues(resuSeq, fieldName)

    # values of the sequential field on the nodes of the local subdomain
    valSeqExtr = valSeq[meshPar.getLocalToGlobalNodeIds()]

    if ownedOnly:
        # nodal values smoothed from cells (SIEF_NOEU) are only complete on the owned nodes,
        # ghost nodes do not have all their neighbouring cells
        rank = CA.MPI.ASTER_COMM_WORLD.Get_rank()
        owned = np.array(meshPar.getNodesOwner()) == rank
        valSeqExtr = valSeqExtr[owned]
        valPar = valPar[owned]

    test.assertLessEqual(maxDiff(valPar, valSeqExtr), atol, f"{label}: {fieldName}")


def testResu(test, resuSeq, resuPar, meshPar, label, atolDepl=1e-12, atolSief=1e-8):
    """Parallel computation: same result as the sequential one."""
    testField(test, resuSeq, resuPar, meshPar, "DEPL", atolDepl, label)
    testField(test, resuSeq, resuPar, meshPar, "SIEF_NOEU", atolSief, label, ownedOnly=True)
