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
:py:mod:`mesh_builder` --- Simple mesh builder
**********************************************

The :py:mod:`mesh_builder` helps generate simple meshes (ring, square,
tube, cube). The user can indicate the geometrical sizes of the shape
and the mesh fineness using the refine parameter.

The functions are exposed as class-method in the :py:class:`Mesh` class.

"""

import math
import os
import traceback
from functools import wraps

from ..Messages import UTMESS
from ..Utilities import medcoupling as medc, Timer
from .medctoaster import MEDCouplingMeshHelper

MEDCTOL = 1.0e-12


def check_medc_error(func):
    """Decorator to highlight medcoupling exceptions as user error message."""

    @wraps(func)
    def wrapper(*args, **kwds):
        """wrapper"""
        try:
            result = func(*args, **kwds)
        except medc.InterpKernelException:
            exc = traceback.format_exc()
            UTMESS("F", "MED_41", valk=exc)
        return result

    return wrapper


@check_medc_error
def buildFromMedCouplingMesh(mesh, mcmesh, verbose=0):
    """Build mesh from medcoupling mesh.

    Arguments:
        mesh (Mesh|ParallelMesh): The Mesh object to be filled.
        mcmesh (*medcoupling.MEDFileUMesh*): The MEDCoupling mesh.
        verbose (int): Verbosity between 0 (a few details) to 2 (more verbosy).
    """
    mreader = MEDCouplingMeshHelper()
    mreader.setMedCouplingMesh(mcmesh)
    mreader.buildMesh(mesh, verbose)


@check_medc_error
def buildFromMedFile(mesh, filename, meshname=None, verbose=0):
    """Build mesh from a MED file.

    Arguments:
        mesh (Mesh|ParallelMesh|IncompleteMesh): The Mesh object to be filled.
        filename (Path|str): Path of the MED file.
        meshname (str): Name of the mesh to be read from file.
        verbose (int): Verbosity between 0 (a few details) to 2 (more verbosy).
    """
    fpath = os.fspath(filename)
    assert os.path.exists(fpath), fpath
    mesh_names = medc.GetMeshNames(fpath)
    if not meshname:
        if len(mesh_names) > 1:
            raise ValueError(f"Multiple meshes available. You must specify one among {mesh_names}.")
        meshname = mesh_names[0]
    elif meshname not in mesh_names:
        raise ValueError(f"Mesh '{meshname}' does not exist in file.")

    mreader = MEDCouplingMeshHelper()
    # un IncompleteMesh est lu par morceaux : chaque processus n'en charge qu'une partie
    mreader.readMedFile(fpath, meshname, partial=mesh.isIncomplete())
    mreader.buildMesh(mesh, verbose)


def _skin(mesh, surfaces):
    """Build the skin of a mesh whose boundary is made of the given surfaces.

    Only the cells that touch the boundary can carry a face of the skin: the faces are
    built for these cells only (about n² cells instead of the n³ cells of the mesh for a
    3D mesh). The skin is the same as the faces that belong to only one cell of the whole
    mesh, in the same order and with the same orientation.

    Arguments:
        mesh (*MEDCouplingUMesh*): The mesh.
        surfaces (list[*DataArrayInt*]): Nodes of each surface of the boundary (planes,
            cylinders...). A face of the skin lies on one of them.

    Returns:
        *MEDCouplingUMesh*: The skin, on the nodes of the mesh.
    """
    bnd_nodes = medc.DataArrayInt.BuildUnion(surfaces)
    bnd_cells = mesh.getCellIdsLyingOnNodes(bnd_nodes, False)
    faces, _, _, _, revDescIdx = mesh[bnd_cells].buildDescendingConnectivity()
    # faces qui n'appartiennent qu'à une maille : la peau, plus la frontière intérieure des
    # mailles du bord. Une face de peau a tous ses noeuds sur une même surface du bord ; une
    # face de la frontière intérieure appartient aussi à une maille qui ne touche pas le bord,
    # elle n'a donc aucun noeud sur le bord. Le critère « tous les noeuds sur le bord » ne
    # suffirait pas : une face intérieure peut relier deux surfaces (anneau à une couche).
    single = faces[revDescIdx.deltaShiftIndex().findIdsEqual(1)]
    on_surface = [single.getCellIdsLyingOnNodes(nodes, True) for nodes in surfaces]
    # union triée : les faces gardent leur ordre
    return single[medc.DataArrayInt.BuildUnion(on_surface)]


def rectangle(xmin, xmax, ymin, ymax, nx=1, ny=1, verbose=1):
    """Build the quadrilateral mesh of a square.

    Arguments:
        xmin [float] : min X coord.
        xmax [float] : max X coord.
        ymin [float] : min Y coord.
        ymax [float] : max Y coord.
        nx [int] : number of segments along the x axis (default 1).
        ny [int] : number of segments along the y axis (default 1).
    """

    assert all(isinstance(i, int) for i in (nx, ny)), "Invalid parameter"
    assert nx >= 1, "Invalid geometry"
    assert ny >= 1, "Invalid geometry"
    assert xmax > xmin, "Invalid geometry"
    assert ymax > ymin, "Invalid geometry"

    timer = Timer(title="medcoupling build")

    with timer("coord"):
        vx = medc.DataArrayDouble(nx + 1)
        vx.iota()
        vx *= (xmax - xmin) / (nx)
        vx += xmin

        vy = medc.DataArrayDouble(ny + 1)
        vy.iota()
        vy *= (ymax - ymin) / (ny)
        vy += ymin

    with timer("cells 2D"):
        # Cartesian mesh
        meshC = medc.MEDCouplingCMesh()
        meshC.setCoords(vx, vy)
        meshU = meshC.buildUnstructured()
        meshU.sortCellsInMEDFileFrmt()

        coords_x = meshU.getCoords()[:, 0]
        coords_y = meshU.getCoords()[:, 1]

    with timer("cells 1D"):
        # Mesh 1D : peau, à partir des 4 côtés du rectangle
        bottom_nodes = coords_y.findIdsInRange(ymin - MEDCTOL, ymin + MEDCTOL)
        top_nodes = coords_y.findIdsInRange(ymax - MEDCTOL, ymax + MEDCTOL)
        left_nodes = coords_x.findIdsInRange(xmin - MEDCTOL, xmin + MEDCTOL)
        right_nodes = coords_x.findIdsInRange(xmax - MEDCTOL, xmax + MEDCTOL)
        skinU = _skin(meshU, [bottom_nodes, top_nodes, left_nodes, right_nodes])

    with timer("groups"):
        # Groups 2D
        surface = medc.DataArrayInt.Range(0, meshU.getNumberOfCells(), 1)
        surface.setName("SURFACE")

        bottom = skinU.getCellIdsLyingOnNodes(bottom_nodes, True)
        bottom.setName("BOTTOM")

        top = skinU.getCellIdsLyingOnNodes(top_nodes, True)
        top.setName("TOP")

        left = skinU.getCellIdsLyingOnNodes(left_nodes, True)
        left.setName("LEFT")

        right = skinU.getCellIdsLyingOnNodes(right_nodes, True)
        right.setName("RIGHT")

        # Groups nodes
        n1 = medc.DataArrayInt.BuildIntersection((left_nodes, top_nodes))
        n1.setName("N1")

        n2 = medc.DataArrayInt.BuildIntersection((right_nodes, top_nodes))
        n2.setName("N2")

        n3 = medc.DataArrayInt.BuildIntersection((left_nodes, bottom_nodes))
        n3.setName("N3")

        n4 = medc.DataArrayInt.BuildIntersection((right_nodes, bottom_nodes))
        n4.setName("N4")

    with timer("assembly"):
        # Compose med mesh
        mcmesh = medc.MEDFileUMesh()
        mcmesh.setName("RECTANGLE")
        mcmesh[0] = meshU
        mcmesh[-1] = skinU
        mcmesh.setGroupsAtLevel(0, [surface])
        mcmesh.setGroupsAtLevel(-1, [left, right, top, bottom])
        mcmesh.setGroupsAtLevel(1, [n1, n2, n3, n4])

    if verbose & 4:
        print(repr(timer), flush=True)

    return mcmesh


def arc(radius, angle, no, verbose=1):
    """Build the mesh of an arc.

    Arguments:
        radius [float] : Arc radius.
        angle [float] : Arc angle in radians.
        no [int] : number of segments along the theta axis.
    """
    assert all(isinstance(i, int) for i in (no,)), "Invalid parameter"
    assert no >= 2, "Invalid geometry"
    assert radius > 0.0, "Invalid geometry"
    assert angle > 0.0, "Invalid geometry"
    assert angle <= 2 * math.pi, "Invalid geometry"

    timer = Timer(title="medcoupling build")

    with timer("coord"):
        coords_rad = medc.DataArrayDouble(no)
        coords_rad[:] = radius

        coords_theta = medc.DataArrayDouble(no)
        coords_theta.iota()
        coords_theta /= (no - 1) / angle

        coords_p = medc.DataArrayDouble.Meld((coords_rad, coords_theta))
        coords_c = coords_p.fromPolarToCart()

    with timer("cells 1D"):
        meshU = medc.MEDCouplingUMesh.Build1DMeshFromCoords(coords_c)

    with timer("groups"):
        arc = medc.DataArrayInt.Range(0, meshU.getNumberOfCells(), 1)
        arc.setName("ARC")

    with timer("assembly"):
        # Compose med mesh
        mcmesh = medc.MEDFileUMesh()
        mcmesh[0] = meshU
        mcmesh.setName("ARC")
        mcmesh.setGroupsAtLevel(0, [arc])

    if verbose & 4:
        print(repr(timer), flush=True)

    return mcmesh


def ring(rmin, rmax, no, nr, verbose=1):
    """Build the mesh of a ring.

    Arguments:
        rmin [float] : min radius.
        rmax [float] : max radius.
        no [int] : number of segments along the theta axis.
        nr [int] : number of segments along the radial axis.
    """

    assert all(isinstance(i, int) for i in (no, nr)), "Invalid parameter"
    assert no >= 4, "Invalid geometry"
    assert nr >= 1, "Invalid geometry"
    assert rmin >= 0.0, "Invalid geometry"
    assert rmax > rmin, "Invalid geometry"

    timer = Timer(title="medcoupling build")

    with timer("coord"):
        r_arr = medc.DataArrayDouble(nr + 1)
        r_arr.iota()
        r_arr *= (rmax - rmin) / (nr)
        r_arr += rmin

        theta = medc.DataArrayDouble(no + 1)
        theta.iota()
        theta *= 2 * math.pi / (no)

    with timer("cells 2D"):
        # Cartesian mesh
        meshC = medc.MEDCouplingCMesh()
        meshC.setCoords(r_arr, theta)

        # Build disk mesh by reducing one edge to one point
        meshU = meshC.buildUnstructured()
        coords = meshU.getCoords()
        coords[:, :2] = coords[:, :2].fromPolarToCart()
        meshU.setCoords(coords)
        # Remove double nodes
        meshU.mergeNodes(MEDCTOL)
        # Convert degenerated QUAD into TRI
        meshU.convertDegeneratedCells()
        # Make mesh compatible for MED
        meshU.sortCellsInMEDFileFrmt()

    with timer("cells 1D"):
        # Mesh 1D : peau, à partir des cercles extérieur et intérieur (si rmin = 0, le
        # centre n'est pas un bord)
        coords_r = (meshU.getCoords()[:, 0] ** 2 + meshU.getCoords()[:, 1] ** 2) ** 0.5
        rmax_nodes = coords_r.findIdsInRange(rmax - MEDCTOL, rmax + MEDCTOL)
        rmin_nodes = coords_r.findIdsInRange(rmin - MEDCTOL, rmin + MEDCTOL)
        skinU = _skin(meshU, [rmax_nodes, rmin_nodes] if rmin > 0.0 else [rmax_nodes])

    with timer("groups"):
        # Groups 2D
        surface = medc.DataArrayInt.Range(0, meshU.getNumberOfCells(), 1)
        surface.setName("SURFACE")

        # Groups 1D
        rmax = skinU.getCellIdsLyingOnNodes(rmax_nodes, True)
        rmax.setName("REXT")

        rmin = skinU.getCellIdsLyingOnNodes(rmin_nodes, True)
        rmin.setName("RINT")

    with timer("assembly"):
        # Compose med mesh
        mcmesh = medc.MEDFileUMesh()
        mcmesh.setName("RING")
        mcmesh[0] = meshU
        mcmesh[-1] = skinU
        mcmesh.setGroupsAtLevel(0, [surface])
        mcmesh.setGroupsAtLevel(-1, [rmin, rmax])

    if verbose & 4:
        print(repr(timer), flush=True)

    return mcmesh


def parallelepiped(xmin, xmax, ymin, ymax, zmin, zmax, nx=1, ny=1, nz=1, verbose=1):
    """Build the hexaedral mesh of a cube.

    Arguments:
        xmin [float] : min X coord.
        xmax [float] : max X coord.
        ymin [float] : min Y coord.
        ymax [float] : max Y coord.
        zmin [float] : min Z coord.
        zmax [float] : max Z coord.
        nx [int] : number of segments along the x axis (default 1).
        ny [int] : number of segments along the y axis (default 1).
        nz [int] : number of segments along the z axis (default 1).
    """

    assert all(isinstance(i, int) for i in (nx, ny, nz)), "Invalid parameter"
    assert nx >= 1, "Invalid geometry"
    assert ny >= 1, "Invalid geometry"
    assert nz >= 1, "Invalid geometry"
    assert xmax > xmin, "Invalid geometry"
    assert ymax > ymin, "Invalid geometry"
    assert zmax > zmin, "Invalid geometry"

    timer = Timer(title="medcoupling build")

    with timer("coord"):
        vx = medc.DataArrayDouble(nx + 1)
        vx.iota()
        vx *= (xmax - xmin) / (nx)
        vx += xmin

        vy = medc.DataArrayDouble(ny + 1)
        vy.iota()
        vy *= (ymax - ymin) / (ny)
        vy += ymin

        vz = medc.DataArrayDouble(nz + 1)
        vz.iota()
        vz *= (zmax - zmin) / (nz)
        vz += zmin

    with timer("cells 3D"):
        # Cartesian mesh
        meshC = medc.MEDCouplingCMesh()
        meshC.setCoords(vx, vy, vz)
        meshU = meshC.buildUnstructured()
        meshU.sortCellsInMEDFileFrmt()

    with timer("cells 2D"):
        # Mesh 2D : peau, à partir des 6 faces du parallélépipède
        coords_x = meshU.getCoords()[:, 0]
        coords_y = meshU.getCoords()[:, 1]
        coords_z = meshU.getCoords()[:, 2]
        bottom_nodes = coords_z.findIdsInRange(zmin - MEDCTOL, zmin + MEDCTOL)
        top_nodes = coords_z.findIdsInRange(zmax - MEDCTOL, zmax + MEDCTOL)
        left_nodes = coords_y.findIdsInRange(ymin - MEDCTOL, ymin + MEDCTOL)
        right_nodes = coords_y.findIdsInRange(ymax - MEDCTOL, ymax + MEDCTOL)
        front_nodes = coords_x.findIdsInRange(xmax - MEDCTOL, xmax + MEDCTOL)
        back_nodes = coords_x.findIdsInRange(xmin - MEDCTOL, xmin + MEDCTOL)
        skinU = _skin(
            meshU, [bottom_nodes, top_nodes, left_nodes, right_nodes, front_nodes, back_nodes]
        )

    with timer("cells 1D"):
        # Mesh 1D : segments des 12 arêtes du parallélépipède.
        # Ils sont cherchés parmi les arêtes de la peau seulement : construire les arêtes de
        # toutes les faces, intérieures comprises, coûte bien plus cher pour le même résultat
        # (mêmes segments, dans le même ordre et avec la même orientation).
        edges, _, _, revDesc_1d, revDescIdx_1d = skinU.buildDescendingConnectivity()
        # la peau est fermée : chaque arête est partagée par exactement 2 faces de peau
        assert revDescIdx_1d.deltaShiftIndex().isUniform(2), "open skin"
        # un segment d'une arête du parallélépipède sépare 2 faces perpendiculaires (cosinus
        # des normales égal à 0), les autres segments séparent 2 faces coplanaires (cosinus 1)
        normals = skinU.buildOrthogonalField().getArray()
        cosine = medc.DataArrayDouble.Dot(normals[revDesc_1d[0::2]], normals[revDesc_1d[1::2]])
        edgeU = edges[cosine.findIdsInRange(-0.5, 0.5)]

    with timer("groups"):
        # Groups 3D
        volume = medc.DataArrayInt.Range(0, meshU.getNumberOfCells(), 1)
        volume.setName("VOLUME")

        # Groups 2D
        bottom = skinU.getCellIdsLyingOnNodes(bottom_nodes, True)
        bottom.setName("BOTTOM")

        top = skinU.getCellIdsLyingOnNodes(top_nodes, True)
        top.setName("TOP")

        left = skinU.getCellIdsLyingOnNodes(left_nodes, True)
        left.setName("LEFT")

        right = skinU.getCellIdsLyingOnNodes(right_nodes, True)
        right.setName("RIGHT")

        front = skinU.getCellIdsLyingOnNodes(front_nodes, True)
        front.setName("FRONT")

        back = skinU.getCellIdsLyingOnNodes(back_nodes, True)
        back.setName("BACK")

        # Groups 1D
        s13_nodes = medc.DataArrayInt.BuildIntersection((bottom_nodes, back_nodes))
        s13 = edgeU.getCellIdsLyingOnNodes(s13_nodes, True)
        s13.setName("S13")

        s24_nodes = medc.DataArrayInt.BuildIntersection((bottom_nodes, front_nodes))
        s24 = edgeU.getCellIdsLyingOnNodes(s24_nodes, True)
        s24.setName("S24")

        s34_nodes = medc.DataArrayInt.BuildIntersection((bottom_nodes, left_nodes))
        s34 = edgeU.getCellIdsLyingOnNodes(s34_nodes, True)
        s34.setName("S34")

        s21_nodes = medc.DataArrayInt.BuildIntersection((bottom_nodes, right_nodes))
        s21 = edgeU.getCellIdsLyingOnNodes(s21_nodes, True)
        s21.setName("S21")

        s51_nodes = medc.DataArrayInt.BuildIntersection((back_nodes, right_nodes))
        s51 = edgeU.getCellIdsLyingOnNodes(s51_nodes, True)
        s51.setName("S51")

        s78_nodes = medc.DataArrayInt.BuildIntersection((top_nodes, left_nodes))
        s78 = edgeU.getCellIdsLyingOnNodes(s78_nodes, True)
        s78.setName("S78")

        s56_nodes = medc.DataArrayInt.BuildIntersection((top_nodes, right_nodes))
        s56 = edgeU.getCellIdsLyingOnNodes(s56_nodes, True)
        s56.setName("S56")

        s84_nodes = medc.DataArrayInt.BuildIntersection((front_nodes, left_nodes))
        s84 = edgeU.getCellIdsLyingOnNodes(s84_nodes, True)
        s84.setName("S84")

        s68_nodes = medc.DataArrayInt.BuildIntersection((front_nodes, top_nodes))
        s68 = edgeU.getCellIdsLyingOnNodes(s68_nodes, True)
        s68.setName("S68")

        s26_nodes = medc.DataArrayInt.BuildIntersection((front_nodes, right_nodes))
        s26 = edgeU.getCellIdsLyingOnNodes(s26_nodes, True)
        s26.setName("S26")

        s75_nodes = medc.DataArrayInt.BuildIntersection((back_nodes, top_nodes))
        s75 = edgeU.getCellIdsLyingOnNodes(s75_nodes, True)
        s75.setName("S75")

        s37_nodes = medc.DataArrayInt.BuildIntersection((back_nodes, left_nodes))
        s37 = edgeU.getCellIdsLyingOnNodes(s37_nodes, True)
        s37.setName("S37")

        # Groups nodes
        n1 = medc.DataArrayInt.BuildIntersection((bottom_nodes, right_nodes, back_nodes))
        n1.setName("N1")

        n2 = medc.DataArrayInt.BuildIntersection((bottom_nodes, right_nodes, front_nodes))
        n2.setName("N2")

        n3 = medc.DataArrayInt.BuildIntersection((bottom_nodes, left_nodes, back_nodes))
        n3.setName("N3")

        n4 = medc.DataArrayInt.BuildIntersection((bottom_nodes, left_nodes, front_nodes))
        n4.setName("N4")

        n5 = medc.DataArrayInt.BuildIntersection((top_nodes, right_nodes, back_nodes))
        n5.setName("N5")

        n6 = medc.DataArrayInt.BuildIntersection((top_nodes, right_nodes, front_nodes))
        n6.setName("N6")

        n7 = medc.DataArrayInt.BuildIntersection((top_nodes, left_nodes, back_nodes))
        n7.setName("N7")

        n8 = medc.DataArrayInt.BuildIntersection((top_nodes, left_nodes, front_nodes))
        n8.setName("N8")

    with timer("assembly"):
        # Compose med mesh
        mcmesh = medc.MEDFileUMesh()
        mcmesh.setName("PARALLEPIPED")
        mcmesh[0] = meshU
        mcmesh[-1] = skinU
        mcmesh[-2] = edgeU
        mcmesh.setGroupsAtLevel(0, [volume])
        mcmesh.setGroupsAtLevel(-1, [left, right, top, bottom, back, front])
        mcmesh.setGroupsAtLevel(-2, [s13, s24, s34, s21, s51, s78, s56, s84, s68, s26, s75, s37])
        mcmesh.setGroupsAtLevel(1, [n1, n2, n3, n4, n5, n6, n7, n8])

    if verbose & 4:
        print(repr(timer), flush=True)

    return mcmesh


def tube(rmin, rmax, zmin, zmax, no, nr, nz, verbose=1):
    """Build the hexaedral mesh of a tube.

    Arguments:
        rmin [float] : min radius.
        rmax [float] : max radius.
        zmin [float] : min Z coord.
        zmax [float] : max Z coord.
        no [int] : number of segments along the theta axis
        nr [int] : number of segments along the radial axis
        nz [int] : number of segments along the z axis
    """

    assert all(isinstance(i, int) for i in (no, nr, nz))
    assert no >= 4, "Invalid geometry"
    assert nr >= 1, "Invalid geometry"
    assert nz >= 1, "Invalid geometry"
    assert rmin >= 0.0, "Invalid geometry"
    assert rmax > rmin, "Invalid geometry"
    assert zmax > zmin, "Invalid geometry"

    timer = Timer(title="medcoupling build")

    with timer("coord"):
        r_arr = medc.DataArrayDouble(nr + 1)
        r_arr.iota()
        r_arr *= (rmax - rmin) / (nr)
        r_arr += rmin

        theta = medc.DataArrayDouble(no + 1)
        theta.iota()
        theta *= 2 * math.pi / (no)

        vz = medc.DataArrayDouble(nz + 1)
        vz.iota()
        vz *= (zmax - zmin) / (nz)
        vz += zmin

    with timer("cells 3D"):
        # Cartesian mesh
        meshC = medc.MEDCouplingCMesh()
        meshC.setCoords(r_arr, theta, vz)

        # Build disk mesh by reducing one face to one edge
        meshU = meshC.buildUnstructured()
        coords = meshU.getCoords()
        coords[:, :2] = coords[:, :2].fromPolarToCart()
        meshU.setCoords(coords)
        # Remove double nodes
        meshU.mergeNodes(MEDCTOL)
        # Convert degenerated HEXA into PRISM
        meshU.convertDegeneratedCells()
        # Make mesh compatible for MED
        meshU.sortCellsInMEDFileFrmt()

    with timer("cells 2D"):
        # Mesh 2D : peau, à partir des fonds et des cylindres extérieur et intérieur (si
        # rmin = 0, l'axe n'est pas un bord)
        coords_z = meshU.getCoords()[:, 2]
        coords_r = (meshU.getCoords()[:, 0] ** 2 + meshU.getCoords()[:, 1] ** 2) ** 0.5
        bottom_nodes = coords_z.findIdsInRange(zmin - MEDCTOL, zmin + MEDCTOL)
        top_nodes = coords_z.findIdsInRange(zmax - MEDCTOL, zmax + MEDCTOL)
        surfext_nodes = coords_r.findIdsInRange(rmax - MEDCTOL, rmax + MEDCTOL)
        surfint_nodes = coords_r.findIdsInRange(rmin - MEDCTOL, rmin + MEDCTOL)
        surfaces = [bottom_nodes, top_nodes, surfext_nodes]
        if rmin > 0.0:
            surfaces.append(surfint_nodes)
        skinU = _skin(meshU, surfaces)
        # tube plein : la peau mêle triangles (fonds des prismes de l'axe) et quadrangles
        skinU.sortCellsInMEDFileFrmt()

    with timer("groups"):
        # Groups 3D
        volume = medc.DataArrayInt.Range(0, meshU.getNumberOfCells(), 1)
        volume.setName("VOLUME")

        # Groups 2D
        bottom = skinU.getCellIdsLyingOnNodes(bottom_nodes, True)
        bottom.setName("BOTTOM")

        top = skinU.getCellIdsLyingOnNodes(top_nodes, True)
        top.setName("TOP")

        surfext = skinU.getCellIdsLyingOnNodes(surfext_nodes, True)
        surfext.setName("SURFEXT")

        surfint = skinU.getCellIdsLyingOnNodes(surfint_nodes, True)
        surfint.setName("SURFINT")

    with timer("assembly"):
        # Compose med mesh
        mcmesh = medc.MEDFileUMesh()
        mcmesh.setName("TUBE")
        mcmesh[0] = meshU
        mcmesh[-1] = skinU
        mcmesh.setGroupsAtLevel(0, [volume])
        mcmesh.setGroupsAtLevel(-1, [surfint, surfext, top, bottom])

    if verbose & 4:
        print(repr(timer), flush=True)

    return mcmesh


def pointcloud(coordlist, groups=False, verbose=1):
    """Build the mesh of a point cloud from a set of coordinates.

    Arguments:
        coordlist list[float] : list of points coordinates (1D, 2D, 3D).
        groups [bool] : if True, creates a group for each point, (default False).
    """

    assert len(coordlist) > 0, "Invalid parameter"
    assert len(set(len(c) for c in (coordlist))) == 1, "Invalid parameter"

    timer = Timer(title="medcoupling build")

    with timer("coord"):
        coords = medc.DataArrayDouble(coordlist)

    with timer("cells 0D"):
        meshU = medc.MEDCouplingUMesh.Build0DMeshFromCoords(coords)
        meshU.setName("CLOUD")

    with timer("groups"):
        grp_points = []
        grp_p_all = medc.DataArrayInt.Range(0, meshU.getNumberOfNodes(), 1)
        grp_p_all.setName("NODES")
        grp_points.append(grp_p_all)

        if groups:
            for i in range(meshU.getNumberOfNodes()):
                grp_i = medc.DataArrayInt([i])
                grp_i.setName("N%d" % (i + 1))
                grp_points.append(grp_i)

    with timer("assembly"):
        mcmesh = medc.MEDFileUMesh()
        mcmesh[0] = meshU
        mcmesh.setGroupsAtLevel(0, grp_points)
        mcmesh.setGroupsAtLevel(1, grp_points)

    if verbose & 4:
        print(repr(timer), flush=True)

    return mcmesh


def spline1d(coordlist, groups=False, verbose=1):
    """Build the mesh of a 1D spline from a set of coordinates.

    Arguments:
        coordlist list[float] : list of points coordinates (1D, 2D, 3D).
        groups [bool] : if True, creates a group for each point, (default False).
    """

    assert len(coordlist) > 1, "Invalid parameter"
    assert len(set(len(c) for c in (coordlist))) == 1, "Invalid parameter"

    timer = Timer(title="medcoupling build")

    with timer("coord"):
        coords = medc.DataArrayDouble(coordlist)

    with timer("cells 1D"):
        meshU = medc.MEDCouplingUMesh.Build1DMeshFromCoords(coords)
        meshU.setName("LINE")

    with timer("groups"):
        grp_points = []

        grp_p_start = medc.DataArrayInt([0])
        grp_p_start.setName("START")
        grp_points.append(grp_p_start)

        grp_p_end = medc.DataArrayInt([meshU.getNumberOfNodes() - 1])
        grp_p_end.setName("END")
        grp_points.append(grp_p_end)

        grp_p_all = medc.DataArrayInt.Range(0, meshU.getNumberOfNodes(), 1)
        grp_p_all.setName("NODES")
        grp_points.append(grp_p_all)

        grp_cells = []
        grp_s_all = medc.DataArrayInt.Range(0, meshU.getNumberOfCells(), 1)
        grp_s_all.setName("LINE")
        grp_cells.append(grp_s_all)

        if groups:
            for i in range(meshU.getNumberOfNodes()):
                grp_i = medc.DataArrayInt([i])
                grp_i.setName("N%d" % (i + 1))
                grp_points.append(grp_i)

            for i in range(meshU.getNumberOfCells()):
                grp_i = medc.DataArrayInt([i])
                grp_i.setName("S%d" % (i + 1))
                grp_cells.append(grp_i)

    with timer("assembly"):
        mcmesh = medc.MEDFileUMesh()
        mcmesh[0] = meshU
        mcmesh.setGroupsAtLevel(0, grp_cells)
        mcmesh.setGroupsAtLevel(1, grp_points)

    if verbose & 4:
        print(repr(timer), flush=True)

    return mcmesh


def multisplines1d(coords_by_path):
    """Build the mesh of a multi 1D splines from a set of coordinates.
    coords_by_path : dict where keys are the group names ; values are the list of coordinate points

    Arguments:
        coords_by_path dict[str, list[float]] : list of points coordinates for each path
    """

    nb_cells = nb_nodes = 0
    for path, coordinates in coords_by_path.items():
        nb_cells += len(coordinates) // 3 - 1
        nb_nodes += len(coordinates) // 3

    coords = medc.DataArrayDouble()
    coords.alloc(nb_nodes, 3)
    connect = medc.DataArrayInt()
    connect.alloc(nb_cells, 3)
    connect[:, 0] = medc.NORM_SEG2

    node_groups = []
    cell_groups = []

    nb_cells = nb_nodes = 0
    for i_path, (path, coordinates) in enumerate(coords_by_path.items()):
        old_nb_cells = nb_cells
        nb_cells += len(coordinates) // 3 - 1
        old_nb_nodes = nb_nodes
        nb_nodes += len(coordinates) // 3
        connect[old_nb_cells:nb_cells, 1] = list(range(old_nb_nodes, nb_nodes - 1))
        connect[old_nb_cells:nb_cells, 2] = list(range(old_nb_nodes + 1, nb_nodes))
        coords[old_nb_nodes:nb_nodes] = coordinates

        node_group = medc.DataArrayInt(list(range(old_nb_nodes, nb_nodes)))
        node_group.setName(path)
        cell_group = medc.DataArrayInt(list(range(old_nb_cells, nb_cells)))
        cell_group.setName(path)

        node_groups.append(node_group)
        cell_groups.append(cell_group)

    connect.rearrange(1)
    connectI = medc.DataArrayInt(nb_cells + 1)
    connectI.iota()
    connectI *= 3

    meshU = medc.MEDCouplingUMesh.New()
    meshU.setMeshDimension(1)
    meshU.setName("SPLINES")
    meshU.setConnectivity(connect, connectI, True)
    meshU.setCoords(coords)
    meshU.checkConsistencyLight()

    mcmesh = medc.MEDFileUMesh()
    mcmesh[0] = meshU
    mcmesh.setGroupsAtLevel(1, node_groups)
    mcmesh.setGroupsAtLevel(0, cell_groups)

    return mcmesh
