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
perf020a - Cube: elementary scaling test (benchmark), doc V1.07.020.

A cube is clamped on its left face and a displacement is imposed on its right
face (AFFE_CHAR_CINE). Linear elasticity, solved by PETSc (default) or MUMPS.

This file is both the testcase (default values) and the generic file of the
benchmark: all the parameters are read from environment variables.

    REFINE         number of refinements of the cube (default: 3)
    USE_LEGACY     1/oui/yes/true: legacy parallelism (complete mesh on each
                   process), 0/non/no/false or unset: distributed mesh (HPC)
    SOLVER         PETSC (default) or MUMPS
    CUBE_STEP      all (default): build the mesh and compute,
                   mesh: only build, partition and write the mesh,
                   calc: only read the partitioned mesh and compute
                   (mesh/calc need the HPC mode and the same number of processes)
    CUBE_MESH_DIR  directory of the partitioned mesh, one MED file per process
                   (default: Cube_mesh-R<REFINE>-<nb procs>p).

PETSc options (ex: -ksp_monitor_true_residual -log_view) are passed through
the standard PETSC_OPTIONS environment variable.
"""

import os
import os.path as osp
from datetime import datetime
from statistics import mean

from code_aster.Commands import *
from code_aster import CA
from code_aster.Utilities import petscInitialize

CA.init("--test")

test = CA.TestCase()

# --------------------------------------------------------------------
# parameters
# --------------------------------------------------------------------
REFINE_DEFAULT = 3


def env_bool(name):
    """Read a boolean from an environment variable (unset means False)."""
    value = os.environ.get(name, "").strip().lower()
    if value in ("", "0", "non", "no", "false"):
        return False
    if value in ("1", "oui", "yes", "true"):
        return True
    raise ValueError(f"invalid value for {name}: {value!r} (expecting 1/0, oui/non, yes/no...)")


def env_choice(name, default, choices):
    """Read a value among `choices` from an environment variable."""
    value = os.environ.get(name, default).strip()
    if value.upper() not in choices:
        raise ValueError(f"invalid value for {name}: {value!r} (expecting one of {choices})")
    return value.upper()


comm = CA.MPI.ASTER_COMM_WORLD
rank = comm.Get_rank()
size = comm.Get_size()

refine = int(os.environ.get("REFINE", REFINE_DEFAULT))
legacy = env_bool("USE_LEGACY")
solver_name = env_choice("SOLVER", "PETSC", ("PETSC", "MUMPS"))
step = env_choice("CUBE_STEP", "ALL", ("ALL", "MESH", "CALC"))
mesh_dir = os.environ.get("CUBE_MESH_DIR", f"Cube_mesh-R{refine}-{size}p")
mesh_file = osp.join(mesh_dir, f"{rank}.med")

if legacy and step != "ALL":
    # the mesh is not partitioned in legacy mode: nothing to save between steps
    raise ValueError("CUBE_STEP=mesh/calc is only available with the distributed mesh (HPC mode)")

nbHexa = 8**refine


# --------------------------------------------------------------------
# utilities
# --------------------------------------------------------------------
class Chrono:
    """Context manager that stores the elapsed time of a block."""

    stats = {}

    def __init__(self, what):
        self._what = what

    def __enter__(self):
        self.start = datetime.now()

    def __exit__(self, exctype, exc, tb):
        self.stats[self._what] = (datetime.now() - self.start).total_seconds()


def print_markdown_table(data, refine, nbcells, nbnodes, nbdofs=None):
    """Print the mean time on all processes as a Markdown table."""

    def show(*args, **kwargs):
        if rank == 0:
            print(*args, **kwargs)

    fmti = "| {0:<16s} | {1:11,d} |"
    fmtt = "| {0:<16s} | {1:11.2f} |"
    separ = "| :--------------- | ----------: |"
    show(fmti.format("Refinement", refine))
    show(separ)
    show(fmti.format("Number of cells", nbcells).replace(",", " "))
    show(fmti.format("Number of nodes", nbnodes).replace(",", " "))
    if nbdofs is not None:
        show(fmti.format("Number of DOFs", nbdofs).replace(",", " "))
    show(fmti.format("Number of procs", size).replace(",", " "))
    if nbdofs is not None:
        show(fmti.format("Nb of DOFs/proc", nbdofs // size).replace(",", " "))
    for key, value in data.items():
        times = comm.gather(value, root=0)
        if rank == 0:
            show(fmtt.format(key, mean(times)))


# start PETSc before the timed blocks
if solver_name == "PETSC" and step != "MESH":
    petscInitialize("")

# --------------------------------------------------------------------
# benchmark
# --------------------------------------------------------------------
with Chrono("Total"):
    if step in ("ALL", "MESH"):
        with Chrono("Build mesh"):
            if legacy:
                mesh = CA.Mesh.buildCube(refine=refine)
            else:
                mesh = CA.ParallelMesh.buildCube(refine=refine)

    if step == "MESH":
        with Chrono("Write mesh"):
            os.makedirs(mesh_dir, exist_ok=True)
            mesh.printMedFile(mesh_file, local=True, mode="w")

    if step == "CALC":
        with Chrono("Read mesh"):
            # the mesh must have been partitioned for the same number of processes
            if not osp.isfile(mesh_file) or osp.isfile(osp.join(mesh_dir, f"{size}.med")):
                raise ValueError(
                    f"{mesh_dir} must contain exactly one MED file per process "
                    f"(0.med to {size - 1}.med)"
                )
            mesh = CA.ParallelMesh().readMedFile(mesh_file, partitioned=True)

    if step in ("ALL", "CALC"):
        with Chrono("Model"):
            model = AFFE_MODELE(
                MAILLAGE=mesh, AFFE=_F(TOUT="OUI", PHENOMENE="MECANIQUE", MODELISATION="3D")
            )

        with Chrono("Material"):
            steel = DEFI_MATERIAU(ELAS=_F(E=200000.0, NU=0.3))

            mater = AFFE_MATERIAU(MAILLAGE=mesh, AFFE=_F(TOUT="OUI", MATER=steel))

        with Chrono("Boundary conditions"):
            block = AFFE_CHAR_CINE(
                MODELE=model, MECA_IMPO=_F(GROUP_MA="LEFT", DX=0.0, DY=0.0, DZ=0.0)
            )

            imposed_displ = AFFE_CHAR_CINE(
                MODELE=model, MECA_IMPO=_F(GROUP_MA="RIGHT", DY=0.001, DZ=0.001)
            )

        with Chrono("Create matrix"):
            stiff_elem = CALC_MATR_ELEM(MODELE=model, OPTION="RIGI_MECA", CHAM_MATER=mater)

        with Chrono("Numbering"):
            dofNum = NUME_DDL(MATR_RIGI=stiff_elem)

        with Chrono("Assembly"):
            stiffness = ASSE_MATRICE(
                MATR_ELEM=stiff_elem, NUME_DDL=dofNum, CHAR_CINE=(block, imposed_displ)
            )

        with Chrono("Build RHS"):
            rhs = CREA_CHAMP(
                TYPE_CHAM="NOEU_DEPL_R",
                OPERATION="AFFE",
                MAILLAGE=mesh,
                AFFE=_F(TOUT="OUI", NOM_CMP=("DX", "DY", "DZ"), VALE=(0.0, 0.0, 0.0)),
            )

            load_vector = CALC_CHAR_CINE(NUME_DDL=dofNum, CHAR_CINE=(block, imposed_displ))

        if solver_name == "PETSC":
            solver = CA.PetscSolver(RENUM="SANS", PRE_COND="GAMG")
        else:
            solver = CA.MumpsSolver(
                MATR_DISTRIBUEE="OUI", RENUM="PARMETIS", ACCELERATION="FR+", POSTTRAITEMENTS="MINI"
            )

        with Chrono("Factorize"):
            solver.factorize(stiffness)

        with Chrono("Solve"):
            resu = solver.solve(rhs, load_vector)

# --------------------------------------------------------------------
# results and checks
# --------------------------------------------------------------------
if legacy:
    nbNodes = mesh.getNumberOfNodes()
else:
    nbNodes = comm.allreduce(len(mesh.getInnerNodes()), CA.MPI.SUM)

nbDOFs = None
if step != "MESH":
    nbDOFs = dofNum.getNumberOfDOFs()

print_markdown_table(Chrono.stats, refine, nbHexa, nbNodes, nbDOFs)

# size of the problem: valid for any refinement
test.assertEqual(nbNodes, (2**refine + 1) ** 3)
if step != "MESH":
    test.assertEqual(nbDOFs, 3 * nbNodes)

test.printSummary()

# non-regression of the solution: only with the default refinement
# (sum of the absolute values of all the DOFs)
VALE_CALC = {"PETSC": 0.7797983398245352, "MUMPS": 0.7797982303525548}
if refine == REFINE_DEFAULT and step != "MESH":
    TEST_RESU(CHAM_NO=_F(CHAM_GD=resu, TYPE_TEST="SOMM_ABS", VALE_CALC=VALE_CALC[solver_name]))

CA.close()
