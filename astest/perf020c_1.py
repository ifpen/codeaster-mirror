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

# Modelisation C, step 2/2: read the partitioned mesh written at step 1
# and compute. The solution must be the same as in perf020a.
# Only the parameters are changed, the generic file perf020a.py is executed.

import os
import os.path as osp
import runpy

os.environ["CUBE_STEP"] = "calc"
os.environ["CUBE_MESH_DIR"] = "perf020c_mesh"

generic = osp.join(osp.dirname(osp.abspath(__file__)), "perf020a.py")

runpy.run_path(generic, run_name="__main__")
