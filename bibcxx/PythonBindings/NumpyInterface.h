/* -------------------------------------------------------------------- */
/* Copyright (C) 1991 - 2026 - EDF - www.code-aster.org                 */
/* This file is part of code_aster.                                     */
/*                                                                      */
/* code_aster is free software: you can redistribute it and/or modify   */
/* it under the terms of the GNU General Public License as published by */
/* the Free Software Foundation, either version 3 of the License, or    */
/* (at your option) any later version.                                  */
/*                                                                      */
/* code_aster is distributed in the hope that it will be useful,        */
/* but WITHOUT ANY WARRANTY; without even the implied warranty of       */
/* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the        */
/* GNU General Public License for more details.                         */
/*                                                                      */
/* You should have received a copy of the GNU General Public License    */
/* along with code_aster.  If not, see <http://www.gnu.org/licenses/>.  */
/* -------------------------------------------------------------------- */

#ifndef NUMPYINTERFACE_H_
#define NUMPYINTERFACE_H_

#include "astercxx.h"

#include "aster_pybind.h"

#include "DataFields/MeshCoordinatesField.h"
#include "DataFields/SimpleFieldOnCells.h"
#include "DataFields/SimpleFieldOnNodes.h"
#include "IOManager/MedVector.h"
#include "MemoryManager/JeveuxCollection.h"
#include "Meshes/BaseMesh.h"

using NpyArrayReal = py::array_t< ASTERDOUBLE, py::array::c_style >;
using NpyArrayLong = py::array_t< ASTERINTEGER, py::array::c_style >;

namespace py = pybind11;

NpyArrayReal coordinatesToNumpy( MeshCoordinatesFieldPtr );

#ifdef ASTER_HAVE_MED
NpyArrayReal medVectorToNumpy( MedVectorPtr );
#endif

NpyArrayLong connectivityToNumpy( BaseMeshPtr );

NpyArrayLong typesToNumpy( BaseMeshPtr );

NpyArrayLong groupOfCellsToNumpy( BaseMeshPtr, const std::string & );

NpyArrayLong groupOfNodesToNumpy( BaseMeshPtr, const std::string & );

py::dict groupsOfNodesToNumpy( BaseMeshPtr );

py::dict groupsOfCellsToNumpy( BaseMeshPtr );

py::tuple allocateDefinition( BaseMeshPtr &mesh, const int &dim, const ASTERINTEGER &nbNodes,
                              const NpyArrayLong &nbnodes, const NpyArrayLong &types );

void setGroupsOfNodes( BaseMeshPtr &mesh, const py::dict &groups );

void setGroupsOfCells( BaseMeshPtr &mesh, const py::dict &groups );

void exportNumpyToPython( py::module_ &mod );

#endif /* NUMPYINTERFACE_H_ */
