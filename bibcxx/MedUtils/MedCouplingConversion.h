#ifndef MEDCOUPLINGCONVERSION_H_
#define MEDCOUPLINGCONVERSION_H_

/**
 * @file MedCouplingConversion.h
 * @brief Fichier entete de MedCouplingConversion
 * @section LICENCE
 *   Copyright (C) 1991 - 2026  EDF www.code-aster.org
 *
 *   This file is part of Code_Aster.
 *
 *   Code_Aster is free software: you can redistribute it and/or modify
 *   it under the terms of the GNU General Public License as published by
 *   the Free Software Foundation, either version 3 of the License, or
 *   (at your option) any later version.
 *
 *   Code_Aster is distributed in the hope that it will be useful,
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *   GNU General Public License for more details.
 *
 *   You should have received a copy of the GNU General Public License
 *   along with Code_Aster.  If not, see <http://www.gnu.org/licenses/>.
 */

#include "astercxx.h"

#include "DataFields/FieldOnCells.h"
#include "DataFields/SimpleFieldOnCells.h"
#include "Discretization/ElementaryCharacteristics.h"
#include "Meshes/BaseMesh.h"
#include "Modeling/FiniteElementDescriptor.h"
#include "Modeling/Model.h"

/**
 * @brief Recuperation donnes pour conversion medcoupling
 * @param
 * @return PyObject
 */

py::dict getQuadratureDict( const SimpleFieldOnCellsRealPtr &aster_field );

py::dict getQuadratureDict( const SimpleFieldOnCellsComplexPtr &aster_field );

SimpleFieldOnCellsRealPtr getSubPointsCoordinates( const ModelPtr &model,
                                                   const FiniteElementDescriptorPtr &fed,
                                                   const ElementaryCharacteristicsPtr &cara_elem,
                                                   const std::string &localization );

MapLong getMedToAsterTypesMap();

MapLong getAsterToMedTypesMap();

MapVectorLong getMedToAsterRenumberingMap();

MapVectorLong getAsterToMedRenumberingMap();

std::string getCellTypeName( ASTERINTEGER & );

#endif /* MEDCOUPLINGCONVERSION_H_ */
