/**
 * @file MedCouplingConversionInterface.cxx
 * @brief Python bindings for MedCouplingConversion.
 * @author Francesco Bettonte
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

#include "aster_pybind.h"

#include <MedUtils/MedCouplingConversion.h>

void exportMedCouplingConversionToPython( py::module_ &mod ) {

    mod.def( "getQuadratureDict",
             py::overload_cast< const SimpleFieldOnCellsComplexPtr & >( &getQuadratureDict ),
             py::arg( "field" ) );
    mod.def( "getQuadratureDict",
             py::overload_cast< const SimpleFieldOnCellsRealPtr & >( &getQuadratureDict ), R"(
Extracts quadrature integration data from a field.

Iterates through cells to retrieve detailed information about their
integration rules, including element type, node counts, Gauss point
coordinates, and weights.

Arguments:
    aster_field (SimpleFieldOnCellsRealPtr): field object containing cell information.

 Returns:
    dict[dict]: A dictionary where each key is a finite element type ID and maps to
    its quadrature data (local mode given by the option of the field). Each quadrature
    data dictionary includes:
    - 'QUADRATURE_FAMILY' (str): Integration family (e.g., 'FPG27').
    - 'REF_ELEMENT' (str): Reference element identifier.
    - 'REF_DIM' (int): Reference element dimension.
    - 'CELL' (str): Cell identifier.
    - 'NB_CORNER_NODES' (int): Number of corner nodes.
    - 'NB_TOTAL_NODES' (int): Total number of nodes.
    - 'NB_GAUSS_POINTS' (int): Number of Gauss integration points.
    - 'DIM' (int): Element dimension.
    - 'REF_COOR' (list of float): Gauss point coordinates in reference space.
    - 'GAUSS_COOR' (list of float): Gauss point coordinates in global space.
    - 'GAUSS_WEIGHTS' (list of float): Gauss point weights.
        )",
             py::arg( "field" ) ),
        mod.def( "getSubPointsCoordinates", &getSubPointsCoordinates, R"(
Positions of the points and of the sub-points (components X, Y, Z and W), with the sub-points
given by the elementary characteristics (thickness, offset and orientation of shells, fibers,
layers and sectors).

For "ELGA", the positions of the Gauss points and sub-points (option COOR_ELGA). For "ELNO",
the positions of the sub-points at the nodes, extrapolated from the Gauss points sub-point by
sub-point as the ELNO fields (W is meaningless).

Arguments:
    model (Model): The model.
    fed (FiniteElementDescriptor): Finite elements of the model (all of them must compute
        COOR_ELGA, see `FiniteElementDescriptor.restrict()`).
    cara_elem (ElementaryCharacteristics): The elementary characteristics.
    localization (str): "ELGA" or "ELNO".

Returns:
    SimpleFieldOnCellsReal: The positions.
        )",
                 py::arg( "model" ), py::arg( "fed" ), py::arg( "cara_elem" ),
                 py::arg( "localization" ) ),
        mod.def( "getCellTypeName", &getCellTypeName, R"(
Retrieves the name of a Code_Aster element type.

Arguments:
    itype (int): Cell type ID.

Returns:
    str: Cell type name.
        )" ),
        mod.def( "getMedToAsterTypes", &getMedToAsterTypesMap, R"(
Retrieves the mapping between MED and Code_Aster element types.

Returns:
    dict[int, int]: TypeA -> TypeB.
        )" ),
        mod.def( "getAsterToMedTypes", &getAsterToMedTypesMap, R"(
Retrieves the mapping between Code_Aster and MED element types.

Returns:
    dict[int, int]: TypeA -> TypeB.
        )" ),
        mod.def( "getMedToAsterConnectivity", &getMedToAsterRenumberingMap, R"(
Retrieves the node renumbering map from MED to Code_Aster.

Returns:
    dict[int, list[int]]: TypeMED -> [nodes].
        )" ),
        mod.def( "getAsterToMedConnectivity", &getAsterToMedRenumberingMap, R"(
Retrieves the node renumbering map from MED to Code_Aster.

Returns:
    dict[int, list[int]]: TypeMED -> [nodes].
        )" );
}
