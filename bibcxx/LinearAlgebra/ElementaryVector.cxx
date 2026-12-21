/**
 * @file ElementaryVector.cxx
 * @brief Explicit instantiations of ElementaryVector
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

#include "LinearAlgebra/ElementaryVector.h"

#include "aster_pybind.h"

/* Pickling support */
template < typename ValueType, PhysicalQuantityEnum PhysicalQuantity >
ElementaryVector< ValueType, PhysicalQuantity >::ElementaryVector( const py::tuple &tup )
    : ElementaryVector( tup[0].cast< std::string >(), tup[1].cast< ModelPtr >() ) {};

// Explicit instantiations (declared as extern template in the header)
template class ElementaryVector< ASTERDOUBLE, Displacement >;
template class ElementaryVector< ASTERDOUBLE, Temperature >;
template class ElementaryVector< ASTERCOMPLEX, Pressure >;
