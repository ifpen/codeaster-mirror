/**
 * @file Node.cxx
 * @brief Implementation of Node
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

#include "Meshes/Node.h"

#include "aster_pybind.h"

/* Pickling support */
Node::Node( const py::tuple &tup )
    : Node( tup[0].cast< ASTERINTEGER >(), tup[1].cast< std::array< ASTERDOUBLE, 3 > >() ) {};

py::tuple Node::_getState() const { return py::make_tuple( _id, _coor ); };
