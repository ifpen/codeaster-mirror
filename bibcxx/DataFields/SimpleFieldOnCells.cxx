/**
 * @file SimpleFieldOnNodes.cxx
 * @brief Implementation de SimpleFieldOnNodes vide car SimpleFieldOnNodes est un template
 * @author Nicolas Sellenet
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

#include "DataFields/SimpleFieldOnCells.h"

#include "aster_pybind.h"

/* Pickling support */
template < class ValueType >
SimpleFieldOnCells< ValueType >::SimpleFieldOnCells( const py::tuple &tup )
    : SimpleFieldOnCells( tup[0].cast< std::string >(), tup[1].cast< BaseMeshPtr >() ) {
    build();
};

template < class ValueType >
py::tuple SimpleFieldOnCells< ValueType >::_getState() const {
    return py::make_tuple( getName(), getMesh() );
};

template SimpleFieldOnCells< ASTERDOUBLE >::SimpleFieldOnCells( const py::tuple &tup );
template py::tuple SimpleFieldOnCells< ASTERDOUBLE >::_getState() const;
template SimpleFieldOnCells< ASTERCOMPLEX >::SimpleFieldOnCells( const py::tuple &tup );
template py::tuple SimpleFieldOnCells< ASTERCOMPLEX >::_getState() const;
template SimpleFieldOnCells< ASTERINTEGER >::SimpleFieldOnCells( const py::tuple &tup );
template py::tuple SimpleFieldOnCells< ASTERINTEGER >::_getState() const;
