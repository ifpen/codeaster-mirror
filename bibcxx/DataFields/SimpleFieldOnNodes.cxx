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

#include "DataFields/SimpleFieldOnNodes.h"

#include "aster_pybind.h"

/* Pickling support */
template < class ValueType >
SimpleFieldOnNodes< ValueType >::SimpleFieldOnNodes( const py::tuple &tup )
    : SimpleFieldOnNodes( tup[0].cast< std::string >(), tup[1].cast< BaseMeshPtr >() ) {
    build();
};

template < class ValueType >
py::tuple SimpleFieldOnNodes< ValueType >::_getState() const {
    return py::make_tuple( getName(), getMesh() );
};

template SimpleFieldOnNodes< ASTERDOUBLE >::SimpleFieldOnNodes( const py::tuple &tup );
template py::tuple SimpleFieldOnNodes< ASTERDOUBLE >::_getState() const;
template SimpleFieldOnNodes< long >::SimpleFieldOnNodes( const py::tuple &tup );
template py::tuple SimpleFieldOnNodes< long >::_getState() const;
template SimpleFieldOnNodes< ASTERCOMPLEX >::SimpleFieldOnNodes( const py::tuple &tup );
template py::tuple SimpleFieldOnNodes< ASTERCOMPLEX >::_getState() const;
