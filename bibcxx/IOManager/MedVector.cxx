/**
 * @file MedVector.cxx
 * @brief Implementation de MedVector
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

#include "IOManager/MedVector.h"

#include "aster_pybind.h"

/* Pickling support */
template < typename TypeName >
MedVector< TypeName >::MedVector( const py::tuple &tup ) : MedVector() {
    _vector = tup[0].cast< decltype( _vector ) >();
    _cumSize = tup[1].cast< decltype( _cumSize ) >();
    _cmps = tup[2].cast< decltype( _cmps ) >();
    _cmpNb = tup[3].cast< int >();
    _cmpName = tup[4].cast< decltype( _cmpName ) >();
};

template MedVector< double >::MedVector( const py::tuple &tup );
template MedVector< long int >::MedVector( const py::tuple &tup );

/* Pickling support */
template < typename TypeName >
py::tuple MedVector< TypeName >::_getState() const {
    return py::make_tuple( _vector, _cumSize, _cmps, _cmpNb, _cmpName );
};

template py::tuple MedVector< double >::_getState() const;
template py::tuple MedVector< long int >::_getState() const;
