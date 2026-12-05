/**
 * @file ConstantFieldOnCells.cxx
 * @brief Implementation de ConstantFieldOnCells vide car ConstantFieldOnCells est un template
 * @author Natacha Bereux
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

#include "DataFields/ConstantFieldOnCells.h"

#include "aster_pybind.h"

/* Pickling support */
template < class ValueType >
ConstantFieldOnCells< ValueType >::ConstantFieldOnCells( const py::tuple &tup )
    : ConstantFieldOnCells( tup[0].cast< std::string >(), tup[1].cast< BaseMeshPtr >(),
                            tup[2].cast< FiniteElementDescriptorPtr >() ) {
    this->updateValuePointers();
};

template < class ValueType >
py::tuple ConstantFieldOnCells< ValueType >::_getState() const {
    return py::make_tuple( getName(), getMesh(), getFiniteElementDescriptor() );
};

template ConstantFieldOnCells< ASTERDOUBLE >::ConstantFieldOnCells( const py::tuple &tup );
template py::tuple ConstantFieldOnCells< ASTERDOUBLE >::_getState() const;
template ConstantFieldOnCells< ASTERINTEGER >::ConstantFieldOnCells( const py::tuple &tup );
template py::tuple ConstantFieldOnCells< ASTERINTEGER >::_getState() const;
template ConstantFieldOnCells< ASTERCOMPLEX >::ConstantFieldOnCells( const py::tuple &tup );
template py::tuple ConstantFieldOnCells< ASTERCOMPLEX >::_getState() const;
template ConstantFieldOnCells< JeveuxChar8 >::ConstantFieldOnCells( const py::tuple &tup );
template py::tuple ConstantFieldOnCells< JeveuxChar8 >::_getState() const;
template ConstantFieldOnCells< JeveuxChar16 >::ConstantFieldOnCells( const py::tuple &tup );
template py::tuple ConstantFieldOnCells< JeveuxChar16 >::_getState() const;
template ConstantFieldOnCells< JeveuxChar24 >::ConstantFieldOnCells( const py::tuple &tup );
template py::tuple ConstantFieldOnCells< JeveuxChar24 >::_getState() const;
