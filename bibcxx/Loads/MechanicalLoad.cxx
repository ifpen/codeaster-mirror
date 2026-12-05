/**
 * @file MechanicalLoad.cxx
 * @brief Implementation of MechanicalLoad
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

#include "Loads/MechanicalLoad.h"

#include "aster_pybind.h"

/* Pickling support */
template < class ConstantFieldOnCellsType >
MechanicalLoad< ConstantFieldOnCellsType >::MechanicalLoad( const py::tuple &tup )
    : MechanicalLoad( tup[0].cast< std::string >(), tup[1].cast< ModelPtr >(),
                      tup[2].cast< FiniteElementDescriptorPtr >() ) {}

template < class ConstantFieldOnCellsType >
py::tuple MechanicalLoad< ConstantFieldOnCellsType >::_getState() const {
    return py::make_tuple( getName(), getModel(), getFiniteElementDescriptor() );
};

template MechanicalLoad< ConstantFieldOnCellsReal >::MechanicalLoad( const py::tuple &tup );
template py::tuple MechanicalLoad< ConstantFieldOnCellsReal >::_getState() const;
template MechanicalLoad< ConstantFieldOnCellsChar24 >::MechanicalLoad( const py::tuple &tup );
template py::tuple MechanicalLoad< ConstantFieldOnCellsChar24 >::_getState() const;
template MechanicalLoad< ConstantFieldOnCellsComplex >::MechanicalLoad( const py::tuple &tup );
template py::tuple MechanicalLoad< ConstantFieldOnCellsComplex >::_getState() const;
