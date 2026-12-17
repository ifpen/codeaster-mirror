/**
 * @file AsterFonctionsModuleInterface.cxx
 * @brief Definition of the 'aster_fonctions' submodule of _libaster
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

#include "PythonBindings/AsterFonctionsModuleInterface.h"

#include "aster_pybind.h"

extern "C" void calc_SPEC_OSCI( int nbpts, double *vale_x, double *vale_y, int len_f,
                                double *l_freq, int len_a, double *l_amor, double *spectr );

using ArrayReal = py::array_t< double, py::array::c_style | py::array::forcecast >;

static ArrayReal SPEC_OSCI( ArrayReal vale_x, ArrayReal vale_y, ArrayReal l_freq,
                            ArrayReal l_amor ) {
    if ( vale_x.ndim() != 1 || vale_y.ndim() != 1 || l_freq.ndim() != 1 || l_amor.ndim() != 1 ) {
        throw py::type_error( "one-dimensional arrays are expected" );
    }
    if ( vale_x.shape( 0 ) != vale_y.shape( 0 ) ) {
        throw py::type_error( "abscissas and ordinates must have the same size" );
    }
    if ( vale_x.shape( 0 ) <= 1 ) {
        throw py::type_error( "not enough values in abscissas and ordinates" );
    }

    const int nbpts = static_cast< int >( vale_x.shape( 0 ) );
    const int len_f = static_cast< int >( l_freq.shape( 0 ) );
    const int len_a = static_cast< int >( l_amor.shape( 0 ) );

    ArrayReal spectr( { static_cast< py::ssize_t >( len_a ), py::ssize_t( 3 ),
                        static_cast< py::ssize_t >( len_f ) } );
    calc_SPEC_OSCI( nbpts, vale_x.mutable_data(), vale_y.mutable_data(), len_f,
                    l_freq.mutable_data(), len_a, l_amor.mutable_data(), spectr.mutable_data() );
    return spectr;
}

void exportAsterFonctionsModuleToPython( py::module_ &mod ) {
    auto sub = mod.def_submodule( "aster_fonctions", "Operations on function objects." );

    sub.def( "SPEC_OSCI", &SPEC_OSCI, R"(
Compute the oscillator response spectrum (SPEC_OSCI operation of CALC_FONCTION).

Arguments:
    vale_x (list[float]): Abscissas (time) of the accelerogram.
    vale_y (list[float]): Ordinates of the accelerogram.
    l_freq (list[float]): Frequencies.
    l_amor (list[float]): Damping ratios.

Returns:
    numpy.ndarray: Spectrum of shape (len(l_amor), 3, len(l_freq)).
        )",
             py::arg( "vale_x" ), py::arg( "vale_y" ), py::arg( "l_freq" ), py::arg( "l_amor" ) );
}
