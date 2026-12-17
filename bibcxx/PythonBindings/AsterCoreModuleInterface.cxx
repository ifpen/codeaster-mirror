/**
 * @file AsterCoreModuleInterface.cxx
 * @brief Definition of the 'aster_core' submodule of _libaster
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

#include "PythonBindings/AsterCoreModuleInterface.h"

#include "aster_fort_mpi.h"
#include "aster_fort_utils.h"
#include "aster_pybind.h"
#include "shared_vars.h"

/**
 * @brief Register the Python instances used from Fortran/libaster.
 *
 * The objects are stored as borrowed references: they are kept alive by the
 * Python side for the whole execution.
 */
static void register_jdc( py::module_ sub, py::object coreopts, py::object msglog ) {
    register_sh_params( coreopts.ptr() );
    register_sh_msglog( msglog.ptr() );

    // shortcut to 'coreopts.get_option'
    sub.attr( "get_option" ) = coreopts.attr( "get_option" );
}

/**
 * @brief Return the values of memory parameters (calls UTGTME).
 */
static py::tuple get_mem_stat( py::args args ) {
    // must match the length of the Fortran strings
    const std::size_t long_nompar = 8;
    ASTERINTEGER nbpar = static_cast< ASTERINTEGER >( args.size() );

    std::string nompar;
    nompar.reserve( nbpar * long_nompar );
    for ( auto arg : args ) {
        std::string name = py::cast< std::string >( arg );
        name.resize( long_nompar, ' ' );
        nompar += name;
    }

    VectorReal valres( nbpar, 0. );
    ASTERINTEGER codret = 0;
    CALL_UTGTME( &nbpar, nompar.data(), valres.data(), &codret );

    return py::make_tuple( py::tuple( py::cast( valres ) ), codret );
}

/**
 * @brief Communicate the execution status in parallel (calls ASMPI_WARN).
 */
static void mpi_warn( const ASTERINTEGER value ) {
    ASTERINTEGER iexc = value;
    CALL_ASMPI_WARN( &iexc );
}

void exportAsterCoreModuleToPython( py::module_ &mod ) {
    auto sub = mod.def_submodule( "aster_core", R"(
Core functions of code_aster.

It gives access to the main objects for Fortran calls
(execution parameters, message logger) and informations about the execution.
'get_option' is added by 'register' as a shortcut to 'ExecutionParameter.get_option'.
        )" );

    sub.def(
        "register",
        [sub]( py::object coreopts, py::object msglog ) { register_jdc( sub, coreopts, msglog ); },
        R"(
Register the global objects used from Fortran/libaster.

Arguments:
    coreopts (ExecutionParameter): Execution parameters.
    msglog (MessageLog): Message logger.
        )",
        py::arg( "coreopts" ), py::arg( "msglog" ) );

    sub.def( "get_mem_stat", &get_mem_stat, R"(
Return the values of memory parameters (interface to UTGTME).

Arguments:
    *args (str): Names of the parameters (for example "VMPEAK", "CMAX_JV").

Returns:
    tuple[tuple[float], int]: Values of the parameters and return code.
        )" );

    sub.def( "MPI_Warn", &mpi_warn, R"(
Communicate the execution status to the other processes (interface to ASMPI_WARN).

Arguments:
    value (int): Status.
        )",
             py::arg( "value" ) );
}
