/**
 * @file FortranParameters.h
 * @brief Access to the execution parameters from Fortran/C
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

#ifndef FORTRANPARAMETERS_H_
#define FORTRANPARAMETERS_H_

#include "aster.h"

#ifdef __cplusplus
extern "C" {
#endif

extern ASTERINTEGER DEFS( JDCGET, jdcget, _IN char *, STRING_SIZE );
extern void DEFSP( JDCSET, jdcset, _IN char *, STRING_SIZE, _IN ASTERINTEGER * );
extern PyObject *GetJdcAttr( _IN const char * );
extern void DEFP( RDTMAX, rdtmax, ASTERDOUBLE * );

extern PyObject *asterc_getopt( _IN const char * );
extern long asterc_getopt_long( _IN const char *, _OUT int * );
extern double asterc_getopt_double( _IN const char *, _OUT int * );
extern char *asterc_getopt_string( _IN const char *, _OUT int * );

#ifdef __cplusplus
}
#endif

#endif /* FORTRANPARAMETERS_H_ */
