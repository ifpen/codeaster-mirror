/**
 * @file FortranSupervis.h
 * @brief Interface functions between Fortran and the Python supervisor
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

#ifndef FORTRANSUPERVIS_H_
#define FORTRANSUPERVIS_H_

#include "aster.h"

#ifdef __cplusplus
extern "C" {
#endif

extern void TraiteMessageErreur( _IN char * );

extern void getvpy( const char *, const char *, const int, PyObject ** );

extern void DEFSSP( CHEKSD, cheksd, _IN char *, _IN STRING_SIZE, _IN char *, _IN STRING_SIZE,
                    _OUT ASTERINTEGER * );

#ifdef __cplusplus
}
#endif

#endif /* FORTRANSUPERVIS_H_ */
