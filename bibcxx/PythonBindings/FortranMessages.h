/**
 * @file FortranMessages.h
 * @brief Interface functions between Fortran and the message logger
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

#ifndef FORTRANMESSAGES_H_
#define FORTRANMESSAGES_H_

#include "aster.h"

#ifdef __cplusplus
extern "C" {
#endif

extern void DEFSPSPSPPPPS( UTPRIN, utprin, _IN char *, _IN STRING_SIZE, _IN ASTERINTEGER *,
                           _IN char *, _IN STRING_SIZE, _IN ASTERINTEGER *, _IN char *,
                           _IN STRING_SIZE, _IN ASTERINTEGER *, _IN ASTERINTEGER *,
                           _IN ASTERINTEGER *, _IN ASTERDOUBLE *, _IN char *, _IN STRING_SIZE );
extern void DEFPP( CHKMSG, chkmsg, _IN ASTERINTEGER *, _OUT ASTERINTEGER * );
extern void DEFP( PRHEAD, prhead, _IN ASTERINTEGER * );

#ifdef __cplusplus
}
#endif

#endif /* FORTRANMESSAGES_H_ */
