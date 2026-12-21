/* -------------------------------------------------------------------- */
/* Copyright (C) 1991 - 2026 - EDF - www.code-aster.org             */
/* This file is part of code_aster.                                     */
/*                                                                      */
/* code_aster is free software: you can redistribute it and/or modify   */
/* it under the terms of the GNU General Public License as published by */
/* the Free Software Foundation, either version 3 of the License, or    */
/* (at your option) any later version.                                  */
/*                                                                      */
/* code_aster is distributed in the hope that it will be useful,        */
/* but WITHOUT ANY WARRANTY; without even the implied warranty of       */
/* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the        */
/* GNU General Public License for more details.                         */
/*                                                                      */
/* You should have received a copy of the GNU General Public License    */
/* along with code_aster.  If not, see <http://www.gnu.org/licenses/>.  */
/* -------------------------------------------------------------------- */

#ifndef SUPERVIS_UTILS_H_
#define SUPERVIS_UTILS_H_

#include "aster.h"

#ifdef __cplusplus
extern "C" {
#endif

#ifdef __FILE_NAME__
#define PATH __FILE_NAME__
#else
#define PATH __FILE__
#endif

extern void PRE_myabort( _IN const char *nomFichier, _IN const int numeroLigne,
                         _IN const char *message );
#define MYABORT( message ) PRE_myabort( PATH, __LINE__, message )

#define CALL_ISJVUP() CALL0( ISJVUP, isjvup )
extern ASTERINTEGER DEF0( ISJVUP, isjvup );

extern void CALLP( XFINI, xfini, _IN ASTERINTEGER * );

extern void gcncon2_( char *, char *, STRING_SIZE, int );

extern void DEFPS( INT_TO_STRING_CONVERSION, int_to_string_conversion, ASTERINTEGER *, char *,
                   STRING_SIZE );

#ifdef __cplusplus
}
#endif

#endif /* SUPERVIS_UTILS_H_ */
