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

#ifndef ASTER_PETSC_H_
#define ASTER_PETSC_H_

#include "aster.h"

#ifdef __cplusplus
extern "C" {
#endif

#ifdef ASTER_HAVE_PETSC
extern void charToPetscArgcArgv( char *, const char *, char **, int * );

extern void DEFSP( ASTER_PETSC_INITIALIZE, aster_petsc_initialize, _IN char *, _IN STRING_SIZE,
                   ASTERINTEGER * );

extern void DEF0( ASTER_PETSC_FINALIZE, aster_petsc_finalize );
#endif

#ifdef __cplusplus
}
#endif

#endif /* ASTER_PETSC_H_ */
