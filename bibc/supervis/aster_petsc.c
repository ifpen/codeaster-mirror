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

/* Initialization and finalization of PETSc */

#include "aster_petsc.h"

#include "aster_utils.h"
#include "supervis_utils.h"

#include <stdlib.h>
#include <string.h>

#ifdef ASTER_HAVE_PETSC
#include "petsc.h"
#endif

#ifdef ASTER_HAVE_PETSC
void charToPetscArgcArgv( char *buffer, const char *delim, char **Output, int *index ) {

    int partcount = 0;
    *index = 0;
    Output[partcount++] = (char *)"petsc_aster";
    *index += 1;
    Output[partcount++] = buffer;

    char *ptr = buffer;

    while ( ptr != 0 ) { // check if the string is over
        ptr = strstr( ptr, delim );
        if ( ptr != NULL ) {
            *ptr = 0;
            Output[partcount++] = ptr + strlen( delim );
            ptr = ptr + strlen( delim );
            *index += 1;
            if ( *index > 2499 )
                MYABORT( "Erreur dans charToPetscArgcArgv" );
        }
    }
    Output[partcount++] = NULL;
    *index += 1;
}

void DEFSP( ASTER_PETSC_INITIALIZE, aster_petsc_initialize, _IN char *options,
            _IN STRING_SIZE loptions, ASTERINTEGER *ierr ) {
    int ierr2 = 0;
    char **myargs;
    char *options2;
    int myargc;

    options2 = MakeCStrFromFStr( options, loptions );
    myargs = (char **)malloc( 2500 * sizeof( *myargs ) );

    charToPetscArgcArgv( options2, " ", myargs, &myargc );

    *ierr = (ASTERINTEGER)PetscInitialize( &myargc, &myargs, NULL, NULL );
    ierr2 = (ASTERINTEGER)PetscInitializeFortran();
    *ierr += ierr2;
    ierr2 = (ASTERINTEGER)PetscLogDefaultBegin();
    *ierr += ierr2;

    FreeStr( options2 );
    free( myargs );
};

void DEF0( ASTER_PETSC_FINALIZE, aster_petsc_finalize ) { PetscFinalize(); };

#endif
