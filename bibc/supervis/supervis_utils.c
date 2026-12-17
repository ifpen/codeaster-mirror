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

/* Utilities of the supervisor that do not need the Python C-API */

#include "aster.h"

#include "supervis_utils.h"

#include "aster_fort_ds.h"
#include "aster_fort_jeveux.h"
#include "aster_fort_material.h"
#include "aster_fort_mesh.h"
#include "aster_fort_mpi.h"
#include "aster_fort_python.h"
#include "aster_fort_superv.h"
#include "aster_fort_utils.h"
#include "aster_mpi.h"
#include "aster_utils.h"
#include "shared_vars.h"

#include "PythonBindings/FortranSupervis.h"

#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

ASTERINTEGER DEF0( ISJVUP, isjvup ) {
    /* "is jeveux up ?" : retourne 1 si jeveux est démarré/initialisé, sinon 0. */
    return (ASTERINTEGER)get_sh_jeveux_status();
}

void DEFP( XFINI, xfini, _IN ASTERINTEGER *code ) {
    /* XFINI est n'appelé que par JEFINI avec code=19 (=EOFError) */
    /* jeveux est fermé */
    register_sh_jeveux_status( 0 );

    // Do not raise EOFError when using new language description.
    // interruptTry(*code);
}

/* ------------------------------------------------------------------ */
void PRE_myabort( _IN const char *nomFichier, _IN const int numeroLigne, _IN const char *message ) {
    /*
    Procedure : PRE_myabort
    Intention
            Cette procedure prepare la chaine de caracteres affichee par TraiteMessageErreur()
            en ajoutant devant cette chaine, le nom du fichier source et le numero
            de la ligne a partir desquels PRE_myabort a ete appelee.
            Puis elle appelle elle-meme TraiteMessageErreur().
            Voir aussi la macro MYABORT qui permet de generer automatiquement le nom
            du fichier et le numero de la ligne.
    */
    char *chaine = (char *)0;
    int longueur = 0;
    longueur += strlen( nomFichier );
    longueur += 1; /* pour le blanc de separation */
    longueur += 5; /* pour le numero de la ligne */
    longueur += 3; /* pour les deux points entre deux blancs */
    longueur += ( message != (const char *)0 ) ? strlen( message ) : 0;
    longueur += 1; /* pour le caractere de fin de chaine */

    chaine = (char *)( malloc( longueur * sizeof( char ) ) );
    sprintf( chaine, "%s %u : %s", nomFichier, numeroLigne, message );
    TraiteMessageErreur( chaine );

    free( chaine );
    chaine = (char *)0;
    longueur = 0;
}

/* ------------------------------------------------------------------ */
void gcncon2_( char *type, char *resul, STRING_SIZE ltype, int lresul ) {
    /* CCAR : cette fonction devrait s appeler gcncon mais elle est utilisee par
              tous les operateurs (???) et pas seulement dans les macros
              Pour le moment il a ete decide de ne pas l'emuler dans le superviseur
              Python mais d'utiliser les fonctions FORTRAN existantes
              Ceci a l avantage d'assurer la coherence entre tous les operateurs
              et de conserver les fonctionnalites de poursuite pour les macros
    */
    /*
      Entrees:
        type vaut soit
                '.' : le concept sera detruit en fin de job
                '_' : le concept ne sera pas detruit

      Sorties:
        resul  nom d'un concept delivre par le superviseur
               Ce nom est de la forme type // '000ijkl' ou ijkl est un nombre
               incremente a chaque appel pour garantir l unicite des noms

      Fonction:
        Delivrer un nom de concept non encore utilise et unique
    */
    MYABORT( "Cette procedure n est pas implementee" );
}

void DEFPS( INT_TO_STRING_CONVERSION, int_to_string_conversion, ASTERINTEGER *value, char *out,
            STRING_SIZE sout ) {
    char tmp[9];
    sprintf( tmp, "%-8ld", *value );
    CopyCStrToFStr( out, tmp, 8 );
    return;
}
