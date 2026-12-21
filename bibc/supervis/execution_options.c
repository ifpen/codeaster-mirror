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

/* Access to the execution options from Fortran (no direct use of the Python C-API) */

#include "execution_options.h"

#include "aster_utils.h"

#include "PythonBindings/FortranParameters.h"

static double _cache_tpmax = -1.;

void reset_tpmax() {
    /*
     * Reset le cache de tpmax.
     * La valeur est mise en cache pour éviter le passage au Python à chaque
     * appel de uttrst/uttcp0/uttcpu.
     */
    _cache_tpmax = -1;
}

double get_tpmax() {
    /*
     * Retourne le temps maximum autorisé pour l'exécution
     */
    int iret = 0;
    double tpmax;
    if ( _cache_tpmax < 0 ) {
        tpmax = asterc_getopt_double( "tpmax", &iret );
        if ( iret == 0 ) {
            _cache_tpmax = tpmax;
        }
    }
    return _cache_tpmax;
}

void DEFSPP( GTOPTI, gtopti, _IN char *option, STRING_SIZE lopt, _OUT ASTERINTEGER *vali,
             _OUT ASTERINTEGER *iret ) {
    /*
     * Interface C/Python pour récupérer une option de la ligne de commande.
     * Retourne la valeur et un code retour :
     *  iret = 0 : tout est ok
     *  iret = 4 : option inexistante, type incorrect.
     */
    long value;
    int ret = 0;
    char *sopt;
    sopt = MakeCStrFromFStr( option, lopt );
    value = asterc_getopt_long( sopt, &ret );

    *vali = (ASTERINTEGER)value;
    *iret = (ASTERINTEGER)ret;
    FreeStr( sopt );
}

void DEFSPP( GTOPTR, gtoptr, _IN char *option, STRING_SIZE lopt, _OUT ASTERDOUBLE *valr,
             _OUT ASTERINTEGER *iret ) {
    /*
     * Interface C/Python pour récupérer une option de la ligne de commande.
     * Retourne la valeur et un code retour :
     *  iret = 0 : tout est ok
     *  iret = 4 : option inexistante, type incorrect.
     */
    double value;
    int ret = 0;
    char *sopt;
    sopt = MakeCStrFromFStr( option, lopt );
    value = asterc_getopt_double( sopt, &ret );

    *valr = (ASTERDOUBLE)value;
    *iret = (ASTERINTEGER)ret;
    FreeStr( sopt );
}

void DEFSSP( GTOPTK, gtoptk, _IN char *option, STRING_SIZE lopt, _OUT char *valk, STRING_SIZE lvalk,
             _OUT ASTERINTEGER *iret ) {
    /*
     * Interface C/Python pour récupérer une option de la ligne de commande.
     * Retourne la valeur et un code retour :
     *  iret = 0 : tout est ok
     *  iret = 1 : longueur de valk insuffisante, valeur tronquée
     *  iret = 4 : option inexistante, type incorrect.
     */
    char *value;
    int ret = 0;
    char *sopt;
    sopt = MakeCStrFromFStr( option, lopt );
    value = asterc_getopt_string( sopt, &ret );

    if ( ret == 0 ) {
        if ( strlen( value ) > lvalk )
            ret = 1;
        CopyCStrToFStr( valk, value, lvalk );
    }
    *iret = (ASTERINTEGER)ret;
    FreeStr( sopt );
    FreeStr( value );
}
