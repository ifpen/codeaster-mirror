/**
 * @file FortranParameters.cxx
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

#include "astercxx.h"

#include "PythonBindings/FortranParameters.h"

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
#include "execution_options.h"
#include "shared_vars.h"
#include "supervis_utils.h"

extern "C" {

/*
 * Functions based on JDC object.
 */
ASTERINTEGER DEFS( JDCGET, jdcget, char *attr, STRING_SIZE l_attr ) {
    /*
     * Permet de récupérer la valeur entière d'un attribut du jdc.
     */
    PyObject *val;
    ASTERINTEGER value;

    val = PyObject_CallMethod( get_sh_params(), "get_option", "s#", attr, l_attr );
    if ( val == NULL ) {
        MYABORT( "erreur dans JDCGET" );
    }
    if ( !PyLong_Check( val ) )
        MYABORT( "Seuls les attributs de type entier peuvent etre recuperes !" );

    value = (ASTERINTEGER)PyLong_AsLong( val );

    Py_XDECREF( val );
    return value;
}

void DEFSP( JDCSET, jdcset, char *attr, STRING_SIZE l_attr, ASTERINTEGER *value ) {
    /*
     * Permet de positionner la valeur entière d'un attribut du jdc à `value`.
     */
    PyObject *res;

    res = PyObject_CallMethod( get_sh_params(), "set_option", "s#l", attr, l_attr, (long)*value );
    if ( res == NULL )
        MYABORT( "erreur dans JDCSET" );
    Py_XDECREF( res );
}

PyObject *GetJdcAttr( _IN const char *attribut ) {
    /*
     * Retourne un attribut du 'jdc' en tant que PyObject.
     *
     * Return value: New reference.
     */
    PyObject *objattr;
    objattr = PyObject_GetAttrString( get_sh_params(), attribut );
    /* traiter l'erreur "objattr == NULL" dans l'appelant */
    return objattr;
}

void DEFP( RDTMAX, rdtmax, _IN ASTERDOUBLE *tsub ) {
    /*
     * Réduit le temps maximum de l'exécution : tpmax = tpmax - tsub
     */
    PyObject *res;

    res = PyObject_CallMethod( get_sh_params(), "sub_tpmax", "d", (double)( *tsub ) );
    if ( res == NULL )
        MYABORT( "erreur dans RDTMAX" );
    // reset du cache
    reset_tpmax();
    Py_DECREF( res );
    return;
}

/*
 * Functions based on CoreOpts object.
 */
PyObject *asterc_getopt( _IN const char *option ) {
    /*
     * Interface Fortran/Python pour récupérer une option de la ligne de commande.
     * Retourne :
     *  iret = 0 : tout est ok
     *  iret > 0   erreur
     *      iret = 1 : longueur de valk insuffisante, valeur tronquée
     *      iret = 4 : option inexistante, type incorrect.
     */
    PyObject *res;

    res = PyObject_CallMethod( get_sh_params(), "get_option", "s", option );
    if ( !res )
        MYABORT( "erreur lors de l'appel a la methode CoreOptions.get_option" );

    return res;
}

long asterc_getopt_long( _IN const char *option, _OUT int *iret ) {
    /*
     * Interface C/Python pour récupérer une option de la ligne de commande.
     * Retourne la valeur et un code retour :
     *  iret = 0 : tout est ok
     *  iret = 4 : option inexistante, type incorrect.
     */
    PyObject *res;
    long value = 0;
    *iret = 4;
    res = asterc_getopt( option );
    if ( PyLong_Check( res ) ) {
        value = PyLong_AsLong( res );
        *iret = 0;
    } else if ( PyLong_Check( res ) ) {
        value = PyLong_AsLong( res );
        *iret = 0;
    }
    Py_DECREF( res );
    return value;
}

double asterc_getopt_double( _IN const char *option, _OUT int *iret ) {
    /*
     * Interface C/Python pour récupérer une option de la ligne de commande.
     * Retourne la valeur et un code retour :
     *  iret = 0 : tout est ok
     *  iret = 4 : option inexistante, type incorrect.
     */
    PyObject *res;
    double value = 0.;
    *iret = 4;
    res = asterc_getopt( option );
    if ( PyFloat_Check( res ) ) {
        value = PyFloat_AsDouble( res );
        *iret = 0;
    } else if ( PyLong_Check( res ) ) {
        value = (double)PyLong_AsLong( res );
        *iret = 0;
    }
    Py_DECREF( res );
    return value;
}

char *asterc_getopt_string( _IN const char *option, _OUT int *iret ) {
    /*
     * Interface C/Python pour récupérer une option de la ligne de commande.
     * Retourne la valeur et un code retour :
     *  iret = 0 : tout est ok
     *  iret = 4 : option inexistante, type incorrect.
     */
    PyObject *res;
    char *value = NULL;
    const char *stmp = NULL;
    STRING_SIZE lv;
    *iret = 4;
    res = asterc_getopt( option );
    if ( PyUnicode_Check( res ) ) {
        stmp = PyUnicode_AsUTF8( res );
        lv = strlen( stmp );
        value = MakeFStrFromCStr( stmp, strlen( stmp ) );
        *iret = 0;
    }
    Py_DECREF( res );
    return value;
}

} // extern "C"
