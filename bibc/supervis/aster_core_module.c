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

/*
 * Module for the core functions of Code_Aster :
 *  - give access to the main object (for fortran calls) :
 *      - JDC : current JDC object,
 *      - CoreOptions : command line options + basic informations
 *      - MessageLog : utility to print message,
 *      - aster_core : pure python module that define functions more easily
 *        than here.
 *  - give informations about the execution.
 */
#include "aster.h"

#include "aster_core_module.h"

#include "aster_exceptions.h"
#include "aster_fort_mpi.h"
#include "aster_fort_utils.h"
#include "aster_mpi.h"
#include "aster_utils.h"
#include "shared_vars.h"
#include "supervis_utils.h"

#include <signal.h>

/*! aster_core C module */
static PyObject *aster_core = (PyObject *)0;

static char register_jdc_doc[] = "Enregistre des objets globaux.";

static PyObject *register_jdc( PyObject *self, PyObject *args ) {
    /*
     * Register the Python instances for usage from fortran/libaster
     */
    PyObject *val;
    PyObject *coreopts, *msglog;
    if ( !PyArg_ParseTuple( args, "OO:register_jdc", &coreopts, &msglog ) )
        return NULL;
    register_sh_params( coreopts );
    register_sh_msglog( msglog );

    // Add some wrappers for convenience
    val = PyObject_GetAttrString( coreopts, "get_option" );
    if ( PyObject_SetAttrString( aster_core, "get_option", val ) < 0 )
        MYABORT( "erreur lors de l'initialisation de 'aster_core.get_option'." );

    Py_DECREF( val );
    Py_INCREF( Py_None );
    return Py_None;
}

static char get_mem_stat_doc[] = "Interface d'appel a la routine fortran UTGTME.\n";

static PyObject *asterc_get_mem_stat( PyObject *self, PyObject *args ) {
    /*
     *  Interface d'appel à la routine fortran UTGTME
     */
    PyObject *t_valres, *t_res;
    int inbpar;
    ASTERINTEGER nbpar, codret;
    char *nompar;
    ASTERDOUBLE *valres;
    /* doit impérativement correspondre aux longueurs des chaines de caractères
     * fortran */
    STRING_SIZE long_nompar = 8;
    void *malloc( size_t size );

    /* Conversion en tableaux de chaines */
    inbpar = (int)PyTuple_Size( args );
    nbpar = (ASTERINTEGER)inbpar;
    nompar = MakeTabFStr( inbpar, long_nompar );
    convertxt( inbpar, args, nompar, long_nompar );

    /* allocation des variables de sortie */
    valres = (ASTERDOUBLE *)malloc( nbpar * sizeof( ASTERDOUBLE ) );

    CALL_UTGTME( &nbpar, nompar, valres, &codret );

    t_valres = MakeTupleFloat( (long)inbpar, valres );

    /* retour de la fonction */
    t_res = PyTuple_New( 2 );
    PyTuple_SetItem( t_res, 0, t_valres );
    PyTuple_SetItem( t_res, 1, PyLong_FromLong( (long)codret ) );

    FreeStr( nompar );
    free( valres );

    return t_res;
}

/*
 * Functions to communicate the execution status in parallel
 */

static PyObject *aster_mpi_warn( PyObject *self, PyObject *args ) {
    int ok = 0, value = 0;
    ASTERINTEGER iexc = 0;
    ok = PyArg_ParseTuple( args, "i", &value );
    /* call ASMPI_WARN */
    iexc = (ASTERINTEGER)value;
    try {
        CALL_ASMPI_WARN( &iexc );
    }
    exceptAll { raiseException(); }
    endTry();
    Py_INCREF( Py_None );
    return Py_None;
}

/*
 * Methods of the aster_core module.
 */
static PyMethodDef methods[] = { { "register", register_jdc, METH_VARARGS, register_jdc_doc },
                                 { "get_mem_stat", asterc_get_mem_stat, METH_VARARGS,
                                   get_mem_stat_doc },
                                 { "MPI_Warn", aster_mpi_warn, METH_VARARGS },
                                 // { "get_option",  ... } : method added in register_jdc
                                 { NULL, NULL, 0, NULL } };

static struct PyModuleDef aster_core_def = {
    PyModuleDef_HEAD_INIT, "aster_core", NULL, -1, methods, NULL, NULL, NULL, NULL
};

#ifndef ASTER_WITHOUT_PYMOD
PyObject *PyInit_aster_core( void ) {
    aster_core = PyModule_Create( &aster_core_def );
    return aster_core;
}
#endif
