/**
 * @file FortranMessages.cxx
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

#include "astercxx.h"

#include "PythonBindings/FortranMessages.h"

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
#include "supervis_utils.h"

#include "PythonBindings/FortranParameters.h"

extern "C" {

/*
 * Functions based on MessageLog object.
 */
void DEFSPSPSPPPPS( UTPRIN, utprin, _IN char *typmess, _IN STRING_SIZE ltype,
                    _IN ASTERINTEGER *exc_typ, _IN char *idmess, _IN STRING_SIZE lidmess,
                    _IN ASTERINTEGER *nbk, _IN char *valk, _IN STRING_SIZE lvk,
                    _IN ASTERINTEGER *nbi, _IN ASTERINTEGER *vali, _IN ASTERINTEGER *nbr,
                    _IN ASTERDOUBLE *valr, _IN char *fname, _IN STRING_SIZE lfn ) {
    /*
     * Fortran/Python interface to print the messages.
     *
     * WARNING: In the case that the error indicator has already been set, we must
     * restore it after PyObject_CallMethod.
     */
    char test = ' ';
    char *kvar;
    int i, iret, iexc = 0;
    PyObject *args, *kwargs, *pyfname, *pFunc, *res;
    PyObject *tup_valk, *tup_vali, *tup_valr;
    PyObject *etype, *eval, *etb;

    if ( PyErr_Occurred() ) {
        iexc = 1;
        PyErr_Fetch( &etype, &eval, &etb );
    }

    tup_valk = PyTuple_New( (Py_ssize_t)*nbk );
    for ( i = 0; i < *nbk; i++ ) {
        kvar = valk + i * lvk;
        char *copyChaine = MakeCStrFromFStr( kvar, lvk );
        PyTuple_SetItem( tup_valk, i, PyUnicode_FromString( copyChaine ) );
        FreeStr( copyChaine );
    }

    tup_vali = PyTuple_New( (Py_ssize_t)*nbi );
    for ( i = 0; i < *nbi; i++ ) {
        PyTuple_SetItem( tup_vali, i, PyLong_FromLong( (long)vali[i] ) );
    }

    tup_valr = PyTuple_New( (Py_ssize_t)*nbr );
    for ( i = 0; i < *nbr; i++ ) {
        PyTuple_SetItem( tup_valr, i, PyFloat_FromDouble( (double)valr[i] ) );
    }

    args = Py_BuildValue( "s#s#OOOi", typmess, ltype, idmess, lidmess, tup_valk, tup_vali, tup_valr,
                          (int)*exc_typ );
    kwargs = PyDict_New();
    pyfname = PyUnicode_FromStringAndSize( fname, lfn );
    iret = PyDict_SetItemString( kwargs, "files", pyfname );
    if ( iret != 0 ) {
        MYABORT( "error the given filename in utprin" );
    }

    res = PyObject_Call( get_sh_msglog(), args, kwargs );
    if ( !res ) {
        MYABORT( "erreur lors de l'appel a MessageLog" );
    }
    if ( iexc == 1 ) {
        PyErr_Restore( etype, eval, etb );
    }

    Py_DECREF( pyfname );
    Py_DECREF( args );
    Py_XDECREF( kwargs );
    Py_DECREF( tup_valk );
    Py_DECREF( tup_vali );
    Py_DECREF( tup_valr );
    Py_DECREF( res );
}

void DEFPP( CHKMSG, chkmsg, _IN ASTERINTEGER *info_alarm, _OUT ASTERINTEGER *iret ) {
    /*
     * Interface Fortran/Python pour la vérification que tout s'est bien
     * passé, destinée à etre appelée dans FIN ou au cours d'une commande.
     * Argument IN :
     *    info_alarm = 1  on vérifie si les alarmes ignorées ont été émises ou
     * non. = 0  on ne fait pas cette vérif Retourne : iret = 0 : tout est ok iret
     * > 0   erreur
     */
    PyObject *res;

    res = PyObject_CallMethod( get_sh_msglog(), "check_counter", "i", (int)*info_alarm );
    if ( !res )
        MYABORT( "erreur lors de l'appel a la methode MessageLog.check_counter" );
    *iret = (ASTERINTEGER)PyLong_AsLong( res );

    Py_DECREF( res );
}

void DEFSS( UTALRM, utalrm, _IN char *is_bool, _IN STRING_SIZE lbool, _IN char *idmess,
            _IN STRING_SIZE lidm ) {
    /* Interface Fortran/Python pour masquer et rétablir l'affichage d'une alarme.
     *
     * call utalrm('OFF', 'CALCULEL5_7') == MasquerAlarme('CALCULEL5_7')
     * call utalrm('ON', 'CALCULEL5_7') == RetablirAlarme('CALCULEL5_7')
     */
    char *onoff, *s_id;
    PyObject *res;

    onoff = MakeCStrFromFStr( is_bool, lbool );
    s_id = MakeCStrFromFStr( idmess, lidm );

    if ( !strcmp( onoff, "OFF" ) ) {
        res = PyObject_CallMethod( get_sh_msglog(), "disable_alarm", "sO", s_id, Py_True );
    } else {
        res = PyObject_CallMethod( get_sh_msglog(), "reset_alarm", "sO", s_id, Py_True );
    }

    Py_DECREF( res );
    FreeStr( onoff );
    FreeStr( s_id );
}

void DEFP( GTALRM, gtalrm, _OUT ASTERINTEGER *nb ) {
    /* Interface Fortran/Python pour obtenir si des alarmes ont été émises.
     */
    PyObject *res;
    res = PyObject_CallMethod( get_sh_msglog(), "get_info_alarm_nb", "" );
    if ( !res )
        MYABORT( "erreur lors de l'appel a la methode 'get_info_alarm_nb'" );
    *nb = (ASTERINTEGER)PyLong_AsLong( res );
    Py_DECREF( res );
}

void DEFP( PRHEAD, prhead, _IN ASTERINTEGER *part ) {
    /*
     * Interface Fortran/Python pour l'affichage des informations systèmes
     * en début d'exécution
     * Voir help(aster_core.print_header)
     */
    PyObject *res;
    PyObject *func = GetJdcAttr( "print_header" );
    res = PyObject_CallFunction( func, "i", (int)( *part ) );
    if ( !res )
        MYABORT( "erreur lors de l'appel a la fonction E_Global.print_header" );
    Py_DECREF( func );
    Py_DECREF( res );
}

void DEFSSPPPPPPPPPPPP( TESTRESU_PRINT, testresu_print, _IN char *refer, _IN STRING_SIZE lref,
                        _IN char *legend, _IN STRING_SIZE lleg, _IN ASTERINTEGER *llab,
                        _IN ASTERINTEGER *skip, _IN ASTERINTEGER *rela, _IN ASTERDOUBLE *tole,
                        _IN ASTERINTEGER *typ, _IN ASTERDOUBLE *refr, _IN ASTERDOUBLE *valr,
                        _IN ASTERINTEGER *refi, _IN ASTERINTEGER *vali, _IN ASTERDOUBLE *refc,
                        _IN ASTERDOUBLE *valc, _IN ASTERDOUBLE *compare ) {
    /*
        Interface Fortran/C pour imprimer le résultat d'un TEST_RESU

        def testresu_print(type_ref, legend, label, skip, relative,
                           tole, ref, val, compare=1.):
    */
    PyObject *res, *func, *args, *kwargs, *ref, *val, *comp = NULL;
    int ityp;

    func = PyObject_GetAttrString( get_sh_params(), "testresu_print" );
    /* positional arguments */
    args = Py_BuildValue( "s#s#llld", refer, lref, legend, lleg, (long)( *llab ), (long)( *skip ),
                          (long)( *rela ), (double)( *tole ) );
    /* keyword arguments */
    ityp = (int)( *typ );
    switch ( ityp ) {
    case 1:
        ref = PyFloat_FromDouble( (double)( *refr ) );
        val = PyFloat_FromDouble( (double)( *valr ) );
        break;
    case 2:
        ref = PyLong_FromLong( (long)( *refi ) );
        val = PyLong_FromLong( (long)( *vali ) );
        break;
    case 3:
        ref = PyComplex_FromDoubles( (double)( *refc ), (double)( *( refc + 1 ) ) );
        val = PyComplex_FromDoubles( (double)( *valc ), (double)( *( valc + 1 ) ) );
        break;
    }
    kwargs = PyDict_New();
    PyDict_SetItemString( kwargs, "ref", ref );
    PyDict_SetItemString( kwargs, "val", val );
    if ( (float)( *compare ) != 1. ) {
        comp = PyFloat_FromDouble( (double)( *compare ) );
        PyDict_SetItemString( kwargs, "compare", comp );
        Py_DECREF( comp );
    }

    res = PyObject_Call( func, args, kwargs );
    if ( !res ) {
        MYABORT( "erreur lors de l'appel a testresu_print" );
    }

    Py_DECREF( res );
    Py_XDECREF( func );
    Py_XDECREF( args );
    Py_XDECREF( kwargs );
    Py_XDECREF( ref );
    Py_XDECREF( val );
}

} // extern "C"
