/**
 * @file FortranBehaviour.cxx
 * @brief Interface functions between Fortran and the catalog of behaviours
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

/* ------------------------------------------------------------------ */
/*   Routines d'interface pour le catalogue de loi de comportement    */
/* ------------------------------------------------------------------ */
void DEFPSS( LCCREE, lccree, _IN ASTERINTEGER *nbkit, _IN char *lkit, STRING_SIZE llkit,
             _OUT char *compor, STRING_SIZE lcompor ) {
    /*
       Créer un assemblage de LC composé des comportements listés dans 'list_kit'
       et retourne le nom attribué automatiquement à ce comportement.

          CALL LCCREE(NBKIT, LKIT, COMPOR)
          ==> comport = catalc.create(*list_kit)
    */
    PyObject *catalc, *res, *tup_kit;
    const char *scomp;

    catalc = GetJdcAttr( "catalc" );
    /* transforme le tableau de chaines fortran en tuple */
    tup_kit = MakeTupleString( (long)*nbkit, lkit, llkit, NULL );

    res = PyObject_CallMethod( catalc, "create", "O", tup_kit );
    if ( res == NULL ) {
        MYABORT( "Echec lors de la creation du comportement (lccree/create) !" );
    }

    scomp = PyUnicode_AsUTF8( res );
    CopyCStrToFStr( compor, scomp, lcompor );

    Py_XDECREF( res );
    Py_XDECREF( tup_kit );
    Py_XDECREF( catalc );
}

void DEFSS( LCALGO, lcalgo, _IN char *compor, STRING_SIZE lcompor, _OUT char *algo,
            STRING_SIZE lalgo ) {
    /*
       Retourne le premier algorithme d'intégration

          CALL LCALGO(COMPOR, ALGO)
          ==> algo_inte = catalc.get_algo(COMPOR)
    */
    PyObject *catalc, *res;

    catalc = GetJdcAttr( "catalc" );
    res = PyObject_CallMethod( catalc, "get_algo", "s#", compor, lcompor );
    if ( res == NULL ) {
        MYABORT( "Echec lors de la recuperation du premier algorithme "
                 "d'integration (lcalgo/get_algo) !" );
    }

    convertxt( 1, res, algo, lalgo );

    Py_XDECREF( res );
    Py_XDECREF( catalc );
}

void DEFSPPP( LCINFO, lcinfo, _IN char *compor, STRING_SIZE lcompor, _OUT ASTERINTEGER *numlc,
              _OUT ASTERINTEGER *nbvari, _OUT ASTERINTEGER *nbvari_exte ) {
    /*
       Retourne le numéro de routine et le nbre de variables internes

          CALL LCINFO(COMPOR, NUMLC, NBVARI, NBVARI_EXTE)
          ==> num_lc, nb_vari, nb_vari_exte = catalc.get_info(COMPOR)
    */
    PyObject *catalc, *res;

    catalc = GetJdcAttr( "catalc" );
    res = PyObject_CallMethod( catalc, "get_info", "s#", compor, lcompor );
    if ( res == NULL ) {
        MYABORT( "Echec lors de la recuperation des informations sur le "
                 "comportement (lcinfo/get_info) !" );
    }

    *numlc = (ASTERINTEGER)PyLong_AsLong( PyTuple_GetItem( res, 0 ) );
    *nbvari = (ASTERINTEGER)PyLong_AsLong( PyTuple_GetItem( res, 1 ) );
    *nbvari_exte = (ASTERINTEGER)PyLong_AsLong( PyTuple_GetItem( res, 2 ) );

    Py_XDECREF( res );
    Py_XDECREF( catalc );
}

void DEFSPS( LCVARI, lcvari, _IN char *compor, STRING_SIZE lcompor, _IN ASTERINTEGER *nbvari,
             _OUT char *nomvar, STRING_SIZE lnomvar ) {
    /*
       Retourne la liste des variables internes

          CALL LCVARI(COMPOR, NBVARI, LVARI)
          ==> nom_vari = catalc.get_vari(COMPOR)
    */
    PyObject *catalc, *res;

    catalc = GetJdcAttr( "catalc" );
    res = PyObject_CallMethod( catalc, "get_vari", "s#", compor, lcompor );
    if ( res == NULL ) {
        MYABORT( "Echec lors de la recuperation des noms des variables internes du "
                 "comportement (lcvari/get_vari) !" );
    }

    convertxt( (int)*nbvari, res, nomvar, lnomvar );

    Py_XDECREF( res );
    Py_XDECREF( catalc );
}

void DEFSPS( LCEXTEVARI, lcextevari, _IN char *compor, STRING_SIZE lcompor,
             _IN ASTERINTEGER *nbvari, _OUT char *nomvar, STRING_SIZE lnomvar ) {
    /*
       Retourne la liste des variables externes

          CALL LCEXTEVARI(COMPOR, NBVARI, LVARI)
          ==> exte_vari = catalc.get_variexte(COMPOR)
    */
    PyObject *catalc, *res;

    catalc = GetJdcAttr( "catalc" );
    res = PyObject_CallMethod( catalc, "get_variexte", "s#", compor, lcompor );
    if ( res == NULL ) {
        MYABORT( "Echec lors de la recuperation des noms des variables externes du "
                 "comportement (lcvariexte/get_variexte) !" );
    }

    convertxt( (int)*nbvari, res, nomvar, lnomvar );

    Py_XDECREF( res );
    Py_XDECREF( catalc );
}

void DEFSSSP( LCTEST, lctest, _IN char *compor, STRING_SIZE lcompor, _IN char *prop,
              STRING_SIZE lprop, _IN char *valeur, STRING_SIZE lvaleur, _OUT ASTERINTEGER *iret ) {
    /*
       Est-ce que VALEUR est un valeur autorisée de PROPRIETE ?
             CALL LCTEST(COMPOR, PROPRIETE, VALEUR, IRET)
             ==> iret = catalc.query(COMPOR, PROPRIETE, VALEUR)
    */
    PyObject *catalc, *res;

    catalc = GetJdcAttr( "catalc" );
    res = PyObject_CallMethod( catalc, "query", "s#s#s#", compor, lcompor, prop, lprop, valeur,
                               lvaleur );
    if ( res == NULL ) {
        MYABORT( "Echec lors du test d'une propriete du comportement (lctest/query) !" );
    }

    *iret = (ASTERINTEGER)PyLong_AsLong( res );

    Py_XDECREF( res );
    Py_XDECREF( catalc );
}

void DEFSS( LCTYPE, lctype, _IN char *compor, STRING_SIZE lcompor, _OUT char *typ,
            STRING_SIZE ltyp ) {
    /*
       Retourne le type de comportement
             CALL LCTYPE(COMPOR, TYPE)
             ==> ldctype = catalc.get_type(COMPOR)
    */
    PyObject *catalc, *res;
    const char *styp;

    catalc = GetJdcAttr( "catalc" );
    res = PyObject_CallMethod( catalc, "get_type", "s#", compor, lcompor );
    if ( res == NULL ) {
        MYABORT( "Echec lors du test d'une propriete du comportement (lctype/get_type) !" );
    }

    styp = PyUnicode_AsUTF8( res );
    CopyCStrToFStr( typ, styp, ltyp );

    Py_XDECREF( res );
    Py_XDECREF( catalc );
}

void DEFS( LCDISCARD, lcdiscard, _IN char *compor, STRING_SIZE lcompor ) {
    /*
       Supprime la loi "de travail"
       Si compor=' ', on supprime toutes les lois de travail

           CALL LCDISCARD(COMPOR)
           ==> catalc.discard(COMPOR)
    */
    PyObject *catalc, *res;

    catalc = GetJdcAttr( "catalc" );
    if ( compor[0] == ' ' ) {
        res = PyObject_CallMethod( catalc, "discard", NULL );
    } else {
        res = PyObject_CallMethod( catalc, "discard", "s#", compor, lcompor );
    }
    if ( res == NULL ) {
        MYABORT( "Echec lors de la suppression des comportements (lcdiscard) !" );
    }

    Py_XDECREF( res );
    Py_XDECREF( catalc );
}

void DEFSS( LCSYMB, lcsymb, _IN char *compor, STRING_SIZE lcompor, _OUT char *name,
            STRING_SIZE lname ) {
    /*
       Retourne le nom de la fonction dans la bibliothèque MFront

          CALL LCFUNC(COMPOR, NAME)
          ==> name = catalc.get_symbol(COMPOR)
    */
    PyObject *catalc, *res;

    catalc = GetJdcAttr( "catalc" );
    res = PyObject_CallMethod( catalc, "get_symbol", "s#", compor, lcompor );
    if ( res == NULL ) {
        MYABORT( "Echec lors de la recuperation du nom de la fonction "
                 "d'integration dans MFront (lcsymb/get_symbol) !" );
    }
    convertxt( 1, res, name, lname );

    Py_XDECREF( res );
    Py_XDECREF( catalc );
}

void DEFSS( LCSYMM, lcsymm, _IN char *compor, STRING_SIZE lcompor, _OUT char *symm,
            STRING_SIZE lsymm ) {
    /*
       Retourne le type de symétrie de la matrice

          CALL LCSYMM(COMPOR, SYMMETRY)
          ==> name = catalc.get_symmetry(COMPOR)
    */
    PyObject *catalc, *res;

    catalc = GetJdcAttr( "catalc" );
    res = PyObject_CallMethod( catalc, "get_symmetry", "s#", compor, lcompor );
    if ( res == NULL ) {
        MYABORT( "Echec lors de la récuperation de la symétrie de la matrice !" );
    }
    convertxt( 1, res, symm, lsymm );

    Py_XDECREF( res );
    Py_XDECREF( catalc );
}

void DEFSS( LCDEFORMLDC, lcdeformldc, _IN char *compor, STRING_SIZE lcompor, _OUT char *deformldc,
            STRING_SIZE ldeformldc ) {
    /*
       Retourne la nature de la déformation en entrée de la ldc

          CALL LCDEFORMLDC(COMPOR, DEFORM_LDC)
          ==> deform_ldc = catalc.get_deformldc(COMPOR)
    */
    PyObject *catalc, *res;

    catalc = GetJdcAttr( "catalc" );
    res = PyObject_CallMethod( catalc, "get_deformldc", "s#", compor, lcompor );
    if ( res == NULL ) {
        MYABORT( "Echec lors de la récuperation de la nature de la  "
                 "déformation en entrée de la ldc (lcdeformldc/get_deformldc) !" );
    }
    convertxt( 1, res, deformldc, ldeformldc );

    Py_XDECREF( res );
    Py_XDECREF( catalc );
}

void DEFSS( LCREGUVISC, lcreguvisc, _IN char *compor, STRING_SIZE lcompor, _OUT char *reguvisc,
            STRING_SIZE lreguvisc ) {
    /*
       Retourne la nature de la régularisation visqueuse

          CALL LCREGUVISC(COMPOR, REGU_VISC)
          ==> regu_visc = catalc.get_reguvisc(COMPOR)
    */
    PyObject *catalc, *res;

    catalc = GetJdcAttr( "catalc" );
    res = PyObject_CallMethod( catalc, "get_reguvisc", "s#", compor, lcompor );
    if ( res == NULL ) {
        MYABORT( "Echec lors de la récuperation de la nature de la  "
                 "régularisation visqueuse !" );
    }
    convertxt( 1, res, reguvisc, lreguvisc );

    Py_XDECREF( res );
    Py_XDECREF( catalc );
}

void DEFPSS( LCKITREAD, lckitread, _IN ASTERINTEGER *nbkit, _IN char *lkit, STRING_SIZE llkit,
             _OUT char *lrela, STRING_SIZE llrela ) {
    PyObject *catalc, *tup_lkit, *res;
    int nb_tuple;
    catalc = GetJdcAttr( "catalc" );

    // Input in tuple: first => name of kit, next => components of kit
    tup_lkit = MakeTupleString( (long)*nbkit, lkit, llkit, NULL );

    // Call C function
    res = PyObject_CallMethod( catalc, "get_kit", "O", tup_lkit );

    if ( res == NULL ) {
        MYABORT( "Echec lors de la lecture du kit (lckitread/get_kit) !" );
        DEBUG_ASSERT( PyTuple_Check( res ) );
    }
    nb_tuple = PyTuple_Size( tup_lkit );
    if ( nb_tuple != 5 ) {
        MYABORT( "Echec lors de la lecture du kit (lckitread/get_kit) !" );
        DEBUG_ASSERT( PyTuple_Check( res ) );
    }

    // Convert output
    convertxt( 4, res, lrela, llrela );

    Py_XDECREF( res );
    Py_XDECREF( tup_lkit );
    Py_XDECREF( catalc );
}

} // extern "C"
