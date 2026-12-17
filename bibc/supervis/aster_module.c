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

/* ------------------------------------------------------------------ */
#include "aster.h"

#include "aster_module.h"

#include "aster_exceptions.h"
#include "aster_fort_ds.h"
#include "aster_fort_jeveux.h"
#include "aster_fort_material.h"
#include "aster_fort_mesh.h"
#include "aster_fort_python.h"
#include "aster_fort_superv.h"
#include "aster_fort_utils.h"
#include "aster_mpi.h"
#include "aster_utils.h"
#include "shared_vars.h"
#include "supervis_utils.h"

#include <ctype.h>
#include <signal.h>
#include <stdlib.h>

/* ------------------------------------------------------------------ */
static char getvectjev_doc[] = "\
Retourne la valeur du concept nomsd \n\
dans un tuple.";

static PyObject *aster_getvectjev( PyObject *self, PyObject *args ) {
    char *nomsd, *nomsd32;
    char *nomob;
    ASTERDOUBLE *f;
    ASTERINTEGER *l;
    ASTERINTEGER4 *i4;
    char *kvar;
    PyObject *tup = NULL;
    ASTERINTEGER lcon, iob;
    int ishf = 0, ilng = 0;
    ASTERINTEGER shf;
    ASTERINTEGER lng;
    ASTERINTEGER ctype = 0;
    int i, ksize = 0;
    char *iaddr;

    if ( !PyArg_ParseTuple( args, "s|ii:getvectjev", &nomsd, &ishf, &ilng ) )
        return NULL;
    shf = (ASTERINTEGER)ishf;
    lng = (ASTERINTEGER)ilng;
    iob = 0;
    nomsd32 = MakeFStrFromCStr( nomsd, 32 );
    nomob = MakeBlankFStr( 24 );

    try {
        CALL_JEMARQ();
        CALL_GETCON( nomsd32, &iob, &shf, &lng, &ctype, &lcon, &iaddr, nomob );
        FreeStr( nomsd32 );
        FreeStr( nomob );
        if ( ctype < 0 ) {
            /* Erreur : vecteur jeveux inexistant, on retourne None */
            CALL_JEDEMA();
            endTry();
            Py_INCREF( Py_None );
            return Py_None;
        } else if ( ctype == 0 ) {
            /* Liste vide */
            tup = PyTuple_New( 0 );
        } else if ( ctype == 1 ) {
            /* REEL */
            f = (ASTERDOUBLE *)iaddr;
            tup = PyTuple_New( (Py_ssize_t)lcon );
            for ( i = 0; i < lcon; i++ ) {
                PyTuple_SetItem( tup, i, PyFloat_FromDouble( (double)f[i] ) );
            }
        } else if ( ctype == 2 ) {
            /* ENTIER */
            l = (ASTERINTEGER *)iaddr;
            tup = PyTuple_New( (Py_ssize_t)lcon );
            for ( i = 0; i < lcon; i++ ) {
                PyTuple_SetItem( tup, i, PyLong_FromLong( (long)l[i] ) );
            }
        } else if ( ctype == 9 ) {
            /* ENTIER COURT */
            i4 = (ASTERINTEGER4 *)iaddr;
            tup = PyTuple_New( (Py_ssize_t)lcon );
            for ( i = 0; i < lcon; i++ ) {
                PyTuple_SetItem( tup, i, PyLong_FromLong( (long)i4[i] ) );
            }
        } else if ( ctype == 3 ) {
            /* COMPLEXE */
            f = (ASTERDOUBLE *)iaddr;
            tup = PyTuple_New( (Py_ssize_t)lcon );
            for ( i = 0; i < lcon; i++ ) {
                PyTuple_SetItem( tup, i,
                                 PyComplex_FromDoubles( (double)f[2 * i], (double)f[2 * i + 1] ) );
            }
        } else if ( ctype == 4 || ctype == 5 || ctype == 6 || ctype == 7 || ctype == 8 ) {
            switch ( ctype ) {
            case 4:
                ksize = 8;
                break;
            case 5:
                ksize = 16;
                break;
            case 6:
                ksize = 24;
                break;
            case 7:
                ksize = 32;
                break;
            case 8:
                ksize = 80;
                break;
            }
            /* CHAINE DE CARACTERES */
            tup = PyTuple_New( (Py_ssize_t)lcon );
            for ( i = 0; i < lcon; i++ ) {
                kvar = iaddr + i * ksize;
                PyTuple_SetItem( tup, i, PyUnicode_FromStringAndSize( kvar, ksize ) );
            }
        }
        CALL_JEDETR( "&&GETCON.PTEUR_NOM" );
        CALL_JEDEMA();
    }
    exceptAll {
        CALL_JEDEMA();
        FreeStr( nomsd32 );
        FreeStr( nomob );
        raiseException();
    }
    endTry();
    return tup;
}

static char getcolljev_doc[] = "\
\n\
Retourne la valeur du concept nomsd \n\
dans un tuple.";

/* ------------------------------------------------------------------ */
static PyObject *aster_getcolljev( PyObject *self, PyObject *args ) {
    char *nomsd, *nom, *nomsd32;
    char *nomob;
    ASTERDOUBLE *f;
    ASTERINTEGER *l;
    ASTERINTEGER4 *i4;
    char *kvar;
    PyObject *tup = NULL, *dico, *key;
    ASTERINTEGER iob, j, ishf, ilng;
    ASTERINTEGER lcon;
    ASTERINTEGER ctype = 0;
    ASTERINTEGER *val, nbval;
    int i, ksize = 0;
    char *iaddr;

    if ( !PyArg_ParseTuple( args, "s:getcolljev", &nomsd ) )
        return NULL;

    /* Taille de la collection */
    nbval = 1;
    nomsd32 = MakeFStrFromCStr( nomsd, 32 );
    nomob = MakeBlankFStr( 24 );
    val = (ASTERINTEGER *)malloc( ( nbval ) * sizeof( ASTERINTEGER ) );
    nom = MakeFStrFromCStr( "LIST_COLLECTION", 24 );
    CALL_JEMARQ();
    CALL_TAILSD( nom, nomsd32, val, &nbval );
    iob = val[0];
#define DictSetAndDecRef( dico, key, item )                                                        \
    PyDict_SetItem( dico, key, item );                                                             \
    Py_DECREF( key );                                                                              \
    Py_DECREF( item );
    dico = PyDict_New();
    try {
        for ( j = 1; j < iob + 1; j++ ) {
            ishf = 0;
            ilng = 0;
            CALL_GETCON( nomsd32, &j, &ishf, &ilng, &ctype, &lcon, &iaddr, nomob );
            if ( nomob[0] == ' ' ) {
                key = PyLong_FromLong( (long)j );
            } else {
                key = PyUnicode_FromStringAndSize( nomob, 24 );
            }
            switch ( ctype ) {
            case 0:
                Py_INCREF( Py_None );
                PyDict_SetItem( dico, key, Py_None );
                Py_DECREF( key );
                break;
            case 1:
                /* REEL */
                f = (ASTERDOUBLE *)iaddr;
                tup = PyTuple_New( (Py_ssize_t)lcon );
                for ( i = 0; i < lcon; i++ ) {
                    PyTuple_SetItem( tup, i, PyFloat_FromDouble( (double)f[i] ) );
                }
                DictSetAndDecRef( dico, key, tup );
                break;
            case 2:
                /* ENTIER */
                l = (ASTERINTEGER *)iaddr;
                tup = PyTuple_New( (Py_ssize_t)lcon );
                for ( i = 0; i < lcon; i++ ) {
                    PyTuple_SetItem( tup, i, PyLong_FromLong( (long)l[i] ) );
                }
                DictSetAndDecRef( dico, key, tup );
                break;
            case 9:
                /* ENTIER COURT */
                i4 = (ASTERINTEGER4 *)iaddr;
                tup = PyTuple_New( (Py_ssize_t)lcon );
                for ( i = 0; i < lcon; i++ ) {
                    PyTuple_SetItem( tup, i, PyLong_FromLong( (long)i4[i] ) );
                }
                DictSetAndDecRef( dico, key, tup );
                break;
            case 3:
                /* COMPLEXE */
                f = (ASTERDOUBLE *)iaddr;
                tup = PyTuple_New( (Py_ssize_t)lcon );
                for ( i = 0; i < lcon; i++ ) {
                    PyTuple_SetItem(
                        tup, i, PyComplex_FromDoubles( (double)f[2 * i], (double)f[2 * i + 1] ) );
                }
                DictSetAndDecRef( dico, key, tup );
                break;
            case 4:
            case 5:
            case 6:
            case 7:
            case 8:
                switch ( ctype ) {
                case 4:
                    ksize = 8;
                    break;
                case 5:
                    ksize = 16;
                    break;
                case 6:
                    ksize = 24;
                    break;
                case 7:
                    ksize = 32;
                    break;
                case 8:
                    ksize = 80;
                    break;
                }
                /* CHAINE DE CARACTERES */
                tup = PyTuple_New( (Py_ssize_t)lcon );
                for ( i = 0; i < lcon; i++ ) {
                    kvar = iaddr + i * ksize;
                    PyTuple_SetItem( tup, i, PyUnicode_FromStringAndSize( kvar, ksize ) );
                }
                DictSetAndDecRef( dico, key, tup );
                break;
            default:
                /* Erreur */
                FreeStr( nom );
                FreeStr( nomob );
                FreeStr( nomsd32 );
                free( val );
                raiseExceptionString( PyExc_KeyError, "Concept inexistant, type inconnu" );
            }
        }
        CALL_JEDETR( "&&GETCON.PTEUR_NOM" );
        CALL_JEDEMA();
        FreeStr( nom );
        FreeStr( nomob );
        FreeStr( nomsd32 );
        free( val );
    }
    exceptAll {
        CALL_JEDEMA();
        FreeStr( nom );
        FreeStr( nomob );
        FreeStr( nomsd32 );
        free( val );
        raiseException();
    }
    endTry();
    return dico;
}

/* ------------------------------------------------------------------ */
static PyObject *aster_impers( PyObject *self, PyObject *args ) {
    CALL_IMPERS();
    Py_INCREF( Py_None );
    return Py_None;
}

/* ------------------------------------------------------------------ */
static PyObject *aster_affich( PyObject *self, PyObject *args ) {
    char *texte;
    char *nomfic;

    if ( !PyArg_ParseTuple( args, "ss:affiche", &nomfic, &texte ) )
        return NULL;
    CALLSS( AFFICH, affich, nomfic, texte );

    Py_INCREF( Py_None );
    return Py_None;
}

/* ------------------------------------------------------------------ */
static PyObject *aster_ulopen( PyObject *self, PyObject *args ) {
    char *fichie;
    char *name;
    char *acces;
    char *autor;
    int iunit = 0;
    ASTERINTEGER unit;

    if ( !PyArg_ParseTuple( args, "ssssi:ulopen", &fichie, &name, &acces, &autor, &iunit ) )
        return NULL;
    unit = (ASTERINTEGER)iunit;
    CALL_ULOPEN( &unit, fichie, name, acces, autor );

    Py_INCREF( Py_None );
    return Py_None;
}

/* ------------------------------------------------------------------ */
static PyObject *aster_fclose( PyObject *self, PyObject *args ) {
    int iunit = 0;
    ASTERINTEGER unit;

    if ( !PyArg_ParseTuple( args, "i:fclose", &iunit ) )
        return NULL;
    unit = (ASTERINTEGER)iunit;
    CALL_FCLOSE( &unit );

    Py_INCREF( Py_None );
    return Py_None;
}

/* ------------------------------------------------------------------ */
static PyObject *aster_gcncon( PyObject *self, PyObject *args ) {
    PyObject *res;
    char *type, *Fty, *result;

    if ( !PyArg_ParseTuple( args, "s", &type ) )
        return NULL;
    result = MakeBlankFStr( 8 );
    Fty = MakeFStrFromCStr( type, 1 );
    if ( CALL_ISJVUP() == 1 ) {
        try {
            CALL_GCNCON( Fty, result );
        }
        exceptAll {
            FreeStr( result );
            FreeStr( Fty );
            raiseException();
        }
        endTry();
    }
    res = PyUnicode_FromStringAndSize( result, FStrlen( result, 8 ) );
    FreeStr( result );
    FreeStr( Fty );
    return res;
}

/* ---------------------------------------------------------------------- */
static char rcvale_doc[] =
    "Interface d'appel a la routine fortran RCVALE.\n"
    "   Arguments : nommat, phenomene, nompar, valpar, nomres, stop\n"
    "   Retourne  : valres, codret (tuples)\n"
    " Aucune verification n'est faite sur les arguments d'entree (c'est l'appelant,\n"
    " a priori mater_sdaster.rcvale, qui le fait)";

static PyObject *aster_rcvale( PyObject *self, PyObject *args ) {
    char *nommat, *phenom;
    int istop;
    PyObject *t_nompar, *t_valpar, *t_nomres;
    PyObject *t_valres, *t_codret;
    PyObject *t_res;
    int inbres, inbpar;
    ASTERINTEGER nbpar, nbres, stop;
    char *nompar, *nomres;
    ASTERINTEGER *codret;
    ASTERDOUBLE *valpar, *valres;
    int long_nompar = 8;  /* doivent impérativement correspondre aux  */
    int long_nomres = 16; /* longueurs des chaines de caractères      */
    void *malloc( size_t size );

    if ( !PyArg_ParseTuple( args, "ssOOOi", &nommat, &phenom, &t_nompar, &t_valpar, &t_nomres,
                            &istop ) )
        return NULL;

    /* Conversion en tableaux de chaines et réels */
    inbpar = PyTuple_Size( t_nompar );
    nbpar = (ASTERINTEGER)inbpar;
    nompar = MakeTabFStr( inbpar, long_nompar );
    convertxt( inbpar, t_nompar, nompar, long_nompar );

    valpar = (ASTERDOUBLE *)malloc( inbpar * sizeof( ASTERDOUBLE ) );
    convr8( inbpar, t_valpar, valpar );

    inbres = PyTuple_Size( t_nomres );
    nbres = (ASTERINTEGER)inbres;
    stop = (ASTERINTEGER)istop;
    nomres = MakeTabFStr( inbres, long_nomres );
    convertxt( inbres, t_nomres, nomres, long_nomres );

    /* allocation des variables de sortie */
    valres = (ASTERDOUBLE *)malloc( inbres * sizeof( ASTERDOUBLE ) );
    codret = (ASTERINTEGER *)malloc( inbres * sizeof( ASTERINTEGER ) );

    CALL_RCVALE_WRAP( nommat, phenom, &nbpar, nompar, valpar, &nbres, nomres, valres, codret,
                      &stop );

    /* création des tuples de sortie */
    t_valres = MakeTupleFloat( (long)inbres, valres );
    t_codret = MakeTupleInt( (long)inbres, codret );

    /* retour de la fonction */
    t_res = PyTuple_New( 2 );
    PyTuple_SetItem( t_res, 0, t_valres );
    PyTuple_SetItem( t_res, 1, t_codret );

    FreeStr( nompar );
    free( valpar );
    FreeStr( nomres );
    free( valres );
    free( codret );

    return t_res;
}

/* ---------------------------------------------------------------------- */
static PyObject *aster_gmardm( PyObject *self, PyObject *args ) {
    char *nomgrm, *modele;
    char *Fnom, *Fmod;
    ASTERINTEGER iret;
    PyObject *res;

    if ( !PyArg_ParseTuple( args, "ss", &nomgrm, &modele ) )
        return NULL;

    Fnom = MakeFStrFromCStr( nomgrm, 32 );
    Fmod = MakeFStrFromCStr( modele, 32 );
    CALL_GMARDM( Fnom, Fmod, &iret );

    res = Py_BuildValue( "i", (int)iret );

    FreeStr( Fnom );
    FreeStr( Fmod );

    return res;
}

/* ---------------------------------------------------------------------- */
static char postkutil_doc[] =
    "Interface d'appel a la routine fortran postkutil.\n"
    "   usage: materiau, modelisa = aster.postkutil(imater,resu, fiss) \n\n"
    "     imater : 1 si on veut chercher un materiau, sinon 0"
    "     resu : nom d'une sd_resultat\n"
    "     fiss : nom d'une sd_fond_fiss ou d'une sd_fiss_xfem\n"
    "   Retourne :\n"
    "     materiau : nom d'une sd_mater\n"
    "     modelisa : une chaine parmi 3D, AXIS, D_PLAN_C_PLAN \n"
    "Voir la description de la routine fortran postkutil pour plus de detail\n";

static PyObject *aster_postkutil( PyObject *self, PyObject *args ) {
    int ilmater;
    char *nomres, *nomfis, *repmod, *nommat;
    ASTERINTEGER lmater;
    char *Fres, *Ffis, *Fmod, *Fmat;
    PyObject *res;

    repmod = MakeBlankFStr( 8 );
    nommat = MakeBlankFStr( 8 );
    if ( !PyArg_ParseTuple( args, "iss", &ilmater, &nomres, &nomfis ) )
        return NULL;

    Fres = MakeFStrFromCStr( nomres, 8 );
    Ffis = MakeFStrFromCStr( nomfis, 8 );
    lmater = (ASTERINTEGER)ilmater;
    CALL_POSTKUTIL( &lmater, Fres, Ffis, nommat, repmod );
    Fmat = MakeCStrFromFStr( nommat, 8 );
    Fmod = MakeCStrFromFStr( repmod, 8 );

    res = Py_BuildValue( "ss", Fmat, Fmod );

    FreeStr( Fres );
    FreeStr( Ffis );
    FreeStr( Fmod );
    FreeStr( Fmat );
    return res;
}

/* ---------------------------------------------------------------------- */
static PyObject *aster_mdnoma( PyObject *self, PyObject *args ) {
    PyObject *temp = (PyObject *)0;
    ASTERINTEGER lnomam = 0;
    ASTERINTEGER codret = 0;
    char *nomast, *Fnom;
    char *nomamd;

    if ( !PyArg_ParseTuple( args, "s", &nomast ) )
        return NULL;
    nomamd = MakeBlankFStr( 64 );
    Fnom = MakeFStrFromCStr( nomast, 8 );
    CALL_MDNOMA( nomamd, &lnomam, Fnom, &codret );

    temp = PyUnicode_FromStringAndSize( nomamd, FStrlen( nomamd, (Py_ssize_t)lnomam ) );
    FreeStr( nomamd );
    FreeStr( Fnom );
    return temp;
}

/* ------------------------------------------------------------------ */
static PyObject *aster_mdnoch( PyObject *self, PyObject *args ) {
    PyObject *temp = (PyObject *)0;
    ASTERINTEGER lnochm = 0;
    ASTERINTEGER lresu;
    int ilresu;
    char *noresu;
    char *nomsym;
    char *nopase;
    ASTERINTEGER codret = 0;
    char *nochmd, *n1, *n2, *n3;

    if ( !PyArg_ParseTuple( args, "isss", &ilresu, &noresu, &nomsym, &nopase ) )
        return NULL;
    nochmd = MakeBlankFStr( 64 );
    n1 = MakeFStrFromCStr( noresu, 32 );
    n2 = MakeFStrFromCStr( nomsym, 16 );
    n3 = MakeFStrFromCStr( nopase, 8 );
    lresu = (ASTERINTEGER)ilresu;
    CALL_MDNOCH( nochmd, &lnochm, &lresu, n1, n2, n3, &codret );
    temp = PyUnicode_FromStringAndSize( nochmd, FStrlen( nochmd, (Py_ssize_t)lnochm ) );
    FreeStr( nochmd );
    FreeStr( n1 );
    FreeStr( n2 );
    FreeStr( n3 );
    return temp;
}

/* ------------------------------------------------------------------ */
static PyObject *jeveux_getobjects( PyObject *self, PyObject *args ) {
    ASTERINTEGER nmax, total;
    char *base;
    PyObject *the_list, *pystr;
    char *dummy;
    char *tmp, *ptr;
    int i;

    if ( !PyArg_ParseTuple( args, "s", &base ) )
        return NULL;

    if ( strlen( base ) != 1 ) {
        MYABORT( "le type de base doit etre 1 caractere" );
    }

    dummy = MakeBlankFStr( 24 );
    nmax = 0;
    /* premier appel avec nmax==0 pour connaitre le total */
    CALL_JELST3( base, dummy, &nmax, &total );
    FreeStr( dummy );
    tmp = MakeTabFStr( total, 24 );
    nmax = total;
    /* second appel après allocation mémoire */
    CALL_JELST3( base, tmp, &nmax, &total );

    the_list = PyList_New( (Py_ssize_t)total );
    for ( i = 0, ptr = tmp; i < total; ++i, ptr += 24 ) {
        pystr = PyUnicode_FromStringAndSize( ptr, 24 );
        PyList_SetItem( the_list, i, pystr );
    }
    FreeStr( tmp );
    return the_list;
}

/* ------------------------------------------------------------------ */
static PyObject *jeveux_getattr( PyObject *self, PyObject *args ) {
    PyObject *res;
    char *nomobj, *attr;
    char *charval;
    ASTERINTEGER intval = 0;

    charval = MakeBlankFStr( 32 );
    if ( !PyArg_ParseTuple( args, "ss", &nomobj, &attr ) )
        return NULL;
    CALL_JELIRA( nomobj, attr, &intval, charval );

    res = Py_BuildValue( "is", (int)intval, charval );
    FreeStr( charval );
    return res;
}

static PyObject *jeveux_exists( PyObject *self, PyObject *args ) {
    char *nomobj;
    char *tmpbuf;
    ASTERINTEGER intval = 0;

    if ( !PyArg_ParseTuple( args, "s", &nomobj ) )
        return NULL;
    tmpbuf = MakeFStrFromCStr( nomobj, 32 );
    try {
        CALL_JEEXIN( tmpbuf, &intval );
        FreeStr( tmpbuf );
    }
    exceptAll {
        FreeStr( tmpbuf );
        raiseException();
    }
    endTry();

    if ( intval == 0 ) {
        Py_INCREF( Py_False );
        return Py_False;
    } else {
        Py_INCREF( Py_True );
        return Py_True;
    }
}

/* ------------------------------------------------------------------ */
static PyObject *aster_argv( _UNUSED PyObject *self, _IN PyObject *args ) {
    Py_INCREF( Py_None );
    return Py_None;
}

/* List of functions defined in the module */
static PyMethodDef aster_methods[] = {
    // {"onFatalError", aster_onFatalError, METH_VARARGS},
    { "fclose", aster_fclose, METH_VARARGS },
    { "ulopen", aster_ulopen, METH_VARARGS },
    { "affiche", aster_affich, METH_VARARGS },
    { "impers", aster_impers, METH_VARARGS },
    { "mdnoma", aster_mdnoma, METH_VARARGS },
    { "mdnoch", aster_mdnoch, METH_VARARGS },
    { "rcvale", aster_rcvale, METH_VARARGS, rcvale_doc },
    { "gmardm", aster_gmardm, METH_VARARGS },
    { "postkutil", aster_postkutil, METH_VARARGS, postkutil_doc },
    { "argv", aster_argv, METH_VARARGS },
    { "getvectjev", aster_getvectjev, METH_VARARGS, getvectjev_doc },
    { "getcolljev", aster_getcolljev, METH_VARARGS, getcolljev_doc },
    { "jeveux_getobjects", jeveux_getobjects, METH_VARARGS },
    { "jeveux_getattr", jeveux_getattr, METH_VARARGS },
    { "jeveux_exists", jeveux_exists, METH_VARARGS },
    { "get_nom_concept_unique", aster_gcncon, METH_VARARGS },
    { NULL, NULL } /* sentinel */
};

#ifndef ASTER_WITHOUT_PYMOD
/* Initialization function for the module (*must* be called initaster) */
static char aster_module_documentation[] = "C implementation of the Python aster module\n"
                                           "\n";

static struct PyModuleDef aster_def = { PyModuleDef_HEAD_INIT,
                                        "aster",
                                        aster_module_documentation,
                                        -1,
                                        aster_methods,
                                        NULL,
                                        NULL,
                                        NULL,
                                        NULL };

PyObject *PyInit_aster( void ) {
    PyObject *aster = (PyObject *)0;

    /* Create the module and add the functions */
    aster = PyModule_Create( &aster_def );

    init_etape_stack();
    return aster;
}
#endif
