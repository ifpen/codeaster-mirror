/**
 * @file FortranSupervis.cxx
 * @brief Interface functions between Fortran and the Python supervisor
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

#include "PythonBindings/FortranSupervis.h"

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
 *   Ce module crée de nombreux objets Python. Il doit respecter les règles
 *   générales de création des objets et en particulier les règles sur le
 *   compteur de références associé à chaque objet.
 *   Tous les objets sont partagés. Seules des références à des objets peuvent
 *   etre acquises.
 *   Si une fonction a acquis une référence sur un objet elle doit la traiter
 *   proprement, soit en la transférant (habituellement à l'appelant), soit en
 *   la relachant (par appel à Py_DECREF ou Py_XDECREF).
 *   Quand une fonction transfere la propriété d'une référence, l'appelant recoit
 *   une nouvelle référence. Quand la propriété n'est pas transférée, l'appelant
 *   emprunte la référence.
 *   Dans l'autre sens, quand un appelant passe une référence à une fonction, il y a
 *   deux possibilités : la fonction vole une référence à l'objet ou elle ne le fait
 *   pas. Peu de fonctions (de l'API Python) volent des références : les deux exceptions
 *   les plus notables sont PyList_SetItem() et PyTuple_SetItem() qui volent une
 *   référence à l'item qui est inséré dans la liste ou dans le tuple.
 *   Ces fonctions qui volent des références existent, en général, pour alléger
 *   la programmation.
 */
/* ------------------------------------------------------------------ */

void TraiteMessageErreur( _IN char *message ) {
    ASTERINTEGER ier = SIGABRT;
    printf( "%s\n", message );
    if ( PyErr_Occurred() )
        PyErr_Print();
    CALL_ASABRT( &ier );
}

/* ------------------------------------------------------------------ */
#define CALL_GETLTX( a, b, c, d, e, f, g ) CALLSSPPPPP( GETLTX, getltx, a, b, c, d, e, f, g )

void DEFSSPPPPP( GETLTX, getltx, _IN char *motfac, _IN STRING_SIZE lfac, _IN char *motcle,
                 _IN STRING_SIZE lcle, _IN ASTERINTEGER *iocc, _IN ASTERINTEGER *taille,
                 _IN ASTERINTEGER *mxval, _OUT ASTERINTEGER *isval, _OUT ASTERINTEGER *nbval ) {
    /*
    Procedure : getltx_ (appelee par le fortran sous le nom GETLTX)
    */
    PyObject *res = (PyObject *)0;
    PyObject *tup = (PyObject *)0;
    char *mfc = (char *)0;
    char *mcs = (char *)0;
    int ok = 0;
    int nval = 0;
    int ioc = 0;

    mfc = MakeCStrFromFStr( motfac, lfac );
    DEBUG_ASSERT( mfc != (char *)0 );
    mcs = MakeCStrFromFStr( motcle, lcle );
    DEBUG_ASSERT( mcs != (char *)0 );
    ioc = (int)*iocc;
    ioc = ioc - 1;
    res = PyObject_CallMethod( get_sh_etape(), "getltx", "ssiii", mfc, mcs, ioc, (int)*mxval,
                               (int)*taille );

    /*  si le retour est NULL : exception Python a transferer
        normalement a l appelant mais FORTRAN ??? */
    if ( res == NULL )
        MYABORT( "erreur dans la partie Python" );

    ok = PyArg_ParseTuple( res, "iO", &nval, &tup );
    if ( !ok )
        MYABORT( "erreur dans la partie Python" );

    *nbval = (ASTERINTEGER)nval;
    if ( nval < 0 )
        nval = (int)*mxval;
    if ( nval > 0 ) {
        convert( nval, tup, isval );
    }
    Py_DECREF( res ); /*  decrement sur le refcount du retour */
    FreeStr( mfc );
    FreeStr( mcs );
    return;
}

/* ------------------------------------------------------------------ */
void DEFSP( GETFAC, getfac, _IN char *nomfac, _IN STRING_SIZE lfac, _OUT ASTERINTEGER *occu ) {
    /*
      Procedure GETFAC pour le FORTRAN : emule le fonctionnement
      de la procedure equivalente ASTER
      Entrees :
        le nom d un mot cle facteur : nomfac (string)
      Retourne :
        le nombre d occurence de ce mot cle dans les args : occu (entier)
        dans l'etape (ou la commande) courante
    */
    PyObject *res = (PyObject *)0;
    char *mfc;
    mfc = MakeCStrFromFStr( nomfac, lfac );
    res = PyObject_CallMethod( get_sh_etape(), "getfac", "s", mfc );

    /*  si le retour est NULL : exception Python a transferer
        normalement a l appelant mais FORTRAN ??? */
    if ( res == NULL )
        MYABORT( "erreur dans la partie Python" );

    *occu = (ASTERINTEGER)PyLong_AsLong( res );

    Py_DECREF( res ); /*  decrement sur le refcount du retour */
    FreeStr( mfc );
    return;
}

/* ------------------------------------------------------------------ */
void DEFP( GETRAN, getran, _OUT ASTERDOUBLE *rval ) {
    /*
      Procedure GETRAN pour le FORTRAN : recupere un réel aleatoire (loi uniforme 0-1)
      du module python Random
      Entrees :
        neant
      Retourne :
        un reel tiré au hasard
    */
    PyObject *res = (PyObject *)0;
    PyObject *val = (PyObject *)0;
    PyObject *func = GetJdcAttr( "getran" );
    int ok = 0;

    res = PyObject_CallFunction( func, "" );
    /*  si le retour est NULL : exception Python a transferer
        normalement a l appelant mais FORTRAN ??? */
    if ( res == NULL )
        MYABORT( "erreur dans la partie Python" );

    ok = PyArg_ParseTuple( res, "O", &val );
    if ( !ok )
        MYABORT( "erreur dans la partie Python" );

    *rval = (ASTERDOUBLE)PyFloat_AsDouble( val );

    Py_DECREF( func );
    Py_DECREF( res ); /*  decrement sur le refcount du retour */
    return;
}

/* ------------------------------------------------------------------ */
void DEFP( INIRAN, iniran, _IN ASTERINTEGER *jump ) {
    /*
      Procedure INIRAN pour le FORTRAN : recupere un réel aleatoire (loi uniforme 0-1)
      du module python Random
      avec un shift eventuel de jump termes
    */
    PyObject *res = (PyObject *)0;
    PyObject *func = GetJdcAttr( "iniran" );

    res = PyObject_CallFunction( func, "i", (int)*jump );
    Py_DECREF( func );
    Py_DECREF( res ); /*  decrement sur le refcount du retour */
    return;
}

/* ------------------------------------------------------------------ */
void DEFPS( GETMAT, getmat, _INOUT ASTERINTEGER *nbarg, _OUT char *motcle, _IN STRING_SIZE lcle ) {
    /*
      Procedure GETMAT pour le FORTRAN
      Routine a l usage de DEFI_MATERIAU : consultation du catalogue (et non de l etape)
      Retourne :
        le nombre de mots cles facteur sous la commande, y compris en eliminant les blocs
        la liste de leur noms
    */
    PyObject *res = (PyObject *)0;
    PyObject *lnom = (PyObject *)0; /* liste python des noms */
    int nval = 0;
    int k = 0;
    DEBUG_ASSERT( lcle > 0 );
    for ( k = 0; k < lcle; k++ )
        motcle[k] = ' ';
    res = PyObject_CallMethod( get_sh_etape(), "getmat", "" );
    /*  si le retour est NULL : exception Python a transferer
        normalement a l appelant mais FORTRAN ??? */
    if ( res == NULL )
        MYABORT( "erreur dans la partie Python" );
    /*  si non impression du retour */

    if ( !PyArg_ParseTuple( res, "O", &lnom ) )
        MYABORT( "erreur dans la partie Python" );
    nval = PyList_Size( lnom );

    if ( nval > 0 && *nbarg > 0 ) {
        converltx( nval, lnom, motcle, lcle ); /* conversion  */
    }
    *nbarg = (ASTERINTEGER)nval;

    Py_DECREF( res ); /*  decrement sur le refcount du retour */
    return;
}

/* ------------------------------------------------------------------ */
void DEFSPPSSP( GETMJM, getmjm, _IN char *nomfac, _IN STRING_SIZE lfac, _IN ASTERINTEGER *iocc,
                _IN ASTERINTEGER *nbval, _OUT char *motcle, _IN STRING_SIZE lcle, _OUT char *type,
                _IN STRING_SIZE ltyp, _OUT ASTERINTEGER *nbarg ) {
    /*
      Procedure GETMJM : emule la procedure equivalente ASTER
       Retourne les nbval premiers mots cles du mot cle facteur nomfac du catalogue
       de la commande en cours
      Entrees :
       nomfac : nom du mot cle facteur
       iocc   : numero d occurence du mot cle facteur
       nbval  : nombre de mots cles facteurs demandes
      Retourne :
       motcle : liste des mots cles du mot cle facteur demande
       type   : liste des types des mots cles du mot cle facteur demande
                R8 , R8L : un reel ou une liste de reels ;
                C8 , C8L : un complexe ou une liste de complexes ;
                 ...
                CO , COL : un concept ou une liste de concepts.
       nbarg  : nombre d arguments des mots cles du mot cle facteur
    */

    PyObject *res = (PyObject *)0;
    PyObject *lnom = (PyObject *)0;
    PyObject *lty = (PyObject *)0; /* liste python des noms */
    int nval = 0;
    int k = 0;
    int ioc = 0;
    char *mfc;
    DEBUG_ASSERT( ltyp > 0 );
    for ( k = 0; k < ltyp; k++ )
        type[k] = ' ';
    ioc = (int)*iocc;
    ioc = ioc - 1;
    mfc = MakeCStrFromFStr( nomfac, lfac );
    res = PyObject_CallMethod( get_sh_etape(), "getmjm", "sii", mfc, ioc, (int)*nbval );
    /*  si le retour est NULL : exception Python a transferer
        normalement a l appelant mais FORTRAN ??? */
    if ( res == NULL )
        MYABORT( "erreur dans la partie Python" );
    /*  si non impression du retour */

    if ( !PyArg_ParseTuple( res, "OO", &lnom, &lty ) )
        MYABORT( "erreur dans la partie Python" );
    nval = (int)PyList_Size( lnom );
    *nbarg = nval > *nbval ? (ASTERINTEGER)-nval : (ASTERINTEGER)nval;
    DEBUG_ASSERT( ( ( nval <= *nbval ) && ( *nbarg == nval ) ) || ( *nbarg == -nval ) );
    if ( *nbarg < 0 )
        nval = (int)*nbval;

    if ( nval > 0 ) {
        converltx( nval, lnom, motcle, lcle ); /* conversion  */
        converltx( nval, lty, type, ltyp );
    }

    /*
    A la demande des developpeurs (J. Pellet), le nom des concepts retourne par
    la methode EXECUTION.getmjm (par exemple grma) est ici remplace par
    la chaine CO (pour COncept).
    les types retournes sont donc parmi les valeurs : R8 , C8 , IS , TX et CO.
    */
    for ( k = 0; k < nval * ltyp; k += ltyp ) {
        char *mot = (char *)0;
        mot = type + k;
        if ( strncmp( mot, "R8", 2 ) != 0 && strncmp( mot, "IS", 2 ) != 0 &&
             strncmp( mot, "TX", 2 ) != 0 && strncmp( mot, "C8", 2 ) != 0 ) {
            int j = 0;

            DEBUG_ASSERT( ltyp > 2 );
            mot[0] = 'C';
            mot[1] = 'O';
            for ( j = 2; j < ltyp; j++ )
                mot[j] = ' ';
        }
    }
    Py_DECREF( res ); /*  decrement sur le refcount du retour */
    FreeStr( mfc );
    return;
}

/* ------------------------------------------------------------------ */
ASTERINTEGER DEFSS( GETEXM, getexm, _IN char *motfac, _IN STRING_SIZE lfac, _IN char *motcle,
                    _IN STRING_SIZE lcle ) {
    /*
      Procedure GETEXM pour le FORTRAN : emule le fonctionnement
      de la procedure equivalente ASTER
      Entrees :
        le nom d un mot cle facteur : motfac (string)
        le nom d un mot cle simple ou sous mot cle : motcle (string)
      Retourne :
        0 si n existe pas 1 si existe
    */
    PyObject *res = (PyObject *)0;
    char *mfc, *mcs;
    ASTERINTEGER presence;
    if ( get_sh_etape() == Py_None ) {
        return (ASTERINTEGER)0;
    }
    DEBUG_ASSERT( motcle != (char *)0 );
    mfc = MakeCStrFromFStr( motfac, lfac );
    mcs = MakeCStrFromFStr( motcle, lcle );
    res = PyObject_CallMethod( get_sh_etape(), "getexm", "ss", mfc, mcs );
    /*  si le retour est NULL : exception Python a transferer
        normalement a l appelant mais FORTRAN ??? */
    if ( res == NULL )
        MYABORT( "erreur dans la partie Python" );
    presence = (ASTERINTEGER)PyLong_AsLong( res );
    /*  decrement sur le refcount du retour */
    Py_DECREF( res ); /*  decrement sur le refcount du retour */
    FreeStr( mfc );
    FreeStr( mcs );
    return presence;
}

/* ------------------------------------------------------------------ */
void DEFSSS( GETRES, getres, _OUT char *nomres, _IN STRING_SIZE lres, _OUT char *concep,
             _IN STRING_SIZE lconc, _OUT char *nomcmd, _IN STRING_SIZE lcmd ) {
    /*
      Procedure GETRES pour le FORTRAN : emule le fonctionnement
      de la procedure equivalente ASTER
      Retourne
        le nom utilisateur du resultat : nomres (string)
        le nom du concept resultat     : concep (string)
        le nom de la commande          : nomcmd (string)
    */
    PyObject *res = (PyObject *)0;
    PyObject *etape;
    int ok;
    char *ss1, *ss2, *ss3;

    /* (MC) le 1er test ne me semble pas suffisant car entre deux commandes,
       commande n'est pas remis à (PyObject*)0... */
    etape = get_sh_etape();
    if ( etape == (PyObject *)0 || PyObject_HasAttrString( etape, "getres" ) == 0 ) {
        /* Aucune commande n'est active on retourne des chaines blanches */
        BlankStr( nomres, lres );
        BlankStr( concep, lconc );
        BlankStr( nomcmd, lcmd );
        return;
    }
    res = PyObject_CallMethod( etape, "getres", "" );

    ok = PyArg_ParseTuple( res, "sss", &ss1, &ss2, &ss3 );
    if ( !ok )
        MYABORT( "erreur dans la partie Python" );

    /* le fortran attend des chaines de caracteres completees par des blancs */
    CopyCStrToFStr( nomres, ss1, lres );
    CopyCStrToFStr( concep, ss2, lconc );
    CopyCStrToFStr( nomcmd, ss3, lcmd );

    Py_DECREF( res ); /*  decrement sur le refcount du retour */
    return;
}

/* ------------------------------------------------------------------ */
void DEFSSPPPP( GETVC8_WRAP, getvc8_wrap, _IN char *motfac, _IN STRING_SIZE lfac, _IN char *motcle,
                _IN STRING_SIZE lcle, _IN ASTERINTEGER *iocc, _IN ASTERINTEGER *mxval,
                _INOUT ASTERDOUBLE *val, _OUT ASTERINTEGER *nbval ) {
    /*
      Procedure GETVC8 pour le FORTRAN : emule le fonctionnement
      de la procedure equivalente ASTER
      Entrees :
        le nom d un mot cle facteur : motfac (string)
        le nom d un mot cle simple ou sous mot cle : motcle (string)
        le numero de l occurence du mot cle facteur : iocc (entier)
        le nombre max de valeur attendues dans val : mxval (entier)
      Retourne :
        le tableau des valeurs attendues : val (2 reels (double) par complexe)
        le nombre de valeurs effectivement retournees : nbval (entier)
           si pas de valeur nbval =0
           si plus de valeur que mxval nbval <0 et valeur abs = nbre valeurs
           si moins de valeurs que mxval nbval>0 et egal au nombre retourne
    */
    PyObject *res = (PyObject *)0;
    PyObject *tup = (PyObject *)0;
    int ok = 0;
    int nval = 0;
    int ioc = 0;
    char *mfc = (char *)0;
    char *mcs = (char *)0;
    mfc = MakeCStrFromFStr( motfac, lfac );
    DEBUG_ASSERT( mfc != (char *)0 );
    mcs = MakeCStrFromFStr( motcle, lcle );
    /*
            VERIFICATION
            Si le mot-cle simple est recherche sous un mot-cle facteur et uniquement dans ce
            cas, le numero d'occurrence (*iocc) doit etre strictement positif.
            Si le mot-cle simple est recherche sans un mot-cle facteur iocc n'est pas utilise

    */
    if ( isalpha( mfc[0] ) && ( *iocc <= 0 ) ) {
        printf( "<F> GETVC8 : le numero d'occurence (IOCC=%ld) est invalide\n", *iocc );
        printf( "             commande : %s\n",
                PyUnicode_AsUTF8( PyObject_CallMethod( get_sh_etape(), "getName", "" ) ) );
        printf( "             mot-cle facteur : %s\n", mfc );
        printf( "             mot-cle simple  : %s\n", mcs );
        MYABORT( "erreur d'utilisation detectee" );
    }

    ioc = (int)*iocc;
    ioc = ioc - 1;
    res = PyObject_CallMethod( get_sh_etape(), "getvc8", "ssii", mfc, mcs, ioc, (int)*mxval );

    /*  si le retour est NULL : exception Python a transferer
        normalement a l appelant mais FORTRAN ??? */
    if ( res == NULL )
        MYABORT( "erreur dans la partie Python" );
    DEBUG_ASSERT( PyTuple_Check( res ) );
    ok = PyArg_ParseTuple( res, "iO", &nval, &tup );
    if ( !ok )
        MYABORT( "erreur dans la partie Python" );

    *nbval = (ASTERINTEGER)nval;
    if ( nval < 0 )
        nval = (int)*mxval;
    if ( nval > 0 ) {
        convc8( nval, tup, val );
    }
    Py_DECREF( res );
    FreeStr( mfc );
    FreeStr( mcs );
    return;
}

/* ------------------------------------------------------------------ */
void DEFSSPPPP( GETVR8_WRAP, getvr8_wrap, _IN char *motfac, _IN STRING_SIZE lfac, _IN char *motcle,
                _IN STRING_SIZE lcle, _IN ASTERINTEGER *iocc, _IN ASTERINTEGER *mxval,
                _INOUT ASTERDOUBLE *val, _OUT ASTERINTEGER *nbval ) {
    /*
      Procedure GETVR8 pour le FORTRAN : emule le fonctionnement
      de la procedure equivalente ASTER
      Entrees :
        le nom d un mot cle facteur : motfac (string)
        le nom d un mot cle simple ou sous mot cle : motcle (string)
        le numero de l occurence du mot cle facteur : iocc (entier)
        le nombre max de valeur attendues dans val : mxval (entier)
      Retourne :
        le tableau des valeurs attendues : val (tableau de R8    )
        le nombre de valeurs effectivement retournees : nbval (entier)
           si pas de valeur nbval =0
           si plus de valeur que mxval nbval <0 et valeur abs = nbre valeurs
           si moins de valeurs que mxval nbval>0 et egal au nombre retourne
    */
    PyObject *res = (PyObject *)0;
    PyObject *tup = (PyObject *)0;
    int ok = 0;
    int nval = 0;
    int ioc = 0;
    char *mfc = (char *)0;
    char *mcs = (char *)0;
    mfc = MakeCStrFromFStr( motfac, lfac ); /* conversion chaine fortran en chaine C */
    DEBUG_ASSERT( mfc != (char *)0 );
    mcs = MakeCStrFromFStr( motcle, lcle );
    /*
     * VERIFICATION
     * Si le mot-cle simple est recherche sous un mot-cle facteur et uniquement dans ce cas,
     * le numero d'occurrence (*iocc) doit etre strictement positif.
     * Si le mot-cle simple est recherche sans un mot-cle facteur iocc n'est pas utilise
     */
    if ( isalpha( mfc[0] ) && ( *iocc <= 0 ) ) {
        printf( "<F> GETVR8 : le numero d'occurence (IOCC=%ld) est invalide\n", *iocc );
        printf( "             commande : %s\n",
                PyUnicode_AsUTF8( PyObject_CallMethod( get_sh_etape(), "getName", "" ) ) );
        printf( "             mot-cle facteur : %s\n", mfc );
        printf( "             mot-cle simple  : %s\n", mcs );
        MYABORT( "erreur d'utilisation detectee" );
    }
    ioc = (int)*iocc;
    ioc = ioc - 1;
    res = PyObject_CallMethod( get_sh_etape(), "getvr8", "ssii", mfc, mcs, ioc, (int)*mxval );
    /*  si le retour est NULL : exception Python a transferer
        normalement a l appelant mais FORTRAN ??? */
    if ( res == NULL )
        MYABORT( "erreur dans la partie Python" );
    DEBUG_ASSERT( PyTuple_Check( res ) );
    ok = PyArg_ParseTuple( res, "iO", &nval, &tup );
    if ( !ok )
        MYABORT( "erreur dans la partie Python" );

    *nbval = (ASTERINTEGER)nval;
    if ( nval < 0 )
        nval = (int)*mxval;
    if ( nval > 0 ) {
        convr8( nval, tup, val );
    }
    Py_DECREF( res ); /*  decrement sur le refcount du retour */
    FreeStr( mfc );
    FreeStr( mcs );
    return;
}

/* ------------------------------------------------------------------ */
void DEFSSPPPP( GETVIS_WRAP, getvis_wrap, _IN char *motfac, _IN STRING_SIZE lfac, _IN char *motcle,
                _IN STRING_SIZE lcle, _IN ASTERINTEGER *iocc, _IN ASTERINTEGER *mxval,
                _INOUT ASTERINTEGER *val, _OUT ASTERINTEGER *nbval ) {
    /*
      Procedure GETVIS pour le FORTRAN : emule le fonctionnement
      de la procedure equivalente ASTER
      Entrees :
        le nom d un mot cle facteur : motfac (string)
        le nom d un mot cle simple ou sous mot cle : motcle (string)
        le numero de l occurence du mot cle facteur : iocc (entier)
        le nombre max de valeur attendues dans val : mxval (entier)
      Retourne :
        le tableau des valeurs attendues : val (tableau d entier )
        le nombre de valeurs effectivement retournees : nbval (entier)
           si pas de valeur nbval =0
           si plus de valeur que mxval nbval <0 et valeur abs = nbre valeurs
           si moins de valeurs que mxval nbval>0 et egal au nombre retourne
    */
    PyObject *res = (PyObject *)0;
    PyObject *tup = (PyObject *)0;
    int ok = 0;
    int nval = 0;
    int ioc = 0;
    char *mfc = (char *)0;
    char *mcs = (char *)0;
    DEBUG_ASSERT( ( *iocc > 0 ) || ( FStrlen( motfac, lfac ) == 0 ) );
    mfc = MakeCStrFromFStr( motfac, lfac ); /* conversion chaine fortran en chaine C */
    DEBUG_ASSERT( mfc != (char *)0 );
    mcs = MakeCStrFromFStr( motcle, lcle );
    /*
            VERIFICATION
            Si le mot-cle simple est recherche sous un mot-cle facteur et uniquement dans ce
            cas, le numero d'occurrence (*iocc) doit etre strictement positif.
            Si le mot-cle simple est recherche sans un mot-cle facteur iocc n'est pas utilise

    */
    if ( isalpha( mfc[0] ) && ( *iocc <= 0 ) ) {
        printf( "<F> GETVIS : le numero d'occurence (IOCC=%ld) est invalide\n", *iocc );
        printf( "             commande : %s\n",
                PyUnicode_AsUTF8( PyObject_CallMethod( get_sh_etape(), "getName", "" ) ) );
        printf( "             mot-cle facteur : %s\n", mfc );
        printf( "             mot-cle simple  : %s\n", mcs );
        MYABORT( "erreur d'utilisation detectee" );
    }
    ioc = (int)*iocc;
    ioc = ioc - 1;
    res = PyObject_CallMethod( get_sh_etape(), "getvis", "ssii", mfc, mcs, ioc, (int)*mxval );

    /*  si le retour est NULL : exception Python a transferer
        normalement a l appelant mais FORTRAN ??? */
    if ( res == NULL )
        MYABORT( "erreur dans la partie Python" );

    ok = PyArg_ParseTuple( res, "iO", &nval, &tup );
    if ( !ok )
        MYABORT( "erreur dans la partie Python" );

    *nbval = (ASTERINTEGER)nval;
    if ( nval < 0 )
        nval = (int)*mxval;
    if ( nval > 0 ) {
        convert( nval, tup, val );
    }
    Py_DECREF( res ); /*  decrement sur le refcount du retour */
    FreeStr( mfc );
    FreeStr( mcs );
    return;
}

/* ------------------------------------------------------------------ */
void DEFSSPPSP( GETVTX_WRAP, getvtx_wrap, _IN char *motfac, _IN STRING_SIZE lfac, _IN char *motcle,
                _IN STRING_SIZE lcle, _IN ASTERINTEGER *iocc, _IN ASTERINTEGER *mxval,
                _INOUT char *txval, _IN STRING_SIZE ltx, _OUT ASTERINTEGER *nbval ) {
    /*
      Procedure GETVTX pour le FORTRAN : emule le fonctionnement
      de la procedure equivalente ASTER
      Entrees :
        le nom d un mot cle facteur : motfac (string)
        le nom d un mot cle simple ou sous mot cle : motcle (string)
        le numero de l occurence du mot cle facteur : iocc (entier)
        le nombre max de valeur attendues dans val : mxval (entier)
      Retourne :
        le tableau des valeurs attendues : txval (tableau de string)
        ATTENTION : txval arrive avec une valeur par defaut
        le nombre de valeurs effectivement retournees : nbval (entier)
           si pas de valeur nbval =0
           si plus de valeur que mxval nbval <0 et valeur abs = nbre valeurs
           si moins de valeurs que mxval nbval>0 et egal au nombre retourne

    */
    PyObject *res = (PyObject *)0;
    PyObject *tup = (PyObject *)0;
    int ok = 0;
    int nval = 0;
    int ioc = 0;
    char *mfc = (char *)0;
    char *mcs = (char *)0;

    mfc = MakeCStrFromFStr( motfac, lfac );
    mcs = MakeCStrFromFStr( motcle, lcle );
    /*
            VERIFICATION
            Si le mot-cle simple est recherche sous un mot-cle facteur et uniquement dans ce
            cas, le numero d'occurrence (*iocc) doit etre strictement positif.
            Si le mot-cle simple est recherche sans un mot-cle facteur iocc n'est pas utilise

    */
    if ( isalpha( mfc[0] ) && ( *iocc <= 0 ) ) {
        printf( "<F> GETVTX : le numero d'occurence (IOCC=%ld) est invalide\n", *iocc );
        printf( "             commande : %s\n",
                PyUnicode_AsUTF8( PyObject_CallMethod( get_sh_etape(), "getName", "" ) ) );
        printf( "             mot-cle facteur : %s\n", mfc );
        printf( "             mot-cle simple  : %s\n", mcs );
        MYABORT( "erreur d'utilisation detectee" );
    }
    ioc = (int)*iocc;
    ioc = ioc - 1;
    res = PyObject_CallMethod( get_sh_etape(), "getvtx", "ssii", mfc, mcs, ioc, (int)*mxval );

    /*  si le retour est NULL : exception Python a transferer
        normalement a l appelant mais FORTRAN ??? */
    if ( res == NULL ) {
        printf( "<F> GETVTX : numero d'occurence (IOCC=%ld) \n", *iocc );
        printf( "             commande : %s\n",
                PyUnicode_AsUTF8( PyObject_CallMethod( get_sh_etape(), "getName", "" ) ) );
        printf( "             mot-cle facteur : %s\n", mfc );
        printf( "             mot-cle simple  : %s\n", mcs );
        MYABORT( "erreur dans la partie Python" );
    }

    ok = PyArg_ParseTuple( res, "iO", &nval, &tup );
    if ( !ok )
        MYABORT( "erreur au decodage d'une chaine dans le module C aster.getvtx" );

    *nbval = (ASTERINTEGER)nval;
    if ( nval < 0 )
        nval = (int)*mxval;
    if ( nval > 0 ) {
        convertxt( nval, tup, txval, ltx );
    }
    /* ATTENTION : il ne faut decrementer le compteur de references de res
     *             qu'apres en avoir fini avec l'utilisation de tup.
     *             NE PAS decrementer le compteur de references de tup car
     *             la disparition de res entrainera un decrement automatique
     *             du compteur de tup (res=(nbval,tup))
     */
    Py_DECREF( res ); /*  decrement sur le refcount du retour */
    FreeStr( mfc );
    FreeStr( mcs );
    return;
}

/* ------------------------------------------------------------------ */
void DEFSSPPSP( GETVID_WRAP, getvid_wrap, _IN char *motfac, _IN STRING_SIZE lfac, _IN char *motcle,
                _IN STRING_SIZE lcle, _IN ASTERINTEGER *iocc, _IN ASTERINTEGER *mxval,
                _INOUT char *txval, _IN STRING_SIZE ltx, _OUT ASTERINTEGER *nbval ) {
    /*
      Procedure GETVID pour le FORTRAN : emule le fonctionnement
      de la procedure equivalente ASTER
      Entrees :
        le nom d un mot cle facteur : motfac (string)
        le nom d un mot cle simple ou sous mot cle : motcle (string)
        le numero de l occurence du mot cle facteur : iocc (entier)
        le nombre max de valeur attendues dans val : mxval (entier)
      Retourne :
        le tableau des valeurs attendues : val (tableau de string)
        le nombre de valeurs effectivement retournees : nbval (entier)
           si pas de valeur nbval =0
           si plus de valeur que mxval nbval <0 et valeur abs = nbre valeurs
           si moins de valeurs que mxval nbval>0 et egal au nombre retourne
    */
    PyObject *res = (PyObject *)0;
    PyObject *tup = (PyObject *)0;
    int ok, nval, ioc;
    char *mfc;
    char *mcs;
    DEBUG_ASSERT( ( *iocc > 0 ) || ( FStrlen( motfac, lfac ) == 0 ) );
    mfc = MakeCStrFromFStr( motfac, lfac ); /* conversion chaine fortran en chaine C */
    DEBUG_ASSERT( mfc != (char *)0 );
    mcs = MakeCStrFromFStr( motcle, lcle );
    /*
            VERIFICATION
            Si le mot-cle simple est recherche sous un mot-cle facteur et uniquement dans ce
            cas, le numero d'occurrence (*iocc) doit etre strictement positif.
            Si le mot-cle simple est recherche sans un mot-cle facteur iocc n'est pas utilise

    */
    if ( isalpha( mfc[0] ) && ( *iocc <= 0 ) ) {
        printf( "<F> GETVID : le numero d'occurence (IOCC=%ld) est invalide\n", *iocc );
        printf( "             commande : %s\n",
                PyUnicode_AsUTF8( PyObject_CallMethod( get_sh_etape(), "getName", "" ) ) );
        printf( "             mot-cle facteur : %s\n", mfc );
        printf( "             mot-cle simple  : %s\n", mcs );
        MYABORT( "erreur d'utilisation detectee" );
    }
    ioc = (int)*iocc;
    ioc = ioc - 1;
    res = PyObject_CallMethod( get_sh_etape(), "getvid", "ssii", mfc, mcs, ioc, (int)*mxval );

    /*  si le retour est NULL : exception Python a transferer
        normalement a l appelant mais FORTRAN ??? */
    if ( res == NULL )
        MYABORT( "erreur dans la partie Python" );

    ok = PyArg_ParseTuple( res, "iO", &nval, &tup );
    if ( !ok )
        MYABORT( "erreur dans la partie Python" );

    *nbval = (ASTERINTEGER)nval;
    if ( nval < 0 )
        nval = (int)*mxval;
    if ( nval > 0 ) {
        convertxt( nval, tup, txval, ltx );
    }
    Py_DECREF( res ); /*  decrement sur le refcount du retour */
    FreeStr( mfc );
    FreeStr( mcs );
    return;
}

/* ------------------------------------------------------------------ */
void getvpy( _IN const char *mfc, _IN const char *mcs, _IN const int ioc, _OUT PyObject **rhs ) {
    /*
      Return an array of Python objects for a user keyword.

      Inputs:
          motfac (string): factor keyword or " "
          motcle (string): simple keyword
          iocc (int): number of occurrence (1-based)

      Outputs:
          rhs (PyObject**): pointer on the tuple

      The caller must free the array of 'PyObject*'!
    */
    PyObject *res = (PyObject *)0;
    PyObject *tup = (PyObject *)0;
    int nbval = 0;
    int ok = 0;
    /*
            VERIFICATION
            Si le mot-cle simple est recherche sous un mot-cle facteur et uniquement dans ce
            cas, le numero d'occurrence (ioc) doit etre strictement positif.
            Si le mot-cle simple est recherche sans un mot-cle facteur ioc n'est pas utilise
    */
    if ( isalpha( mfc[0] ) && ( ioc <= 0 ) ) {
        printf( "<F> GETVPY : le numero d'occurence (IOCC=%d) est invalide\n", ioc );
        printf( "             commande : %s\n",
                PyUnicode_AsUTF8( PyObject_CallMethod( get_sh_etape(), "getName", "" ) ) );
        printf( "             mot-cle facteur : %s\n", mfc );
        printf( "             mot-cle simple  : %s\n", mcs );
        MYABORT( "erreur d'utilisation detectee" );
    }
    res = PyObject_CallMethod( get_sh_etape(), "getvpy", "ssi", mfc, mcs, ioc - 1 );

    if ( res == NULL )
        MYABORT( "erreur dans la partie Python" );

    ok = PyArg_ParseTuple( res, "iO", &nbval, &tup );
    if ( !ok )
        MYABORT( "erreur dans la partie Python" );

    *rhs = tup;
    Py_INCREF( tup );
    Py_DECREF( res ); /*  decrement sur le refcount du retour */
    return;
}

/* ------------------------------------------------------------------ */
void DEFP( PUTVIR, putvir, _IN ASTERINTEGER *ival ) {
    /*
       Entrees:
          ival entier à affecter
       Fonction:
          renseigner l'attribut valeur associé à la sd
          n'est utile que pour DEFI_FICHIER, EXTR_TABLE
          cet attribut est ensuite évalué par la méthode traite_value
          de B_ETAPE.py
    */
    PyObject *res = (PyObject *)0;

    res = PyObject_CallMethod( get_sh_etape(), "setres", "i", (int)*ival );
    if ( res == NULL )
        MYABORT( "erreur a l appel de setres dans la partie Python" );

    Py_DECREF( res );
}

void DEFP( PUTVRR, putvrr, _IN ASTERDOUBLE *rval ) {
    /*
       Entrees:
          rval réel à affecter
       Fonction:
          renseigner l'attribut valeur associé à la sd
          n'est utile que pour EXTR_TABLE
          cet attribut est ensuite évalué par la méthode traite_value
          de B_ETAPE.py
    */
    PyObject *res = (PyObject *)0;

    res = PyObject_CallMethod( get_sh_etape(), "setres", "d", (double)*rval );
    if ( res == NULL )
        MYABORT( "erreur a l appel de setres dans la partie Python" );

    Py_DECREF( res );
}

/* ------------------------------------------------------------------ */
void DEFP( GCECDU, gcecdu, ASTERINTEGER *numint ) {
    /*
      Sortie :
        numint  numero de l operateur de la commande
      Fonction:
         Recuperation du numero de l operateur
    */
    PyObject *res = (PyObject *)0;
    res = PyObject_CallMethod( get_sh_etape(), "getoper", "" );
    /*
                Si le retour est NULL : une exception a ete levee dans le code Python appele
                Cette exception est a transferer normalement a l appelant mais FORTRAN ???
                On produit donc un abort en ecrivant des messages sur la stdout
    */
    if ( res == NULL )
        MYABORT( "erreur a l appel de gcecdu dans la partie Python" );

    *numint = (ASTERINTEGER)PyLong_AsLong( res );
    Py_DECREF( res );
}

void DEFSSP( CHEKSD, cheksd, _IN char *nomsd, _IN STRING_SIZE lnom, _IN char *typsd,
             _IN STRING_SIZE ltyp, _OUT ASTERINTEGER *iret ) {
    /*
        Interface Fortran/C pour vérifier que la structure de données `nomsd`
        est conforme au type `typsd`.

        Exemple d'appel :
            call cheksd('MA', 'sd_maillage', iret)
    */
    PyObject *res;
    PyObject *func = GetJdcAttr( "checksd" );
    res = PyObject_CallFunction( func, "s#s#", nomsd, lnom, typsd, ltyp );
    if ( !res )
        MYABORT( "erreur lors de l'appel a la methode CHECKSD" );
    *iret = (ASTERINTEGER)PyLong_AsLong( res );
    Py_DECREF( func );
    Py_DECREF( res );
}

} // extern "C"
