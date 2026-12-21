/**
 * @file AsterModuleInterface.cxx
 * @brief Definition of the 'aster' submodule of _libaster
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

#include "PythonBindings/AsterModuleInterface.h"

#include "aster_fort_ds.h"
#include "aster_fort_jeveux.h"
#include "aster_fort_material.h"
#include "aster_fort_mesh.h"
#include "aster_fort_python.h"
#include "aster_fort_superv.h"
#include "aster_fort_utils.h"
#include "aster_pybind.h"
#include "shared_vars.h"
#include "supervis_utils.h"

/* ------------------------------------------------------------------ */
/*   Utilities for Fortran strings                                    */
/* ------------------------------------------------------------------ */

/** @brief Return a copy of `str` padded with blanks (or truncated) to `length`. */
static std::string toFortran( const std::string &str, const std::size_t length ) {
    std::string fstr = str.substr( 0, length );
    fstr.resize( length, ' ' );
    return fstr;
}

/** @brief Concatenate the strings of `values`, each one adjusted to `length`. */
static std::string toFortranArray( const VectorString &values, const std::size_t length ) {
    std::string fstr;
    fstr.reserve( values.size() * length );
    for ( const auto &value : values ) {
        fstr += toFortran( value, length );
    }
    return fstr;
}

/** @brief Return a copy of the Fortran string `fstr` without its trailing blanks. */
static std::string fromFortran( const char *fstr, const std::size_t length ) {
    std::size_t n = length;
    while ( n > 0 && fstr[n - 1] == ' ' ) {
        --n;
    }
    return std::string( fstr, n );
}

/** @brief Return the length of strings for a type code returned by GETCON. */
static std::size_t stringSize( const ASTERINTEGER ctype ) {
    switch ( ctype ) {
    case 4:
        return 8;
    case 5:
        return 16;
    case 6:
        return 24;
    case 7:
        return 32;
    case 8:
        return 80;
    default:
        return 0;
    }
}

/**
 * @brief Convert the content of a jeveux object (as returned by GETCON) into a tuple.
 *
 * @return A tuple, or None if the type is not supported.
 */
static py::object getconToTuple( const ASTERINTEGER ctype, const ASTERINTEGER lcon,
                                 const char *iaddr ) {
    py::tuple tup( ctype == 0 ? 0 : lcon );
    switch ( ctype ) {
    case 0:
        break;
    case 1: {
        auto values = reinterpret_cast< const ASTERDOUBLE * >( iaddr );
        for ( ASTERINTEGER i = 0; i < lcon; ++i ) {
            tup[i] = py::float_( values[i] );
        }
        break;
    }
    case 2: {
        auto values = reinterpret_cast< const ASTERINTEGER * >( iaddr );
        for ( ASTERINTEGER i = 0; i < lcon; ++i ) {
            tup[i] = py::int_( values[i] );
        }
        break;
    }
    case 9: {
        auto values = reinterpret_cast< const ASTERINTEGER4 * >( iaddr );
        for ( ASTERINTEGER i = 0; i < lcon; ++i ) {
            tup[i] = py::int_( values[i] );
        }
        break;
    }
    case 3: {
        auto values = reinterpret_cast< const ASTERDOUBLE * >( iaddr );
        for ( ASTERINTEGER i = 0; i < lcon; ++i ) {
            tup[i] = py::cast( ASTERCOMPLEX( values[2 * i], values[2 * i + 1] ) );
        }
        break;
    }
    case 4:
    case 5:
    case 6:
    case 7:
    case 8: {
        const std::size_t ksize = stringSize( ctype );
        for ( ASTERINTEGER i = 0; i < lcon; ++i ) {
            tup[i] = py::str( iaddr + i * ksize, ksize );
        }
        break;
    }
    default:
        return py::none();
    }
    return tup;
}

/* ------------------------------------------------------------------ */
/*   Functions of the 'aster' submodule                               */
/* ------------------------------------------------------------------ */

static py::object getvectjev( const std::string &nomsd, const ASTERINTEGER ishf,
                              const ASTERINTEGER ilng ) {
    std::string nomsd32 = toFortran( nomsd, 32 );
    std::string nomob( 24, ' ' );
    ASTERINTEGER iob = 0, shf = ishf, lng = ilng, ctype = 0, lcon = 0;
    char *iaddr = nullptr;
    py::object result;

    CALL_JEMARQ();
    try {
        CALL_GETCON( nomsd32.data(), &iob, &shf, &lng, &ctype, &lcon, &iaddr, nomob.data() );
        if ( ctype < 0 ) {
            // the jeveux object does not exist
            CALL_JEDEMA();
            return py::none();
        }
        result = getconToTuple( ctype, lcon, iaddr );
        CALL_JEDETR( "&&GETCON.PTEUR_NOM" );
    } catch ( ... ) {
        CALL_JEDEMA();
        throw;
    }
    CALL_JEDEMA();
    return result;
}

static py::dict getcolljev( const std::string &nomsd ) {
    std::string nomsd32 = toFortran( nomsd, 32 );
    std::string nomob( 24, ' ' );
    std::string nom = toFortran( "LIST_COLLECTION", 24 );
    ASTERINTEGER nbval = 1, ctype = 0, lcon = 0;
    VectorLong val( nbval, 0 );
    char *iaddr = nullptr;
    py::dict dico;

    CALL_JEMARQ();
    try {
        CALL_TAILSD( nom.data(), nomsd32.data(), val.data(), &nbval );
        const ASTERINTEGER iob = val[0];
        for ( ASTERINTEGER j = 1; j < iob + 1; ++j ) {
            ASTERINTEGER ishf = 0, ilng = 0, jj = j;
            CALL_GETCON( nomsd32.data(), &jj, &ishf, &ilng, &ctype, &lcon, &iaddr, nomob.data() );
            py::object key;
            if ( nomob[0] == ' ' ) {
                key = py::int_( j );
            } else {
                key = py::str( nomob );
            }
            py::object item = getconToTuple( ctype, lcon, iaddr );
            if ( item.is_none() && ctype != 0 ) {
                throw py::key_error( "unknown type for object " + nomsd );
            }
            dico[key] = ctype == 0 ? py::none() : item;
        }
        CALL_JEDETR( "&&GETCON.PTEUR_NOM" );
    } catch ( ... ) {
        CALL_JEDEMA();
        throw;
    }
    CALL_JEDEMA();
    return dico;
}

static void impers() { CALL_IMPERS(); }

static void affiche( const std::string &nomfic, const std::string &texte ) {
    CALL_AFFICH( nomfic, texte );
}

static void ulopen( const std::string &fichie, const std::string &name, const std::string &acces,
                    const std::string &autor, const ASTERINTEGER iunit ) {
    ASTERINTEGER unit = iunit;
    std::string f_fichie( fichie ), f_name( name ), f_acces( acces ), f_autor( autor );
    CALL_ULOPEN( &unit, f_fichie.data(), f_name.data(), f_acces.data(), f_autor.data() );
}

static void aster_fclose( const ASTERINTEGER iunit ) {
    ASTERINTEGER unit = iunit;
    CALL_FCLOSE( &unit );
}

static std::string get_nom_concept_unique( const std::string &type ) {
    std::string result( 8, ' ' );
    std::string fty = toFortran( type, 1 );
    if ( CALL_ISJVUP() == 1 ) {
        CALL_GCNCON( fty.data(), result.data() );
    }
    return fromFortran( result.data(), result.size() );
}

static py::tuple rcvale( const std::string &nommat, const std::string &phenom,
                         const VectorString &nompar, const VectorReal &valpar,
                         const VectorString &nomres, const ASTERINTEGER stop ) {
    // must match the length of the Fortran strings
    const std::size_t long_nompar = 8;
    const std::size_t long_nomres = 16;

    std::string f_nommat( nommat ), f_phenom( phenom );
    ASTERINTEGER nbpar = static_cast< ASTERINTEGER >( nompar.size() );
    std::string f_nompar = toFortranArray( nompar, long_nompar );
    VectorReal f_valpar( valpar );
    f_valpar.resize( nbpar, 0. );

    ASTERINTEGER nbres = static_cast< ASTERINTEGER >( nomres.size() );
    std::string f_nomres = toFortranArray( nomres, long_nomres );
    VectorReal valres( nbres, 0. );
    VectorLong codret( nbres, 0 );
    ASTERINTEGER f_stop = stop;

    CALL_RCVALE_WRAP( f_nommat.data(), f_phenom.data(), &nbpar, f_nompar.data(), f_valpar.data(),
                      &nbres, f_nomres.data(), valres.data(), codret.data(), &f_stop );

    return py::make_tuple( py::tuple( py::cast( valres ) ), py::tuple( py::cast( codret ) ) );
}

static ASTERINTEGER gmardm( const std::string &nomgrm, const std::string &modele ) {
    std::string f_nom = toFortran( nomgrm, 32 );
    std::string f_mod = toFortran( modele, 32 );
    ASTERINTEGER iret = 0;
    CALL_GMARDM( f_nom.data(), f_mod.data(), &iret );
    return iret;
}

static py::tuple postkutil( const ASTERINTEGER imater, const std::string &nomres,
                            const std::string &nomfis ) {
    std::string f_res = toFortran( nomres, 8 );
    std::string f_fis = toFortran( nomfis, 8 );
    std::string nommat( 8, ' ' ), repmod( 8, ' ' );
    ASTERINTEGER lmater = imater;
    CALL_POSTKUTIL( &lmater, f_res.data(), f_fis.data(), nommat.data(), repmod.data() );
    return py::make_tuple( fromFortran( nommat.data(), 8 ), fromFortran( repmod.data(), 8 ) );
}

static std::string mdnoma( const std::string &nomast ) {
    std::string nomamd( 64, ' ' );
    std::string f_nom = toFortran( nomast, 8 );
    ASTERINTEGER lnomam = 0, codret = 0;
    CALL_MDNOMA( nomamd.data(), &lnomam, f_nom.data(), &codret );
    return fromFortran( nomamd.data(), lnomam );
}

static std::string mdnoch( const ASTERINTEGER ilresu, const std::string &noresu,
                           const std::string &nomsym, const std::string &nopase ) {
    std::string nochmd( 64, ' ' );
    std::string n1 = toFortran( noresu, 32 );
    std::string n2 = toFortran( nomsym, 16 );
    std::string n3 = toFortran( nopase, 8 );
    ASTERINTEGER lnochm = 0, lresu = ilresu, codret = 0;
    CALL_MDNOCH( nochmd.data(), &lnochm, &lresu, n1.data(), n2.data(), n3.data(), &codret );
    return fromFortran( nochmd.data(), lnochm );
}

static VectorString jeveux_getobjects( const std::string &base ) {
    if ( base.size() != 1 ) {
        throw py::value_error( "the database name must be one character long" );
    }
    std::string f_base( base );
    std::string dummy( 24, ' ' );
    ASTERINTEGER nmax = 0, total = 0;
    // first call with nmax=0 to get the number of objects
    CALL_JELST3( f_base.data(), dummy.data(), &nmax, &total );

    std::string names( total * 24, ' ' );
    nmax = total;
    CALL_JELST3( f_base.data(), names.data(), &nmax, &total );

    VectorString objects;
    objects.reserve( total );
    for ( ASTERINTEGER i = 0; i < total; ++i ) {
        objects.push_back( names.substr( i * 24, 24 ) );
    }
    return objects;
}

static py::tuple jeveux_getattr( const std::string &nomobj, const std::string &attr ) {
    std::string f_nomobj( nomobj ), f_attr( attr );
    std::string charval( 32, ' ' );
    ASTERINTEGER intval = 0;
    CALL_JELIRA( f_nomobj.data(), f_attr.data(), &intval, charval.data() );
    return py::make_tuple( intval, charval );
}

static bool jeveux_exists( const std::string &nomobj ) {
    std::string f_nomobj = toFortran( nomobj, 32 );
    ASTERINTEGER intval = 0;
    CALL_JEEXIN( f_nomobj.data(), &intval );
    return intval != 0;
}

void exportAsterModuleToPython( py::module_ &mod ) {
    auto sub = mod.def_submodule( "aster", "Interface to some Fortran subroutines." );

    init_etape_stack();

    sub.def( "getvectjev", &getvectjev, R"(
Return the content of a jeveux vector.

Arguments:
    nomsd (str): Name of the jeveux object.
    ishf (int): Shift, number of values to be skipped.
    ilng (int): Number of values to be returned (0 means all).

Returns:
    tuple: Values of the object or None if it does not exist.
        )",
             py::arg( "nomsd" ), py::arg( "ishf" ) = 0, py::arg( "ilng" ) = 0 );

    sub.def( "getcolljev", &getcolljev, R"(
Return the content of a jeveux collection.

Arguments:
    nomsd (str): Name of the jeveux collection.

Returns:
    dict: Content of each object of the collection, indexed by name or number.
        )",
             py::arg( "nomsd" ) );

    sub.def( "impers", &impers, "Print the summary of the timers (interface to IMPERS)." );

    sub.def( "affiche", &affiche, R"(
Print a text on a logical unit (interface to AFFICH).

Arguments:
    nomfic (str): Name of the logical unit ("MESSAGE", "RESULTAT"...).
    texte (str): Text to be printed.
        )",
             py::arg( "nomfic" ), py::arg( "texte" ) );

    sub.def( "ulopen", &ulopen, R"(
Associate a logical unit to a file (interface to ULOPEN).

Arguments:
    fichie (str): Path of the file.
    name (str): Name of the file.
    acces (str): Access mode.
    autor (str): Authorize the reopening ('O' or 'N').
    iunit (int): Logical unit number.
        )",
             py::arg( "fichie" ), py::arg( "name" ), py::arg( "acces" ), py::arg( "autor" ),
             py::arg( "iunit" ) );

    sub.def( "fclose", &aster_fclose, R"(
Close a logical unit (interface to FCLOSE).

Arguments:
    iunit (int): Logical unit number.
        )",
             py::arg( "iunit" ) );

    sub.def( "get_nom_concept_unique", &get_nom_concept_unique, R"(
Return a unique name for a new result (interface to GCNCON).

Arguments:
    type (str): Type of name ('_' for a temporary object, '.' otherwise).

Returns:
    str: New name, empty if jeveux is not started.
        )",
             py::arg( "type" ) );

    sub.def( "rcvale", &rcvale, R"(
Return the values of material properties (interface to RCVALE).

The arguments are not checked here (see 'Material.RCVALE').

Arguments:
    nommat (str): Name of the material.
    phenom (str): Name of the behaviour.
    nompar (list[str]): Names of the parameters.
    valpar (list[float]): Values of the parameters.
    nomres (list[str]): Names of the properties.
    stop (int): Stop (1) or not (0) if a property is not found.

Returns:
    tuple[tuple[float], tuple[int]]: Values and return codes of the properties.
        )",
             py::arg( "nommat" ), py::arg( "phenom" ), py::arg( "nompar" ), py::arg( "valpar" ),
             py::arg( "nomres" ), py::arg( "stop" ) );

    sub.def( "gmardm", &gmardm, R"(
Check that a group of cells belongs to the boundary of a model (interface to GMARDM).

Arguments:
    nomgrm (str): Name of the group of cells.
    modele (str): Name of the model.

Returns:
    int: Return code.
        )",
             py::arg( "nomgrm" ), py::arg( "modele" ) );

    sub.def( "postkutil", &postkutil, R"(
Return the material and modelisation for POST_K* (interface to POSTKUTIL).

Arguments:
    imater (int): 1 to search a material, 0 otherwise.
    nomres (str): Name of a result.
    nomfis (str): Name of a crack (sd_fond_fiss or sd_fiss_xfem).

Returns:
    tuple[str, str]: Name of the material and modelisation ("3D", "AXIS", "D_PLAN", "C_PLAN").
        )",
             py::arg( "imater" ), py::arg( "nomres" ), py::arg( "nomfis" ) );

    sub.def( "mdnoma", &mdnoma, R"(
Return the MED name of a mesh (interface to MDNOMA).

Arguments:
    nomast (str): Name of the mesh.

Returns:
    str: MED name of the mesh.
        )",
             py::arg( "nomast" ) );

    sub.def( "mdnoch", &mdnoch, R"(
Return the MED name of a field (interface to MDNOCH).

Arguments:
    ilresu (int): 1 if the field belongs to a result, 0 otherwise.
    noresu (str): Name of the result or field.
    nomsym (str): Symbolic name of the field.
    nopase (str): Name of the sensitive parameter.

Returns:
    str: MED name of the field.
        )",
             py::arg( "ilresu" ), py::arg( "noresu" ), py::arg( "nomsym" ), py::arg( "nopase" ) );

    sub.def( "jeveux_getobjects", &jeveux_getobjects, R"(
Return the names of the objects of a jeveux database.

Arguments:
    base (str): Name of the database ("G" or "V").

Returns:
    list[str]: Names of the objects.
        )",
             py::arg( "base" ) );

    sub.def( "jeveux_getattr", &jeveux_getattr, R"(
Return an attribute of a jeveux object (interface to JELIRA).

Arguments:
    nomobj (str): Name of the jeveux object.
    attr (str): Name of the attribute.

Returns:
    tuple[int, str]: Integer and string values of the attribute.
        )",
             py::arg( "nomobj" ), py::arg( "attr" ) );

    sub.def( "jeveux_exists", &jeveux_exists, R"(
Tell if a jeveux object exists (interface to JEEXIN).

Arguments:
    nomobj (str): Name of the jeveux object.

Returns:
    bool: True if the object exists.
        )",
             py::arg( "nomobj" ) );

    sub.def(
        "argv", []( py::args ) {}, "Deprecated, does nothing." );
}
