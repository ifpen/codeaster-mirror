/**
 * @file NamedVariablesField.cxx
 * @brief Champ des variables internes nommées
 * @author Francesco Bettonte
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

#include "DataFields/NamedVariablesField.h"

#include "DataFields/FieldOnCells.h"
#include "MemoryManager/JeveuxVector.h"

// appel Fortran local (évite de modifier definition.h, inclus partout)
#ifdef ASTER_STRLEN_AT_END
#define DEFSSSSSSPP( UN, LN, a, la, b, lb, c, lc, d, ld, e, le, f, lf, g, h )                      \
    STDCALL( UN, LN )( a, b, c, d, e, f, g, h, la, lb, lc, ld, le, lf )
#define CALLOOOOOOPP( UN, LN, a, b, c, d, e, f, g, h )                                             \
    F_FUNC( UN, LN )                                                                               \
    ( ( a ).c_str(), ( b ).c_str(), ( c ).c_str(), ( d ).c_str(), ( e ).c_str(), ( f ).c_str(), g, \
      h, ( a ).size(), ( b ).size(), ( c ).size(), ( d ).size(), ( e ).size(), ( f ).size() )
#else
#define DEFSSSSSSPP( UN, LN, a, la, b, lb, c, lc, d, ld, e, le, f, lf, g, h )                      \
    STDCALL( UN, LN )( a, la, b, lb, c, lc, d, ld, e, le, f, lf, g, h )
#define CALLOOOOOOPP( UN, LN, a, b, c, d, e, f, g, h )                                             \
    F_FUNC( UN, LN )                                                                               \
    ( ( a ).c_str(), ( a ).size(), ( b ).c_str(), ( b ).size(), ( c ).c_str(), ( c ).size(),       \
      ( d ).c_str(), ( d ).size(), ( e ).c_str(), ( e ).size(), ( f ).c_str(), ( f ).size(), g,    \
      h )
#endif

#define CALLO_NAMED_VARI_FIELD_WRAP( a, b, c, d, e, f, g, h )                                      \
    CALLOOOOOOPP( NAMED_VARI_FIELD_WRAP, named_vari_field_wrap, a, b, c, d, e, f, g, h )
extern "C" void DEFSSSSSSPP( NAMED_VARI_FIELD_WRAP, named_vari_field_wrap, const char *,
                             STRING_SIZE, const char *, STRING_SIZE, const char *, STRING_SIZE,
                             const char *, STRING_SIZE, const char *, STRING_SIZE, const char *,
                             STRING_SIZE, ASTERINTEGER *, ASTERINTEGER * );

std::pair< FieldOnCellsRealPtr, std::optional< std::map< std::string, std::string > > >
getNamedVariablesField( const ResultPtr &result, const std::string &fieldType,
                        const ASTERINTEGER storageIndex ) {
    if ( fieldType != "VARI_ELGA" && fieldType != "META_ELNO" ) {
        throw std::runtime_error( "Expected 'VARI_ELGA' or 'META_ELNO', got '" + fieldType + "'" );
    }
    auto field = result->getFieldOnCellsReal( fieldType, storageIndex );
    auto fed = field->getDescription();
    auto named = std::make_shared< FieldOnCellsReal >( fed );
    const std::string label( "&&NAMED_VARI.LABEL " );
    ASTERINTEGER rank = storageIndex, codret = 0;
    // longueurs des chaînes attendues par le Fortran
    auto ljust = []( const std::string &str, const std::size_t size ) {
        std::string padded( str );
        padded.resize( size, ' ' );
        return padded;
    };
    CALLO_NAMED_VARI_FIELD_WRAP( ljust( result->getName(), 8 ), ljust( fieldType, 16 ),
                                 ljust( field->getName(), 19 ), ljust( fed->getName(), 19 ),
                                 ljust( named->getName(), 19 ), label, &rank, &codret );
    std::map< std::string, std::string > names;
    if ( codret == 300 ) {
        // comportement sans variable interne : rien à nommer
        return { nullptr, names };
    }
    if ( codret != 0 ) {
        // variables sans nom (poutres multifibres...) ou comportement absent
        return { nullptr, std::nullopt };
    }
    named->build( { fed } );
    // paires (Vxx, nom de la variable)
    JeveuxVectorChar16 labels( label );
    labels->updateValuePointer();
    for ( ASTERINTEGER i = 0; i + 1 < labels->size(); i += 2 ) {
        names[strip( ( *labels )[i].toString() )] = strip( ( *labels )[i + 1].toString() );
    }
    labels->deallocate();
    return { named, names };
}
