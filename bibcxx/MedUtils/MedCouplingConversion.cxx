/**
 * @file MedCouplingConversion.cxx
 * @brief Implementation de MedCouplingConversion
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

#include "astercxx.h"

#include "MedUtils/MedCouplingConversion.h"

#include "aster_pybind.h"

#include "DataFields/SimpleFieldOnCells.h"
#include "MemoryManager/JeveuxVector.h"
#include "Messages/Messages.h"

const ASTERINTEGER MAX_BUFFER_ELEMENTS = 3000;

struct CellQuadratureData {
    std::string family;
    std::string ref_element;
    std::string element;
    ASTERINTEGER num_corner_nodes = 0;
    ASTERINTEGER num_total_nodes = 0;
    ASTERINTEGER num_gauss_points = 0;
    ASTERINTEGER dimension = 0;
    ASTERINTEGER ref_element_dimension = 0;
    VectorReal ref_coords;
    VectorReal gauss_coords;
    VectorReal gauss_weights;
};

using QuadratureMap = std::map< ASTERINTEGER, CellQuadratureData >;

CellQuadratureData fillQuadrature( ASTERINTEGER element_type_id, ASTERINTEGER local_mode_id,
                                   const std::string &field_name, VectorReal &ref_coords_buffer,
                                   VectorReal &gauss_coords_buffer, VectorReal &weights_buffer ) {

    JeveuxChar8 ref_element_char;
    JeveuxChar8 family_char;
    JeveuxChar8 element_char;
    ASTERLOGICAL renum = false;
    ASTERINTEGER num_corner_nodes = 0;
    ASTERINTEGER num_total_nodes = 0;
    ASTERINTEGER num_gauss_points = 0;
    ASTERINTEGER dimension = 0;
    ASTERINTEGER ref_element_dimension = 0;
    ASTERINTEGER return_code = 0;

    CALLO_UTEREF2( &element_type_id, &local_mode_id, &renum, ref_element_char, family_char,
                   element_char, &num_corner_nodes, &num_total_nodes, &num_gauss_points, &dimension,
                   &ref_element_dimension, ref_coords_buffer.data(), gauss_coords_buffer.data(),
                   weights_buffer.data(), &return_code );

    if ( return_code == 1 ) {
        UTMESS( "F", "MED2_11" );
    } else if ( return_code == 2 ) {
        UTMESS( "F", "MED2_5", { field_name, family_char, element_char } );
    } else if ( return_code == 3 ) {
        UTMESS( "F", "MED2_6", { field_name } );
    } else {
        AS_ASSERT( return_code == 0 );
    }

    AS_ASSERT( ( num_gauss_points * dimension ) <= MAX_BUFFER_ELEMENTS );
    AS_ASSERT( ( num_total_nodes * dimension ) <= MAX_BUFFER_ELEMENTS );

    CellQuadratureData data;
    data.family = strip( family_char.toString() );
    data.ref_element = strip( ref_element_char.toString() );
    data.element = strip( element_char.toString() );
    data.num_corner_nodes = num_corner_nodes;
    data.num_total_nodes = num_total_nodes;
    data.num_gauss_points = num_gauss_points;
    data.dimension = dimension;
    data.ref_element_dimension = ref_element_dimension;

    data.ref_coords.assign( ref_coords_buffer.begin(),
                            ref_coords_buffer.begin() + ( num_total_nodes * dimension ) );
    data.gauss_coords.assign( gauss_coords_buffer.begin(),
                              gauss_coords_buffer.begin() + ( num_gauss_points * dimension ) );
    data.gauss_weights.assign( weights_buffer.begin(), weights_buffer.begin() + num_gauss_points );

    return data;
}

template < typename ValueType >
QuadratureMap
getQuadratureMap( const std::shared_ptr< SimpleFieldOnCells< ValueType > > &aster_field ) {
    aster_field->updateValuePointers();

    auto localization = aster_field->getLocalization();
    if ( localization != "ELGA" ) {
        throw std::runtime_error( "Expected 'ELGA', got '" + localization + "'" );
    }

    auto field_name = aster_field->getName();

    VectorReal ref_coords_buffer( MAX_BUFFER_ELEMENTS );
    VectorReal gauss_coords_buffer( MAX_BUFFER_ELEMENTS );
    VectorReal weights_buffer( MAX_BUFFER_ELEMENTS );

    QuadratureMap output;
    auto num_cells = aster_field->getMesh()->getNumberOfCells();

    // une quadrature par type d'élément : le mode local s'en déduit (option du champ)
    std::set< ASTERINTEGER > done;
    for ( ASTERINTEGER i = 0; i < num_cells; ++i ) {
        auto element_type_id = aster_field->getTypeId( i );
        if ( element_type_id == 0 || !done.insert( element_type_id ).second ) {
            continue;
        }
        auto local_mode_id = aster_field->getLocatedComponentIdOfType( element_type_id );
        if ( local_mode_id == 0 ) {
            continue;
        }
        output.emplace( element_type_id,
                        fillQuadrature( element_type_id, local_mode_id, field_name,
                                        ref_coords_buffer, gauss_coords_buffer, weights_buffer ) );
    }

    return output;
}

py::dict toPyDict( const QuadratureMap &cpp_map ) {
    py::dict py_map;
    for ( const auto &[key, data] : cpp_map ) {
        py::dict cell_data;
        cell_data["QUADRATURE_FAMILY"] = std::move( data.family );
        cell_data["CELL"] = std::move( data.element );
        cell_data["REF_ELEMENT"] = std::move( data.ref_element );
        cell_data["REF_DIM"] = data.ref_element_dimension;
        cell_data["NB_CORNER_NODES"] = data.num_corner_nodes;
        cell_data["NB_TOTAL_NODES"] = data.num_total_nodes;
        cell_data["NB_GAUSS_POINTS"] = data.num_gauss_points;
        cell_data["DIM"] = data.dimension;
        cell_data["REF_COOR"] = py::cast( std::move( data.ref_coords ) );
        cell_data["GAUSS_COOR"] = py::cast( std::move( data.gauss_coords ) );
        cell_data["GAUSS_WEIGHTS"] = py::cast( std::move( data.gauss_weights ) );

        py_map[py::cast( key )] = cell_data;
    }
    return py_map;
}

SimpleFieldOnCellsRealPtr getSubPointsCoordinates( const ModelPtr &model,
                                                   const FiniteElementDescriptorPtr &fed,
                                                   const ElementaryCharacteristicsPtr &cara_elem,
                                                   const std::string &localization ) {
    // COOR_ELGA avec les sous-points des caractéristiques élémentaires, extrapolé aux noeuds
    // pour ELNO
    if ( localization != "ELGA" && localization != "ELNO" )
        throw std::runtime_error( "Unexpected localization: " + localization );
    auto field = std::make_shared< SimpleFieldOnCellsReal >( model->getMesh() );
    CALLO_SUBPOINTS_COORDINATES( model->getName(), fed->getName(), cara_elem->getName(),
                                 localization, field->getName() );
    field->build();
    return field;
}

py::dict getQuadratureDict( const SimpleFieldOnCellsRealPtr &aster_field ) {
    return toPyDict( getQuadratureMap( aster_field ) );
}

py::dict getQuadratureDict( const SimpleFieldOnCellsComplexPtr &aster_field ) {
    return toPyDict( getQuadratureMap( aster_field ) );
}

VectorLong reverseConnectivity( const VectorLong &nodes ) {
    VectorLong out;
    MapLong tmp;

    for ( ASTERINTEGER i = 0; i < nodes.size(); ++i ) {
        tmp[nodes[i]] = i;
    }

    out.reserve( tmp.size() );

    for ( const auto &[val, index] : tmp ) {
        out.push_back( index );
    }

    return out;
}

/**
 * @brief Récupère la correspondance entre les types d'éléments MED et Code_Aster.
 *
 * @return MapLong associant [Type Aster] -> [Type MED].
 */
MapLong getTypesMap( bool aster ) {

    ASTERINTEGER sz = 0;
    VectorLong aster_buffer( MAX_BUFFER_ELEMENTS );
    VectorLong med_buffer( MAX_BUFFER_ELEMENTS );

    CALLO_GET_MED_MAP( &sz, aster_buffer.data(), med_buffer.data() );

    MapLong typesmap;
    for ( ASTERINTEGER i = 0; i < sz; i++ ) {
        if ( aster ) {
            typesmap[aster_buffer[i]] = med_buffer[i];
        } else {
            typesmap[med_buffer[i]] = aster_buffer[i];
        }
    }

    return typesmap;
}

MapLong getMedToAsterTypesMap() { return getTypesMap( false ); }
MapLong getAsterToMedTypesMap() { return getTypesMap( true ); }

/**
 * @brief Récupère la table de renumérotation des nœuds pour les éléments MED.
 **
 * @param aster Si vrai, retourne la renumérotation inverse (Aster vers MED).
 *                  Si faux, retourne la renumérotation directe (MED vers Aster).
 * @return MapVectorLong Une map associant [Type MED] -> [Renumérotation].
 */

MapVectorLong getRenumberingMap( bool aster ) {
    ASTERINTEGER sz = 0;
    VectorLong aster_buffer( MAX_BUFFER_ELEMENTS );
    VectorLong med_buffer( MAX_BUFFER_ELEMENTS );

    CALLO_GET_MED_MAP( &sz, aster_buffer.data(), med_buffer.data() );

    VectorLong numnoa_buffer( MAX_BUFFER_ELEMENTS );
    VectorLong nuanom_buffer( MAX_BUFFER_ELEMENTS );
    MapVectorLong renummap;

    for ( ASTERINTEGER i = 0; i < sz; ++i ) {
        ASTERINTEGER nno = 0;
        CALLO_GET_MED_RENUM( &aster_buffer[i], &nno, numnoa_buffer.data(), nuanom_buffer.data() );

        VectorLong fdirect( numnoa_buffer.begin(), numnoa_buffer.begin() + nno );
        VectorLong freverse( nuanom_buffer.begin(), nuanom_buffer.begin() + nno );

        if ( freverse != reverseConnectivity( fdirect ) ) {
            AS_ABORT( "Fortran connectivity error!" );
        }

        renummap[med_buffer[i]] = std::move( aster ? freverse : fdirect );
    }

    return renummap;
}

MapVectorLong getMedToAsterRenumberingMap() { return getRenumberingMap( false ); }
MapVectorLong getAsterToMedRenumberingMap() { return getRenumberingMap( true ); }

std::string getCellTypeName( ASTERINTEGER &cellType ) {
    const std::string cata = "&CATA.TM.NOMTM";
    JeveuxChar32 objName, charName;
    CALLO_JEXNUM( objName, cata, &cellType );
    CALLO_JENUNO( objName, charName );
    return strip( charName.toString() );
};
