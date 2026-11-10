/* -------------------------------------------------------------------- */
/* Copyright (C) 1991 - 2026 - EDF - www.code-aster.org                 */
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

#include "PythonBindings/NumpyInterface.h"

/**
 * @brief Returns a capsule that keeps an object alive, to be used as base object
 * of a numpy array that points on its memory.
 *
 * The object is copied, so it must be a shared handle (JeveuxVector, JeveuxCollection,
 * std::shared_ptr...): the copy only shares the ownership, not the data.
 */
template < typename HandleType >
py::capsule ownerCapsule( const HandleType &handle ) {
    return py::capsule( new HandleType( handle ),
                        []( void *ptr ) { delete static_cast< HandleType * >( ptr ); } );
}

/** @brief Exposes a JeveuxVector as a read-only 1D NumPy array (zero-copy) */
template < typename ValueType >
py::array_t< ValueType, py::array::c_style >
jeveuxVectorToNumpy( const JeveuxVector< ValueType > &jvect ) {
    using ArrayType = py::array_t< ValueType, py::array::c_style >;

    if ( !jvect.exists() ) {
        return ArrayType( 0 );
    }

    const auto size = jvect->size();
    if ( size <= 0 ) {
        return ArrayType( 0 );
    }

    jvect->updateValuePointer();

    ValueType *dataPtr = jvect->getDataPtr();
    if ( !dataPtr ) {
        throw std::runtime_error( "Failed to get memory pointer" );
    }

    ArrayType array( { static_cast< ssize_t >( size ) }, { sizeof( ValueType ) }, dataPtr,
                     ownerCapsule( jvect ) );
    array.attr( "flags" ).attr( "writeable" ) = false;
    return array;
}

/** @brief Exposes a contiguous JeveuxCollection as a read-only 1D NumPy array (zero-copy) */
template < typename ValueType, typename AccessType = ASTERINTEGER >
py::array_t< ValueType, py::array::c_style > jeveuxContiguousCollectionToNumpy(
    const JeveuxCollection< ValueType, AccessType, Contiguous > &jcoll ) {
    using ArrayType = py::array_t< ValueType, py::array::c_style >;

    if ( !jcoll->exists() ) {
        return ArrayType( 0 );
    }

    const auto totalSize = jcoll->totalSize();
    if ( totalSize <= 0 ) {
        return ArrayType( 0 );
    }

    const ValueType *dataPtr = jcoll->getDataPtr();
    if ( !dataPtr ) {
        throw std::runtime_error( "Failed to get memory pointer" );
    }

    ArrayType array( { static_cast< ssize_t >( totalSize ) }, { sizeof( ValueType ) }, dataPtr,
                     ownerCapsule( jcoll ) );
    array.attr( "flags" ).attr( "writeable" ) = false;
    return array;
}

/**
 * @brief Exposes a JeveuxCollectionObject as a read-only 1D NumPy array (zero-copy)
 *
 * A collection object does not keep its collection alive: 'owner' must hold the collection.
 */
template < typename ValueType >
py::array_t< ValueType, py::array::c_style >
jeveuxVectorToNumpy( const JeveuxCollectionObject< ValueType > &jcollobj, py::handle owner ) {
    using ArrayType = py::array_t< ValueType, py::array::c_style >;

    if ( !jcollobj->exists() ) {
        return ArrayType( 0 );
    }

    const auto size = jcollobj->size();
    if ( size <= 0 ) {
        return ArrayType( 0 );
    }

    jcollobj->updateValuePointer();
    ValueType *dataPtr = jcollobj->getDataPtr();
    if ( !dataPtr ) {
        throw std::runtime_error( "Failed to get memory pointer" );
    }

    ArrayType array( { static_cast< ssize_t >( size ) }, { sizeof( ValueType ) }, dataPtr, owner );
    array.attr( "flags" ).attr( "writeable" ) = false;
    return array;
}

#ifdef ASTER_HAVE_MED
/** @brief Exposes the content of a MedVector as a read-only 1D NumPy array (zero-copy) */
NpyArrayReal medVectorToNumpy( MedVectorPtr medvect ) {
    const auto size = medvect->totalSize();
    if ( size <= 0 ) {
        return NpyArrayReal( 0 );
    }

    NpyArrayReal array( { static_cast< ssize_t >( size ) }, { sizeof( ASTERDOUBLE ) },
                        medvect->getDataPtr(), ownerCapsule( medvect ) );
    array.attr( "flags" ).attr( "writeable" ) = false;
    return array;
}
#endif

/**
 * @brief Exposes a mesh node group as a 1-based read-only NumPy array (zero-copy).
 */
NpyArrayLong groupOfNodesToNumpy( BaseMeshPtr mesh, const std::string &name ) {
    auto gmap = mesh->getGroupsOfNodesPtr();
    if ( !gmap->exists() || !gmap->contains( name ) ) {
        return NpyArrayLong( 0 );
    }
    return jeveuxVectorToNumpy( ( *gmap )[name], ownerCapsule( gmap ) );
}

/**
 * @brief Exposes a mesh cell group as a 1-based read-only NumPy array (zero-copy).
 */
NpyArrayLong groupOfCellsToNumpy( BaseMeshPtr mesh, const std::string &name ) {
    auto gmap = mesh->getGroupsOfCellsPtr();
    if ( !gmap->exists() || !gmap->contains( name ) ) {
        return NpyArrayLong( 0 );
    }
    return jeveuxVectorToNumpy( ( *gmap )[name], ownerCapsule( gmap ) );
}

/**
 * @brief Mesh types as a read-only NumPy array.
 */
NpyArrayLong typesToNumpy( BaseMeshPtr mesh ) {
    return jeveuxVectorToNumpy< ASTERINTEGER >( mesh->getCellsType() );
}

/**
 * @brief Mesh connectivity as a read-only NumPy array.
 */
NpyArrayLong connectivityToNumpy( BaseMeshPtr mesh ) {
    return jeveuxContiguousCollectionToNumpy( mesh->getConnectivity() );
}

/**
 * @brief Get _valuesList as NumPy array
 */
NpyArrayReal coordinatesToNumpy( MeshCoordinatesFieldPtr coords ) {
    coords->updateValuePointers();
    auto values = coords->getValues();
    int ncol = 3;
    auto nrow = values->size() / ncol;
    std::vector< ssize_t > shape = { nrow, ncol };
    std::vector< ssize_t > strides = { 3 * sizeof( ASTERDOUBLE ), sizeof( ASTERDOUBLE ) };
    NpyArrayReal array( shape, strides, values->getDataPtr(), ownerCapsule( values ) );
    return array;
}

template < typename ValueType >
py::tuple simpleFieldOnNodesToNumpy( std::shared_ptr< SimpleFieldOnNodes< ValueType > > field ) {
    field->updateValuePointers();

    auto values = field->getValues();
    auto bools = field->getLogicalValues();
    auto size = values->size();
    auto ncol = (ssize_t)field->getNumberOfComponents();
    auto nrow = size / ncol;
    std::vector< ssize_t > shape = { nrow, ncol };
    std::vector< ssize_t > strides = { ncol * (ssize_t)sizeof( ValueType ), sizeof( ValueType ) };
    std::vector< ssize_t > strides_mask = { ncol * (ssize_t)sizeof( bool ), sizeof( bool ) };

    py::array_t< ValueType > array_values( shape, strides, values->getDataPtr(),
                                           ownerCapsule( values ) );
    py::array_t< bool > array_mask( shape, strides_mask, bools->getDataPtr(),
                                    ownerCapsule( bools ) );
    py::tuple ret = py::make_tuple( array_values, array_mask );
    return ret;
};

template < typename ValueType >
py::tuple simpleFieldOnCellsToNumpy( std::shared_ptr< SimpleFieldOnCells< ValueType > > field ) {
    field->updateValuePointers();

    auto values = field->getValues();
    auto sizes = field->getSizes();
    auto bools = field->getLogicalValues();
    auto size = values->size();
    auto modes = field->getTypeAndLocatedComponentIds();
    auto ncol = (ssize_t)field->getNumberOfComponents();
    auto nrow = size / ncol;
    auto nbma = (ssize_t)( modes->size() / 2 );
    std::vector< ssize_t > shape = { nrow, ncol };
    std::vector< ssize_t > strides = { ncol * (ssize_t)sizeof( ValueType ), sizeof( ValueType ) };
    std::vector< ssize_t > strides_mask = { ncol * (ssize_t)sizeof( bool ), sizeof( bool ) };

    std::vector< ssize_t > shape_sizes = { sizes->size() };
    std::vector< ssize_t > shape_modes = { nbma, 2 };
    std::vector< ssize_t > strides_sizes = { sizeof( ASTERINTEGER ) };
    std::vector< ssize_t > strides_modes = { 2 * (ssize_t)sizeof( ASTERINTEGER ),
                                             sizeof( ASTERINTEGER ) };

    py::array_t< ValueType > array_values( shape, strides, values->getDataPtr(),
                                           ownerCapsule( values ) );
    py::array_t< bool > array_mask( shape, strides_mask, bools->getDataPtr(),
                                    ownerCapsule( bools ) );
    py::array_t< ASTERINTEGER > array_sizes( shape_sizes, strides_sizes, sizes->getDataPtr(),
                                             ownerCapsule( sizes ) );
    py::array_t< ASTERINTEGER > array_modes( shape_modes, strides_modes, modes->getDataPtr(),
                                             ownerCapsule( modes ) );

    py::tuple ret = py::make_tuple( array_values, array_mask, array_sizes, array_modes );
    return ret;
}

template py::tuple simpleFieldOnNodesToNumpy< ASTERDOUBLE >( SimpleFieldOnNodesRealPtr );
template py::tuple simpleFieldOnNodesToNumpy< ASTERCOMPLEX >( SimpleFieldOnNodesComplexPtr );

template py::tuple simpleFieldOnCellsToNumpy< ASTERDOUBLE >( SimpleFieldOnCellsRealPtr );

void initDefinition( BaseMeshPtr &mesh, const int &dim, const NpyArrayReal &coord,
                     const NpyArrayLong &connect, const NpyArrayLong &nbnodes,
                     const NpyArrayLong &types ) {

    auto coordinates = mesh->getCoordinates();
    AS_ASSERT( !coordinates->exists() );
    coordinates->buildDescriptor();
    coordinates->getValues()->allocate( coord.size() );
    std::copy( coord.data(), coord.data() + coord.size(), coordinates->getValues()->getDataPtr() );

    auto cellsType = mesh->getCellsType();
    AS_ASSERT( !cellsType.exists() );
    cellsType->allocate( types.size() );
    std::copy( types.data(), types.data() + types.size(), cellsType->getDataPtr() );

    auto connectivity = mesh->getConnectivity();
    AS_ASSERT( !connectivity.exists() );
    connectivity->allocateFromSizes( nbnodes, connect.size() );
    std::copy( connect.data(), connect.data() + connect.size(), connectivity->getDataPtr() );

    mesh->buildInformations( dim );
}

void setGroupsFromDict( JeveuxCollectionLongName &collection, const py::dict &groups ) {
    const auto nbGroups = groups.size();
    if ( nbGroups == 0 ) {
        return;
    }

    collection->reserveBatch( nbGroups );

    for ( auto item : groups ) {
        auto name = item.first.cast< std::string >();
        auto arr = item.second.cast< NpyArrayLong >();
        collection->allocateObject( name, arr.size(), arr.data() );
    }
}

void setGroupsOfNodes( BaseMeshPtr &mesh, const py::dict &groups ) {
    auto ptr = mesh->getGroupsOfNodesPtr();
    setGroupsFromDict( ptr, groups );
}

void setGroupsOfCells( BaseMeshPtr &mesh, const py::dict &groups ) {
    auto ptr = mesh->getGroupsOfCellsPtr();
    setGroupsFromDict( ptr, groups );
}

void exportNumpyToPython( py::module_ &mod ) {
    mod.def( "_coordinatesToNumpy", &coordinatesToNumpy );
#ifdef ASTER_HAVE_MED
    mod.def( "_medVectorToNumpy", &medVectorToNumpy );
#endif
    mod.def( "_connectivityToNumpy", &connectivityToNumpy );
    mod.def( "_typesToNumpy", &typesToNumpy );
    mod.def( "_groupOfNodesToNumpy", &groupOfNodesToNumpy );
    mod.def( "_groupOfCellsToNumpy", &groupOfCellsToNumpy );
    mod.def( "_simpleFieldOnNodesToNumpyReal", &simpleFieldOnNodesToNumpy< ASTERDOUBLE > );
    mod.def( "_simpleFieldOnNodesToNumpyComplex", &simpleFieldOnNodesToNumpy< ASTERCOMPLEX > );
    mod.def( "_simpleFieldOnCellsToNumpyReal", &simpleFieldOnCellsToNumpy< ASTERDOUBLE > );
    mod.def( "_initDefinition", &initDefinition, R"(
Initialize the mesh definition (*for internal use only*).

Arguments:
    mesh (BaseMesh): Mesh.
    dimension (int): Dimension of the mesh.
    coordinates (array[float]): Nodes coordinates (size: 3 x number of nodes).
    connect (array[int]): Flat connectivity of all cells).
    nbnodes (array[int]): Number of nodes of each cell (size: number of cells).
    types (array[int]): Types of each cell (size: number of cells).
        )",
             py::arg( "mesh" ), py::arg( "dimension" ), py::arg( "coordinates" ),
             py::arg( "connect" ), py::arg( "nbnodes" ), py::arg( "types" ) );

    mod.def( "_setGroupsOfNodes", &setGroupsOfNodes, R"(
Set groups of nodes (*for internal use only*).

Arguments:
    mesh (BaseMesh): Mesh.
    groups (dict): Dict of groups as NumPy arrays.
        )",
             py::arg( "mesh" ), py::arg( "groups" ) );

    mod.def( "_setGroupsOfCells", &setGroupsOfCells, R"(
Set groups of cells (*for internal use only*).

Arguments:
    mesh (BaseMesh): Mesh.
    groups (dict): Dict of groups as NumPy arrays.
        )",
             py::arg( "mesh" ), py::arg( "groups" ) );
}
