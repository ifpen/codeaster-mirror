/**
 * @file JeveuxUtils.h
 * @brief Helper functions on Jeveux objects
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

#include <string>

bool jeveuxExists( const std::string name );

/**
 * @brief Read the sizes of the first objects of a sparse collection at once
 * @param collName Name of the collection
 * @param nbObjects Number of objects (the first ones)
 * @param attr "LONMAX" or "LONUTI"
 * @return Size of each object
 */
VectorLong getCollectionObjectsSizes( const std::string &collName, ASTERINTEGER nbObjects,
                                      const std::string &attr );

/**
 * @brief Copy all the objects of a sparse collection of integers at once
 * @param collName Name of the collection
 * @param nbObjects Number of objects (all must exist)
 * @param total Sum of the sizes (LONUTI) of the objects
 * @param values Array of size 'total' filled with the values of the objects
 */
void copyCollectionObjects( const std::string &collName, ASTERINTEGER nbObjects, ASTERINTEGER total,
                            ASTERINTEGER *values );
