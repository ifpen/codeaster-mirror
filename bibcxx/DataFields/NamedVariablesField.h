/**
 * @file NamedVariablesField.h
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

#ifndef NAMEDVARIABLESFIELD_H_
#define NAMEDVARIABLESFIELD_H_

#include "astercxx.h"

#include "DataFields/FieldOnCells.h"
#include "Results/Result.h"

#include <map>
#include <optional>

/**
 * @brief Field of internal variables (VARI_ELGA) or metallurgical variables (META_ELNO)
 * with the components regrouped by name, as printed by IMPR_RESU with IMPR_NOM_VARI
 * @return The field (components V1, V2...) and the name of the variable of each
 *         component; the field is null if there is no variable to name, the names are
 *         empty if the behaviour has no variable, absent if its variables have no name
 */
std::pair< FieldOnCellsRealPtr, std::optional< std::map< std::string, std::string > > >
getNamedVariablesField( const ResultPtr &result, const std::string &fieldType,
                        const ASTERINTEGER storageIndex );

#endif /* NAMEDVARIABLESFIELD_H_ */
