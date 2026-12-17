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

#ifndef EXECUTION_OPTIONS_H_
#define EXECUTION_OPTIONS_H_

#include "aster.h"

#ifdef __cplusplus
extern "C" {
#endif

extern void reset_tpmax();
extern double get_tpmax();

extern void DEFSPP( GTOPTI, gtopti, _IN char *, STRING_SIZE, _OUT ASTERINTEGER *,
                    _OUT ASTERINTEGER * );
extern void DEFSPP( GTOPTR, gtoptr, _IN char *, STRING_SIZE, _OUT ASTERDOUBLE *,
                    _OUT ASTERINTEGER * );
extern void DEFSSP( GTOPTK, gtoptk, _IN char *, STRING_SIZE, _OUT char *, STRING_SIZE,
                    _OUT ASTERINTEGER * );

#ifdef __cplusplus
}
#endif

#endif /* EXECUTION_OPTIONS_H_ */
