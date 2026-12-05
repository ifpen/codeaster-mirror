#pragma once

/**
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

/*
 * Lightweight header that only provides the Python object wrappers
 * (py::object, py::tuple, py::dict, py::none...) without the type casters.
 *
 * Use it in headers that only store or pass Python objects.
 * Code that converts C++ values to/from Python (py::cast, .cast< T >(),
 * py::make_tuple...) must include "aster_pybind.h" to see all the type casters
 * (STL, complex, JeveuxVector...). Never include <pybind11/cast.h> alone.
 */

#include "astercxx.h"

#include <pybind11/pytypes.h>

namespace py = pybind11;
