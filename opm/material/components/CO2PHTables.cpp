// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 NORCE Research AS

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 2 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.
*/
#include <config.h>
#include <opm/material/components/CO2PHTables.hpp>

#include <opm/material/components/co2tables_ph.inc>

#include <vector>

namespace Opm {

namespace {

template <class Traits>
UniformHermiteTable2D makeTable()
{
    UniformHermiteTable2D table;
    std::vector<double> values(static_cast<std::size_t>(Traits::numX) * Traits::numY);
    for (int i = 0; i < Traits::numX; ++i) {
        for (int j = 0; j < Traits::numY; ++j) {
            values[static_cast<std::size_t>(i) * Traits::numY + j] = Traits::vals[i][j];
        }
    }
    // x: enthalpy, z: pressure
    table.init(Traits::xMin, (Traits::xMax - Traits::xMin) / (Traits::numX - 1),
               Traits::yMin, (Traits::yMax - Traits::yMin) / (Traits::numY - 1),
               Traits::numX, Traits::numY, std::move(values));
    return table;
}

} // namespace

CO2PHTables::CO2PHTables()
    : hMin_(co2PHTabulatedDensityTraits::xMin)
    , hMax_(co2PHTabulatedDensityTraits::xMax)
    , pMin_(co2PHTabulatedDensityTraits::yMin)
    , pMax_(co2PHTabulatedDensityTraits::yMax)
    , density_(makeTable<co2PHTabulatedDensityTraits>())
    , temperature_(makeTable<co2PHTabulatedTemperatureTraits>())
{
}

const CO2PHTables& CO2PHTables::instance()
{
    static const CO2PHTables tables;
    return tables;
}

} // namespace Opm
