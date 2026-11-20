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
#include <opm/material/components/co2tables_sat.inc>

#include <algorithm>
#include <cmath>
#include <stdexcept>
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
    initSaturationData_();
}

void CO2PHTables::initSaturationData_()
{
    using ST = co2SaturationTraits;
    constexpr int nq = 200;
    constexpr int nxiL = 64;
    constexpr int nxiV = 128;
    if (std::abs(ST::hMin - hMin_) > 1.0e-6 || std::abs(ST::hMax - hMax_) > 1.0e-6) {
        throw std::logic_error("co2tables_sat.inc and co2tables_ph.inc have different enthalpy ranges");
    }
    const double dq = (ST::qMax - ST::qMin) / (nq - 1);   // negative: q decreases with increasing pressure
    const auto make = [&](const double* v) { return std::vector<double>(v, v + nq); };
    Tsat_.init(ST::qMin, dq, make(ST::Tsat));
    hl_.init(ST::qMin, dq, make(ST::hl));
    hv_.init(ST::qMin, dq, make(ST::hv));
    rhoL_.init(ST::qMin, dq, make(ST::rhoL));
    rhoV_.init(ST::qMin, dq, make(ST::rhoV));
    criticalPressure_ = ST::criticalPressure;
    criticalTemperature_ = ST::criticalTemperature;

    // single-phase tables that follow the edges of the two-phase region, on (normalised enthalpy, q)
    const auto make2D = [&](UniformHermiteTable2D& t, const double* v, int nxi) {
        t.init(0.0, 1.0 / (nxi - 1), ST::qMin, dq, nxi, nq,
               std::vector<double>(v, v + static_cast<std::size_t>(nxi) * nq));
    };
    make2D(liquidT_, ST::liquidT, nxiL);
    make2D(liquidLnRho_, ST::liquidLnRho, nxiL);
    make2D(vaporT_, ST::vaporT, nxiV);
    make2D(vaporLnRho_, ST::vaporLnRho, nxiV);

    domeMinPressure_ = ST::criticalPressure - std::pow(ST::qMin, 3);
    domeMaxPressure_ = ST::criticalPressure - std::pow(ST::qMax, 3);
}

const CO2PHTables& CO2PHTables::instance()
{
    static const CO2PHTables tables;
    return tables;
}

} // namespace Opm
