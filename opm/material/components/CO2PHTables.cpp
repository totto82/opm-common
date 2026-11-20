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

namespace {

struct DomeColumn
{
    double Tsat{0}, hl{0}, hv{0}, rhoL{0}, rhoV{0};
    int i0{0}, i1{0};   // number of enthalpy nodes below hl, and the first node above hv
};

// cubic Hermite interpolation through (x[k], y[k]) with increasing x and three-point tangents
double hermiteNonuniform(const std::vector<double>& x, const std::vector<double>& y, double at)
{
    const std::size_t n = x.size();
    const auto slope = [&](std::size_t k) { return (y[k + 1] - y[k]) / (x[k + 1] - x[k]); };
    const auto tangent = [&](std::size_t k) {
        if (k == 0) {
            return slope(0) + (slope(0) - slope(1)) * (x[1] - x[0]) / (x[2] - x[0]);
        }
        if (k == n - 1) {
            return slope(n - 2) + (slope(n - 2) - slope(n - 3)) * (x[n - 1] - x[n - 2]) / (x[n - 1] - x[n - 3]);
        }
        return (slope(k - 1) * (x[k + 1] - x[k]) + slope(k) * (x[k] - x[k - 1])) / (x[k + 1] - x[k - 1]);
    };
    std::size_t k = std::upper_bound(x.begin(), x.end(), at) - x.begin();
    k = k == 0 ? 0 : std::min(k - 1, n - 2);
    const double dx = x[k + 1] - x[k];
    const double s = (at - x[k]) / dx;
    const double s2 = s * s, s3 = s2 * s;
    return (2 * s3 - 3 * s2 + 1) * y[k] + (s3 - 2 * s2 + s) * dx * tangent(k)
         + (-2 * s3 + 3 * s2) * y[k + 1] + (s3 - s2) * dx * tangent(k + 1);
}

} // namespace

void CO2PHTables::initSaturationData_()
{
    using ST = co2SaturationTraits;
    constexpr int nq = 200;
    const double dq = (ST::qMax - ST::qMin) / (nq - 1);   // negative: q decreases with increasing pressure
    Tsat_.init(ST::qMin, dq, std::vector<double>(ST::Tsat, ST::Tsat + nq));
    hl_.init(ST::qMin, dq, std::vector<double>(ST::hl, ST::hl + nq));
    hv_.init(ST::qMin, dq, std::vector<double>(ST::hv, ST::hv + nq));
    rhoL_.init(ST::qMin, dq, std::vector<double>(ST::rhoL, ST::rhoL + nq));
    rhoV_.init(ST::qMin, dq, std::vector<double>(ST::rhoV, ST::rhoV + nq));
    criticalPressure_ = ST::criticalPressure;
    criticalTemperature_ = ST::criticalTemperature;

    using DT = co2PHTabulatedDensityTraits;
    constexpr int ny = DT::numY;
    constexpr int nx = DT::numX;
    const double dp = (pMax_ - pMin_) / (ny - 1);
    const double dh = (DT::xMax - DT::xMin) / (nx - 1);

    // the saturation data covers pLo <= p <= pHi (the last point is 2 kPa below the critical pressure);
    // the liquid branch needs at least minNodes enthalpy nodes of the tables below hl
    constexpr int minNodes = 4;
    const double pLo = ST::criticalPressure - std::pow(ST::qMin, 3);
    const double pHi = ST::criticalPressure - std::pow(ST::qMax, 3);
    std::vector<DomeColumn> cols;
    int firstColumn = -1;
    for (int j = 0; j < ny; ++j) {
        const double p = pMin_ + j * dp;
        if (p < pLo || p > pHi) {
            continue;
        }
        DomeColumn col;
        col.Tsat = Tsat_.eval(satCoordinate(p));
        col.hl = hl_.eval(satCoordinate(p));
        col.hv = hv_.eval(satCoordinate(p));
        col.rhoL = rhoL_.eval(satCoordinate(p));
        col.rhoV = rhoV_.eval(satCoordinate(p));
        col.i0 = 0;
        while (col.i0 < nx && hMin_ + col.i0 * dh < col.hl) {
            ++col.i0;
        }
        col.i1 = col.i0;
        while (col.i1 < nx && hMin_ + col.i1 * dh <= col.hv) {
            ++col.i1;
        }
        if (col.i0 < minNodes || col.i1 > nx - 4) {
            // not enough single-phase nodes to resolve the branches: the dome has to start above this pressure
            if (firstColumn >= 0) {
                break;
            }
            continue;
        }
        if (firstColumn < 0) {
            firstColumn = j;
        }
        cols.push_back(col);
    }
    const int bestStart = firstColumn;
    const int bestLen = static_cast<int>(cols.size());
    if (bestLen < 4) {
        return;   // no usable two-phase region in the tables
    }
    const double p0 = pMin_ + bestStart * dp;
    domeMinPressure_ = p0;
    domeMaxPressure_ = p0 + (bestLen - 1) * dp;
    // single-phase tables that follow the edges of the two-phase region
    {
        using DT = co2PHTabulatedDensityTraits;
        using TT = co2PHTabulatedTemperatureTraits;
        constexpr int nx = DT::numX;
        const double dh = (DT::xMax - DT::xMin) / (nx - 1);
        constexpr int nxiLiquid = 64, nxiVapor = 128;
        std::vector<double> lT(static_cast<std::size_t>(nxiLiquid) * bestLen), lR(lT.size());
        std::vector<double> vT(static_cast<std::size_t>(nxiVapor) * bestLen), vR(vT.size());

        for (int c = 0; c < bestLen; ++c) {
            const int j = bestStart + c;
            const auto& col = cols[c];

            // liquid side: nodes below the two-phase region and the saturated liquid point
            std::vector<double> xs, yT, yR;
            for (int i = 0; i < col.i0; ++i) {
                xs.push_back(hMin_ + i * dh);
                yT.push_back(TT::vals[i][j]);
                yR.push_back(std::log(DT::vals[i][j]));
            }
            xs.push_back(col.hl); yT.push_back(col.Tsat); yR.push_back(std::log(col.rhoL));
            for (int k = 0; k < nxiLiquid; ++k) {
                const double xi = static_cast<double>(k) / (nxiLiquid - 1);
                const double hh = k == nxiLiquid - 1 ? col.hl : hMin_ + xi * (col.hl - hMin_);
                lT[static_cast<std::size_t>(k) * bestLen + c] = hermiteNonuniform(xs, yT, hh);
                lR[static_cast<std::size_t>(k) * bestLen + c] = hermiteNonuniform(xs, yR, hh);
            }

            // vapour side: the saturated vapour point and the nodes above the two-phase region
            xs.clear(); yT.clear(); yR.clear();
            xs.push_back(col.hv); yT.push_back(col.Tsat); yR.push_back(std::log(col.rhoV));
            for (int i = col.i1; i < nx; ++i) {
                xs.push_back(hMin_ + i * dh);
                yT.push_back(TT::vals[i][j]);
                yR.push_back(std::log(DT::vals[i][j]));
            }
            for (int k = 0; k < nxiVapor; ++k) {
                const double xi = static_cast<double>(k) / (nxiVapor - 1);
                const double hh = k == 0 ? col.hv : (k == nxiVapor - 1 ? hMax_ : col.hv + xi * (hMax_ - col.hv));
                vT[static_cast<std::size_t>(k) * bestLen + c] = hermiteNonuniform(xs, yT, hh);
                vR[static_cast<std::size_t>(k) * bestLen + c] = hermiteNonuniform(xs, yR, hh);
            }
        }
        // x: normalised enthalpy, z: pressure
        liquidT_.init(0.0, 1.0 / (nxiLiquid - 1), p0, dp, nxiLiquid, bestLen, std::move(lT));
        liquidLnRho_.init(0.0, 1.0 / (nxiLiquid - 1), p0, dp, nxiLiquid, bestLen, std::move(lR));
        vaporT_.init(0.0, 1.0 / (nxiVapor - 1), p0, dp, nxiVapor, bestLen, std::move(vT));
        vaporLnRho_.init(0.0, 1.0 / (nxiVapor - 1), p0, dp, nxiVapor, bestLen, std::move(vR));
    }

}

const CO2PHTables& CO2PHTables::instance()
{
    static const CO2PHTables tables;
    return tables;
}

} // namespace Opm
