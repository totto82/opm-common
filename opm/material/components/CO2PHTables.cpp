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
    extractSaturationData_();
}

namespace {

struct DomeColumn
{
    bool ok{false};
    double Tsat{0}, hl{0}, hv{0}, rhoL{0}, rhoV{0};
    int i0{0}, i1{0};   // first and last enthalpy node of the two-phase region
};

// quadratic through (x[k], y[k]), k = 0..2
double quadratic(const double* x, const double* y, double at)
{
    return y[0] * (at - x[1]) * (at - x[2]) / ((x[0] - x[1]) * (x[0] - x[2]))
         + y[1] * (at - x[0]) * (at - x[2]) / ((x[1] - x[0]) * (x[1] - x[2]))
         + y[2] * (at - x[0]) * (at - x[1]) / ((x[2] - x[0]) * (x[2] - x[1]));
}

// the saturation data of the pressure column j of the p-h tables, if the two-phase region is resolved
DomeColumn extractColumn(int j)
{
    using DT = co2PHTabulatedDensityTraits;
    using TT = co2PHTabulatedTemperatureTraits;
    constexpr int nx = DT::numX;
    const double dh = (DT::xMax - DT::xMin) / (nx - 1);
    const auto h = [&](int i) { return DT::xMin + i * dh; };
    const auto T = [&](int i) { return TT::vals[i][j]; };
    const auto v = [&](int i) { return 1.0 / DT::vals[i][j]; };   // specific volume

    // the longest run of nodes with constant temperature is the two-phase region
    int bestStart = 0, bestLen = 0, start = 0;
    for (int i = 1; i <= nx; ++i) {
        const bool flat = i < nx && std::abs(T(i) - T(i - 1)) < 1.0e-7 * T(i);
        if (!flat) {
            const int len = i - start;
            if (len > bestLen) { bestLen = len; bestStart = start; }
            start = i;
        }
    }
    const int i0 = bestStart;
    const int i1 = bestStart + bestLen - 1;
    constexpr int minNodes = 6;
    if (bestLen < minNodes || i0 < 3 || i1 > nx - 4) {
        return {};
    }

    DomeColumn col;
    col.i0 = i0;
    col.i1 = i1;
    col.Tsat = T(i0 + bestLen / 2);

    // the specific volume is linear in h inside the two-phase region: v = a + b h
    const double ha = h(i0), hb = h(i1);
    const double b = (v(i1) - v(i0)) / (hb - ha);
    const double a = v(i0) - b * ha;
    const auto line = [&](double hh) { return a + b * hh; };

    // single-phase branches, extrapolated with a quadratic through the three nodes next to the region
    double xl[3] = {h(i0 - 3), h(i0 - 2), h(i0 - 1)};
    double yl[3] = {v(i0 - 3), v(i0 - 2), v(i0 - 1)};
    double xv[3] = {h(i1 + 1), h(i1 + 2), h(i1 + 3)};
    double yv[3] = {v(i1 + 1), v(i1 + 2), v(i1 + 3)};

    const auto crossing = [&](const double* x, const double* y, double lo, double hi) {
        const auto g = [&](double hh) { return quadratic(x, y, hh) - line(hh); };
        double glo = g(lo);
        for (int it = 0; it < 80; ++it) {
            const double mid = 0.5 * (lo + hi);
            const double gm = g(mid);
            if ((gm > 0) == (glo > 0)) { lo = mid; glo = gm; } else { hi = mid; }
        }
        return 0.5 * (lo + hi);
    };
    col.hl = crossing(xl, yl, h(i0 - 1), h(i0));
    col.hv = crossing(xv, yv, h(i1), h(i1 + 1));
    col.rhoL = 1.0 / line(col.hl);
    col.rhoV = 1.0 / line(col.hv);
    col.ok = col.hl < col.hv && col.rhoL > col.rhoV && col.rhoV > 0.0;
    return col;
}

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

void CO2PHTables::extractSaturationData_()
{
    constexpr int ny = co2PHTabulatedDensityTraits::numY;
    const double dp = (pMax_ - pMin_) / (ny - 1);

    std::vector<DomeColumn> cols(ny);
    for (int j = 0; j < ny; ++j) {
        cols[j] = extractColumn(j);
    }

    // the longest contiguous range of pressures with a resolved two-phase region
    int bestStart = 0, bestLen = 0, start = 0;
    for (int j = 1; j <= ny; ++j) {
        if (j == ny || !cols[j].ok || !cols[j - 1].ok) {
            const int len = cols[start].ok ? j - start : 0;
            if (len > bestLen) { bestLen = len; bestStart = start; }
            start = j;
        }
    }
    if (bestLen < 4) {
        return;   // no usable two-phase region in the tables
    }

    std::vector<double> Tsat, hl, hv, rhoL, rhoV;
    for (int j = bestStart; j < bestStart + bestLen; ++j) {
        Tsat.push_back(cols[j].Tsat);
        hl.push_back(cols[j].hl);
        hv.push_back(cols[j].hv);
        rhoL.push_back(cols[j].rhoL);
        rhoV.push_back(cols[j].rhoV);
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
            const auto& col = cols[j];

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
            for (int i = col.i1 + 1; i < nx; ++i) {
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

    Tsat_.init(p0, dp, std::move(Tsat));
    hl_.init(p0, dp, std::move(hl));
    hv_.init(p0, dp, std::move(hv));
    rhoL_.init(p0, dp, std::move(rhoL));
    rhoV_.init(p0, dp, std::move(rhoV));
}

const CO2PHTables& CO2PHTables::instance()
{
    static const CO2PHTables tables;
    return tables;
}

} // namespace Opm
