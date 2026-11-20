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
/*!
 * \file
 *
 * \brief Tests of the CO2 pressure-enthalpy tables against the (T,p) tables of Opm::CO2Tables.
 */
#include "config.h"

#define BOOST_TEST_MODULE CO2PHTables
#include <boost/test/unit_test.hpp>

#include <opm/material/components/CO2.hpp>
#include <opm/material/components/CO2PHTables.hpp>
#include <opm/material/components/CO2Tables.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

using Scalar = double;
using Eval = Opm::DenseAd::Evaluation<Scalar, 2>;   // derivatives: 0 = p, 1 = h
using CO2 = Opm::CO2<Scalar>;

namespace {

const Opm::CO2Tables<double>& tpTables()
{
    static Opm::CO2Tables<double> tables;
    return tables;
}

Scalar saturationTemperature(Scalar p)   // from the vapour pressure curve of CO2, T below the critical point
{
    Scalar lo = 217.0, hi = CO2::criticalTemperature();
    for (int it = 0; it < 100; ++it) {
        const Scalar mid = 0.5 * (lo + hi);
        (CO2::vaporPressure(mid) < p ? lo : hi) = mid;
    }
    return 0.5 * (lo + hi);
}

} // namespace

BOOST_AUTO_TEST_CASE(RangesAndSanity)
{
    const auto& t = Opm::CO2PHTables::instance();
    std::cout << "p-h table range: h " << t.minEnthalpy() << " .. " << t.maxEnthalpy() << " J/kg, p "
              << t.minPressure() << " .. " << t.maxPressure() << " Pa\n";
    // reference state of the tables: h = 0 at 288.71 K and 0.101325 MPa (gas)
    const Scalar T = t.temperature(Eval(1.01325e5), Eval(0.0)).value();
    std::cout << "T(p=1 atm, h=0) = " << T << " K\n";
    BOOST_CHECK_SMALL(T - 288.71, 0.1);
    BOOST_CHECK_GT(t.density(Eval(1.0e7), Eval(-2.0e5)).value(), 600.0);   // dense liquid-like CO2
    BOOST_CHECK_LT(t.density(Eval(2.0e5), Eval(5.0e4)).value(), 10.0);     // low pressure gas
}

// Round trip: take (T,p) from the old tables, compute its enthalpy there, and look the state up in the p-h tables.
BOOST_AUTO_TEST_CASE(AgainstTemperaturePressureTables)
{
    const auto& ph = Opm::CO2PHTables::instance();
    struct Stat { Scalar maxRho = 0, maxT = 0, sumRho = 0, sumT = 0; int n = 0; Scalar pAt = 0, TAt = 0; };
    Stat all, nearSat, nearCrit, rest;

    for (Scalar p = 0.5e6; p <= 99.0e6; p *= 1.06) {
        const Scalar Tsat = p < CO2::criticalPressure() ? saturationTemperature(p) : 0.0;
        for (Scalar T = 281.0; T <= 399.0; T += 1.7) {
            const Scalar h = CO2::gasEnthalpy(tpTables(), Eval(T), Eval(p)).value();
            const Scalar rho = CO2::gasDensity(tpTables(), Eval(T), Eval(p)).value();
            if (h <= ph.minEnthalpy() || h >= ph.maxEnthalpy()) { continue; }
            const Scalar rhoPh = ph.density(Eval(p), Eval(h)).value();
            const Scalar TPh = ph.temperature(Eval(p), Eval(h)).value();
            const Scalar eRho = std::abs(rhoPh - rho) / rho;
            const Scalar eT = std::abs(TPh - T);

            const bool isNearSat = p < CO2::criticalPressure() && std::abs(T - Tsat) < 3.0;
            const bool isNearCrit = std::abs(T - CO2::criticalTemperature()) < 10.0 &&
                                    p > 0.6 * CO2::criticalPressure() && p < 1.6 * CO2::criticalPressure();
            for (Stat* s : {&all, isNearSat ? &nearSat : (isNearCrit ? &nearCrit : &rest)}) {
                s->n++; s->sumRho += eRho; s->sumT += eT;
                if (eRho > s->maxRho) { s->maxRho = eRho; s->pAt = p; s->TAt = T; }
                s->maxT = std::max(s->maxT, eT);
            }
        }
    }
    const auto print = [](const char* name, const Stat& s) {
        std::cout << name << ": n=" << s.n << "  rel. density error max " << s.maxRho << " (at p=" << s.pAt
                  << " T=" << s.TAt << ") mean " << s.sumRho / std::max(1, s.n) << ";  |dT| max " << s.maxT
                  << " mean " << s.sumT / std::max(1, s.n) << " K\n";
    };
    print("all        ", all);
    print("near sat.  ", nearSat);   // informational: the (T,p) table itself is discontinuous here
    print("near crit. ", nearCrit);
    print("elsewhere  ", rest);
    BOOST_CHECK_GT(all.n, 1000);
    // The (T,p) tables are discontinuous across the saturation line (liquid/gas density jump), so the comparison
    // only means something away from it. Near the critical point the density varies steeply.
    BOOST_CHECK_SMALL(rest.maxRho, 3.0e-3);
    BOOST_CHECK_SMALL(rest.maxT, 0.1);
    BOOST_CHECK_SMALL(nearCrit.maxRho, 3.0e-2);
    BOOST_CHECK_SMALL(nearCrit.maxT, 0.3);
}

// The two-phase region: T is the saturation temperature, and the density is the mixture density.
BOOST_AUTO_TEST_CASE(TwoPhaseRegion)
{
    const auto& ph = Opm::CO2PHTables::instance();
    for (Scalar p : {1.0e6, 2.0e6, 4.0e6, 6.0e6, 7.0e6}) {
        const Scalar Tsat = saturationTemperature(p);
        // scan the enthalpy: the plateau where T == Tsat is the two-phase region
        Scalar hFirst = 0, hLast = 0;
        const Scalar hMin = ph.minEnthalpy(), hMax = ph.maxEnthalpy();
        for (Scalar h = hMin; h <= hMax; h += (hMax - hMin) / 4000.0) {
            if (std::abs(ph.temperature(Eval(p), Eval(h)).value() - Tsat) < 0.05) {
                if (hFirst == 0) { hFirst = h; }
                hLast = h;
            }
        }
        std::cout << "p=" << p / 1e6 << " MPa  Tsat " << Tsat << " K  plateau (|T-Tsat|<0.05) h in [" << hFirst
                  << ", " << hLast << "] J/kg, width " << hLast - hFirst << "\n";
        BOOST_CHECK_GT(hLast - hFirst, 1.0e4);
    }
}

// Saturation data extracted from the tables: self-consistency and comparison with the vapour pressure curve of CO2.
BOOST_AUTO_TEST_CASE(SaturationData)
{
    const auto& ph = Opm::CO2PHTables::instance();
    std::cout << "dome data for p in [" << ph.minDomePressure() / 1e6 << ", " << ph.maxDomePressure() / 1e6 << "] MPa\n";
    BOOST_REQUIRE_GT(ph.maxDomePressure(), ph.minDomePressure());
    // T >= 280 K means psat >= 4.16 MPa; the dome must cover the pressures where liquid CO2 can occur
    BOOST_CHECK_LT(ph.minDomePressure(), 4.3e6);
    BOOST_CHECK_GT(ph.maxDomePressure(), 7.2e6);

    Scalar maxTsatErr = 0, maxClapeyron = 0;
    for (Scalar p = ph.minDomePressure() + 1.0e4; p < ph.maxDomePressure() - 1.0e4; p += 9.7e4) {
        const Eval pe(p);
        const Scalar Tsat = ph.saturationTemperature(pe).value();
        const Scalar hl = ph.saturatedLiquidEnthalpy(pe).value();
        const Scalar hv = ph.saturatedVaporEnthalpy(pe).value();
        const Scalar rl = ph.saturatedLiquidDensity(pe).value();
        const Scalar rv = ph.saturatedVaporDensity(pe).value();
        BOOST_REQUIRE_LT(hl, hv);
        BOOST_REQUIRE_GT(rl, rv);
        // saturation temperature against the vapour pressure curve
        maxTsatErr = std::max(maxTsatErr, std::abs(saturationTemperature(p) - Tsat));
        // Clapeyron: dp/dT = (hv - hl) / (T (1/rv - 1/rl)), dp/dT from the vapour pressure curve
        const Scalar dT = 1.0e-3;
        const Scalar dpdT = (CO2::vaporPressure(Tsat + dT) - CO2::vaporPressure(Tsat - dT)) / (2 * dT);
        const Scalar clapeyron = (hv - hl) / (Tsat * (1.0 / rv - 1.0 / rl));
        maxClapeyron = std::max(maxClapeyron, std::abs(clapeyron - dpdT) / dpdT);
    }
    std::cout << "max |Tsat(table) - Tsat(vapour pressure)| " << maxTsatErr << " K, max Clapeyron relative error "
              << maxClapeyron << "\n";
    BOOST_CHECK_SMALL(maxTsatErr, 0.05);
    BOOST_CHECK_SMALL(maxClapeyron, 0.05);

    // two known points (NIST): at 20 C the saturated liquid is about 773 and the vapour 194.5 kg/m3, hv-hl about 154 kJ/kg
    const Scalar p20 = CO2::vaporPressure(293.15);
    BOOST_CHECK_CLOSE(ph.saturatedLiquidDensity(Eval(p20)).value(), 773.0, 3.0);
    BOOST_CHECK_CLOSE(ph.saturatedVaporDensity(Eval(p20)).value(), 194.5, 2.0);
    BOOST_CHECK_CLOSE(ph.saturatedVaporEnthalpy(Eval(p20)).value() - ph.saturatedLiquidEnthalpy(Eval(p20)).value(),
                      1.54e5, 5.0);
}

// reference values from CoolProp 8.0.0 with the reference state of the tables (h = 0 at 288.71 K, 0.101325 MPa),
// computed with set_reference_state('CO2', 288.71, Dmolar(T, 101325), 0, 0)
BOOST_AUTO_TEST_CASE(SaturationDataAgainstCoolProp)
{
    const auto& ph = Opm::CO2PHTables::instance();
    // p, Tsat, hl, hv, rho_l, rho_v
    const Scalar ref[][6] = {
        {4500000.0, 283.1304412786, -272176.024458, -74947.360255, 861.26502924, 135.06760346},
        {5000000.0, 287.4339238106, -259986.102691, -80194.642927, 827.31622137, 156.67341239},
        {6000000.0, 295.1279009918, -235005.658280, -94531.862640, 751.03344516, 210.88242841},
        {7000000.0, 301.8325152968, -203971.000679, -120938.963654, 638.30804205, 304.03244810},
        {7350000.0, 303.9673317272, -180519.787065, -148578.105996, 535.11499890, 401.53478766},
    };
    for (const auto& r : ref) {
        const Eval p(r[0]);
        BOOST_CHECK_SMALL(ph.saturationTemperature(p).value() - r[1], 1.0e-4);
        BOOST_CHECK_SMALL(ph.saturatedLiquidEnthalpy(p).value() - r[2], 0.5);
        BOOST_CHECK_SMALL(ph.saturatedVaporEnthalpy(p).value() - r[3], 0.5);
        BOOST_CHECK_CLOSE(ph.saturatedLiquidDensity(p).value(), r[4], 1.0e-4);
        BOOST_CHECK_CLOSE(ph.saturatedVaporDensity(p).value(), r[5], 1.0e-4);
    }
    BOOST_CHECK_CLOSE(ph.criticalPressure(), 7377298.373, 1.0e-6);
    BOOST_CHECK_CLOSE(ph.criticalTemperature(), 304.1282, 1.0e-5);

    // the single-phase branches meet the saturation data at the edges of the two-phase region
    for (const auto& r : ref) {
        const double p = std::min(r[0], ph.maxDomePressure());
        const Eval pe(p);
        const Scalar hl = ph.saturatedLiquidEnthalpy(pe).value();
        const Scalar hv = ph.saturatedVaporEnthalpy(pe).value();
        const Scalar eps = 1.0;   // J/kg
        // the single-phase tables are resampled from the 0.2 MPa pressure columns of the p-h tables, which limits
        // how well they meet the saturation data near the critical point (0.1% at 7 MPa)
        BOOST_CHECK_CLOSE(ph.density(pe, Eval(hl - eps)).value(), ph.saturatedLiquidDensity(pe).value(), 0.2);
        BOOST_CHECK_CLOSE(ph.density(pe, Eval(hv + eps)).value(), ph.saturatedVaporDensity(pe).value(), 0.2);
        BOOST_CHECK_SMALL(ph.temperature(pe, Eval(hl - eps)).value() - ph.saturationTemperature(pe).value(), 1.0e-3);
        BOOST_CHECK_SMALL(ph.temperature(pe, Eval(hv + eps)).value() - ph.saturationTemperature(pe).value(), 1.0e-3);
    }
}
