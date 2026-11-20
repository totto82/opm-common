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
 * \brief Tests of the CO2 state as a function of pressure and enthalpy (Opm::CO2PH).
 */
#include "config.h"

#define BOOST_TEST_MODULE CO2PH
#include <boost/test/unit_test.hpp>

#include <opm/material/components/CO2.hpp>
#include <opm/material/components/CO2PH.hpp>
#include <opm/material/components/CO2Tables.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>

using Scalar = double;
using Eval = Opm::DenseAd::Evaluation<Scalar, 2>;   // derivatives: 0 = p, 1 = h
using CO2 = Opm::CO2<Scalar>;
using CO2PH = Opm::CO2PH<Scalar>;

namespace {

const Opm::CO2Tables<double>& tpTables()
{
    static Opm::CO2Tables<double> tables;
    return tables;
}

Eval var(Scalar v, int idx) { return Eval::createVariable(v, idx); }

// enthalpy of CO2 at (T,p) from the (T,p) tables
Scalar enthalpyTP(Scalar T, Scalar p) { return CO2::gasEnthalpy(tpTables(), Eval(T), Eval(p)).value(); }

} // namespace

BOOST_AUTO_TEST_CASE(RegionsFollowTheTemperatureRule)
{
    const Scalar Tc = CO2::criticalTemperature();
    // dense CO2 below the critical temperature is liquid-like also above the critical pressure
    BOOST_CHECK_EQUAL(CO2PH::region(1.0e7, enthalpyTP(290.0, 1.0e7)), CO2PH::regionLiquid);
    BOOST_CHECK_EQUAL(CO2PH::region(3.0e7, enthalpyTP(300.0, 3.0e7)), CO2PH::regionLiquid);
    BOOST_CHECK_EQUAL(CO2PH::region(1.0e7, enthalpyTP(Tc + 5.0, 1.0e7)), CO2PH::regionGas);
    BOOST_CHECK_EQUAL(CO2PH::region(5.0e7, enthalpyTP(350.0, 5.0e7)), CO2PH::regionGas);
    // below the saturation temperature: liquid; above it: gas
    BOOST_CHECK_EQUAL(CO2PH::region(6.0e6, enthalpyTP(283.0, 6.0e6)), CO2PH::regionLiquid);
    BOOST_CHECK_EQUAL(CO2PH::region(6.0e6, enthalpyTP(310.0, 6.0e6)), CO2PH::regionGas);
    // low pressure: gas
    BOOST_CHECK_EQUAL(CO2PH::region(2.0e6, enthalpyTP(300.0, 2.0e6)), CO2PH::regionGas);
    // two-phase: between the saturation enthalpies
    const auto& t = Opm::CO2PHTables::instance();
    const Scalar p = 5.0e6;
    const Scalar hl = t.saturatedLiquidEnthalpy(p), hv = t.saturatedVaporEnthalpy(p);
    BOOST_CHECK_EQUAL(CO2PH::region(p, 0.5 * (hl + hv)), CO2PH::regionTwoPhase);
    BOOST_CHECK_EQUAL(CO2PH::region(p, hl - 1.0e3), CO2PH::regionLiquid);
    BOOST_CHECK_EQUAL(CO2PH::region(p, hv + 1.0e3), CO2PH::regionGas);

    // continuity of the labelling in pressure at T < Tc: liquid just below and above the critical pressure
    for (Scalar pp : {7.0e6, 7.30e6, 7.34e6, 7.40e6, 7.6e6, 8.5e6}) {
        BOOST_CHECK_EQUAL(CO2PH::region(pp, enthalpyTP(298.0, pp)), CO2PH::regionLiquid);
    }
}

BOOST_AUTO_TEST_CASE(TwoPhaseState)
{
    const Scalar p = 5.5e6;
    const auto& t = Opm::CO2PHTables::instance();
    const Scalar hl = t.saturatedLiquidEnthalpy(p), hv = t.saturatedVaporEnthalpy(p);
    for (Scalar x : {0.05, 0.3, 0.7, 0.95}) {
        const Scalar h = hl + x * (hv - hl);
        const auto s = CO2PH::solve(var(p, 0), var(h, 1));
        BOOST_CHECK_EQUAL(s.region, CO2PH::regionTwoPhase);
        BOOST_CHECK_CLOSE(s.quality.value(), x, 1e-8);
        BOOST_CHECK_CLOSE(s.temperature.value(), t.saturationTemperature(p), 1e-10);
        // the mixture density of the tables is the mass-weighted harmonic mean of the saturated densities
        const Scalar rhoMix = 1.0 / (x / s.densityVapor.value() + (1.0 - x) / s.densityLiquid.value());
        BOOST_CHECK_CLOSE(rhoMix, t.density(Eval(p), Eval(h)).value(), 0.5);
        // volume fraction of the liquid
        const Scalar vl = (1 - x) / s.densityLiquid.value(), vg = x / s.densityVapor.value();
        BOOST_CHECK_CLOSE(s.liquidVolumeFraction.value(), vl / (vl + vg), 1e-8);
        BOOST_CHECK_GT(s.viscosityLiquid.value(), s.viscosityVapor.value());
    }
}

// Properties are continuous across the saturation enthalpies.
BOOST_AUTO_TEST_CASE(ContinuityAtTheDomeEdges)
{
    const auto& t = Opm::CO2PHTables::instance();
    Scalar maxRho = 0, maxMu = 0, maxT = 0;
    for (Scalar p = 4.2e6; p < 7.2e6; p += 1.3e5) {
        const Scalar hl = t.saturatedLiquidEnthalpy(p), hv = t.saturatedVaporEnthalpy(p);
        const Scalar eps = 1.0;   // J/kg
        const auto a = CO2PH::solve(Eval(p), Eval(hl - eps)), b = CO2PH::solve(Eval(p), Eval(hl + eps));
        const auto c = CO2PH::solve(Eval(p), Eval(hv - eps)), d = CO2PH::solve(Eval(p), Eval(hv + eps));
        BOOST_CHECK_EQUAL(a.region, CO2PH::regionLiquid);
        BOOST_CHECK_EQUAL(b.region, CO2PH::regionTwoPhase);
        BOOST_CHECK_EQUAL(c.region, CO2PH::regionTwoPhase);
        BOOST_CHECK_EQUAL(d.region, CO2PH::regionGas);
        maxRho = std::max({maxRho, std::abs(a.densityLiquid.value() - b.densityLiquid.value()) / a.densityLiquid.value(),
                                   std::abs(c.densityVapor.value() - d.densityVapor.value()) / d.densityVapor.value()});
        maxMu = std::max({maxMu, std::abs(a.viscosityLiquid.value() - b.viscosityLiquid.value()) / a.viscosityLiquid.value(),
                                 std::abs(c.viscosityVapor.value() - d.viscosityVapor.value()) / d.viscosityVapor.value()});
        maxT = std::max({maxT, std::abs(a.temperature.value() - b.temperature.value()),
                               std::abs(c.temperature.value() - d.temperature.value())});
    }
    std::cout << "jump across the dome edges: density " << maxRho << ", viscosity " << maxMu << ", T " << maxT << " K\n";
    BOOST_CHECK_SMALL(maxRho, 1.0e-4);
    BOOST_CHECK_SMALL(maxMu, 1.0e-4);
    BOOST_CHECK_SMALL(maxT, 2.0e-3);
}

// The viscosity correlation with the table density reproduces the one of CO2.hpp with the (T,p) tables.
BOOST_AUTO_TEST_CASE(Viscosity)
{
    Scalar maxErr = 0;
    for (Scalar p : {1.0e6, 3.0e6, 1.0e7, 2.0e7, 5.0e7}) {
        for (Scalar T : {310.0, 330.0, 360.0, 390.0}) {
            const Scalar rho = CO2::gasDensity(tpTables(), Eval(T), Eval(p)).value();
            const Scalar mu = CO2PH::viscosity(Eval(T), Eval(rho)).value();
            const Scalar muRef = CO2::gasViscosity(tpTables(), Eval(T), Eval(p)).value();
            maxErr = std::max(maxErr, std::abs(mu - muRef) / muRef);
        }
    }
    std::cout << "viscosity against CO2::gasViscosity: max relative difference " << maxErr << "\n";
    BOOST_CHECK_SMALL(maxErr, 1e-10);
}

// AD derivatives against finite differences, in every region.
BOOST_AUTO_TEST_CASE(Derivatives)
{
    const auto& t = Opm::CO2PHTables::instance();
    struct Point { Scalar p, h; };
    std::vector<Point> points;
    points.push_back({1.0e7, enthalpyTP(290.0, 1.0e7)});   // liquid
    points.push_back({2.0e7, enthalpyTP(300.0, 2.0e7)});
    points.push_back({1.2e7, enthalpyTP(340.0, 1.2e7)});   // gas
    points.push_back({3.0e6, enthalpyTP(320.0, 3.0e6)});
    const Scalar pd = 5.5e6;
    points.push_back({pd, 0.4 * t.saturatedLiquidEnthalpy(pd) + 0.6 * t.saturatedVaporEnthalpy(pd)});   // two-phase

    Scalar maxErr = 0;
    for (const auto& pt : points) {
        const auto s0 = CO2PH::solve(var(pt.p, 0), var(pt.h, 1));
        const Scalar dp = 1.0e-4 * pt.p, dh = 20.0;
        const auto sp = CO2PH::solve(Eval(pt.p + dp), Eval(pt.h)), sm = CO2PH::solve(Eval(pt.p - dp), Eval(pt.h));
        const auto hp = CO2PH::solve(Eval(pt.p), Eval(pt.h + dh)), hm = CO2PH::solve(Eval(pt.p), Eval(pt.h - dh));
        BOOST_REQUIRE_EQUAL(sp.region, s0.region);
        BOOST_REQUIRE_EQUAL(hp.region, s0.region);
        BOOST_REQUIRE_EQUAL(hm.region, s0.region);
        const auto check = [&](const Eval& a, Scalar fp, Scalar fm, Scalar gp, Scalar gm) {
            const Scalar fdp = (fp - fm) / (2 * dp), fdh = (gp - gm) / (2 * dh);
            const Scalar scaleP = std::abs(a.value()) / pt.p, scaleH = std::abs(a.value()) / 1.0e5;
            maxErr = std::max({maxErr, std::abs(a.derivative(0) - fdp) / (scaleP + std::abs(fdp)),
                                       std::abs(a.derivative(1) - fdh) / (scaleH + std::abs(fdh))});
        };
        check(s0.temperature, sp.temperature.value(), sm.temperature.value(), hp.temperature.value(), hm.temperature.value());
        check(s0.densityLiquid, sp.densityLiquid.value(), sm.densityLiquid.value(), hp.densityLiquid.value(), hm.densityLiquid.value());
        check(s0.densityVapor, sp.densityVapor.value(), sm.densityVapor.value(), hp.densityVapor.value(), hm.densityVapor.value());
        check(s0.viscosityVapor, sp.viscosityVapor.value(), sm.viscosityVapor.value(), hp.viscosityVapor.value(), hm.viscosityVapor.value());
        check(s0.liquidVolumeFraction, sp.liquidVolumeFraction.value(), sm.liquidVolumeFraction.value(),
              hp.liquidVolumeFraction.value(), hm.liquidVolumeFraction.value());
    }
    std::cout << "max relative AD vs finite difference error " << maxErr << "\n";
    BOOST_CHECK_SMALL(maxErr, 1e-3);
}

// Temperature limits as enthalpy limits.
BOOST_AUTO_TEST_CASE(EnthalpyAtTemperature)
{
    const auto& t = Opm::CO2PHTables::instance();
    for (Scalar p : {8.0e6, 1.5e7, 4.0e7}) {
        for (Scalar T : {285.0, 330.0, 395.0}) {
            const Scalar h = CO2PH::enthalpyAtTemperature(p, T, /*lowest=*/true);
            BOOST_CHECK_SMALL(t.temperature(p, h) - T, 0.05);
            BOOST_CHECK_SMALL(h - enthalpyTP(T, p), 3.0e3);   // the (T,p) tables agree to a few kJ/kg
        }
    }
    // in the two-phase region the lowest and highest enthalpy at T = Tsat are the dome edges
    const Scalar p = 5.0e6, Tsat = t.saturationTemperature(p);
    BOOST_CHECK_SMALL(CO2PH::enthalpyAtTemperature(p, Tsat, true) - t.saturatedLiquidEnthalpy(p), 3.0e3);
    BOOST_CHECK_SMALL(CO2PH::enthalpyAtTemperature(p, Tsat, false) - t.saturatedVaporEnthalpy(p), 3.0e3);
}
