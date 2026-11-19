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
 * \brief Tests of the CO2-brine pressure-enthalpy provider.
 */
#include "config.h"

#define BOOST_TEST_MODULE Co2BrineProvider
#include <boost/test/unit_test.hpp>

#include <opm/common/Exceptions.hpp>
#include <opm/material/constraintsolvers/Co2BrinePressureEnthalpyProvider.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <vector>

using Scalar = double;
using Eval = Opm::DenseAd::Evaluation<Scalar, 3>;   // derivatives: 0 = p, 1 = h, 2 = s
using Provider = Opm::Co2BrinePressureEnthalpyProvider<Scalar>;
using FS = Opm::Co2StoreFluidSystem<Scalar>;
using C = Opm::CO2PH<Scalar>;

namespace {

Eval var(Scalar v, int idx) { return Eval::createVariable(v, idx); }

// a state: pressure, third variable and meaning, with the mixture enthalpy computed from the CO2 enthalpy u
struct Case
{
    const char* name;
    Scalar p, u, s;
    int meaning;
    Scalar T;   // aqueous only: the temperature
};

Scalar enthalpyOf(const Case& c)
{
    if (c.meaning == Provider::aqueousOnly) {
        return Provider::aqueousMixtureEnthalpy(Eval(c.p), Eval(c.T), Eval(c.s)).value();
    }
    return Provider::mixtureEnthalpy(Eval(c.p), Eval(c.u), Eval(c.s), c.meaning).value();
}

std::vector<Case> cases()
{
    const auto uAt = [](Scalar p, Scalar T) { return C::enthalpyAtTemperature(p, T, true); };
    const auto& t = Opm::CO2PHTables::instance();
    const Scalar pd = 5.0e6;
    const Scalar hl = t.saturatedLiquidEnthalpy(pd), hv = t.saturatedVaporEnthalpy(pd);
    return {
        {"supercritical CO2 + brine", 1.2e7, uAt(1.2e7, 340.0), 0.4, Provider::bothPhases, 0},
        {"liquid-like CO2 + brine", 1.0e7, uAt(1.0e7, 290.0), 0.6, Provider::bothPhases, 0},
        {"dense CO2 at 20 MPa + brine", 2.0e7, uAt(2.0e7, 322.0), 0.3, Provider::bothPhases, 0},
        {"gas CO2 at 3 MPa + brine", 3.0e6, uAt(3.0e6, 300.0), 0.5, Provider::bothPhases, 0},
        {"two-phase CO2 (q=0.3) + brine", pd, hl + 0.3 * (hv - hl), 0.5, Provider::bothPhases, 0},
        {"two-phase CO2 (q=0.8) + brine", pd, hl + 0.8 * (hv - hl), 0.7, Provider::bothPhases, 0},
        {"CO2 only (supercritical)", 1.5e7, uAt(1.5e7, 350.0), 0.002, Provider::co2Only, 0},
        {"CO2 only (two-phase)", pd, hl + 0.5 * (hv - hl), 0.001, Provider::co2Only, 0},
        {"aqueous only", 1.5e7, 0, 0.02, Provider::aqueousOnly, 330.0},
        {"aqueous only, no CO2", 8.0e6, 0, 0.0, Provider::aqueousOnly, 295.0},
    };
}

} // namespace

BOOST_AUTO_TEST_CASE(RoundTripAndConsistency)
{
    for (const auto& c : cases()) {
        const Scalar h = enthalpyOf(c);
        const auto st = Provider::solve(Eval(c.p), Eval(h), Eval(c.s), c.meaning);
        std::cout << c.name << ": T = " << st.temperature().value() << " K, Sw = " << st.saturation(Provider::waterPhaseIdx).value()
                  << ", S_liqCO2 = " << st.saturation(Provider::oilPhaseIdx).value()
                  << ", S_gasCO2 = " << st.saturation(Provider::gasPhaseIdx).value()
                  << ", region " << st.regionId() << "\n";
        if (c.meaning == Provider::aqueousOnly) {
            BOOST_CHECK_SMALL(st.temperature().value() - c.T, 1e-6);
        } else {
            BOOST_CHECK_SMALL(st.co2Enthalpy().value() - c.u, 1e-3);
        }
        // saturations and mass fractions sum to one
        Scalar sumS = 0;
        for (unsigned ph = 0; ph < Provider::numPhases; ++ph) { sumS += st.saturation(ph).value(); }
        BOOST_CHECK_CLOSE(sumS, 1.0, 1e-9);
        for (unsigned ph = 0; ph < Provider::numPhases; ++ph) {
            BOOST_CHECK_CLOSE(st.massFraction(ph, FS::BrineIdx).value() + st.massFraction(ph, FS::CO2Idx).value(), 1.0, 1e-9);
            BOOST_CHECK_GT(st.density(ph).value(), 0.0);
            BOOST_CHECK_GT(st.viscosity(ph).value(), 0.0);
        }
        // the mixture enthalpy is the h that was given
        Scalar mass = 0, energy = 0;
        for (unsigned ph = 0; ph < Provider::numPhases; ++ph) {
            const Scalar m = st.saturation(ph).value() * st.density(ph).value();
            mass += m;
            energy += m * st.enthalpy(ph).value();
        }
        BOOST_CHECK_SMALL(energy / mass - h, 1e-3);
        BOOST_CHECK_GE(st.temperature().value(), Provider::minTemperature());
        BOOST_CHECK_LE(st.temperature().value(), Provider::maxTemperature());
    }
}

// Saturated compositions in the state with both phases; dissolved/brine content as given otherwise.
BOOST_AUTO_TEST_CASE(Compositions)
{
    const auto cs = cases();
    const auto& c = cs[0];
    const auto st = Provider::solve(Eval(c.p), Eval(enthalpyOf(c)), Eval(c.s), c.meaning);
    Eval X, Y;
    FS::equilibriumMassFractions(st.temperature(), Eval(c.p), X, Y);
    BOOST_CHECK_CLOSE(st.massFraction(Provider::waterPhaseIdx, FS::CO2Idx).value(), X.value(), 1e-6);
    BOOST_CHECK_CLOSE(st.massFraction(Provider::gasPhaseIdx, FS::BrineIdx).value(), Y.value(), 1e-6);
    // only the gas-like CO2 slot is occupied for supercritical CO2
    BOOST_CHECK_EQUAL(st.saturation(Provider::oilPhaseIdx).value(), 0.0);
    BOOST_CHECK_CLOSE(st.saturation(Provider::gasPhaseIdx).value(), 1.0 - c.s, 1e-9);

    const auto& liquid = cs[1];
    const auto sl = Provider::solve(Eval(liquid.p), Eval(enthalpyOf(liquid)), Eval(liquid.s), liquid.meaning);
    BOOST_CHECK_EQUAL(sl.saturation(Provider::gasPhaseIdx).value(), 0.0);
    BOOST_CHECK_CLOSE(sl.saturation(Provider::oilPhaseIdx).value(), 1.0 - liquid.s, 1e-9);

    const auto& dome = cs[4];
    const auto sd = Provider::solve(Eval(dome.p), Eval(enthalpyOf(dome)), Eval(dome.s), dome.meaning);
    BOOST_CHECK_GT(sd.saturation(Provider::oilPhaseIdx).value(), 0.0);
    BOOST_CHECK_GT(sd.saturation(Provider::gasPhaseIdx).value(), 0.0);
    BOOST_CHECK_CLOSE(sd.temperature().value(), Opm::CO2PHTables::instance().saturationTemperature(dome.p), 1e-6);
}

// AD derivatives wrt (p, h, s) against finite differences, all meanings and regions.
BOOST_AUTO_TEST_CASE(Derivatives)
{
    Scalar maxErr = 0;
    for (const auto& c : cases()) {
        const Scalar h = enthalpyOf(c);
        const auto st0 = Provider::solve(var(c.p, 0), var(h, 1), var(c.s, 2), c.meaning);
        const std::array<Scalar, 3> x0{c.p, h, c.s};
        const std::array<Scalar, 3> dx{1.0e-4 * c.p, 50.0, std::max(1.0e-6, 1.0e-4 * std::abs(c.s))};
        for (int k = 0; k < 3; ++k) {
            auto xp = x0, xm = x0;
            xp[k] += dx[k]; xm[k] -= dx[k];
            const auto sp = Provider::solve(Eval(xp[0]), Eval(xp[1]), Eval(xp[2]), c.meaning);
            const auto sm = Provider::solve(Eval(xm[0]), Eval(xm[1]), Eval(xm[2]), c.meaning);
            if (sp.regionId() != st0.regionId() || sm.regionId() != st0.regionId()) { continue; }
            const char* what = "";
            const auto check = [&](const Eval& a, Scalar fp, Scalar fm, Scalar scale) {
                const Scalar fd = (fp - fm) / (2 * dx[k]);
                const Scalar err = std::abs(a.derivative(k) - fd) / (std::abs(a.value()) / scale + std::abs(fd));
                if (err > 1.0e-2) {
                    std::cout << "  derivative mismatch: " << c.name << ", variable " << k << ", " << what << ": AD "
                              << a.derivative(k) << " FD " << fd << " (value " << a.value() << ")\n";
                }
                maxErr = std::max(maxErr, err);
            };
            const Scalar scale = k == 0 ? c.p : (k == 1 ? 1.0e5 : std::max(0.01, std::abs(c.s)));
            what = "T";
            check(st0.temperature(), sp.temperature().value(), sm.temperature().value(), scale);
            for (unsigned ph = 0; ph < Provider::numPhases; ++ph) {
                what = "saturation";
                check(st0.saturation(ph), sp.saturation(ph).value(), sm.saturation(ph).value(), scale);
                // the properties of an absent phase are representative constants (they multiply a zero saturation)
                if (st0.saturation(ph).value() <= 0.0) { continue; }
                what = "density";
                check(st0.density(ph), sp.density(ph).value(), sm.density(ph).value(), scale);
                what = "enthalpy";
                check(st0.enthalpy(ph), sp.enthalpy(ph).value(), sm.enthalpy(ph).value(), scale);
                what = "viscosity";
                check(st0.viscosity(ph), sp.viscosity(ph).value(), sm.viscosity(ph).value(), scale);
                what = "mass fraction";
                check(st0.massFraction(ph, FS::CO2Idx), sp.massFraction(ph, FS::CO2Idx).value(),
                      sm.massFraction(ph, FS::CO2Idx).value(), scale);
            }
        }
    }
    std::cout << "max relative AD vs finite difference error " << maxErr << "\n";
    BOOST_CHECK_SMALL(maxErr, 5e-3);
}

// Switching of the meaning of the third variable.
BOOST_AUTO_TEST_CASE(VariableSwitching)
{
    const auto cs = cases();
    constexpr Scalar eps = Provider::appearanceSaturation();

    // the CO2-rich phase disappears: Sw >= 1 -> aqueous only with the saturated dissolved CO2
    {
        const auto& c = cs[0];
        const Scalar h = enthalpyOf(c);
        Scalar s = 1.05;
        int meaning = Provider::bothPhases;
        BOOST_CHECK(Provider::adaptVariables(c.p, h, s, meaning));
        BOOST_CHECK_EQUAL(meaning, Provider::aqueousOnly);
        const auto st = Provider::solve(Eval(c.p), Eval(h), Eval(s), meaning);
        Eval X, Y;
        FS::equilibriumMassFractions(st.temperature(), Eval(c.p), X, Y);
        BOOST_CHECK_CLOSE(s, X.value(), 1e-2);   // percent; T of the aqueous-only state differs a little
        // undersaturated dissolved CO2 stays; supersaturated appears as a CO2-rich phase
        s *= 0.5;
        BOOST_CHECK(!Provider::adaptVariables(c.p, h, s, meaning));
        BOOST_CHECK_EQUAL(meaning, Provider::aqueousOnly);
        s = 1.2 * X.value();
        BOOST_CHECK(Provider::adaptVariables(c.p, h, s, meaning));
        BOOST_CHECK_EQUAL(meaning, Provider::bothPhases);
        BOOST_CHECK_CLOSE(s, 1.0 - eps, 1e-9);
    }
    // the aqueous phase disappears: Sw <= 0 -> CO2 only with the saturated brine content. The enthalpy is that
    // of a state that is mostly CO2.
    {
        const auto& c = cs[6];
        const Scalar h = enthalpyOf(c);
        Scalar s = -0.01;
        int meaning = Provider::bothPhases;
        BOOST_CHECK(Provider::adaptVariables(c.p, h, s, meaning));
        BOOST_CHECK_EQUAL(meaning, Provider::co2Only);
        BOOST_CHECK_GT(s, 0.0);
        const Scalar Ysat = s;
        s = 0.5 * Ysat;
        BOOST_CHECK(!Provider::adaptVariables(c.p, h, s, meaning));
        s = 2.0 * Ysat;
        BOOST_CHECK(Provider::adaptVariables(c.p, h, s, meaning));
        BOOST_CHECK_EQUAL(meaning, Provider::bothPhases);
        BOOST_CHECK_CLOSE(s, eps, 1e-9);
    }
    // an overshoot to Sw < 0 that keeps the enthalpy of a brine-rich state would put the CO2 above the
    // temperature range of the model: it is reported (the Newton method then cuts the step)
    {
        const auto& c = cs[0];
        Scalar s = -0.01;
        int meaning = Provider::bothPhases;
        BOOST_CHECK_THROW(Provider::adaptVariables(c.p, enthalpyOf(c), s, meaning), Opm::NumericalProblem);
    }
    // a consistent state is not switched
    {
        const auto& c = cs[1];
        Scalar s = c.s;
        int meaning = c.meaning;
        BOOST_CHECK(!Provider::adaptVariables(c.p, enthalpyOf(c), s, meaning));
    }
}

BOOST_AUTO_TEST_CASE(InitialVariablesAndInjection)
{
    const Scalar p = 1.5e7, T = 330.0;
    Scalar h, s;
    int meaning;
    // both phases
    Provider::initialVariables(p, T, 0.7, 0.0, 0.0, h, s, meaning);
    BOOST_CHECK_EQUAL(meaning, Provider::bothPhases);
    auto st = Provider::solve(Eval(p), Eval(h), Eval(s), meaning);
    BOOST_CHECK_SMALL(st.temperature().value() - T, 1e-4);
    // aqueous only with dissolved CO2
    Provider::initialVariables(p, T, 1.0, 0.01, 0.0, h, s, meaning);
    BOOST_CHECK_EQUAL(meaning, Provider::aqueousOnly);
    st = Provider::solve(Eval(p), Eval(h), Eval(s), meaning);
    BOOST_CHECK_SMALL(st.temperature().value() - T, 1e-6);
    // CO2 only
    Provider::initialVariables(p, T, 0.0, 0.0, 0.001, h, s, meaning);
    BOOST_CHECK_EQUAL(meaning, Provider::co2Only);
    st = Provider::solve(Eval(p), Eval(h), Eval(s), meaning);
    BOOST_CHECK_SMALL(st.temperature().value() - T, 1e-4);

    // injected CO2 at T has the CO2 enthalpy of the tables there, and injected brine the brine enthalpy
    const Scalar uInj = Provider::injectionEnthalpy(true, Eval(p), Eval(T)).value();
    BOOST_CHECK_SMALL(uInj - C::enthalpyAtTemperature(p, T, true), 1e-6);
    const Scalar hBrine = Provider::injectionEnthalpy(false, Eval(p), Eval(T)).value();
    BOOST_CHECK_CLOSE(hBrine, FS::aqueousEnthalpy(Eval(T), Eval(p), Eval(0.0)).value(), 1e-9);
    // injection temperature derivative: dh/dT is a heat capacity
    const Eval hv = Provider::injectionEnthalpy(true, Eval(p), var(T, 0));
    BOOST_CHECK_GT(hv.derivative(0), 500.0);
    BOOST_CHECK_LT(hv.derivative(0), 5.0e4);   // supercritical CO2 has a large heat capacity near the critical point
}

BOOST_AUTO_TEST_CASE(Limits)
{
    for (Scalar p : {1.0e6, 5.0e6, 1.0e7, 5.0e7}) {
        BOOST_CHECK_LT(Provider::minEnthalpy(p), Provider::maxEnthalpy(p));
        BOOST_CHECK_GT(Provider::maxEnthalpyStep(p), 0.0);
    }
    // an enthalpy above the highest temperature, or a pressure out of range, is reported
    const Scalar p = 1.0e7;
    BOOST_CHECK_THROW(Provider::solve(Eval(p), Eval(Provider::maxEnthalpy(p) + 1.0e5), Eval(0.5), Provider::bothPhases),
                      Opm::NumericalProblem);
    BOOST_CHECK_THROW(Provider::solve(Eval(p), Eval(Provider::minEnthalpy(p) - 1.0e5), Eval(0.5), Provider::bothPhases),
                      Opm::NumericalProblem);
    BOOST_CHECK_THROW(Provider::solve(Eval(1.0e3), Eval(0.0), Eval(0.5), Provider::bothPhases), Opm::NumericalProblem);
}

BOOST_AUTO_TEST_CASE(Speed)
{
    using Clock = std::chrono::steady_clock;
    const auto cs = cases();
    std::vector<Scalar> hs;
    for (const auto& c : cs) { hs.push_back(enthalpyOf(c)); }
    const int reps = 20;
    Scalar sink = 0;
    const auto t0 = Clock::now();
    for (int r = 0; r < reps; ++r) {
        for (std::size_t i = 0; i < cs.size(); ++i) {
            sink += Provider::solve(var(cs[i].p, 0), var(hs[i], 1), var(cs[i].s, 2), cs[i].meaning).temperature().value();
        }
    }
    const double us = std::chrono::duration<double>(Clock::now() - t0).count() / (reps * cs.size()) * 1e6;
    std::cout << "solve with AD: " << us << " us (sink " << sink << ")\n";
    BOOST_CHECK_LT(us, 5.0e4);
}
