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
 * \brief Tests of the CO2 storage fluid system with enthalpy as a primary variable (Opm::Co2StoreFluidSystem).
 */
#include "config.h"

#define BOOST_TEST_MODULE Co2StoreFluidSystem
#include <boost/test/unit_test.hpp>

#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>
#include <opm/material/fluidsystems/Co2StoreFluidSystem.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>

using Scalar = double;
using Eval = Opm::DenseAd::Evaluation<Scalar, 2>;   // derivatives: 0 = p, 1 = T
using FS = Opm::Co2StoreFluidSystem<Scalar>;

namespace {
Eval var(Scalar v, int idx) { return Eval::createVariable(v, idx); }
}

BOOST_AUTO_TEST_CASE(Indices)
{
    BOOST_CHECK_EQUAL(FS::numPhases, 3);
    BOOST_CHECK_EQUAL(FS::numComponents, 2);
    BOOST_CHECK_NE(FS::BrineIdx, FS::CO2Idx);
    BOOST_CHECK_CLOSE(FS::molarMass(FS::CO2Idx), 0.044, 1.0);
}

BOOST_AUTO_TEST_CASE(CompositionConversion)
{
    for (Scalar x : {0.0, 0.01, 0.2, 0.9, 1.0}) {
        const Eval X = FS::massFractionCO2(Eval(x));
        BOOST_CHECK_SMALL(FS::moleFractionCO2(X).value() - x, 1e-14);
    }
    BOOST_CHECK_EQUAL(FS::massFractionCO2(Eval(0.0)).value(), 0.0);
    BOOST_CHECK_CLOSE(FS::massFractionCO2(Eval(1.0)).value(), 1.0, 1e-12);
}

BOOST_AUTO_TEST_CASE(MutualSolubility)
{
    Eval X, Y;
    std::cout << "T [K], p [MPa]: CO2 mass fraction in brine, brine mass fraction in the CO2-rich phase\n";
    for (Scalar T : {300.0, 323.15, 360.0}) {
        for (Scalar p : {5.0e6, 1.0e7, 2.0e7, 5.0e7}) {
            FS::equilibriumMassFractions(var(T, 1), var(p, 0), X, Y);
            std::cout << T << ", " << p / 1e6 << ": " << X.value() << ", " << Y.value() << "\n";
            BOOST_CHECK_GT(X.value(), 0.0);
            BOOST_CHECK_LT(X.value(), 0.1);
            BOOST_CHECK_GT(Y.value(), 0.0);
            BOOST_CHECK_LT(Y.value(), 0.1);
        }
    }
    // solubility of CO2 grows with pressure. (The water content of the CO2-rich phase does not vary
    // monotonically with pressure: the correlation is discontinuous across the CO2 saturation line.)
    Eval X1, Y1, X2, Y2;
    FS::equilibriumMassFractions(Eval(323.15), Eval(1.0e7), X1, Y1);
    FS::equilibriumMassFractions(Eval(323.15), Eval(3.0e7), X2, Y2);
    BOOST_CHECK_GT(X2.value(), X1.value());
    // and the water content of the CO2 grows with temperature
    FS::equilibriumMassFractions(Eval(300.0), Eval(1.0e7), X1, Y1);
    FS::equilibriumMassFractions(Eval(360.0), Eval(1.0e7), X2, Y2);
    BOOST_CHECK_GT(Y2.value(), Y1.value());
}

BOOST_AUTO_TEST_CASE(AqueousPhaseProperties)
{
    const Scalar T = 323.15, p = 1.5e7;
    Eval Xs, Y;
    FS::equilibriumMassFractions(Eval(T), Eval(p), Xs, Y);
    const Scalar rho0 = FS::aqueousDensity(Eval(T), Eval(p), Eval(0.0)).value();
    const Scalar rho1 = FS::aqueousDensity(Eval(T), Eval(p), Xs).value();
    std::cout << "aqueous density without/with dissolved CO2: " << rho0 << " / " << rho1 << " kg/m3\n";
    BOOST_CHECK_GT(rho0, 1000.0);   // brine with salinity 0.1
    BOOST_CHECK_LT(rho0, 1200.0);
    BOOST_CHECK_GT(rho1, rho0);    // dissolved CO2 increases the density of the brine
    BOOST_CHECK_LT(rho1 - rho0, 20.0);

    // the enthalpy grows with temperature, with a heat capacity of the order of the one of water
    const Scalar h1 = FS::aqueousEnthalpy(Eval(300.0), Eval(p), Eval(0.0)).value();
    const Scalar h2 = FS::aqueousEnthalpy(Eval(310.0), Eval(p), Eval(0.0)).value();
    BOOST_CHECK_GT((h2 - h1) / 10.0, 3000.0);
    BOOST_CHECK_LT((h2 - h1) / 10.0, 4500.0);
    // dissolved CO2 is exothermic
    const Scalar hCO2 = FS::aqueousEnthalpy(Eval(T), Eval(p), Eval(0.03)).value();
    const Scalar hPlain = FS::aqueousEnthalpy(Eval(T), Eval(p), Eval(0.0)).value();
    std::cout << "aqueous enthalpy with 3% CO2 minus without: " << hCO2 - hPlain << " J/kg\n";
    BOOST_CHECK_LT(std::abs(hCO2 - hPlain), 5.0e5);

    const Scalar mu = FS::aqueousViscosity(Eval(T), Eval(p)).value();
    BOOST_CHECK_GT(mu, 3.0e-4);
    BOOST_CHECK_LT(mu, 1.5e-3);
    // water vapour: the latent heat of evaporation above the liquid, independent of the pressure
    // as long as the pressure is above the vapour pressure of water
    const Scalar hv1 = FS::waterVaporEnthalpy(Eval(T), Eval(p)).value();
    const Scalar hv2 = FS::waterVaporEnthalpy(Eval(T), Eval(3.0e7)).value();
    BOOST_CHECK_EQUAL(hv1, hv2);
    const Scalar hLiquidWater = Opm::H2O<Scalar>::liquidEnthalpy(T, p);
    std::cout << "water vapour minus liquid water enthalpy at " << T << " K: " << hv1 - hLiquidWater << " J/kg\n";
    BOOST_CHECK_GT(hv1 - hLiquidWater, 2.2e6);
    BOOST_CHECK_LT(hv1 - hLiquidWater, 2.6e6);
}

// AD derivatives of the property functions against finite differences.
BOOST_AUTO_TEST_CASE(Derivatives)
{
    Scalar maxErr = 0;
    for (Scalar T : {300.0, 340.0}) {
        for (Scalar p : {8.0e6, 3.0e7}) {
            const Scalar dT = 1e-3, dp = 1e3;
            const auto check = [&](auto f) {
                const Eval a = f(var(p, 0), var(T, 1));
                const Scalar fdp = (f(Eval(p + dp), Eval(T)).value() - f(Eval(p - dp), Eval(T)).value()) / (2 * dp);
                const Scalar fdT = (f(Eval(p), Eval(T + dT)).value() - f(Eval(p), Eval(T - dT)).value()) / (2 * dT);
                const Scalar scaleP = std::abs(a.value()) / p, scaleT = std::abs(a.value()) / T;
                maxErr = std::max({maxErr, std::abs(a.derivative(0) - fdp) / (scaleP + std::abs(fdp)),
                                           std::abs(a.derivative(1) - fdT) / (scaleT + std::abs(fdT))});
            };
            check([](Eval pe, Eval Te) { Eval X, Y; FS::equilibriumMassFractions(Te, pe, X, Y); return X; });
            check([](Eval pe, Eval Te) { Eval X, Y; FS::equilibriumMassFractions(Te, pe, X, Y); return Y; });
            check([](Eval pe, Eval Te) { return FS::aqueousDensity(Te, pe, Eval(0.02)); });
            check([](Eval pe, Eval Te) { return FS::aqueousEnthalpy(Te, pe, Eval(0.02)); });
            check([](Eval pe, Eval Te) { return FS::aqueousViscosity(Te, pe); });
            check([](Eval pe, Eval Te) { return FS::waterVaporEnthalpy(Te, pe); });
        }
    }
    std::cout << "max relative AD vs finite difference error " << maxErr << "\n";
    BOOST_CHECK_SMALL(maxErr, 2e-3);
}
