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
 * \brief Pressure-enthalpy provider for CO2 storage: brine and CO2 in three phases (brine,
 *        liquid CO2, gas CO2) and two components, with the CO2 properties from the p-h tables.
 *
 * Primary variables of a cell: the pressure p of the aqueous phase, the specific enthalpy h of the
 * mixture (sum over phases of S rho h / sum of S rho) and a third variable s with three meanings,
 * as the saturation and dissolution variables of black-oil models:
 *  - BothPhases: both the aqueous and the CO2-rich phase are present, s is the aqueous saturation
 *    Sw. The phases are in equilibrium: CO2 in the brine and water in the CO2 are at saturation.
 *  - AqueousOnly: no CO2-rich phase, s is the mass fraction X of CO2 dissolved in the aqueous phase
 *    (at most the solubility).
 *  - Co2Only: no aqueous phase, s is the mass fraction Y of brine in the CO2-rich phase (at most the
 *    saturated value).
 * The CO2-rich phase is liquid, gas or both, see Opm::CO2PH for the labelling.
 *
 * Temperature. With a CO2-rich phase present, the unknown is u, the enthalpy of the CO2 component of
 * the CO2-rich phase: T and the phase split of the CO2 follow from (p, u) in the p-h tables, and the
 * energy balance of the cell, sum over phases of S rho (h_phase - h) = 0, is one scalar equation for
 * u. It is solved with a safeguarded Newton iteration in the temperature range of the model (the
 * validity range of the solubility correlations). The derivatives wrt (p, h, s) are attached with one
 * Newton step in the arithmetic of the arguments (implicit function theorem). Without a CO2-rich
 * phase the unknown is T.
 *
 * Phase slots are those of Opm::Co2StoreFluidSystem (oil = liquid CO2, gas, water = brine).
 * Phases that are absent have zero saturation and report properties of a representative state so
 * that the state stays defined.
 *
 * Validity: minTemperature() <= T <= maxTemperature(), minPressure() <= p <= maxPressure(). Outside
 * it solve() throws Opm::NumericalProblem.
 */
#ifndef OPM_CO2_BRINE_PRESSURE_ENTHALPY_PROVIDER_HPP
#define OPM_CO2_BRINE_PRESSURE_ENTHALPY_PROVIDER_HPP

#include <opm/common/Exceptions.hpp>

#include <opm/material/common/MathToolbox.hpp>
#include <opm/material/common/UniformHermiteTables.hpp>
#include <opm/material/components/CO2PH.hpp>
#include <opm/material/components/CO2PHTables.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>
#include <opm/material/fluidsystems/Co2StoreFluidSystem.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace Opm {

template <class Scalar>
class Co2BrinePressureEnthalpyProvider
{
    using FS = Co2StoreFluidSystem<Scalar>;
    using C = CO2PH<Scalar>;
    using Eval1 = DenseAd::Evaluation<Scalar, 1>;

public:
    //! meaning of the third primary variable
    static constexpr int bothPhases = 0;
    static constexpr int aqueousOnly = 1;
    static constexpr int co2Only = 2;

    static constexpr unsigned numPhases = FS::numPhases;
    static constexpr unsigned oilPhaseIdx = FS::oilPhaseIdx;
    static constexpr unsigned gasPhaseIdx = FS::gasPhaseIdx;
    static constexpr unsigned waterPhaseIdx = FS::waterPhaseIdx;

    //! temperature range of the model [K]
    static constexpr Scalar minTemperature() { return 280.0; }
    static constexpr Scalar maxTemperature() { return 400.0; }
    //! pressure range [Pa]
    static constexpr Scalar minPressure() { return 5.0e5; }
    static constexpr Scalar maxPressure() { return 1.0e8; }

    //! Secondary variables found from (p, h, s)
    template <class Evaluation>
    class State
    {
    public:
        const Evaluation& saturation(unsigned phaseIdx) const { return saturation_[phaseIdx]; }
        const Evaluation& density(unsigned phaseIdx) const { return density_[phaseIdx]; }
        const Evaluation& enthalpy(unsigned phaseIdx) const { return enthalpy_[phaseIdx]; }
        const Evaluation& viscosity(unsigned phaseIdx) const { return viscosity_[phaseIdx]; }
        //! mass fraction of component compIdx (FS::BrineIdx, FS::CO2Idx) in a phase
        const Evaluation& massFraction(unsigned phaseIdx, unsigned compIdx) const
        { return massFraction_[phaseIdx][compIdx]; }
        const Evaluation& temperature() const { return temperature_; }
        //! enthalpy of the CO2 component of the CO2-rich phase
        const Evaluation& co2Enthalpy() const { return co2Enthalpy_; }
        int meaning() const { return meaning_; }
        //! CO2 region (CO2PH::regionLiquid/TwoPhase/Gas), meaningless without a CO2-rich phase
        int co2Region() const { return co2Region_; }
        //! meaning and CO2 region in one id: a change of the id means a phase boundary was crossed
        int regionId() const { return meaning_ * 3 + (meaning_ == aqueousOnly ? 0 : co2Region_); }

        // used by the provider
        std::array<Evaluation, numPhases> saturation_, density_, enthalpy_, viscosity_;
        std::array<std::array<Evaluation, 2>, numPhases> massFraction_;
        Evaluation temperature_, co2Enthalpy_;
        int meaning_{bothPhases};
        int co2Region_{0};
    };

    // --- the flash ---

    /*!
     * \brief State of a cell with pressure p, mixture enthalpy h and third variable s of the given meaning.
     */
    template <class Evaluation>
    static State<Evaluation> solve(const Evaluation& p, const Evaluation& h, const Evaluation& s, int meaning)
    {
        const Scalar pv = scalar_(p);
        const Scalar hv = scalar_(h);
        const Scalar sv = scalar_(s);
        checkPressure_(pv);

        if (meaning == aqueousOnly) {
            // unknown: the temperature, from h = h_aqueous(T, p, X)
            const Scalar T = solveAqueousTemperature_(pv, hv, sv);
            const Eval1 fT = aqueousEnthalpy_(Eval1::createVariable(T, 0), Eval1(pv), Eval1(sv)) - Eval1(hv);
            const Evaluation TE = Evaluation(T) - (aqueousEnthalpy_(Evaluation(T), p, s) - h) / fT.derivative(0);
            return aqueousState_(p, TE, s);
        }

        const Scalar u = solveCo2Enthalpy_(pv, hv, sv, meaning);
        const Eval1 uVar = Eval1::createVariable(u, 0);
        const Scalar Fu = energyResidual_(Eval1(pv), Eval1(hv), Eval1(sv), meaning, uVar).derivative(0);
        const Evaluation uE = Evaluation(u) - energyResidual_(p, h, s, meaning, Evaluation(u)) / Fu;
        return co2State_(p, uE, s, meaning);
    }

    /*!
     * \brief The state with both phases for the pressure p, the mixture enthalpy h and the overall CO2 mass fraction Z.
     *
     * The phases are in equilibrium at the temperature T of the state, so that their compositions X and Y, the
     * densities and the enthalpies depend on (p, u) only, with u the enthalpy of the CO2 component (as in solve()),
     * and the aqueous saturation that gives Z is explicit,
     *   Sw / (1 - Sw) = rho_n (1 - Y - Z) / (rho_w (Z - X)),
     * with rho_n the density of the CO2-rich phase (volume weighted liquid and gas CO2). The mixture enthalpy is then
     * a smooth, increasing function of u alone, solved by a safeguarded secant iteration in the temperature range:
     * a few evaluations of the states, without the inner solve of solve().
     * \return false if there is no state with both phases (X < Z < 1 - Y fails) in the temperature range of
     *         the model; Sw and state are then undefined.
     */
    static bool bothPhasesFromComposition(Scalar p, Scalar h, Scalar Z, Scalar& Sw, State<Scalar>& state)
    {
        checkPressure_(p);
        const Scalar uLow = limits_().uLow.eval(p);
        const Scalar uHigh = limits_().uHigh.eval(p);
        // the saturations and the temperature of the result are as accurate as this residual: no polishing step
        const Scalar tolerance = 1.0e-11 * std::max(1.0, std::abs(h));

        // aqueous saturation of the equilibrium state at (p, u) that has the overall CO2 mass fraction Z
        const auto saturation = [&](Scalar u, Scalar& X, Scalar& Y) {
            const auto c = C::solve(p, u);
            Eval1 Xe, Ye;
            FS::equilibriumMassFractions(Eval1(c.temperature), Eval1(p), Xe, Ye);
            X = Xe.value();
            Y = Ye.value();
            const Scalar rhoW = FS::aqueousDensity(Eval1(c.temperature), Eval1(p), Eval1(X)).value();
            const Scalar rhoN = c.liquidVolumeFraction * c.densityLiquid
                + (1.0 - c.liquidVolumeFraction) * c.densityVapor;
            const Scalar num = rhoN * (1.0 - Y - Z);
            const Scalar den = rhoW * (Z - X);
            if (!(num > 0.0)) {
                return Scalar(0.0);   // only the CO2-rich phase
            }
            if (!(den > 0.0)) {
                return Scalar(1.0);   // only the aqueous phase
            }
            return num / (num + den);
        };
        const auto residual = [&](Scalar u, Scalar& sw) {
            Scalar X, Y;
            sw = saturation(u, X, Y);
            return mixtureEnthalpy_(co2State_(p, u, sw, bothPhases)) - h;
        };

        Scalar sw;
        Scalar flo = residual(uLow, sw);
        Scalar fhi = residual(uHigh, sw);
        if (!(flo <= 0.0 && fhi >= 0.0)) {
            return false;   // the enthalpy is outside the temperature range with these saturations
        }
        Scalar lo = uLow, hi = uHigh;
        const Scalar T0 = std::clamp(288.71 + h / 3.0e3, minTemperature() + 1.0, maxTemperature() - 1.0);
        Scalar u = uLow + (T0 - minTemperature()) / (maxTemperature() - minTemperature()) * (uHigh - uLow);
        Scalar uPrev = lo, fPrev = flo;   // the last two points of the secant iteration
        Scalar fu = 0.0;
        bool converged = false;
        for (int it = 0; it < 60; ++it) {
            fu = residual(u, sw);
            if (std::abs(fu) < tolerance) {
                converged = true;
                break;
            }
            if (it > 0 && std::abs(u - uPrev) < 1.0e-14 * std::abs(u) && std::abs(fu) < 1.0e-8 * std::max(1.0, std::abs(h))) {
                converged = true;   // the iteration cannot do better than the noise of the tables
                break;
            }
            (fu > 0.0 ? hi : lo) = u;
            Scalar next = std::abs(fu - fPrev) > 0.0 ? u - fu * (u - uPrev) / (fu - fPrev) : 0.5 * (lo + hi);
            if (!(next > lo && next < hi) || !std::isfinite(next)) {
                next = 0.5 * (lo + hi);
            }
            uPrev = u;
            fPrev = fu;
            u = next;
        }
        if (!converged) {
            return false;
        }
        // the root has to be a state with both phases, not one with a saturation clamped to 0 or 1
        constexpr Scalar eps = 1.0e-12;
        if (!(sw > eps && sw < 1.0 - eps)) {
            return false;
        }
        Sw = sw;
        state = co2State_(p, u, sw, bothPhases);
        return true;
    }

    /*!
     * \brief Mixture enthalpy [J/kg] of a state given by p, the enthalpy u of the CO2 component of the
     *        CO2-rich phase and s (only for the meanings with a CO2-rich phase).
     */
    template <class Evaluation>
    static Evaluation mixtureEnthalpy(const Evaluation& p, const Evaluation& u, const Evaluation& s, int meaning)
    { return mixtureEnthalpy_(co2State_(p, u, s, meaning)); }

    /*!
     * \brief Mixture enthalpy [J/kg] of an aqueous-only state at temperature T with dissolved CO2 mass fraction X.
     */
    template <class Evaluation>
    static Evaluation aqueousMixtureEnthalpy(const Evaluation& p, const Evaluation& T, const Evaluation& X)
    { return aqueousEnthalpy_(T, p, X); }

    // --- validity range ---

    //! lowest and highest mixture enthalpy at pressure p that any state in the temperature range has
    static Scalar minEnthalpy(Scalar p)
    {
        return std::min(limits_().uLow.eval(p), aqueousEnthalpy_(minTemperature(), p, Scalar(0.0)));
    }
    static Scalar maxEnthalpy(Scalar p)
    {
        return std::max(limits_().uHigh.eval(p), aqueousEnthalpy_(maxTemperature(), p, Scalar(0.0)));
    }

    //! largest enthalpy change a Newton iteration should take at pressure p
    static Scalar maxEnthalpyStep(Scalar p)
    {
        const auto& t = CO2PHTables::instance();
        if (t.hasDome(p)) {
            return 0.25 * (t.saturatedVaporEnthalpy(p) - t.saturatedLiquidEnthalpy(p));
        }
        return 5.0e4;
    }

    // --- variable switching ---

    /*!
     * \brief Checks whether the state (p, h, s) is consistent with its meaning, and if not switches the meaning.
     *
     * Aqueous saturation Sw >= 1 (or <= 0) means that the CO2-rich (aqueous) phase has disappeared, and
     * a CO2 mass fraction above the solubility (a brine content above the saturated value) means that the CO2-rich
     * (aqueous) phase appears. The new s is the saturated composition (or a small saturation, appearanceSaturation()).
     * \return true if meaning and s were changed
     */
    static bool adaptVariables(Scalar p, Scalar h, Scalar& s, int& meaning)
    {
        using E = Eval1;
        constexpr Scalar eps = appearanceSaturation();
        if (meaning == bothPhases) {
            if (s >= 1.0 || s <= 0.0) {
                // the saturated composition at the temperature of the state, Sw clamped inside
                const Scalar Sw = std::clamp(s, eps, 1.0 - eps);
                Scalar T;
                try {
                    T = solve(E(p), E(h), E(Sw), bothPhases).temperature().value();
                }
                catch (const NumericalProblem&) {
                    // the enthalpy of the other phase mix is outside the temperature range with the extreme
                    // saturation: take the temperature of the state with only the remaining phase, without dissolved
                    // CO2 (aqueous) or brine (CO2)
                    T = solve(E(p), E(h), E(0.0), s >= 1.0 ? aqueousOnly : co2Only).temperature().value();
                }
                E X, Y;
                FS::equilibriumMassFractions(E(T), E(p), X, Y);
                if (s >= 1.0) {
                    meaning = aqueousOnly;
                    s = X.value();
                } else {
                    meaning = co2Only;
                    s = Y.value();
                }
                return true;
            }
            return false;
        }
        const auto st = solve(E(p), E(h), E(s), meaning);
        const Scalar T = st.temperature().value();
        E X, Y;
        FS::equilibriumMassFractions(E(T), E(p), X, Y);
        if (meaning == aqueousOnly && s > X.value()) {
            meaning = bothPhases;
            s = 1.0 - eps;
            return true;
        }
        if (meaning == co2Only && s > Y.value()) {
            meaning = bothPhases;
            s = eps;
            return true;
        }
        return false;
    }

    //! aqueous saturation that a phase gets when it appears
    static constexpr Scalar appearanceSaturation() { return 1.0e-4; }

    // --- initialisation and sources ---

    /*!
     * \brief Primary variables (h, s, meaning) of a cell given by the pressure, the temperature, the aqueous
     *        saturation Sw and the dissolved CO2 mass fraction X (aqueous only) or the brine mass fraction Y (CO2 only).
     *
     * 0 < Sw < 1: both phases in equilibrium (X and Y are not used). Sw >= 1: aqueous only with X.
     * Sw <= 0: CO2 only with Y. The CO2 must be single-phase at (p,T) (not at the saturation temperature).
     */
    static void initialVariables(Scalar p, Scalar T, Scalar Sw, Scalar X, Scalar Y,
                                 Scalar& h, Scalar& s, int& meaning)
    {
        checkPressure_(p);
        if (!(T >= minTemperature() && T <= maxTemperature())) {
            throw std::invalid_argument("Temperature " + std::to_string(T) + " K is outside the range of the CO2 storage model");
        }
        if (Sw >= 1.0) {
            meaning = aqueousOnly;
            s = X;
            h = aqueousEnthalpy_(T, p, X);
            return;
        }
        const Scalar u = C::enthalpyAtTemperature(p, T, /*lowest=*/true);
        if (Sw <= 0.0) {
            meaning = co2Only;
            s = Y;
        } else {
            meaning = bothPhases;
            s = Sw;
        }
        h = mixtureEnthalpy(Eval1(p), Eval1(u), Eval1(s), meaning).value();
    }

    /*!
     * \brief Enthalpy [J/kg] of a stream that is injected at temperature T: pure CO2 (CO2 = true) or brine.
     */
    template <class Evaluation>
    static Evaluation injectionEnthalpy(bool co2, const Evaluation& p, const Evaluation& T)
    {
        if (co2) {
            // enthalpy of CO2 at (T, p) from the p-h tables
            const Scalar u = C::enthalpyAtTemperature(scalar_(p), scalar_(T), /*lowest=*/true);
            // derivative wrt T from the heat capacity: dh/dT = 1 / (dT/dh)
            const Eval1 Tu = C::template solve<Eval1>(Eval1(scalar_(p)), Eval1::createVariable(u, 0)).temperature;
            // flat T(h) (two-phase): use a heat capacity of 1 kJ/(kg K)
            const Scalar dTdu = Tu.derivative(0) > 1.0e-9 ? Tu.derivative(0) : 1.0e-3;
            return Evaluation(u) + (T - scalar_(T)) / dTdu;
        }
        return aqueousEnthalpy_(T, p, Evaluation(0.0));
    }

private:
    template <class Evaluation>
    static Scalar scalar_(const Evaluation& x) { return MathToolbox<Evaluation>::scalarValue(x); }

    static void checkPressure_(Scalar p)
    {
        if (!(p >= minPressure() && p <= maxPressure())) {
            throw NumericalProblem("Co2BrinePressureEnthalpyProvider: pressure " + std::to_string(p) + " Pa outside [" +
                                   std::to_string(minPressure()) + ", " + std::to_string(maxPressure()) + "]");
        }
    }

    // enthalpy limits of the CO2 component for the temperature range, as functions of p
    struct Limits
    {
        UniformHermiteTable1D uLow, uHigh;
        Limits()
        {
            constexpr int n = 400;
            const Scalar p0 = minPressure(), dp = (maxPressure() - minPressure()) / (n - 1);
            std::vector<double> lo(n), hi(n);
            for (int i = 0; i < n; ++i) {
                const Scalar p = std::min(p0 + i * dp, maxPressure());
                lo[i] = C::enthalpyAtTemperature(p, minTemperature(), /*lowest=*/true);
                hi[i] = C::enthalpyAtTemperature(p, maxTemperature(), /*lowest=*/false);
            }
            uLow.init(p0, dp, std::move(lo));
            uHigh.init(p0, dp, std::move(hi));
        }
    };
    static const Limits& limits_()
    {
        static const Limits limits;
        return limits;
    }

    template <class Evaluation>
    static Evaluation aqueousEnthalpy_(const Evaluation& T, const Evaluation& p, const Evaluation& X)
    { return FS::aqueousEnthalpy(T, p, X); }

    static Scalar aqueousEnthalpy_(Scalar T, Scalar p, Scalar X)
    { return FS::aqueousEnthalpy(Eval1(T), Eval1(p), Eval1(X)).value(); }

    // --- states ---

    // the aqueous-only state at temperature T and dissolved mass fraction X
    template <class Evaluation>
    static State<Evaluation> aqueousState_(const Evaluation& p, const Evaluation& T, const Evaluation& X)
    {
        State<Evaluation> s;
        s.meaning_ = aqueousOnly;
        s.temperature_ = T;
        s.co2Region_ = C::regionGas;

        const Evaluation rhoA = FS::aqueousDensity(T, p, X);
        s.saturation_[waterPhaseIdx] = Evaluation(1.0);
        s.density_[waterPhaseIdx] = rhoA;
        s.enthalpy_[waterPhaseIdx] = FS::aqueousEnthalpy(T, p, X);
        s.viscosity_[waterPhaseIdx] = FS::aqueousViscosity(T, p);
        s.massFraction_[waterPhaseIdx][FS::CO2Idx] = X;
        s.massFraction_[waterPhaseIdx][FS::BrineIdx] = 1.0 - X;

        // absent CO2-rich phases: CO2 at the temperature of the cell, enthalpy from a heat capacity of 1 kJ/(kg K)
        const Scalar uMin = CO2PHTables::instance().minEnthalpy(), uMax = CO2PHTables::instance().maxEnthalpy();
        const Scalar uGuess = std::clamp(1.0e3 * (scalar_(T) - 288.71), 0.9 * uMin, 0.9 * uMax);
        const auto c = C::solve(p, Evaluation(uGuess));
        const Evaluation zero(0.0);
        for (unsigned phase : {oilPhaseIdx, gasPhaseIdx}) {
            s.saturation_[phase] = zero;
            s.massFraction_[phase][FS::BrineIdx] = zero;
            s.massFraction_[phase][FS::CO2Idx] = Evaluation(1.0);
        }
        s.density_[oilPhaseIdx] = c.densityLiquid;
        s.density_[gasPhaseIdx] = c.densityVapor;
        s.enthalpy_[oilPhaseIdx] = c.enthalpyLiquid;
        s.enthalpy_[gasPhaseIdx] = c.enthalpyVapor;
        s.viscosity_[oilPhaseIdx] = c.viscosityLiquid;
        s.viscosity_[gasPhaseIdx] = c.viscosityVapor;
        s.co2Enthalpy_ = Evaluation(uGuess);
        return s;
    }

    // the state with a CO2-rich phase (meaning both or CO2 only) for the CO2 enthalpy u
    template <class Evaluation>
    static State<Evaluation> co2State_(const Evaluation& p, const Evaluation& u, const Evaluation& sVar, int meaning)
    {
        State<Evaluation> s;
        s.meaning_ = meaning;
        const auto c = C::solve(p, u);
        s.co2Region_ = c.region;
        const Evaluation& T = c.temperature;
        s.temperature_ = T;
        s.co2Enthalpy_ = u;

        Evaluation Sw, X, Y;
        if (meaning == bothPhases) {
            Sw = sVar;
            FS::equilibriumMassFractions(T, p, X, Y);
        } else {
            Sw = Evaluation(0.0);
            X = Evaluation(0.0);
            Y = sVar;
        }

        // aqueous phase (absent for CO2 only: representative properties)
        s.saturation_[waterPhaseIdx] = Sw;
        s.density_[waterPhaseIdx] = FS::aqueousDensity(T, p, X);
        s.enthalpy_[waterPhaseIdx] = FS::aqueousEnthalpy(T, p, X);
        s.viscosity_[waterPhaseIdx] = FS::aqueousViscosity(T, p);
        s.massFraction_[waterPhaseIdx][FS::CO2Idx] = X;
        s.massFraction_[waterPhaseIdx][FS::BrineIdx] = 1.0 - X;

        // CO2-rich phases: pure CO2 densities and viscosities, the brine (water vapour) content Y.
        // The density and the viscosity do not depend on Y: this is the same simplification as in Opm::Co2GasPvt of the
        // black-oil CO2STORE model, which uses CO2::gasDensity (pure CO2) and has the ideal mixing
        // 1/rho = Y/rho_H2O + (1-Y)/rho_CO2 commented out. Y enters the composition and the phase enthalpy only.
        // The error is of the order of 0.6 times the mole fraction of water in the CO2-rich phase (an estimate for ideal
        // mixing: under about 1 % at 0.3-0.5 % water by mass, more at high temperature). The component masses stay consistent,
        // S rho (1-Y) of CO2 and S rho Y of brine add up to S rho.
        const Evaluation hwv = FS::waterVaporEnthalpy(T, p);
        const Evaluation Sc = 1.0 - Sw;
        const Evaluation So = Sc * c.liquidVolumeFraction;
        s.saturation_[oilPhaseIdx] = So;
        s.saturation_[gasPhaseIdx] = Sc - So;
        s.density_[oilPhaseIdx] = c.densityLiquid;
        s.density_[gasPhaseIdx] = c.densityVapor;
        s.enthalpy_[oilPhaseIdx] = Y * hwv + (1.0 - Y) * c.enthalpyLiquid;
        s.enthalpy_[gasPhaseIdx] = Y * hwv + (1.0 - Y) * c.enthalpyVapor;
        s.viscosity_[oilPhaseIdx] = c.viscosityLiquid;
        s.viscosity_[gasPhaseIdx] = c.viscosityVapor;
        for (unsigned phase : {oilPhaseIdx, gasPhaseIdx}) {
            s.massFraction_[phase][FS::BrineIdx] = Y;
            s.massFraction_[phase][FS::CO2Idx] = 1.0 - Y;
        }
        return s;
    }

    template <class Evaluation>
    static Evaluation mixtureEnthalpy_(const State<Evaluation>& s)
    {
        Evaluation mass = 0.0, energy = 0.0;
        for (unsigned phase = 0; phase < numPhases; ++phase) {
            const Evaluation m = s.saturation_[phase] * s.density_[phase];
            mass += m;
            energy += m * s.enthalpy_[phase];
        }
        return energy / mass;
    }

    // energy balance per unit mass, sum over phases of S rho (h_phase - h) / sum of S rho
    template <class Evaluation>
    static Evaluation energyResidual_(const Evaluation& p, const Evaluation& h, const Evaluation& sVar,
                                      int meaning, const Evaluation& u)
    { return mixtureEnthalpy_(co2State_(p, u, sVar, meaning)) - h; }

    // --- scalar solves ---

    // temperature of an aqueous-only state: bisection/Newton on h_aqueous(T) = h
    static Scalar solveAqueousTemperature_(Scalar p, Scalar h, Scalar X)
    {
        Scalar lo = minTemperature(), hi = maxTemperature();
        const auto f = [&](Scalar T) { return FS::aqueousEnthalpy(Eval1::createVariable(T, 0), Eval1(p), Eval1(X)) - Eval1(h); };
        if (f(lo).value() > 0.0 || f(hi).value() < 0.0) {
            throw NumericalProblem("Co2BrinePressureEnthalpyProvider: enthalpy " + std::to_string(h) +
                                   " J/kg is outside the temperature range for aqueous-only state at p=" + std::to_string(p));
        }
        Scalar T = 0.5 * (lo + hi);
        for (int it = 0; it < 100; ++it) {
            const auto r = f(T);
            if (std::abs(r.value()) < 1.0e-8) { break; }
            (r.value() > 0.0 ? hi : lo) = T;
            Scalar Tn = T - r.value() / r.derivative(0);
            if (!(Tn > lo && Tn < hi)) { Tn = 0.5 * (lo + hi); }
            if (std::abs(Tn - T) < 1.0e-12 * T) { T = Tn; break; }
            T = Tn;
        }
        return T;
    }

    // the CO2 enthalpy u with energyResidual_(u) = 0: safeguarded Newton in the temperature range
    static Scalar solveCo2Enthalpy_(Scalar p, Scalar h, Scalar s, int meaning)
    {
        const Scalar uLowLimit = limits_().uLow.eval(p);
        const Scalar uHighLimit = limits_().uHigh.eval(p);
        Scalar lo = uLowLimit, hi = uHighLimit;

        const auto F = [&](Scalar u) {
            return energyResidual_(Eval1(p), Eval1(h), Eval1(s), meaning, Eval1::createVariable(u, 0));
        };

        // start from the temperature of a mixture with a heat capacity of 3 kJ/(kg K)
        const Scalar T0 = std::clamp(288.71 + h / 3.0e3, minTemperature() + 1.0, maxTemperature() - 1.0);
        Scalar u = lo + (T0 - minTemperature()) / (maxTemperature() - minTemperature()) * (hi - lo);

        Scalar Flo = 0, Fhi = 0;
        bool haveLo = false, haveHi = false;
        for (int it = 0; it < 100; ++it) {
            const auto r = F(u);
            const Scalar f = r.value();
            if (std::abs(f) < 1.0e-7 * std::max(1.0, std::abs(h))) {
                return u;
            }
            if (f > 0.0) { hi = u; Fhi = f; haveHi = true; } else { lo = u; Flo = f; haveLo = true; }
            Scalar un = u - f / r.derivative(0);
            if (!(un > lo && un < hi) || !std::isfinite(un)) {
                un = 0.5 * (lo + hi);
            }
            if (std::abs(un - u) < 1.0e-12 * std::max(1.0, std::abs(u))) {
                // the step is negligible: a root, unless the iteration ran into the end of the temperature range
                if (std::abs(F(un).value()) < 1.0e-5 * std::max(1.0, std::abs(h))) {
                    return un;
                }
                break;
            }
            u = un;
        }
        (void)Flo; (void)Fhi; (void)haveLo; (void)haveHi;
        throw NumericalProblem("Co2BrinePressureEnthalpyProvider: no temperature found for p=" + std::to_string(p) +
                               " Pa, h=" + std::to_string(h) + " J/kg, s=" + std::to_string(s) +
                               ", meaning " + std::to_string(meaning) + " (outside the temperature range?)");
    }
};

} // namespace Opm

#endif
