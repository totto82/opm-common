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
 * \brief Pure CO2 as a function of pressure and specific enthalpy, from the p-h tables
 *        (Opm::CO2PHTables): temperature, vapour-liquid phase split, phase densities,
 *        enthalpies and viscosities, with derivatives wrt p and h.
 *
 * The enthalpy is that of the (T,p) tables of Opm::CO2Tables (h = 0 at 288.71 K and 1 atm).
 *
 * Phase labelling. The CO2 of a cell is either liquid-like (it goes in the liquid CO2 phase
 * slot), gas-like (gas slot) or two-phase (both):
 *  - for p within the range of the saturation data, h <= hl(p) is liquid, h >= hv(p) is gas
 *    and in between there are two phases at the saturation temperature;
 *  - above that range CO2 is liquid-like if T < Tc (the critical temperature) and gas-like otherwise,
 *    and below it (p under about 3.9 MPa, where a state with T > 280 K is not below the saturation
 *    temperature) it is gas-like.
 * The labelling is continuous through the critical pressure: a state below the saturation temperature
 * is liquid and the isotherm T = Tc continues the saturation line.
 */
#ifndef OPM_CO2_PH_HPP
#define OPM_CO2_PH_HPP

#include <opm/material/common/MathToolbox.hpp>
#include <opm/material/components/CO2.hpp>
#include <opm/material/components/CO2PHTables.hpp>
#include <opm/material/densead/Math.hpp>

#include <cmath>

namespace Opm {

template <class Scalar>
class CO2PH
{
    using Co2 = CO2<Scalar>;

public:
    //! phase region of CO2: liquid-like, two-phase (vapour and liquid), gas-like
    static constexpr int regionLiquid = 0;
    static constexpr int regionTwoPhase = 1;
    static constexpr int regionGas = 2;

    //! All quantities of the CO2 of a cell at given pressure and enthalpy
    template <class Evaluation>
    struct State
    {
        int region{regionGas};
        Evaluation temperature;
        Evaluation quality;                //!< vapour mass fraction of the CO2
        Evaluation liquidVolumeFraction;   //!< volume fraction of the liquid in the CO2 (0, 1 or between)
        Evaluation densityLiquid, densityVapor;      //!< [kg/m3]
        Evaluation enthalpyLiquid, enthalpyVapor;    //!< [J/kg]
        Evaluation viscosityLiquid, viscosityVapor;  //!< [Pa s]
    };

    static Scalar minPressure() { return CO2PHTables::instance().minPressure(); }
    static Scalar maxPressure() { return CO2PHTables::instance().maxPressure(); }
    static Scalar minEnthalpy() { return CO2PHTables::instance().minEnthalpy(); }
    static Scalar maxEnthalpy() { return CO2PHTables::instance().maxEnthalpy(); }

    /*!
     * \brief Phase region of (p, h).
     */
    static int region(Scalar p, Scalar h)
    {
        const auto& t = CO2PHTables::instance();
        if (t.hasDome(p)) {
            if (h <= t.saturatedLiquidEnthalpy(p)) {
                return regionLiquid;
            }
            return h >= t.saturatedVaporEnthalpy(p) ? regionGas : regionTwoPhase;
        }
        if (p < t.minDomePressure()) {
            return regionGas;
        }
        return t.temperature(p, h) < Co2::criticalTemperature() ? regionLiquid : regionGas;
    }

    /*!
     * \brief Viscosity [Pa s] of CO2 at temperature T and density rho (Fenghour et al., 1998).
     */
    template <class Evaluation>
    static Evaluation viscosity(const Evaluation& temperatureIn, const Evaluation& rho)
    {
        constexpr Scalar a0 = 0.235156;
        constexpr Scalar a1 = -0.491266;
        constexpr Scalar a2 = 5.211155e-2;
        constexpr Scalar a3 = 5.347906e-2;
        constexpr Scalar a4 = -1.537102e-2;

        constexpr Scalar d11 = 0.4071119e-2;
        constexpr Scalar d21 = 0.7198037e-4;
        constexpr Scalar d64 = 0.2411697e-16;
        constexpr Scalar d81 = 0.2971072e-22;
        constexpr Scalar d82 = -0.1627888e-22;

        constexpr Scalar ESP = 251.196;

        const Evaluation temperature = temperatureIn < 275.0 ? Evaluation(275.0) : temperatureIn;   // regularization
        const Evaluation TStar = temperature / ESP;

        // mu0: viscosity in the zero-density limit
        const Evaluation logTStar = log(TStar);
        const Evaluation sigmaStar = exp(a0 + logTStar * (a1 + logTStar * (a2 + logTStar * (a3 + logTStar * a4))));
        const Evaluation mu0 = 1.00697 * sqrt(temperature) / sigmaStar;

        // dmu: excess viscosity at elevated density
        const Evaluation dmu = d11 * rho
            + d21 * rho * rho
            + d64 * pow(rho, 6.0) / (TStar * TStar * TStar)
            + d81 * pow(rho, 8.0)
            + d82 * pow(rho, 8.0) / TStar;

        return (mu0 + dmu) / 1.0e6;
    }

    /*!
     * \brief Flash of CO2 at pressure p and enthalpy h.
     */
    template <class Evaluation>
    static State<Evaluation> solve(const Evaluation& p, const Evaluation& h)
    {
        const auto& t = CO2PHTables::instance();
        const Scalar pv = MathToolbox<Evaluation>::scalarValue(p);
        const Scalar hv = MathToolbox<Evaluation>::scalarValue(h);

        State<Evaluation> s;
        s.region = region(pv, hv);

        if (s.region == regionTwoPhase) {
            const Evaluation hl = t.saturatedLiquidEnthalpy(p);
            const Evaluation hg = t.saturatedVaporEnthalpy(p);
            s.temperature = t.saturationTemperature(p);
            s.densityLiquid = t.saturatedLiquidDensity(p);
            s.densityVapor = t.saturatedVaporDensity(p);
            s.enthalpyLiquid = hl;
            s.enthalpyVapor = hg;
            s.quality = (h - hl) / (hg - hl);
            const Evaluation vl = (1.0 - s.quality) / s.densityLiquid;
            const Evaluation vg = s.quality / s.densityVapor;
            s.liquidVolumeFraction = vl / (vl + vg);
        }
        else {
            s.temperature = t.temperature(p, h);
            const Evaluation rho = t.density(p, h);
            // the absent phase: its saturation properties where they exist, otherwise those of the present phase
            const bool dome = t.hasDome(pv);
            if (s.region == regionLiquid) {
                s.densityLiquid = rho;
                s.enthalpyLiquid = h;
                s.densityVapor = dome ? t.saturatedVaporDensity(p) : rho;
                s.enthalpyVapor = dome ? t.saturatedVaporEnthalpy(p) : h;
                s.quality = Evaluation(0.0);
                s.liquidVolumeFraction = Evaluation(1.0);
            }
            else {
                s.densityVapor = rho;
                s.enthalpyVapor = h;
                s.densityLiquid = dome ? t.saturatedLiquidDensity(p) : rho;
                s.enthalpyLiquid = dome ? t.saturatedLiquidEnthalpy(p) : h;
                s.quality = Evaluation(1.0);
                s.liquidVolumeFraction = Evaluation(0.0);
            }
        }
        s.viscosityLiquid = viscosity(s.temperature, s.densityLiquid);
        s.viscosityVapor = viscosity(s.temperature, s.densityVapor);
        return s;
    }

    /*!
     * \brief The lowest (lowest == true) or highest enthalpy at which the temperature of the tables at
     *        pressure p is T. Since T(p,h) is constant in the two-phase region, T = Tsat is a range of enthalpies.
     *
     * Used to translate temperature limits of a model into enthalpy limits. Returns the end of the
     * enthalpy range of the tables if T is outside the temperature range at p.
     */
    static Scalar enthalpyAtTemperature(Scalar p, Scalar T, bool lowest)
    {
        const auto& t = CO2PHTables::instance();
        const auto Tof = [&](Scalar h) { return t.temperature(p, h); };
        Scalar lo = t.minEnthalpy(), hi = t.maxEnthalpy();
        if (Tof(lo) >= T) { return lowest ? lo : lo; }
        if (Tof(hi) <= T) { return hi; }
        // T(p,h) does not decrease with h; bisection on T(h) < T (lowest h with T(h) >= T) or T(h) <= T (highest)
        for (int it = 0; it < 100; ++it) {
            const Scalar mid = 0.5 * (lo + hi);
            const bool below = lowest ? Tof(mid) < T : Tof(mid) <= T;
            (below ? lo : hi) = mid;
        }
        return lowest ? hi : lo;
    }
};

} // namespace Opm

#endif
