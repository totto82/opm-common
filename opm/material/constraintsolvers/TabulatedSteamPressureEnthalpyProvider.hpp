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
 * \brief Tabulated pressure-enthalpy provider for pure water and steam. The tables are
 *        generated from the raw IAPWS-IF97 flash (Opm::WaterPHFlash) the first time the
 *        provider is used, and the flash is then not evaluated in the simulation any more.
 *        Same contract and phase slots as Opm::SteamPressureEnthalpyProvider.
 *
 * The enthalpy range of the tables (minEnthalpy, maxEnthalpy) is 1e-4 of the span inside
 * the range of the raw flash.
 *
 * Layout (the point of the design: T(p,h) and the saturations are only continuous
 * across the saturation enthalpies, so the phase boundaries must lie on grid lines):
 *  - Tables in p only, on a grid uniform in ln(p): Tsat, hl, hg, hmin, hmax and the
 *    saturated phase properties. The two-phase region needs nothing else: T = Tsat, the
 *    quality is (h-hl)/(hg-hl) and the saturation follows from the saturated densities.
 *  - Liquid: tables of T, ln(rho) and ln(mu) on (ln p, xi) with xi = (h-hmin(p))/(hl(p)-hmin(p)).
 *  - Steam:  the same on (ln p, xi) with xi = (h-hg(p))/(hmax(p)-hg(p)).
 * Interpolation is cubic Hermite (bicubic for the 2D tables) with finite difference node
 * derivatives, so the interpolants are C1 inside a region and the derivatives that
 * the AD evaluations carry are those of the interpolant: the residual and its Jacobian
 * are consistent.
 *
 * Initial and injection enthalpies are not tabulated (they are not hot paths); they use
 * the raw provider.
 */
#ifndef OPM_TABULATED_STEAM_PRESSURE_ENTHALPY_PROVIDER_HPP
#define OPM_TABULATED_STEAM_PRESSURE_ENTHALPY_PROVIDER_HPP

#include <opm/material/common/MathToolbox.hpp>
#include <opm/material/common/UniformHermiteTables.hpp>
#include <opm/material/components/H2O.hpp>
#include <opm/material/constraintsolvers/PressureEnthalpyProvider.hpp>
#include <opm/material/constraintsolvers/SteamPressureEnthalpyProvider.hpp>
#include <opm/material/constraintsolvers/SteamProviderState.hpp>
#include <opm/material/constraintsolvers/WaterPHFlash.hpp>
#include <opm/material/densead/Math.hpp>
#include <opm/material/fluidsystems/SteamFluidSystem.hpp>

#include <algorithm>
#include <cmath>
#include <vector>

namespace Opm {

namespace SteamTableDetail {
using Table1D = UniformHermiteTable1D;
using Table2D = UniformHermiteTable2D;
} // namespace SteamTableDetail

template <class Scalar>
class TabulatedSteamPressureEnthalpyProvider
{
    using Flash = WaterPHFlash<Scalar>;
    using Water = H2O<Scalar>;
    using FluidSystem = SteamFluidSystem<Scalar>;
    using Raw = SteamPressureEnthalpyProvider<Scalar>;

    static constexpr unsigned gasPhaseIdx = FluidSystem::gasPhaseIdx;
    static constexpr unsigned waterPhaseIdx = FluidSystem::waterPhaseIdx;
    static constexpr unsigned oilPhaseIdx = FluidSystem::oilPhaseIdx;

public:
    //! number of grid points in ln(p) and in the normalised enthalpy
    static constexpr std::size_t numPressurePoints = 240;
    static constexpr std::size_t numEnthalpyPoints = 120;

    template <class Evaluation>
    using State = SteamProviderState<Scalar, Evaluation>;

    // --- validity range and phase regions, used by the Newton step limiter ---

    static Scalar minPressure() { return Flash::minPressure(); }
    static Scalar maxPressure() { return Flash::maxPressure(); }
    static Scalar minEnthalpy(Scalar p) { return tables().hmin.eval(lnp_(p)); }
    static Scalar maxEnthalpy(Scalar p) { return tables().hmax.eval(lnp_(p)); }

    static Scalar maxEnthalpyStep(Scalar p)
    {
        constexpr Scalar maxLatentFraction = 0.25;
        const Scalar x = lnp_(p);
        return maxLatentFraction * (tables().hg.eval(x) - tables().hl.eval(x));
    }

    //! 0: liquid, 1: two-phase, 2: vapour
    static int region(Scalar p, Scalar h)
    {
        const Scalar x = lnp_(p);
        if (h <= tables().hl.eval(x)) {
            return 0;
        }
        return h >= tables().hg.eval(x) ? 2 : 1;
    }

    // --- the tabulated flash ---

    template <class Evaluation>
    static State<Evaluation> solve(const Evaluation& p, const Evaluation& h)
    {
        const auto& t = tables();
        using std::log;
        using std::exp;
        const Evaluation x = log(p);

        const Evaluation hl = t.hl.eval(x);
        const Evaluation hg = t.hg.eval(x);
        const Scalar hv = MathToolbox<Evaluation>::scalarValue(h);

        // saturated properties (used as they are in the two-phase region, and for the absent phase)
        const Evaluation rhoLs = exp(t.lnRhoLsat.eval(x));
        const Evaluation rhoGs = exp(t.lnRhoGsat.eval(x));
        const Evaluation muLs = exp(t.lnMuLsat.eval(x));
        const Evaluation muGs = exp(t.lnMuGsat.eval(x));

        State<Evaluation> s;
        Evaluation T, Sg, quality, rhoL = rhoLs, rhoG = rhoGs, muL = muLs, muG = muGs, hL = hl, hG = hg;

        if (hv <= MathToolbox<Evaluation>::scalarValue(hl)) {
            s.setRegionId(0);
            const Evaluation hmin = t.hmin.eval(x);
            const Evaluation xi = (h - hmin) / (hl - hmin);
            T = t.liqT.eval(x, xi);
            rhoL = exp(t.liqLnRho.eval(x, xi));
            muL = exp(t.liqLnMu.eval(x, xi));
            hL = h;
            Sg = Evaluation(0.0);
            quality = Evaluation(0.0);
        }
        else if (hv >= MathToolbox<Evaluation>::scalarValue(hg)) {
            s.setRegionId(2);
            const Evaluation hmax = t.hmax.eval(x);
            const Evaluation xi = (h - hg) / (hmax - hg);
            T = t.vapT.eval(x, xi);
            rhoG = exp(t.vapLnRho.eval(x, xi));
            muG = exp(t.vapLnMu.eval(x, xi));
            hG = h;
            Sg = Evaluation(1.0);
            quality = Evaluation(1.0);
        }
        else {
            s.setRegionId(1);
            T = t.Tsat.eval(x);
            quality = (h - hl) / (hg - hl);
            const Evaluation vg = quality / rhoG;
            const Evaluation vl = (1.0 - quality) / rhoL;
            Sg = vg / (vg + vl);
        }

        s.setTemperature(T);
        s.setSteamQuality(quality);
        s.setSaturation(gasPhaseIdx, Sg);
        s.setSaturation(waterPhaseIdx, 1.0 - Sg);
        s.setSaturation(oilPhaseIdx, Evaluation(0.0));
        s.setDensity(gasPhaseIdx, rhoG);
        s.setDensity(waterPhaseIdx, rhoL);
        s.setDensity(oilPhaseIdx, rhoL);
        s.setEnthalpy(gasPhaseIdx, hG);
        s.setEnthalpy(waterPhaseIdx, hL);
        s.setEnthalpy(oilPhaseIdx, hL);
        s.setViscosity(gasPhaseIdx, muG);
        s.setViscosity(waterPhaseIdx, muL);
        s.setViscosity(oilPhaseIdx, muL);
        return s;
    }

    // --- initialisation and sources: not tabulated ---

    static Scalar initialEnthalpy(Scalar p, Scalar T, Scalar Sg)
    { return Raw::initialEnthalpy(p, T, Sg); }

    template <class Evaluation>
    static Evaluation injectionEnthalpy(unsigned phaseIdx, const Evaluation& p, const Evaluation& T)
    { return Raw::injectionEnthalpy(phaseIdx, p, T); }

private:
    struct Tables
    {
        SteamTableDetail::Table1D Tsat, hl, hg, hmin, hmax, lnRhoLsat, lnRhoGsat, lnMuLsat, lnMuGsat;
        SteamTableDetail::Table2D liqT, liqLnRho, liqLnMu, vapT, vapLnRho, vapLnMu;

        Tables()
        {
            constexpr std::size_t nx = numPressurePoints;
            constexpr std::size_t nz = numEnthalpyPoints;
            const double x0 = std::log(Flash::minPressure());
            const double x1 = std::log(Flash::maxPressure());
            const double dx = (x1 - x0) / static_cast<double>(nx - 1);
            const double dz = 1.0 / static_cast<double>(nz - 1);

            std::vector<double> fTsat(nx), fhl(nx), fhg(nx), fhmin(nx), fhmax(nx);
            std::vector<double> fLnRhoL(nx), fLnRhoG(nx), fLnMuL(nx), fLnMuG(nx);
            std::vector<double> lT(nx * nz), lRho(nx * nz), lMu(nx * nz), vT(nx * nz), vRho(nx * nz), vMu(nx * nz);

            for (std::size_t i = 0; i < nx; ++i) {
                const double p = std::clamp(std::exp(x0 + static_cast<double>(i) * dx),
                                            Flash::minPressure(), Flash::maxPressure());
                const double Tsat = Flash::saturationTemperature(p);
                const double hl = Flash::saturatedLiquidEnthalpy(p);
                const double hg = Flash::saturatedVaporEnthalpy(p);
                // the tables end a little inside the validity range of the flash, whose
                // limits themselves are not evaluable for every property
                constexpr double inset = 1.0e-4;
                const double hminRaw = Flash::minEnthalpy(p);
                const double hmaxRaw = Flash::maxEnthalpy(p);
                const double hmin = hminRaw + inset * (hl - hminRaw);
                const double hmax = hmaxRaw - inset * (hmaxRaw - hg);
                fTsat[i] = Tsat;
                fhl[i] = hl;
                fhg[i] = hg;
                fhmin[i] = hmin;
                fhmax[i] = hmax;
                fLnRhoL[i] = std::log(Water::liquidDensity(Tsat, p));
                fLnRhoG[i] = std::log(Water::gasDensity(Tsat, p));
                fLnMuL[i] = std::log(Water::liquidViscosity(Tsat, p));
                fLnMuG[i] = std::log(Water::gasViscosity(Tsat, p));

                for (std::size_t j = 0; j < nz; ++j) {
                    const double xi = static_cast<double>(j) * dz;
                    // liquid: hmin .. hl, steam: hg .. hmax (the end points exactly)
                    const double hLiq = j == nz - 1 ? hl : hmin + xi * (hl - hmin);
                    const double hVap = j == 0 ? hg : (j == nz - 1 ? hmax : hg + xi * (hmax - hg));
                    const auto sl = Flash::solve(p, hLiq);
                    const auto sv = Flash::solve(p, hVap);
                    lT[i * nz + j] = sl.temperature;
                    lRho[i * nz + j] = std::log(sl.liquidDensity);
                    lMu[i * nz + j] = std::log(Water::liquidViscosity(sl.temperature, p));
                    vT[i * nz + j] = sv.temperature;
                    vRho[i * nz + j] = std::log(sv.vaporDensity);
                    vMu[i * nz + j] = std::log(Water::gasViscosity(sv.temperature, p));
                }
            }

            Tsat.init(x0, dx, fTsat);
            hl.init(x0, dx, fhl);
            hg.init(x0, dx, fhg);
            hmin.init(x0, dx, fhmin);
            hmax.init(x0, dx, fhmax);
            lnRhoLsat.init(x0, dx, fLnRhoL);
            lnRhoGsat.init(x0, dx, fLnRhoG);
            lnMuLsat.init(x0, dx, fLnMuL);
            lnMuGsat.init(x0, dx, fLnMuG);
            liqT.init(x0, dx, 0.0, dz, nx, nz, lT);
            liqLnRho.init(x0, dx, 0.0, dz, nx, nz, lRho);
            liqLnMu.init(x0, dx, 0.0, dz, nx, nz, lMu);
            vapT.init(x0, dx, 0.0, dz, nx, nz, vT);
            vapLnRho.init(x0, dx, 0.0, dz, nx, nz, vRho);
            vapLnMu.init(x0, dx, 0.0, dz, nx, nz, vMu);
        }
    };

    static const Tables& tables()
    {
        static const Tables tables;
        return tables;
    }

    static Scalar lnp_(Scalar p) { return std::log(p); }
};

} // namespace Opm

#endif
