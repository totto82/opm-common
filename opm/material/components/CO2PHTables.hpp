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
 * \brief Tables of the density and the temperature of CO2 as functions of pressure and
 *        specific enthalpy (p-h tables), generated with CoolProp.
 *
 * The data are in co2tables_ph.inc: uniform grids in the specific enthalpy [J/kg] and the pressure [Pa]
 * with the enthalpy reference of the (T,p) tables of Opm::CO2Tables (h = 0 at 288.71 K and
 * 0.101325 MPa). In the two-phase region the density is the homogeneous mixture density and the
 * temperature is the saturation temperature. Points without a fluid state (below the triple point) are
 * filled by constant extrapolation along the enthalpy.
 *
 * The tables are interpolated with bicubic Hermite polynomials (C1), evaluated in the arithmetic
 * of the arguments. T(p,h) and rho(p,h) are not differentiable at the edges of the two-phase
 * region, and a uniform grid does not follow them, so the interpolation is smoothed there.
 */
#ifndef OPM_CO2_PH_TABLES_HPP
#define OPM_CO2_PH_TABLES_HPP

#include <opm/material/common/UniformHermiteTables.hpp>

namespace Opm {

struct co2PHTabulatedDensityTraits
{
    using Scalar = double;
    static const char  *name;
    static const int    numX = 200;   // enthalpy [J/kg]
    static const Scalar xMin;
    static const Scalar xMax;
    static const int    numY = 500;   // pressure [Pa]
    static const Scalar yMin;
    static const Scalar yMax;
    static const Scalar vals[200][500];
};

struct co2PHTabulatedTemperatureTraits
{
    using Scalar = double;
    static const char  *name;
    static const int    numX = 200;   // enthalpy [J/kg]
    static const Scalar xMin;
    static const Scalar xMax;
    static const int    numY = 500;   // pressure [Pa]
    static const Scalar yMin;
    static const Scalar yMax;
    static const Scalar vals[200][500];
};

class CO2PHTables
{
public:
    //! The tables, built from the data on first use
    static const CO2PHTables& instance();

    double minEnthalpy() const { return hMin_; }
    double maxEnthalpy() const { return hMax_; }
    double minPressure() const { return pMin_; }
    double maxPressure() const { return pMax_; }

    //! density [kg/m3] (homogeneous mixture density in the two-phase region)
    template <class Evaluation>
    Evaluation density(const Evaluation& p, const Evaluation& h) const
    { return density_.eval(h, p); }

    //! temperature [K] (the saturation temperature in the two-phase region)
    template <class Evaluation>
    Evaluation temperature(const Evaluation& p, const Evaluation& h) const
    { return temperature_.eval(h, p); }

    /*!
     * Saturation data of the two-phase region (vapour-liquid equilibrium of pure CO2).
     *
     * The tables only hold the homogeneous mixture density in the two-phase region. The saturated
     * liquid and vapour enthalpies and densities are therefore extracted from the tables, one pressure
     * column at a time: the temperature is constant and the specific volume is linear in the
     * enthalpy in the two-phase region, and the single-phase branches on both sides are extrapolated
     * to meet that line. This is approximate (errors of the order of the grid spacing in h, 2 kJ/kg,
     * are expected); exact saturation tables should replace it. The data exists for
     * minDomePressure() <= p <= maxDomePressure(): below it the saturated liquid is outside the enthalpy
     * range of the tables, above it the two-phase region is only a few grid points wide.
     */
    double minDomePressure() const { return domeMinPressure_; }
    double maxDomePressure() const { return domeMaxPressure_; }
    bool hasDome(double p) const { return p >= domeMinPressure_ && p <= domeMaxPressure_; }

    template <class Evaluation>
    Evaluation saturationTemperature(const Evaluation& p) const { return Tsat_.eval(p); }
    template <class Evaluation>
    Evaluation saturatedLiquidEnthalpy(const Evaluation& p) const { return hl_.eval(p); }
    template <class Evaluation>
    Evaluation saturatedVaporEnthalpy(const Evaluation& p) const { return hv_.eval(p); }
    template <class Evaluation>
    Evaluation saturatedLiquidDensity(const Evaluation& p) const { return rhoL_.eval(p); }
    template <class Evaluation>
    Evaluation saturatedVaporDensity(const Evaluation& p) const { return rhoV_.eval(p); }

private:
    CO2PHTables();

    void extractSaturationData_();

    double hMin_, hMax_, pMin_, pMax_;
    UniformHermiteTable2D density_;
    UniformHermiteTable2D temperature_;

    double domeMinPressure_{0.0};
    double domeMaxPressure_{0.0};
    UniformHermiteTable1D Tsat_, hl_, hv_, rhoL_, rhoV_;
};

} // namespace Opm

#endif
