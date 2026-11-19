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

private:
    CO2PHTables();

    double hMin_, hMax_, pMin_, pMax_;
    UniformHermiteTable2D density_;
    UniformHermiteTable2D temperature_;
};

} // namespace Opm

#endif
