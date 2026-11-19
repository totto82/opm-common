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
 * \brief Cubic Hermite interpolation on uniform grids, for tabulated thermodynamic properties.
 *
 * Opm::UniformHermiteTable1D and Opm::UniformHermiteTable2D interpolate with cubic (bicubic)
 * Hermite polynomials, with node derivatives from finite differences. The interpolants are C1,
 * and they are evaluated in the arithmetic of the argument, so the derivatives that an
 * AD evaluation carries are those of the interpolant and a residual that uses a table is
 * consistent with its Jacobian. Outside the grid the cell polynomial of the nearest cell is used.
 */
#ifndef OPM_UNIFORM_HERMITE_TABLES_HPP
#define OPM_UNIFORM_HERMITE_TABLES_HPP

#include <opm/material/common/MathToolbox.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace Opm {

template <class Evaluation>
inline void hermiteBasis(const Evaluation& s, Evaluation& h00, Evaluation& h10, Evaluation& h01, Evaluation& h11)
{
    const Evaluation s2 = s * s;
    const Evaluation s3 = s2 * s;
    h00 = 2.0 * s3 - 3.0 * s2 + 1.0;
    h10 = s3 - 2.0 * s2 + s;
    h01 = -2.0 * s3 + 3.0 * s2;
    h11 = s3 - s2;
}

//! cubic Hermite interpolation on a uniform grid
class UniformHermiteTable1D
{
public:
    void init(double x0, double dx, std::vector<double> f)
    {
        x0_ = x0;
        dx_ = dx;
        f_ = std::move(f);
        const std::size_t n = f_.size();
        d_.resize(n);
        d_[0] = 0.5 * (-3.0 * f_[0] + 4.0 * f_[1] - f_[2]);
        d_[n - 1] = 0.5 * (3.0 * f_[n - 1] - 4.0 * f_[n - 2] + f_[n - 3]);
        for (std::size_t i = 1; i + 1 < n; ++i) {
            d_[i] = 0.5 * (f_[i + 1] - f_[i - 1]);
        }
    }

    template <class Evaluation>
    Evaluation eval(const Evaluation& x) const
    {
        const double xv = MathToolbox<Evaluation>::scalarValue(x);
        const auto n = static_cast<long>(f_.size());
        const long i = std::clamp(static_cast<long>(std::floor((xv - x0_) / dx_)), 0L, n - 2);
        const Evaluation s = (x - (x0_ + static_cast<double>(i) * dx_)) / dx_;
        Evaluation h00, h10, h01, h11;
        hermiteBasis(s, h00, h10, h01, h11);
        return h00 * f_[i] + h10 * d_[i] + h01 * f_[i + 1] + h11 * d_[i + 1];
    }

private:
    double x0_{0.0};
    double dx_{1.0};
    std::vector<double> f_;
    std::vector<double> d_;   // scaled by dx
};

//! bicubic Hermite interpolation on a uniform grid (x: ln p, z: normalised enthalpy)
class UniformHermiteTable2D
{
public:
    void init(double x0, double dx, double z0, double dz, std::size_t nx, std::size_t nz, std::vector<double> f)
    {
        x0_ = x0; dx_ = dx; z0_ = z0; dz_ = dz; nx_ = nx; nz_ = nz;
        f_ = std::move(f);
        fx_.assign(f_.size(), 0.0);
        fz_.assign(f_.size(), 0.0);
        fxz_.assign(f_.size(), 0.0);
        // derivatives scaled by the grid steps
        for (std::size_t i = 0; i < nx_; ++i) {
            for (std::size_t j = 0; j < nz_; ++j) {
                fx_[i * nz_ + j] = derivative_(f_, i, j, /*alongX=*/true);
                fz_[i * nz_ + j] = derivative_(f_, i, j, /*alongX=*/false);
            }
        }
        for (std::size_t i = 0; i < nx_; ++i) {
            for (std::size_t j = 0; j < nz_; ++j) {
                fxz_[i * nz_ + j] = derivative_(fx_, i, j, /*alongX=*/false);
            }
        }
    }

    template <class Evaluation>
    Evaluation eval(const Evaluation& x, const Evaluation& z) const
    {
        const double xv = MathToolbox<Evaluation>::scalarValue(x);
        const double zv = MathToolbox<Evaluation>::scalarValue(z);
        const long i = std::clamp(static_cast<long>(std::floor((xv - x0_) / dx_)), 0L, static_cast<long>(nx_) - 2);
        const long j = std::clamp(static_cast<long>(std::floor((zv - z0_) / dz_)), 0L, static_cast<long>(nz_) - 2);
        const Evaluation sx = (x - (x0_ + static_cast<double>(i) * dx_)) / dx_;
        const Evaluation sz = (z - (z0_ + static_cast<double>(j) * dz_)) / dz_;
        Evaluation x00, x10, x01, x11, z00, z10, z01, z11;
        hermiteBasis(sx, x00, x10, x01, x11);
        hermiteBasis(sz, z00, z10, z01, z11);

        Evaluation result = 0.0;
        for (int a = 0; a < 2; ++a) {
            const Evaluation& Hx0 = a == 0 ? x00 : x01;   // value basis
            const Evaluation& Hx1 = a == 0 ? x10 : x11;   // slope basis
            for (int b = 0; b < 2; ++b) {
                const Evaluation& Hz0 = b == 0 ? z00 : z01;
                const Evaluation& Hz1 = b == 0 ? z10 : z11;
                const std::size_t k = static_cast<std::size_t>(i + a) * nz_ + static_cast<std::size_t>(j + b);
                result += f_[k] * Hx0 * Hz0 + fx_[k] * Hx1 * Hz0 + fz_[k] * Hx0 * Hz1 + fxz_[k] * Hx1 * Hz1;
            }
        }
        return result;
    }

private:
    // derivative per grid step along x (i) or z (j), second order, one-sided at the edges
    double derivative_(const std::vector<double>& a, std::size_t i, std::size_t j, bool alongX) const
    {
        const std::size_t n = alongX ? nx_ : nz_;
        const std::size_t k = alongX ? i : j;
        const auto v = [&](std::size_t m) { return alongX ? a[m * nz_ + j] : a[i * nz_ + m]; };
        if (k == 0) {
            return 0.5 * (-3.0 * v(0) + 4.0 * v(1) - v(2));
        }
        if (k == n - 1) {
            return 0.5 * (3.0 * v(n - 1) - 4.0 * v(n - 2) + v(n - 3));
        }
        return 0.5 * (v(k + 1) - v(k - 1));
    }

    double x0_{0.0}, dx_{1.0}, z0_{0.0}, dz_{1.0};
    std::size_t nx_{0}, nz_{0};
    std::vector<double> f_, fx_, fz_, fxz_;
};

} // namespace Opm

#endif
