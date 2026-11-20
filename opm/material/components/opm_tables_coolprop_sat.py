#!/usr/bin/env python3
# Copyright 2026 NORCE Research AS
#
# This file is part of the Open Porous Media project (OPM).
# OPM is free software: you can redistribute it and/or modify it under the terms of the
# GNU General Public License as published by the Free Software Foundation, either
# version 2 of the License, or (at your option) any later version.
"""
Generates the vapour-liquid saturation data of a pure fluid (default CO2) for the
pressure-enthalpy tables, with CoolProp (https://doi.org/10.1021/ie4033999):

  Tsat, hl, hv (saturated liquid and vapour enthalpy), rho_l, rho_v

as functions of the pressure, in the same reference state as the p-h tables
(h = 0 at 288.71 K and 0.101325 MPa by default, see opm_tables_coolprop_ph.py).

The data is tabulated on a grid that is uniform in q = (p_c - p)^(1/3), not in p. The
densities and enthalpies of the saturated phases have an infinite slope in p at the critical
point, and the cube root removes that singularity: with 200 points between 3.9 MPa and
p_c - 2 kPa the cubic Hermite interpolation reproduces CoolProp to 1e-7 relative in T and
density and to 0.05 J/kg in the enthalpies (a grid uniform in p needs more than 400 points
for 1e-2).  The points are stored by increasing pressure, i.e. by decreasing q.

Usage:
  python3 opm_tables_coolprop_sat.py -p1 3.9e6 -dpc 2000 -n 200 -tref 288.71 -pref 101325 -c CO2 \
      > co2tables_sat.inc

Note: CoolProp.set_reference_state takes the MOLAR density and the MOLAR enthalpy and entropy.
"""
import argparse
import sys

import numpy as np
from CoolProp.CoolProp import PropsSI, set_reference_state


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-c', default='CO2', help='fluid')
    parser.add_argument('-p1', type=float, default=3.9e6, help='lowest pressure [Pa]')
    parser.add_argument('-dpc', type=float, default=2000.0, help='distance of the last point to the critical pressure [Pa]')
    parser.add_argument('-n', type=int, default=200, help='number of points')
    parser.add_argument('-tref', type=float, default=288.71, help='reference temperature [K]')
    parser.add_argument('-pref', type=float, default=101325.0, help='reference pressure [Pa]')
    args = parser.parse_args()

    fluid = args.c
    set_reference_state(fluid, args.tref, PropsSI('Dmolar', 'T', args.tref, 'P', args.pref, fluid), 0.0, 0.0)
    pc = PropsSI('pcrit', fluid)
    tc = PropsSI('Tcrit', fluid)

    q = np.linspace((pc - args.p1) ** (1.0 / 3.0), (args.dpc) ** (1.0 / 3.0), args.n)
    p = pc - q ** 3

    data = {
        'Tsat': [PropsSI('T', 'P', x, 'Q', 0, fluid) for x in p],
        'hl': [PropsSI('H', 'P', x, 'Q', 0, fluid) for x in p],
        'hv': [PropsSI('H', 'P', x, 'Q', 1, fluid) for x in p],
        'rhoL': [PropsSI('D', 'P', x, 'Q', 0, fluid) for x in p],
        'rhoV': [PropsSI('D', 'P', x, 'Q', 1, fluid) for x in p],
    }

    out = sys.stdout
    out.write('#ifndef CO2TABLES_SAT_INC\n#define CO2TABLES_SAT_INC\n\n')
    out.write('/* The data has been calculated using the CoolProp Python package https://doi.org/10.1021/ie4033999.\n')
    out.write('*\n* THIS AN AUTO-GENERATED FILE! DO NOT EDIT IT!\n*\n')
    out.write('* Bell, Ian H. and Wronski, Jorrit and Quoilin, Sylvain and Lemort, Vincent\n')
    out.write('* Pure and Pseudo-pure Fluid Thermophysical Property Evaluation and\n')
    out.write('* the Open-Source Thermophysical Property Library CoolProp\n')
    out.write('* Industrial & Engineering Chemistry Research, 53(6), 2014\n* DOI: 10.1021/ie4033999\n*\n')
    out.write('* Saturation data (vapour-liquid equilibrium) of %s for the p-h tables:\n' % fluid)
    out.write('* temperature [K], saturated liquid and vapour enthalpy [J/kg], saturated liquid and vapour density [kg/m3]\n')
    out.write('* Reference temperature and pressure: %.2f K and %.6f MPa (h = 0, s = 0)\n' % (args.tref, args.pref / 1e6))
    out.write('* Pressure range: %.6f MPa to %.6f MPa, using %d points uniform in q = (p_c - p)^(1/3),\n'
              % (args.p1 / 1e6, p[-1] / 1e6, args.n))
    out.write('* stored by increasing pressure (decreasing q). Critical pressure %.1f Pa, temperature %.4f K.\n*\n' % (pc, tc))
    out.write('* Generated using opm_tables_coolprop_sat.py like this:\n*\n')
    out.write('* >> python3 opm_tables_coolprop_sat.py -p1 %g -dpc %g -n %d -tref %g -pref %g -c %s\n*/\n'
              % (args.p1, args.dpc, args.n, args.tref, args.pref, fluid))
    out.write('// Fill in the data for a struct like this:\n')
    out.write('//struct Opm::co2SaturationTraits { static const int numQ; qMin, qMax, criticalPressure, ... }\n\n')
    out.write('inline const char* Opm::co2SaturationTraits::name = "%s";\n' % fluid)
    out.write('inline const double Opm::co2SaturationTraits::criticalPressure = %.15e;\n' % pc)
    out.write('inline const double Opm::co2SaturationTraits::criticalTemperature = %.15e;\n' % tc)
    out.write('inline const double Opm::co2SaturationTraits::qMin = %.15e;\n' % q[0])
    out.write('inline const double Opm::co2SaturationTraits::qMax = %.15e;\n' % q[-1])
    for name, vals in data.items():
        out.write('inline const double Opm::co2SaturationTraits::%s[%d] = {\n' % (name, args.n))
        for k in range(0, args.n, 4):
            out.write('    ' + ', '.join('%.15e' % v for v in vals[k:k + 4]) + ',\n')
        out.write('};\n')
    out.write('\n#endif\n')


if __name__ == '__main__':
    main()
