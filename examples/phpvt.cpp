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
 * \brief Standalone program for the properties of pure water/steam and pure CO2 as they are
 *        used by the pressure-enthalpy models (flow_steam, flow_co2store): the same providers
 *        as the simulators, evaluated at one state.
 */
#include "config.h"

#include <opm/material/components/CO2PH.hpp>
#include <opm/material/components/H2O.hpp>
#include <opm/material/constraintsolvers/SteamPressureEnthalpyProvider.hpp>
#include <opm/material/constraintsolvers/TabulatedSteamPressureEnthalpyProvider.hpp>
#include <opm/material/fluidsystems/SteamFluidSystem.hpp>

#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using Opm::SteamFluidSystem;

// The properties of a state, whatever the fluid.
struct Result
{
    int region{};                     // 0 liquid, 1 two-phase, 2 gas
    double temperature{};             // K
    double enthalpy{};                // J/kg, mixture
    double quality{};                 // gas mass fraction
    double gasSaturation{};           // gas volume fraction
    double density[2]{};              // kg/m3, [liquid, gas]
    double viscosity[2]{};            // Pa s
    double enthalpyPhase[2]{};        // J/kg
};

constexpr int liquid = 0;
constexpr int gas = 1;

// ---------------------------------------------------------------- steam

template <class Provider>
struct Steam
{
    using Water = Opm::H2O<double>;
    using Flash = Opm::WaterPHFlash<double>;

    static std::string describe() { return "water/steam, IAPWS-IF97"; }
    static double minPressure() { return Provider::minPressure(); }
    static double maxPressure() { return Provider::maxPressure(); }
    static double minEnthalpy(double p) { return Provider::minEnthalpy(p); }
    static double maxEnthalpy(double p) { return Provider::maxEnthalpy(p); }

    static double saturationTemperature(double p) { return Flash::saturationTemperature(p); }

    // enthalpy of the single-phase state at (p, T)
    static double enthalpyOfTemperature(double p, double T)
    {
        if (T > 623.15) {
            throw std::runtime_error("the temperature is above 350 C, the limit of the steam tables");
        }
        return T <= saturationTemperature(p) ? Water::liquidEnthalpy(T, p) : Water::gasEnthalpy(T, p);
    }

    // enthalpy at the given gas mass fraction on the saturation line
    static bool enthalpyOfQuality(double p, double x, double& h)
    {
        const double hl = Flash::saturatedLiquidEnthalpy(p);
        const double hg = Flash::saturatedVaporEnthalpy(p);
        h = hl + x * (hg - hl);
        return true;
    }

    static Result solve(double p, double h)
    {
        const auto s = Provider::template solve<double>(p, h);
        using FS = SteamFluidSystem<double>;
        Result r;
        r.region = s.regionId();
        r.temperature = s.temperature();
        r.enthalpy = h;
        r.quality = s.steamQuality();
        r.gasSaturation = s.saturation(FS::gasPhaseIdx);
        r.density[liquid] = s.density(FS::waterPhaseIdx);
        r.density[gas] = s.density(FS::gasPhaseIdx);
        r.viscosity[liquid] = s.viscosity(FS::waterPhaseIdx);
        r.viscosity[gas] = s.viscosity(FS::gasPhaseIdx);
        r.enthalpyPhase[liquid] = s.enthalpy(FS::waterPhaseIdx);
        r.enthalpyPhase[gas] = s.enthalpy(FS::gasPhaseIdx);
        return r;
    }
};

// ---------------------------------------------------------------- CO2

struct Co2
{
    using PH = Opm::CO2PH<double>;
    using Tables = Opm::CO2PHTables;

    static std::string describe() { return "CO2, Span-Wagner (p-h tables)"; }
    static double minPressure() { return PH::minPressure(); }
    static double maxPressure() { return PH::maxPressure(); }
    static double minEnthalpy(double) { return PH::minEnthalpy(); }
    static double maxEnthalpy(double) { return PH::maxEnthalpy(); }

    static double saturationTemperature(double p)
    {
        const auto& t = Tables::instance();
        return t.hasDome(p) ? t.saturationTemperature(p) : std::numeric_limits<double>::quiet_NaN();
    }

    static double enthalpyOfTemperature(double p, double T)
    {
        return PH::enthalpyAtTemperature(p, T, /*lowest=*/true);
    }

    static bool enthalpyOfQuality(double p, double x, double& h)
    {
        const auto& t = Tables::instance();
        if (!t.hasDome(p)) {
            return false;
        }
        const double hl = t.saturatedLiquidEnthalpy(p);
        const double hg = t.saturatedVaporEnthalpy(p);
        h = hl + x * (hg - hl);
        return true;
    }

    static Result solve(double p, double h)
    {
        const auto s = PH::solve<double>(p, h);
        Result r;
        r.region = s.region;
        r.temperature = s.temperature;
        r.enthalpy = h;
        r.quality = s.quality;
        r.gasSaturation = 1.0 - s.liquidVolumeFraction;
        r.density[liquid] = s.densityLiquid;
        r.density[gas] = s.densityVapor;
        r.viscosity[liquid] = s.viscosityLiquid;
        r.viscosity[gas] = s.viscosityVapor;
        r.enthalpyPhase[liquid] = s.enthalpyLiquid;
        r.enthalpyPhase[gas] = s.enthalpyVapor;
        return r;
    }
};

// ---------------------------------------------------------------- driver

void usage()
{
    std::cout <<
        "USAGE:\n"
        "phpvt <fluid> <prop> <phase> <p> <T> [OPTIONS]\n"
        "phpvt <fluid> <prop> <phase> <p> --h=<enthalpy> [OPTIONS]\n"
        "phpvt <fluid> <prop> <phase> <p> --x=<quality> [OPTIONS]\n"
        "fluid = {steam, co2}\n"
        "prop  = {density, viscosity, enthalpy, temperature, quality, saturation, region, Tsat, all}\n"
        "phase = {liquid, gas}  (steam: water is liquid; for temperature, quality, saturation, region,\n"
        "        Tsat and all the phase is not used, but must be given, for instance 'mix')\n"
        "p: pressure in bar\n"
        "T: temperature in celsius. The state is the single-phase fluid at (p, T): liquid below the\n"
        "   saturation temperature at p, gas above; give --h or --x for a state inside the two-phase region\n"
        "OPTIONS:\n"
        "--h=<kJ/kg>  specific enthalpy instead of the temperature\n"
        "--x=<0..1>   gas mass fraction on the saturation line instead of the temperature\n"
        "--raw        steam only: the raw IAPWS-IF97 flash instead of the tables of the simulator\n"
        "--help       print this help and exit\n"
        "OUTPUT: a single number (SI units: kg/m3, Pa s, J/kg, celsius, mass fraction, volume fraction);\n"
        "region is 0 (liquid), 1 (two-phase) or 2 (gas). 'all' prints every property of the state.\n"
        "DESCRIPTION:\n"
        "phpvt evaluates the pressure-enthalpy flash of pure water (flow_steam) or pure CO2 (flow_co2store):\n"
        "the same code as the simulators use, so the numbers are those of a cell with this pressure and\n"
        "enthalpy. The enthalpy of CO2 is 0 at 288.71 K and 1 atm (CO2Tables); the enthalpy of water follows IAPWS-IF97.\n"
        "In the two-phase region the density, viscosity and enthalpy of a phase are those on the saturation line.\n"
        "The temperature of a single-phase state is the result of the flash, not the input.\n";
}

template <class Fluid>
int run(const std::string& prop, const std::string& phase, double p, bool haveT, double T,
        bool haveH, double h, bool haveX, double x)
{
    if (!(p >= Fluid::minPressure() && p <= Fluid::maxPressure())) {
        throw std::runtime_error("pressure " + std::to_string(p / 1e5) + " bar is outside the range " +
                                 std::to_string(Fluid::minPressure() / 1e5) + " - " +
                                 std::to_string(Fluid::maxPressure() / 1e5) + " bar of the " + Fluid::describe() +
                                 " tables");
    }

    if (haveX) {
        if (!(x >= 0.0 && x <= 1.0)) {
            throw std::runtime_error("the quality must be between 0 and 1");
        }
        if (!Fluid::enthalpyOfQuality(p, x, h)) {
            throw std::runtime_error("there is no saturation line at this pressure (above the critical pressure, "
                                     "or below the saturation data of the tables)");
        }
    }
    else if (haveT) {
        h = Fluid::enthalpyOfTemperature(p, T);
    }
    if (!(h >= Fluid::minEnthalpy(p) && h <= Fluid::maxEnthalpy(p))) {
        throw std::runtime_error("the state is outside the range of the tables: enthalpy " + std::to_string(h / 1e3) +
                                 " kJ/kg at " + std::to_string(p / 1e5) + " bar, the range is " +
                                 std::to_string(Fluid::minEnthalpy(p) / 1e3) + " - " +
                                 std::to_string(Fluid::maxEnthalpy(p) / 1e3) + " kJ/kg");
    }

    const Result r = Fluid::solve(p, h);

    int ph = -1;
    if (phase == "liquid" || phase == "water") {
        ph = liquid;
    }
    else if (phase == "gas" || phase == "steam" || phase == "CO2" || phase == "vapor") {
        ph = gas;
    }
    const auto needPhase = [&]() {
        if (ph < 0) {
            throw std::runtime_error("phase " + phase + " not recognized. Use either liquid or gas");
        }
    };

    std::cout << std::setprecision(15);
    if (prop == "density") {
        needPhase();
        std::cout << r.density[ph] << std::endl;
    }
    else if (prop == "viscosity") {
        needPhase();
        std::cout << r.viscosity[ph] << std::endl;
    }
    else if (prop == "enthalpy") {
        if (ph < 0) {
            std::cout << r.enthalpy << std::endl;   // the mixture
        }
        else {
            std::cout << r.enthalpyPhase[ph] << std::endl;
        }
    }
    else if (prop == "temperature") {
        std::cout << r.temperature - 273.15 << std::endl;
    }
    else if (prop == "quality") {
        std::cout << r.quality << std::endl;
    }
    else if (prop == "saturation") {
        std::cout << (ph == liquid ? 1.0 - r.gasSaturation : r.gasSaturation) << std::endl;
    }
    else if (prop == "region") {
        std::cout << r.region << std::endl;
    }
    else if (prop == "Tsat") {
        std::cout << Fluid::saturationTemperature(p) - 273.15 << std::endl;
    }
    else if (prop == "all") {
        static const char* regionName[] = {"liquid", "two-phase", "gas"};
        std::cout << std::setprecision(10);
        std::cout << "fluid                  " << Fluid::describe() << "\n"
                  << "pressure         [bar] " << p / 1e5 << "\n"
                  << "enthalpy        [J/kg] " << r.enthalpy << "\n"
                  << "temperature        [C] " << r.temperature - 273.15 << "\n"
                  << "region                 " << r.region << " (" << regionName[r.region] << ")\n"
                  << "gas mass fraction  [-] " << r.quality << "\n"
                  << "gas saturation     [-] " << r.gasSaturation << "\n"
                  << "liquid density [kg/m3] " << r.density[liquid] << "\n"
                  << "gas density    [kg/m3] " << r.density[gas] << "\n"
                  << "liquid viscosity [Pas] " << r.viscosity[liquid] << "\n"
                  << "gas viscosity    [Pas] " << r.viscosity[gas] << "\n"
                  << "liquid enthalpy [J/kg] " << r.enthalpyPhase[liquid] << "\n"
                  << "gas enthalpy    [J/kg] " << r.enthalpyPhase[gas] << "\n";
        const double Tsat = Fluid::saturationTemperature(p);
        if (Tsat == Tsat) {
            std::cout << "saturation temperature [C] " << Tsat - 273.15 << "\n";
        }
    }
    else {
        throw std::runtime_error("prop " + prop + " not recognized. Use either density, viscosity, enthalpy, "
                                 "temperature, quality, saturation, region, Tsat or all");
    }
    return EXIT_SUCCESS;
}

} // anonymous namespace

int main(int argc, char** argv)
{
    std::vector<std::string> args;
    bool raw = false;
    bool haveH = false;
    bool haveX = false;
    double h = 0.0;
    double x = 0.0;
    bool help = false;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--help" || a == "-h") {
            help = true;
        }
        else if (a == "--raw") {
            raw = true;
        }
        else if (a.rfind("--h=", 0) == 0) {
            haveH = true;
            h = std::atof(a.c_str() + 4) * 1e3;
        }
        else if (a.rfind("--x=", 0) == 0) {
            haveX = true;
            x = std::atof(a.c_str() + 4);
        }
        else {
            args.push_back(a);
        }
    }

    const bool haveT = args.size() > 4;
    if (help || args.size() < 4 || (haveT + haveH + haveX) != 1) {
        usage();
        return help ? EXIT_SUCCESS : EXIT_FAILURE;
    }

    try {
        const std::string fluid = args[0];
        const std::string prop = args[1];
        const std::string phase = args[2];
        const double p = std::atof(args[3].c_str()) * 1e5;
        const double T = haveT ? std::atof(args[4].c_str()) + 273.15 : 0.0;

        if (fluid == "steam") {
            if (raw) {
                return run<Steam<Opm::SteamPressureEnthalpyProvider<double>>>(prop, phase, p, haveT, T, haveH, h, haveX, x);
            }
            return run<Steam<Opm::TabulatedSteamPressureEnthalpyProvider<double>>>(prop, phase, p, haveT, T, haveH, h, haveX, x);
        }
        if (fluid == "co2") {
            if (raw) {
                throw std::runtime_error("--raw is for steam only: CO2 is always evaluated from its tables");
            }
            return run<Co2>(prop, phase, p, haveT, T, haveH, h, haveX, x);
        }
        throw std::runtime_error("fluid " + fluid + " not recognized. Use either steam or co2");
    }
    catch (const std::exception& e) {
        std::cerr << "phpvt: " << e.what() << std::endl;
        return EXIT_FAILURE;
    }
}
