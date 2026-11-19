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
 * \brief Fluid system for CO2 storage with enthalpy as a primary variable: brine and CO2 in
 *        three phases (brine, liquid CO2, gas CO2) and two components (brine and CO2).
 *
 * Phase slots: oil = liquid CO2, gas = gas-like CO2, water = the aqueous phase (brine with dissolved
 * CO2). The components are the same as in Opm::BrineCO2FluidSystem: brine (water with the salinity
 * of the CO2 tables, 0.1) and CO2.
 *
 * The aqueous phase properties (density with dissolved CO2, enthalpy including the heat of
 * dissolution, viscosity), the mutual solubility (CO2 in brine and water in the CO2-rich phase,
 * from Opm::BinaryCoeff::Brine_CO2) and the enthalpy of water vapour are those of
 * Opm::BrineCO2FluidSystem and are functions of pressure and temperature. The CO2 properties are not
 * part of this class: they come from the pressure-enthalpy tables, see Opm::CO2PH.
 * All compositions here are mass fractions, so that densities and enthalpies are per mass.
 *
 * Known limitation (inherited from the correlations of Opm::BrineCO2FluidSystem): the solubility
 * correlation reads the density of CO2 from the (T,p) tables, which are discontinuous across the
 * saturation line of CO2, so the water content of the CO2-rich phase jumps by a factor of 2-3
 * there (about 0.1 % of the mass of that phase).
 */
#ifndef OPM_CO2_STORE_FLUID_SYSTEM_HPP
#define OPM_CO2_STORE_FLUID_SYSTEM_HPP

#include <opm/common/utility/SaltArray.hpp>

#include <opm/material/common/MathToolbox.hpp>
#include <opm/material/components/CO2Tables.hpp>
#include <opm/material/components/H2O.hpp>
#include <opm/material/densead/Math.hpp>
#include <opm/material/fluidsystems/BaseFluidSystem.hpp>
#include <opm/material/fluidsystems/BrineCO2FluidSystem.hpp>
#include <opm/material/fluidsystems/NullParameterCache.hpp>

#include <mutex>
#include <string_view>

namespace Opm {

class EclipseState;
class Schedule;

template <class Scalar>
class Co2StoreFluidSystem : public BaseFluidSystem<Scalar, Co2StoreFluidSystem<Scalar>>
{
    using BrineCo2 = BrineCO2FluidSystem<Scalar>;
    using Brine = typename BrineCo2::Brine;
    using CO2 = typename BrineCo2::CO2;
    using BinaryCoeffBrineCO2 = typename BrineCo2::BinaryCoeffBrineCO2;

public:
    static constexpr bool waterEnabled = true;
    static constexpr int numPhases = 3;
    static constexpr int numComponents = 2;

    static constexpr int oilPhaseIdx = 0;     //!< liquid CO2
    static constexpr int gasPhaseIdx = 1;     //!< gas-like CO2
    static constexpr int waterPhaseIdx = 2;   //!< brine with dissolved CO2

    static constexpr int BrineIdx = BrineCo2::BrineIdx;
    static constexpr int CO2Idx = BrineCo2::CO2Idx;

    // component indices under the names of the black-oil components that the output code uses:
    // water is brine, gas is CO2 (the liquid CO2 is a phase of the CO2 component, there is no oil component)
    static constexpr int waterCompIdx = BrineIdx;
    static constexpr int gasCompIdx = CO2Idx;
    static constexpr int oilCompIdx = -1;

    //! reference ("surface") conditions, as in the black-oil fluid system
    static constexpr Scalar surfaceTemperature = 288.71;  // 15.56 C
    static constexpr Scalar surfacePressure = 101325.0;

    template <class ValueType>
    using ParameterCache = NullParameterCache<ValueType>;

    static void initFromState(const EclipseState&, const Schedule&) { init(); }

    /*!
     * \brief Initializes the tabulated components of the brine properties for the temperature
     *        and pressure ranges of the model. Called once, further calls do nothing.
     */
    static void init()
    {
        static std::once_flag flag;
        std::call_once(flag, [] {
            BrineCo2::init(/*tempMin=*/273.15, /*tempMax=*/450.0, /*nTemp=*/120,
                           /*pressMin=*/1.0e5, /*pressMax=*/1.0e8, /*nPress=*/300);
        });
    }

    static bool phaseIsActive(unsigned) { return true; }

    static std::string_view phaseName(unsigned phaseIdx)
    {
        switch (phaseIdx) {
        case oilPhaseIdx: return "liquid CO2";
        case gasPhaseIdx: return "gas CO2";
        default: return "brine";
        }
    }

    static std::string_view componentName(unsigned compIdx) { return BrineCo2::componentName(compIdx); }

    //! molar mass [kg/mol]
    static Scalar molarMass(unsigned compIdx) { return BrineCo2::molarMass(compIdx); }

    // no black-oil style dissolution parameters
    static bool enableDissolvedGas() { return false; }
    static bool enableDissolvedGasInWater() { return false; }
    static bool enableVaporizedOil() { return false; }
    static bool enableVaporizedWater() { return false; }

    static bool isLiquid(unsigned phaseIdx) { return phaseIdx != gasPhaseIdx; }
    static bool isCompressible(unsigned) { return true; }
    static bool isIdealMixture(unsigned) { return false; }
    static bool isIdealGas(unsigned) { return false; }

    // --- composition conversions ---

    //! mass fraction of CO2 from its mole fraction in a phase of brine and CO2
    template <class Evaluation>
    static Evaluation massFractionCO2(const Evaluation& moleFractionCO2)
    {
        const Scalar mCO2 = molarMass(CO2Idx), mBrine = molarMass(BrineIdx);
        return moleFractionCO2 * mCO2 / (moleFractionCO2 * mCO2 + (1.0 - moleFractionCO2) * mBrine);
    }

    //! mole fraction of CO2 from its mass fraction in a phase of brine and CO2
    template <class Evaluation>
    static Evaluation moleFractionCO2(const Evaluation& massFractionCO2)
    {
        const Scalar mCO2 = molarMass(CO2Idx), mBrine = molarMass(BrineIdx);
        return (massFractionCO2 / mCO2) / (massFractionCO2 / mCO2 + (1.0 - massFractionCO2) / mBrine);
    }

    // --- mutual solubility ---

    /*!
     * \brief Mass fraction of CO2 in the aqueous phase and of brine (water) in the CO2-rich phase
     *        when the two phases are in equilibrium at temperature T and pressure p.
     */
    template <class Evaluation>
    static void equilibriumMassFractions(const Evaluation& T, const Evaluation& p,
                                         Evaluation& XCO2aqueous, Evaluation& XBrineGas)
    {
        init();
        // the (T,p) tables of CO2 that the correlations read end at 280 K and 400 K; iterates and states at the
        // ends of the temperature range of a model must not fall off them by round-off
        const Evaluation Tc = min(max(T, Evaluation(280.0)), Evaluation(400.0));
        // Activity model for the salt-out effect, as in BrineCO2FluidSystem
        constexpr int activityModel = 3;
        SaltArray<Evaluation, SaltMassFraction> salinityArray;
        const Scalar salinity = CO2::brineSalinity;
        const Scalar mNa = saltMolarMass<Scalar>(SaltIndex::NA);
        const Scalar mCl = saltMolarMass<Scalar>(SaltIndex::CL);
        const Scalar mNaCl = mNa + mCl;
        salinityArray[SaltIndex::NA] = (mNa / mNaCl) * Evaluation(salinity);
        salinityArray[SaltIndex::CL] = (mCl / mNaCl) * Evaluation(salinity);

        Evaluation xlCO2, xgH2O;
        BinaryCoeffBrineCO2::calculateMoleFractions(co2Tables(), Tc, p, salinityArray,
                                                    /*knownPhaseIdx=*/-1, xlCO2, xgH2O, activityModel);
        xlCO2 = max(0.0, min(1.0, xlCO2));
        xgH2O = max(0.0, min(1.0, xgH2O));

        XCO2aqueous = massFractionCO2(xlCO2);
        XBrineGas = 1.0 - massFractionCO2(1.0 - xgH2O);
    }

    // --- aqueous phase ---

    //! density [kg/m3] of the aqueous phase with the CO2 mass fraction XCO2
    template <class Evaluation>
    static Evaluation aqueousDensity(const Evaluation& T, const Evaluation& p, const Evaluation& XCO2)
    {
        init();
        const AqueousState<Evaluation> fs(T, p, XCO2);
        typename BrineCo2::template ParameterCache<Evaluation> cache;
        return BrineCo2::density(fs, cache, BrineCo2::liquidPhaseIdx);
    }

    //! enthalpy [J/kg] of the aqueous phase with the CO2 mass fraction XCO2 (includes the heat of dissolution)
    template <class Evaluation>
    static Evaluation aqueousEnthalpy(const Evaluation& T, const Evaluation& p, const Evaluation& XCO2)
    {
        init();
        // the dissolution term reads the (T,p) tables of CO2, which end at 280 K and 400 K
        const AqueousState<Evaluation> fs(min(max(T, Evaluation(280.0)), Evaluation(400.0)), p, XCO2);
        typename BrineCo2::template ParameterCache<Evaluation> cache;
        return BrineCo2::enthalpy(fs, cache, BrineCo2::liquidPhaseIdx);
    }

    //! viscosity [Pa s] of the aqueous phase (pure brine)
    template <class Evaluation>
    static Evaluation aqueousViscosity(const Evaluation& T, const Evaluation& p)
    {
        init();
        const AqueousState<Evaluation> fs(T, p, Evaluation(0.0));
        typename BrineCo2::template ParameterCache<Evaluation> cache;
        return BrineCo2::viscosity(fs, cache, BrineCo2::liquidPhaseIdx);
    }

    /*!
     * \brief Enthalpy [J/kg] of the water (brine) component in the CO2-rich phase: water vapour at
     *        temperature T, evaluated at min(p, psat(T)).
     *
     * The water in the CO2-rich phase is at its partial pressure, far below the total pressure. The
     * steam tables cannot be evaluated at the total pressure (the extrapolation of the vapour
     * region to p = 15 MPa at 300 K gives -5 MJ/kg), and for the vapour the pressure dependence of the
     * enthalpy is weak. The result includes the latent heat of evaporation of water.
     */
    template <class Evaluation>
    static Evaluation waterVaporEnthalpy(const Evaluation& T, const Evaluation& p)
    {
        init();
        const Evaluation pSat = H2O<Scalar>::vaporPressure(T);
        return H2O<Scalar>::gasEnthalpy(T, min(p, pSat));
    }

    //! the (T,p) tables of CO2 that the solubility correlations use
    static const CO2Tables<double>& co2Tables()
    {
        static CO2Tables<double> tables;
        return tables;
    }

private:
    // The aqueous phase of BrineCO2FluidSystem as a fluid state with a given temperature,
    // pressure and CO2 mass fraction.
    template <class Evaluation>
    class AqueousState
    {
    public:
        using ValueType = Evaluation;

        AqueousState(const Evaluation& T, const Evaluation& p, const Evaluation& XCO2)
            : T_(T), p_(p), XCO2_(XCO2), xCO2_(moleFractionCO2(XCO2))
        {}

        const Evaluation& temperature(unsigned) const { return T_; }
        const Evaluation& pressure(unsigned) const { return p_; }
        Evaluation massFraction(unsigned, unsigned compIdx) const
        { return compIdx == CO2Idx ? XCO2_ : 1.0 - XCO2_; }
        Evaluation moleFraction(unsigned, unsigned compIdx) const
        { return compIdx == CO2Idx ? xCO2_ : 1.0 - xCO2_; }

    private:
        Evaluation T_, p_, XCO2_, xCO2_;
    };
};

} // namespace Opm

#endif
