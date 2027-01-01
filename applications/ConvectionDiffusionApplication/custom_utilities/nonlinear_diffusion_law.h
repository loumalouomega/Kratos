// KRATOS ___ ___  _  ___   __   ___ ___ ___ ___
//       / __/ _ \| \| \ \ / /__|   \_ _| __| __|
//      | (_| (_) | .` |\ V /___| |) | || _|| _|
//       \___\___/|_|\_| \_/    |___/___|_| |_|  APPLICATION
//
//  License: BSD License
//                   Kratos default license: kratos/license.txt
//

#pragma once

// System includes
#include <memory>
#include <string>

// Project includes
#include "includes/properties.h"
#include "includes/variables.h"

namespace Kratos
{

/**
 * @class NonlinearDiffusionLaw
 * @ingroup ConvectionDiffusionApplication
 * @brief Material of NonlinearHeatElement: the amount b(u) stored by unit of volume and the coefficient k(u, T) of the flux -k grad u
 * @details The property DIFFUSION_LAW chooses the law. All of them read their parameters from the properties and do not have a state.
 *
 * "enthalpy", the default one, for the heat equation. The storage is the enthalpy by unit of volume
 *     - with the table (unknown, ENTHALPY) in the properties, this table
 *     - if not, DENSITY (c (T) + LATENT_HEAT f_l), with the integral of SPECIFIC_HEAT, constant or a table. The liquid fraction f_l grows linearly from MELT_TEMPERATURE_1 to MELT_TEMPERATURE_2
 *   and CONDUCTIVITY is constant or a table. The tables have constant values out of their range, except the one of the enthalpy, which keeps its slopes.
 *
 * The laws for the drying of concrete. The unknown is the water content C, in mass by unit of volume, which is also the storage
 *     - "granger": D = a exp(b C) f(T), with a = DRYING_DIFFUSIVITY and b = DRYING_EXPONENT (Granger, Comportement differe du beton dans les enceintes de centrales nucleaires, 1995)
 *     - "bazant": D = D_1 (al + (1 - al) / (1 + ((1 - h) / (1 - h_c))^n)) f(T), with D_1 = DRYING_DIFFUSIVITY, al = DRYING_DIFFUSIVITY_RATIO, h_c = DRYING_CRITICAL_HUMIDITY and n = DRYING_EXPONENT (Bazant and Najjar, Nonlinear water
 *       diffusion in nonsaturated concrete, Materials and Structures 5, 1972). The humidity h(C) comes from the sorption curve
 *     - "capillary": D = D_l + D_v, with the flow of the liquid by the capillary pressure, with INTRINSIC_PERMEABILITY and the relative permeability of van Genuchten and Mualem, and the diffusion of the vapour, with the factor of Millington and
 *       Quirk n^a (1 - S)^b (VAPOUR_POROSITY_EXPONENT, 4/3, and VAPOUR_SATURATION_EXPONENT, 10/3). It needs the sorption curve of van Genuchten and SI units with kelvin
 *     - f(T) = (T / T_0) exp(-Q/R (1 / T - 1 / T_0)), with DRYING_ACTIVATION_TEMPERATURE = Q / R and REFERENCE_TEMPERATURE, in kelvin. The temperature is the nodal TEMPERATURE. Without an activation temperature the factor is 1
 *
 * The sorption curve h(C): the table (unknown, RELATIVE_HUMIDITY), or the one of van Genuchten (A closed-form equation for predicting the hydraulic conductivity of unsaturated soils, Soil Science Society of America Journal 44, 1980) with the
 * law of Kelvin, h = exp(-p_c M / (rho_w R T)), p_c = CAPILLARY_PRESSURE_SCALE (S^(-1/m) - 1)^(1 - m), m = CAPILLARY_EXPONENT and S = C / (POROSITY rho_w)
 */
class KRATOS_API(CONVECTION_DIFFUSION_APPLICATION) NonlinearDiffusionLaw
{
public:
    /// A value and its derivative with respect to the unknown
    struct Result
    {
        double Value = 0.0;
        double Derivative = 0.0;
    };

    virtual ~NonlinearDiffusionLaw() = default;

    /// The law of these properties. It is shared by all the elements
    static const NonlinearDiffusionLaw& Get(const Properties& rProperties);

    /// The amount by unit of volume: enthalpy or water
    virtual Result CalculateStorage(
        const double Unknown,
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties) const;

    virtual Result CalculateDiffusivity(
        const double Unknown,
        const double Temperature,
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties) const = 0;

    virtual int Check(
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties) const = 0;

    /// The sorption curve, for the laws of drying
    static Result CalculateHumidity(
        const double WaterContent,
        const double Temperature,
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties);

    static bool HasSorptionCurve(
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties);

    static void CheckSorptionCurve(
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties);

    /// Temperature of the laws of drying without a nodal one: REFERENCE_TEMPERATURE, or 293.15
    static double GetReferenceTemperature(const Properties& rProperties);
};

} // namespace Kratos
