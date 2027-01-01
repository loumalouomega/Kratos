// KRATOS ___ ___  _  ___   __   ___ ___ ___ ___
//       / __/ _ \| \| \ \ / /__|   \_ _| __| __|
//      | (_| (_) | .` |\ V /___| |) | || _|| _|
//       \___\___/|_|\_| \_/    |___/___|_| |_|  APPLICATION
//
//  License: BSD License
//                   Kratos default license: kratos/license.txt
//

// System includes
#include <algorithm>
#include <cmath>
#include <complex>
#include <unordered_map>

// Project includes
#include "includes/mat_variables.h"

// Application includes
#include "convection_diffusion_application_variables.h"
#include "custom_utilities/nonlinear_diffusion_law.h"

namespace Kratos
{

namespace
{

using Result = NonlinearDiffusionLaw::Result;
using DiffusionTable = Table<double, double>;

constexpr double WaterDensity = 1000.0, WaterMolarMass = 0.01801528, GasConstant = 8.31446;
constexpr double MinimumSaturation = 1.0e-4, MaximumSaturation = 0.9999;

/// Interpolation with constant values out of the range. Table extrapolates
Result InterpolateTable(const DiffusionTable& rTable, const double X)
{
    const auto& r_data = rTable.Data();
    KRATOS_ERROR_IF(r_data.empty()) << "A table of the properties is empty" << std::endl;
    if (X <= r_data.front().first) return {r_data.front().second[0], 0.0};
    if (X >= r_data.back().first) return {r_data.back().second[0], 0.0};
    const auto it = std::upper_bound(r_data.begin(), r_data.end(), X, [](const double Value, const auto& rRow) { return Value < rRow.first; });
    const auto& r_first = *(it - 1);
    const double slope = (it->second[0] - r_first.second[0]) / (it->first - r_first.first);
    return {r_first.second[0] + slope * (X - r_first.first), slope};
}

/// The same with the slope of the ends
Result ExtrapolateTable(const DiffusionTable& rTable, const double X)
{
    const auto& r_data = rTable.Data();
    KRATOS_ERROR_IF(r_data.size() < 2) << "The table of ENTHALPY needs two rows" << std::endl;
    auto it = std::upper_bound(r_data.begin() + 1, r_data.end() - 1, X, [](const double Value, const auto& rRow) { return Value < rRow.first; });
    const auto& r_first = *(it - 1);
    const double slope = (it->second[0] - r_first.second[0]) / (it->first - r_first.first);
    return {r_first.second[0] + slope * (X - r_first.first), slope};
}

/// Integral from the first row
Result IntegrateTable(const DiffusionTable& rTable, const double X)
{
    const auto& r_data = rTable.Data();
    const Result value = InterpolateTable(rTable, X);
    if (X <= r_data.front().first) return {value.Value * (X - r_data.front().first), value.Value};
    double integral = 0.0;
    for (std::size_t i = 1; i < r_data.size(); ++i) {
        const double end = std::min(X, r_data[i].first);
        integral += 0.5 * (r_data[i - 1].second[0] + InterpolateTable(rTable, end).Value) * (end - r_data[i - 1].first);
        if (X <= r_data[i].first) return {integral, value.Value};
    }
    return {integral + value.Value * (X - r_data.back().first), value.Value};
}

double GetOptional(const Variable<double>& rVariable, const Properties& rProperties, const double Default)
{
    return rProperties.Has(rVariable) ? rProperties[rVariable] : Default;
}

void CheckPositive(const Variable<double>& rVariable, const Properties& rProperties)
{
    KRATOS_ERROR_IF_NOT(rProperties.Has(rVariable) && rProperties[rVariable] > 0.0) << rVariable.Name() << " must be positive in the properties " << rProperties.Id() << std::endl;
}

/// Value and derivative of an analytic function, with the method of the complex step
template<class TFunction>
Result Differentiate(const TFunction& rFunction, const double X)
{
    constexpr double step = 1.0e-30;
    const double scale = std::max(std::abs(X), 1.0e-10);
    const std::complex<double> value = rFunction(std::complex<double>(X, step * scale));
    return {value.real(), value.imag() / (step * scale)};
}

/// p_c(S) of van Genuchten and -dp_c/dS
template<class T>
T CalculateCapillaryPressure(const T& rSaturation, const Properties& rProperties)
{
    const double m = rProperties[CAPILLARY_EXPONENT];
    return rProperties[CAPILLARY_PRESSURE_SCALE] * std::pow(std::pow(rSaturation, -1.0 / m) - 1.0, 1.0 - m);
}

template<class T>
T CalculateCapillarySlope(const T& rSaturation, const Properties& rProperties)
{
    const double m = rProperties[CAPILLARY_EXPONENT];
    return rProperties[CAPILLARY_PRESSURE_SCALE] * (1.0 - m) / m * std::pow(std::pow(rSaturation, -1.0 / m) - 1.0, -m) * std::pow(rSaturation, -1.0 / m - 1.0);
}

/// Saturation inside of the range of the formulas. Out of it the functions are constant
double LimitSaturation(const double WaterContent, const Properties& rProperties, double& rFactor)
{
    rFactor = 1.0 / (rProperties[POROSITY] * WaterDensity);
    const double saturation = WaterContent * rFactor;
    if (saturation <= MinimumSaturation || saturation >= MaximumSaturation) rFactor = 0.0;
    return std::clamp(saturation, MinimumSaturation, MaximumSaturation);
}

double CalculateTemperatureFactor(const double Temperature, const Properties& rProperties)
{
    if (!rProperties.Has(DRYING_ACTIVATION_TEMPERATURE)) return 1.0;
    KRATOS_ERROR_IF_NOT(Temperature > 0.0) << "The laws of drying need the temperature in kelvin, and it is " << Temperature << std::endl;
    const double reference = NonlinearDiffusionLaw::GetReferenceTemperature(rProperties);
    return Temperature / reference * std::exp(-rProperties[DRYING_ACTIVATION_TEMPERATURE] * (1.0 / Temperature - 1.0 / reference));
}

class EnthalpyLaw : public NonlinearDiffusionLaw
{
public:
    Result CalculateStorage(
        const double Unknown,
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties) const override
    {
        if (rProperties.HasTable(rUnknownVariable, ENTHALPY)) return ExtrapolateTable(rProperties.GetTable(rUnknownVariable, ENTHALPY), Unknown);

        Result enthalpy;
        if (rProperties.HasTable(rUnknownVariable, SPECIFIC_HEAT)) {
            enthalpy = IntegrateTable(rProperties.GetTable(rUnknownVariable, SPECIFIC_HEAT), Unknown);
        } else {
            enthalpy = {rProperties[SPECIFIC_HEAT] * Unknown, rProperties[SPECIFIC_HEAT]};
        }
        if (rProperties.Has(LATENT_HEAT)) {
            const double solid = rProperties[MELT_TEMPERATURE_1], interval = rProperties[MELT_TEMPERATURE_2] - solid;
            const double fraction = (Unknown - solid) / interval;
            enthalpy.Value += rProperties[LATENT_HEAT] * std::clamp(fraction, 0.0, 1.0);
            if (fraction > 0.0 && fraction < 1.0) enthalpy.Derivative += rProperties[LATENT_HEAT] / interval;
        }
        return {rProperties[DENSITY] * enthalpy.Value, rProperties[DENSITY] * enthalpy.Derivative};
    }

    Result CalculateDiffusivity(
        const double Unknown,
        const double Temperature,
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties) const override
    {
        if (rProperties.HasTable(rUnknownVariable, CONDUCTIVITY)) return InterpolateTable(rProperties.GetTable(rUnknownVariable, CONDUCTIVITY), Unknown);
        return {rProperties[CONDUCTIVITY], 0.0};
    }

    int Check(
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties) const override
    {
        if (!rProperties.HasTable(rUnknownVariable, CONDUCTIVITY)) CheckPositive(CONDUCTIVITY, rProperties);
        if (rProperties.HasTable(rUnknownVariable, ENTHALPY)) {
            const auto& r_data = rProperties.GetTable(rUnknownVariable, ENTHALPY).Data();
            for (std::size_t i = 1; i < r_data.size(); ++i) {
                KRATOS_ERROR_IF_NOT(r_data[i].second[0] > r_data[i - 1].second[0]) << "The table of ENTHALPY must be increasing in the properties " << rProperties.Id() << std::endl;
            }
        } else {
            CheckPositive(DENSITY, rProperties);
            if (!rProperties.HasTable(rUnknownVariable, SPECIFIC_HEAT)) CheckPositive(SPECIFIC_HEAT, rProperties);
            if (rProperties.Has(LATENT_HEAT)) {
                KRATOS_ERROR_IF_NOT(rProperties.Has(MELT_TEMPERATURE_1) && rProperties.Has(MELT_TEMPERATURE_2) && rProperties[MELT_TEMPERATURE_2] > rProperties[MELT_TEMPERATURE_1])
                    << "With LATENT_HEAT, MELT_TEMPERATURE_2 must be larger than MELT_TEMPERATURE_1. For a pure material use a small interval. Properties " << rProperties.Id() << std::endl;
            }
        }
        return 0;
    }
};

class GrangerLaw : public NonlinearDiffusionLaw
{
public:
    Result CalculateDiffusivity(
        const double Unknown,
        const double Temperature,
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties) const override
    {
        const double exponent = GetOptional(DRYING_EXPONENT, rProperties, 0.0);
        const double value = rProperties[DRYING_DIFFUSIVITY] * std::exp(exponent * Unknown) * CalculateTemperatureFactor(Temperature, rProperties);
        return {value, exponent * value};
    }

    int Check(
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties) const override
    {
        CheckPositive(DRYING_DIFFUSIVITY, rProperties);
        return 0;
    }
};

class BazantLaw : public NonlinearDiffusionLaw
{
public:
    Result CalculateDiffusivity(
        const double Unknown,
        const double Temperature,
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties) const override
    {
        const Result humidity = CalculateHumidity(Unknown, Temperature, rUnknownVariable, rProperties);
        const double ratio = rProperties[DRYING_DIFFUSIVITY_RATIO], exponent = rProperties[DRYING_EXPONENT], factor = rProperties[DRYING_DIFFUSIVITY] * CalculateTemperatureFactor(Temperature, rProperties);
        const double dry = std::max(1.0 - humidity.Value, 0.0) / (1.0 - rProperties[DRYING_CRITICAL_HUMIDITY]);
        const double power = std::pow(dry, exponent);
        const double derivative = dry > 0.0 ? (1.0 - ratio) / std::pow(1.0 + power, 2) * exponent * power / dry / (1.0 - rProperties[DRYING_CRITICAL_HUMIDITY]) : 0.0;
        return {factor * (ratio + (1.0 - ratio) / (1.0 + power)), factor * derivative * humidity.Derivative};
    }

    int Check(
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties) const override
    {
        for (const auto* p_variable : {&DRYING_DIFFUSIVITY, &DRYING_DIFFUSIVITY_RATIO, &DRYING_EXPONENT, &DRYING_CRITICAL_HUMIDITY}) CheckPositive(*p_variable, rProperties);
        KRATOS_ERROR_IF_NOT(rProperties[DRYING_CRITICAL_HUMIDITY] < 1.0) << "DRYING_CRITICAL_HUMIDITY must be smaller than 1" << std::endl;
        CheckSorptionCurve(rUnknownVariable, rProperties);
        return 0;
    }
};

class CapillaryLaw : public NonlinearDiffusionLaw
{
public:
    Result CalculateDiffusivity(
        const double Unknown,
        const double Temperature,
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties) const override
    {
        KRATOS_ERROR_IF_NOT(Temperature > 200.0) << "The law \"capillary\" needs the temperature in kelvin, and it is " << Temperature << std::endl;
        double factor;
        const double saturation = LimitSaturation(Unknown, rProperties, factor);
        const double porosity = rProperties[POROSITY], m = rProperties[CAPILLARY_EXPONENT];
        const double porosity_exponent = GetOptional(VAPOUR_POROSITY_EXPONENT, rProperties, 4.0 / 3.0), saturation_exponent = GetOptional(VAPOUR_SATURATION_EXPONENT, rProperties, 10.0 / 3.0);
        // Common fits for the viscosity of the water (Pa s), the saturation pressure (Pa) and the diffusivity of the vapour in the air (m2/s, at the atmospheric pressure)
        const double viscosity = 2.414e-5 * std::pow(10.0, 247.8 / (Temperature - 140.0));
        const double saturation_pressure = 610.78 * std::exp(17.27 * (Temperature - 273.15) / (Temperature - 35.85));
        const double vapour_diffusivity = 2.17e-5 * std::pow(Temperature / 273.15, 1.88);
        const double molar = WaterMolarMass / (WaterDensity * GasConstant * Temperature);

        const auto calculate = [&](const auto& rSaturation) {
            const auto slope = CalculateCapillarySlope(rSaturation, rProperties);
            const auto relative_permeability = std::sqrt(rSaturation) * std::pow(1.0 - std::pow(1.0 - std::pow(rSaturation, 1.0 / m), m), 2.0);
            const auto vapour_pressure = saturation_pressure * std::exp(-molar * CalculateCapillaryPressure(rSaturation, rProperties));
            return slope / porosity * (rProperties[INTRINSIC_PERMEABILITY] / viscosity * relative_permeability
                + vapour_diffusivity * std::pow(porosity, porosity_exponent) * std::pow(1.0 - rSaturation, saturation_exponent) * vapour_pressure * molar * molar);
        };
        const Result result = Differentiate(calculate, saturation);
        return {result.Value, result.Derivative * factor};
    }

    int Check(
        const Variable<double>& rUnknownVariable,
        const Properties& rProperties) const override
    {
        for (const auto* p_variable : {&INTRINSIC_PERMEABILITY, &POROSITY, &CAPILLARY_PRESSURE_SCALE, &CAPILLARY_EXPONENT}) CheckPositive(*p_variable, rProperties);
        CheckSorptionCurve(rUnknownVariable, rProperties);
        return 0;
    }
};

} // namespace

const NonlinearDiffusionLaw& NonlinearDiffusionLaw::Get(const Properties& rProperties)
{
    static const std::unordered_map<std::string, std::shared_ptr<const NonlinearDiffusionLaw>> laws {
        {"enthalpy", std::make_shared<EnthalpyLaw>()},
        {"granger", std::make_shared<GrangerLaw>()},
        {"bazant", std::make_shared<BazantLaw>()},
        {"capillary", std::make_shared<CapillaryLaw>()}
    };
    const auto it = laws.find(rProperties.Has(DIFFUSION_LAW) ? rProperties[DIFFUSION_LAW] : "enthalpy");
    KRATOS_ERROR_IF(it == laws.end()) << "Unknown DIFFUSION_LAW \"" << rProperties[DIFFUSION_LAW] << "\" in the properties " << rProperties.Id() << ". The options are \"enthalpy\", \"granger\", \"bazant\" and \"capillary\"" << std::endl;
    return *it->second;
}

NonlinearDiffusionLaw::Result NonlinearDiffusionLaw::CalculateStorage(
    const double Unknown,
    const Variable<double>& rUnknownVariable,
    const Properties& rProperties) const
{
    return {Unknown, 1.0};
}

double NonlinearDiffusionLaw::GetReferenceTemperature(const Properties& rProperties)
{
    return GetOptional(REFERENCE_TEMPERATURE, rProperties, 293.15);
}

bool NonlinearDiffusionLaw::HasSorptionCurve(
    const Variable<double>& rUnknownVariable,
    const Properties& rProperties)
{
    return rProperties.HasTable(rUnknownVariable, RELATIVE_HUMIDITY) || rProperties.Has(CAPILLARY_PRESSURE_SCALE);
}

void NonlinearDiffusionLaw::CheckSorptionCurve(
    const Variable<double>& rUnknownVariable,
    const Properties& rProperties)
{
    if (rProperties.HasTable(rUnknownVariable, RELATIVE_HUMIDITY)) return;
    KRATOS_ERROR_IF_NOT(HasSorptionCurve(rUnknownVariable, rProperties)) << "The properties " << rProperties.Id() << " need the sorption curve: a table (" << rUnknownVariable.Name()
        << ", RELATIVE_HUMIDITY), or POROSITY, CAPILLARY_PRESSURE_SCALE and CAPILLARY_EXPONENT" << std::endl;
    for (const auto* p_variable : {&POROSITY, &CAPILLARY_PRESSURE_SCALE, &CAPILLARY_EXPONENT}) CheckPositive(*p_variable, rProperties);
    KRATOS_ERROR_IF_NOT(rProperties[CAPILLARY_EXPONENT] < 1.0) << "CAPILLARY_EXPONENT must be smaller than 1" << std::endl;
}

NonlinearDiffusionLaw::Result NonlinearDiffusionLaw::CalculateHumidity(
    const double WaterContent,
    const double Temperature,
    const Variable<double>& rUnknownVariable,
    const Properties& rProperties)
{
    if (rProperties.HasTable(rUnknownVariable, RELATIVE_HUMIDITY)) return InterpolateTable(rProperties.GetTable(rUnknownVariable, RELATIVE_HUMIDITY), WaterContent);
    KRATOS_ERROR_IF_NOT(Temperature > 200.0) << "The sorption curve needs the temperature in kelvin, and it is " << Temperature << std::endl;
    double factor;
    const double saturation = LimitSaturation(WaterContent, rProperties, factor);
    const double molar = WaterMolarMass / (WaterDensity * GasConstant * Temperature);
    const double humidity = std::exp(-molar * CalculateCapillaryPressure(saturation, rProperties));
    return {humidity, humidity * molar * CalculateCapillarySlope(saturation, rProperties) * factor};
}

} // namespace Kratos
