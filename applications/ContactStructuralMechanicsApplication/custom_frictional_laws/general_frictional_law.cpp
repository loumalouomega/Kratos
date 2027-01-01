// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes
#include <algorithm>
#include <cmath>

// External includes

// Project includes
#include "custom_frictional_laws/general_frictional_law.h"

namespace Kratos
{
namespace
{

GeneralFrictionalLaw::TableType ReadFrictionFactors(const Parameters Factors)
{
    GeneralFrictionalLaw::TableType table;
    for (std::size_t i = 0; i < Factors.size(); ++i) {
        KRATOS_ERROR_IF(Factors[i].size() != 2) << "Each entry of a table of friction factors must be a pair [value, factor]: " << Factors[i] << std::endl;
        table.emplace_back(Factors[i][0].GetDouble(), Factors[i][1].GetDouble());
        KRATOS_ERROR_IF(table.back().second < 0.0) << "The friction factors can not be negative: " << Factors[i] << std::endl;
        KRATOS_ERROR_IF(i > 0 && table[i].first <= table[i - 1].first) << "The values of a table of friction factors must be increasing: " << Factors << std::endl;
    }
    return table;
}

double InterpolateFrictionFactor(
    const GeneralFrictionalLaw::TableType& rTable,
    const double Value
    )
{
    if (rTable.empty()) return 1.0;
    if (Value <= rTable.front().first) return rTable.front().second;
    for (std::size_t i = 1; i < rTable.size(); ++i) {
        if (Value <= rTable[i].first) {
            const double ratio = (Value - rTable[i - 1].first) / (rTable[i].first - rTable[i - 1].first);
            return rTable[i - 1].second + ratio * (rTable[i].second - rTable[i - 1].second);
        }
    }
    return rTable.back().second;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

GeneralFrictionalLaw::GeneralFrictionalLaw(Parameters ThisParameters)
{
    KRATOS_ERROR_IF_NOT(ThisParameters.Has("name")) << "The frictional law needs a \"name\"" << std::endl;
    const std::string name = ThisParameters["name"].GetString();

    Parameters default_parameters(R"({
        "name"                : "",
        "temperature_factors" : [],
        "wear_factors"        : []
    })");
    const bool is_general = name == "General";
    const bool is_rate_dependent = name == "RateDependentCoulomb" || is_general;
    const bool has_limit = name == "Tresca" || name == "CappedCoulomb";
    KRATOS_ERROR_IF_NOT(is_rate_dependent || has_limit || name == "Coulomb") << "Unknown frictional law: " << name << ". Available: Coulomb, Tresca, CappedCoulomb, RateDependentCoulomb, General" << std::endl;
    if (is_rate_dependent) {
        default_parameters.AddDouble("static_friction_coefficient", 0.0);
        default_parameters.AddDouble("kinetic_friction_coefficient", 0.0);
        default_parameters.AddDouble("critical_velocity", 0.0);
    } else if (name != "Tresca") {
        default_parameters.AddDouble("friction_coefficient", 0.0);
    }
    if (has_limit) {
        default_parameters.AddDouble("friction_threshold", 0.0);
        KRATOS_ERROR_IF_NOT(ThisParameters.Has("friction_threshold")) << "The frictional law " << name << " needs \"friction_threshold\"" << std::endl;
    }
    if (is_general) {
        default_parameters.AddDouble("cohesion", 0.0);
        default_parameters.AddDouble("friction_threshold", std::numeric_limits<double>::max());
    }
    ThisParameters.ValidateAndAssignDefaults(default_parameters);

    if (is_rate_dependent) {
        mStaticCoefficient = ThisParameters["static_friction_coefficient"].GetDouble();
        mKineticCoefficient = ThisParameters["kinetic_friction_coefficient"].GetDouble();
        mCriticalVelocity = ThisParameters["critical_velocity"].GetDouble();
        KRATOS_ERROR_IF(mStaticCoefficient != mKineticCoefficient && mCriticalVelocity <= 0.0) << "\"critical_velocity\" must be positive" << std::endl;
    } else if (name != "Tresca") {
        mStaticCoefficient = ThisParameters["friction_coefficient"].GetDouble();
        mKineticCoefficient = mStaticCoefficient;
    }
    if (is_general) {
        mCohesion = ThisParameters["cohesion"].GetDouble();
    }
    if (has_limit || is_general) {
        mLimit = ThisParameters["friction_threshold"].GetDouble();
    }
    if (name == "Tresca") {
        mCohesion = mLimit;
    }
    KRATOS_ERROR_IF(mStaticCoefficient < 0.0 || mKineticCoefficient < 0.0 || mCohesion < 0.0 || mLimit < 0.0) << "The parameters of a frictional law can not be negative: " << ThisParameters << std::endl;

    mTemperatureFactors = ReadFrictionFactors(ThisParameters["temperature_factors"]);
    mWearFactors = ReadFrictionFactors(ThisParameters["wear_factors"]);
}

/***********************************************************************************/
/***********************************************************************************/

FrictionalThreshold GeneralFrictionalLaw::CalculateThreshold(
    const FrictionalState& rState,
    const Node& rNode,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    double mu = mStaticCoefficient;
    double velocity_derivative = 0.0;
    if (mStaticCoefficient != mKineticCoefficient) {
        const double decay = (mStaticCoefficient - mKineticCoefficient) * std::exp(- rState.SlipVelocity / mCriticalVelocity);
        mu = mKineticCoefficient + decay;
        velocity_derivative = - decay / mCriticalVelocity;
    }
    const double factor = InterpolateFrictionFactor(mTemperatureFactors, rState.Temperature) * InterpolateFrictionFactor(mWearFactors, rState.PressureSlipIntegral);

    const double value = mCohesion + factor * mu * rState.Pressure;
    if (value >= mLimit) {
        return {mLimit, 0.0, 0.0};
    }
    return {value, factor * mu, factor * velocity_derivative * rState.Pressure};
}

/***********************************************************************************/
/***********************************************************************************/

double GeneralFrictionalLaw::InitialFrictionCoefficient() const
{
    if (mLimit == 0.0) return 0.0;
    return mCohesion > 0.0 ? 1.0 : std::max(mStaticCoefficient, mKineticCoefficient);
}

/***********************************************************************************/
/***********************************************************************************/

void GeneralFrictionalLaw::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, FrictionalLaw);
    rSerializer.save("StaticCoefficient", mStaticCoefficient);
    rSerializer.save("KineticCoefficient", mKineticCoefficient);
    rSerializer.save("CriticalVelocity", mCriticalVelocity);
    rSerializer.save("Cohesion", mCohesion);
    rSerializer.save("Limit", mLimit);
    rSerializer.save("TemperatureFactors", mTemperatureFactors);
    rSerializer.save("WearFactors", mWearFactors);
}

/***********************************************************************************/
/***********************************************************************************/

void GeneralFrictionalLaw::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, FrictionalLaw);
    rSerializer.load("StaticCoefficient", mStaticCoefficient);
    rSerializer.load("KineticCoefficient", mKineticCoefficient);
    rSerializer.load("CriticalVelocity", mCriticalVelocity);
    rSerializer.load("Cohesion", mCohesion);
    rSerializer.load("Limit", mLimit);
    rSerializer.load("TemperatureFactors", mTemperatureFactors);
    rSerializer.load("WearFactors", mWearFactors);
}

}  // namespace Kratos
