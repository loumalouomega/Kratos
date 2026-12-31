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

// External includes

// Project includes
#include "includes/variables.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_frictional_laws/coulomb_frictional_law.h"

namespace Kratos
{

namespace
{
/// The law considered if there is no one assigned
const FrictionalLaw::Pointer& pGetDefaultLaw()
{
    static const FrictionalLaw::Pointer p_default_law = Kratos::make_shared<CoulombFrictionalLaw>();
    return p_default_law;
}
} // namespace

/***********************************************************************************/
/***********************************************************************************/

const FrictionalLaw::Pointer& FrictionalLaw::pGetLaw(const Properties& rProperties)
{
    if (rProperties.Has(FRICTIONAL_LAW)) {
        const auto& p_law = rProperties.GetValue(FRICTIONAL_LAW);
        if (p_law != nullptr) return p_law;
    }
    return pGetDefaultLaw();
}

/***********************************************************************************/
/***********************************************************************************/

const FrictionalLaw& FrictionalLaw::GetLaw(
    const Node& rNode,
    const Properties* pProperties
    )
{
    if (rNode.Has(FRICTIONAL_LAW)) {
        const auto& p_law = rNode.GetValue(FRICTIONAL_LAW);
        if (p_law != nullptr) return *p_law;
    }
    return pProperties != nullptr ? *pGetLaw(*pProperties) : *pGetDefaultLaw();
}

/***********************************************************************************/
/***********************************************************************************/

bool FrictionalLaw::IsFrictionlessNode(
    const Node& rNode,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    return GetLaw(rNode).IsFrictionless(rNode, nullptr, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

FrictionalLaw::Pointer FrictionalLaw::Clone() const
{
    KRATOS_ERROR << "You are calling to the base class method Clone, check your frictional law declaration" << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

void FrictionalLaw::CalculateThreshold(Values& rValues) const
{
    KRATOS_ERROR << "You are calling to the base class method CalculateThreshold, check your frictional law declaration" << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

double FrictionalLaw::CalculateStickThreshold(const Values& rValues) const
{
    Values values_without_slip(rValues);
    values_without_slip.WeightedSlip = ZeroVector(3);
    values_without_slip.SlipNorm = 0.0;
    this->CalculateThreshold(values_without_slip);
    return std::min(rValues.Threshold, values_without_slip.Threshold);
}

/***********************************************************************************/
/***********************************************************************************/

void FrictionalLaw::CalculateTraction(Values& rValues) const
{
    this->CalculateThreshold(rValues);

    const bool has_direction = IsTrialDirectionValid(rValues);
    const double inverse_trial_norm = has_direction ? 1.0/norm_2(rValues.TrialTraction) : 0.0;
    const array_1d<double, 3> direction = has_direction ? array_1d<double, 3>(inverse_trial_norm * rValues.TrialTraction) : rValues.DefaultDirection;
    array_1d<double, 3> slip_direction = ZeroVector(3); // Without slip, the node will start to slip in the direction of the traction
    if (rValues.SlipNorm > ZeroTolerance) {
        noalias(slip_direction) = rValues.WeightedSlip/rValues.SlipNorm;
    } else if (has_direction && rValues.DThresholdDSlipNorm > 0.0) { // A decreasing threshold is not extrapolated, as the Newton method would not be stable
        noalias(slip_direction) = direction;
    }

    noalias(rValues.Traction) = rValues.Threshold * direction;
    noalias(rValues.DTractionDNormalPressure) = rValues.DThresholdDNormalPressure * direction;
    noalias(rValues.DTractionDSlip) = rValues.DThresholdDSlipNorm * outer_prod(direction, slip_direction);
    noalias(rValues.DTractionDTrial) = rValues.Threshold * inverse_trial_norm * (IdentityMatrix(3) - outer_prod(direction, direction));
    noalias(rValues.DTractionDNormal) = ZeroMatrix(3, 3);
}

/***********************************************************************************/
/***********************************************************************************/

bool FrictionalLaw::HasStickState() const
{
    return true;
}

/***********************************************************************************/
/***********************************************************************************/

bool FrictionalLaw::IsTrialDirectionValid(const Values& rValues) const
{
    return norm_2(rValues.TrialTraction) > (rValues.HasLagrangeMultiplier ? std::max(CalculateStickThreshold(rValues), ZeroTolerance) : ZeroTolerance);
}

/***********************************************************************************/
/***********************************************************************************/

bool FrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return false;
}

/***********************************************************************************/
/***********************************************************************************/

void FrictionalLaw::FinalizeNodeState(
    Node& rNode,
    const Values& rValues
    ) const
{
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<const Variable<double>*> FrictionalLaw::GetParameterVariables() const
{
    return {};
}

/***********************************************************************************/
/***********************************************************************************/

int FrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return 0;
}

/***********************************************************************************/
/***********************************************************************************/

double FrictionalLaw::GetFrictionCoefficient(
    const Node& rNode,
    const PairedCondition& rCondition,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return GetParameter(FRICTION_COEFFICIENT, rNode, &rCondition.GetProperties(), rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

double FrictionalLaw::GetThresholdValue(
    const Node& rNode,
    const PairedCondition& rCondition,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    Values values(rNode, &rCondition.GetProperties(), rCurrentProcessInfo);
    values.NormalPressure = rNode.GetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE);
    this->CalculateThreshold(values);
    return values.Threshold;
}

/***********************************************************************************/
/***********************************************************************************/

double FrictionalLaw::GetParameter(
    const Variable<double>& rVariable,
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    if (rNode.Has(rVariable)) {
        return rNode.GetValue(rVariable);
    } else if (pProperties != nullptr && pProperties->Has(rVariable)) {
        return pProperties->GetValue(rVariable);
    } else if (rCurrentProcessInfo.Has(rVariable)) {
        return rCurrentProcessInfo.GetValue(rVariable);
    }

    return 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

double FrictionalLaw::GetState(
    const Variable<double>& rVariable,
    const Node& rNode
    )
{
    if (rNode.SolutionStepsDataHas(rVariable)) return rNode.FastGetSolutionStepValue(rVariable);
    return rNode.Has(rVariable) ? rNode.GetValue(rVariable) : 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

double FrictionalLaw::GetTimeStep(const ProcessInfo& rCurrentProcessInfo)
{
    const double delta_time = rCurrentProcessInfo.Has(DELTA_TIME) ? rCurrentProcessInfo.GetValue(DELTA_TIME) : 0.0;
    KRATOS_ERROR_IF(delta_time < ZeroTolerance) << "The frictional law depends on the slip velocity, but DELTA_TIME is not positive: " << delta_time << std::endl;
    return delta_time;
}

/***********************************************************************************/
/***********************************************************************************/

void FrictionalLaw::CheckParameter(
    const Variable<double>& rVariable,
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo,
    const bool IsMandatory,
    const ParameterRange Range
    ) const
{
    const bool has_property = rMaterialProperties.Has(rVariable);
    if (!has_property && !rCurrentProcessInfo.Has(rVariable)) {
        KRATOS_ERROR_IF(IsMandatory) << Info() << ": " << rVariable.Name() << " is not defined in the properties " << rMaterialProperties.Id() << " nor in the process info" << std::endl;
        return;
    }
    const double value = has_property ? rMaterialProperties.GetValue(rVariable) : rCurrentProcessInfo.GetValue(rVariable);
    KRATOS_ERROR_IF(Range != ParameterRange::ANY && value < 0.0) << Info() << ": " << rVariable.Name() << " is negative in the properties " << rMaterialProperties.Id() << ": " << value << std::endl;
    KRATOS_ERROR_IF(Range == ParameterRange::POSITIVE && value < ZeroTolerance) << Info() << ": " << rVariable.Name() << " must be positive in the properties " << rMaterialProperties.Id() << ": " << value << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

template class KratosComponents<FrictionalLaw>;

}  // namespace Kratos.
