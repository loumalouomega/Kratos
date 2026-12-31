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
