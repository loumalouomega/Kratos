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


#pragma once

// System includes
#include <cmath>

// External includes

// Project includes
#include "includes/variables.h"
#include "custom_frictional_laws/frictional_law.h"

namespace Kratos::Testing
{

/**
 * @class SlipWeakeningTestFrictionalLaw
 * @brief Law used only in the tests, in order to check that a law different from the ones of the application works without modifying the conditions
 * @details s = - FRICTION_COEFFICIENT * p * (0.6 + 0.4 * exp(-slip)). FinalizeNodeState counts the calls and stores the last threshold in the node
 */
class SlipWeakeningTestFrictionalLaw
    : public FrictionalLaw
{
public:
    KRATOS_CLASS_POINTER_DEFINITION( SlipWeakeningTestFrictionalLaw );

    FrictionalLaw::Pointer Clone() const override
    {
        return Kratos::make_shared<SlipWeakeningTestFrictionalLaw>(*this);
    }

    void CalculateThreshold(Values& rValues) const override
    {
        const double mu = GetParameter(FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
        const double decay = 0.4 * std::exp(-rValues.SlipNorm);

        rValues.Threshold = - mu * rValues.NormalPressure * (0.6 + decay);
        rValues.DThresholdDNormalPressure = - mu * (0.6 + decay);
        rValues.DThresholdDSlipNorm = mu * rValues.NormalPressure * decay;
    }

    void FinalizeNodeState(
        Node& rNode,
        const Values& rValues
        ) const override
    {
        rNode.SetValue(TEMPERATURE, rNode.GetValue(TEMPERATURE) + 1.0);
        rNode.SetValue(PRESSURE, rValues.Threshold);
    }

    std::string Info() const override
    {
        return "SlipWeakeningTestFrictionalLaw";
    }
};

} // namespace Kratos::Testing
