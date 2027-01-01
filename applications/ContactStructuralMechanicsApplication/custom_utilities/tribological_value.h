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

// External includes

// Project includes
#include "includes/define.h"
#include "includes/kratos_parameters.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class TribologicalValue
 * @ingroup ContactStructuralMechanicsApplication
 * @brief The value of one parameter of a frictional law between two materials
 * @details It is evaluated in the slave nodes by AssignTribologicalPropertiesProcess
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) TribologicalValue
{
public:
    ///@name Life Cycle
    ///@{

    /**
     * @brief Constructor
     * @param rSettings The definition of the value, a number
     */
    explicit TribologicalValue(const Parameters& rSettings);

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief This method tells if the value is the same one in every node and time
     */
    bool IsConstant() const;

    /**
     * @brief This method evaluates the value
     */
    double Evaluate() const;

    ///@}

private:
    ///@name Member Variables
    ///@{

    double mConstant = 1.0; /// The number

    ///@}
}; // Class TribologicalValue

///@}

}  // namespace Kratos.
