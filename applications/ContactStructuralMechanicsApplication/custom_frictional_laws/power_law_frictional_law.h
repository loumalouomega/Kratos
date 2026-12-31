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
#include "custom_frictional_laws/frictional_law.h"

namespace Kratos
{

///@name Kratos Classes
///@{

/**
 * @class PowerLawFrictionalLaw
 * @ingroup ContactStructuralMechanicsApplication
 * @brief This class defines a frictional law where the threshold is a power of the normal pressure
 * @details The threshold is s = FRICTION_POWER_COEFFICIENT * (-p)^FRICTION_POWER_EXPONENT, with p negative in compression. Below FRICTION_REFERENCE_PRESSURE it is linear, as the derivative of the power is not bounded without pressure if the exponent is lower than one
 * @author Vicente Mataix Ferrandiz
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) PowerLawFrictionalLaw
    : public FrictionalLaw
{
public:

    ///@name Type Definitions
    ///@{

    /// Base class definition
    using BaseType = FrictionalLaw;

    /// Counted pointer of PowerLawFrictionalLaw
    KRATOS_CLASS_POINTER_DEFINITION( PowerLawFrictionalLaw );

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief This method creates a copy of the law
     * @return A pointer to the new law
     */
    FrictionalLaw::Pointer Clone() const override;

    /**
     * @brief This method computes the threshold and its derivatives
     * @param rValues The data of the node, both input and output
     */
    void CalculateThreshold(Values& rValues) const override;

    /**
     * @brief This method tells if the node cannot transfer any tangential traction
     * @param rNode The node to check
     * @param pProperties The properties of the paired condition, it can be null
     * @param rCurrentProcessInfo The current instance of the process info
     * @return True if FRICTION_POWER_COEFFICIENT is zero
     */
    bool IsFrictionless(
        const Node& rNode,
        const Properties* pProperties,
        const ProcessInfo& rCurrentProcessInfo
        ) const override;

    /**
     * @brief This method returns the parameters of the law
     * @return The variables, which the contact processes transfer to the properties and the nodes
     */
    std::vector<const Variable<double>*> GetParameterVariables() const override;

    /**
     * @brief This method checks the parameters of the law
     * @param rMaterialProperties The properties to check
     * @param rCurrentProcessInfo The current instance of the process info
     * @return 0 if everything is correct
     */
    int Check(
        const Properties& rMaterialProperties,
        const ProcessInfo& rCurrentProcessInfo
        ) const override;

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const override
    {
        return "PowerLawFrictionalLaw";
    }

    ///@}
private:
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType );
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType );
    }

    ///@}
}; // Class PowerLawFrictionalLaw

///@}

}  // namespace Kratos.
