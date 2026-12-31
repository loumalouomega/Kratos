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
 * @class WearCoulombFrictionalLaw
 * @ingroup ContactStructuralMechanicsApplication
 * @brief This class defines the Coulomb frictional law with a friction coefficient which evolves with the wear
 * @details The friction coefficient goes from FRICTION_COEFFICIENT to WORN_FRICTION_COEFFICIENT, mu = mu_worn + (mu - mu_worn) * exp(-W/FRICTION_CRITICAL_WORK), with W the frictional work by unit of area at the beginning of the step (FRICTIONAL_WORK). The wear depth of Archard is stored in WEAR_DEPTH, being ARCHARD_WEAR_COEFFICIENT the depth by unit of pressure and slip. It is only an output, the geometry is not modified
 * @author Vicente Mataix Ferrandiz
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) WearCoulombFrictionalLaw
    : public FrictionalLaw
{
public:

    ///@name Type Definitions
    ///@{

    /// Base class definition
    using BaseType = FrictionalLaw;

    /// Counted pointer of WearCoulombFrictionalLaw
    KRATOS_CLASS_POINTER_DEFINITION( WearCoulombFrictionalLaw );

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
     * @return True if FRICTION_COEFFICIENT and WORN_FRICTION_COEFFICIENT are zero
     */
    bool IsFrictionless(
        const Node& rNode,
        const Properties* pProperties,
        const ProcessInfo& rCurrentProcessInfo
        ) const override;

    /**
     * @brief This method updates the state of the node, stored in FRICTIONAL_WORK and WEAR_DEPTH
     * @param rNode The node where the state is stored
     * @param rValues The converged data of the node, with the threshold already computed
     */
    void FinalizeNodeState(
        Node& rNode,
        const Values& rValues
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
        return "WearCoulombFrictionalLaw";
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
}; // Class WearCoulombFrictionalLaw

///@}

}  // namespace Kratos.
