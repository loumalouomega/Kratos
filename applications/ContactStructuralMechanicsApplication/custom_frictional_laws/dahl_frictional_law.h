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
 * @class DahlFrictionalLaw
 * @ingroup ContactStructuralMechanicsApplication
 * @brief This class defines the frictional law of Dahl
 * @details The surfaces are connected with elastic bristles, whose deflection z evolves as dz/dt = v - BRISTLE_STIFFNESS * |v| * z/FRICTION_COEFFICIENT, with v the slip velocity. The traction is t = - p * BRISTLE_STIFFNESS * z, with p negative in compression, so it tends to the one of Coulomb with the slip. The evolution is integrated with backward Euler, and the deflection is stored in BRISTLE_DEFLECTION
 * @author Vicente Mataix Ferrandiz
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) DahlFrictionalLaw
    : public FrictionalLaw
{
public:

    ///@name Type Definitions
    ///@{

    /// Base class definition
    using BaseType = FrictionalLaw;

    /// Counted pointer of DahlFrictionalLaw
    KRATOS_CLASS_POINTER_DEFINITION( DahlFrictionalLaw );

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
     * @brief This method computes the threshold, the tangential traction in slip and its derivatives
     * @param rValues The data of the node, both input and output
     */
    void CalculateTraction(Values& rValues) const override;

    /**
     * @brief This method updates the deflection of the bristles, stored in BRISTLE_DEFLECTION
     * @param rNode The node where the state is stored
     * @param rValues The converged data of the node
     */
    void FinalizeNodeState(
        Node& rNode,
        const Values& rValues
        ) const override;

    /**
     * @brief This method tells if the nodes can be in stick
     * @return False, the traction before the sliding is the one of the deflection of the bristles
     */
    bool HasStickState() const override;

    /**
     * @brief This method tells if the node cannot transfer any tangential traction
     * @param rNode The node to check
     * @param pProperties The properties of the paired condition, it can be null
     * @param rCurrentProcessInfo The current instance of the process info
     * @return True if FRICTION_COEFFICIENT is zero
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
        return "DahlFrictionalLaw";
    }

    ///@}
protected:
    ///@name Protected Type Definitions
    ///@{

    /// The coefficients of the bristles in the current state. All of them are relative to the normal pressure
    struct BristleData
    {
        double Stiffness = 0.0;                           /// The stiffness
        double Damping = 0.0;                             /// The damping, already divided by the time step
        double Viscosity = 0.0;                           /// The viscosity, already divided by the time step
        double FrictionCoefficient = 0.0;                 /// The friction coefficient in steady state
        double DFrictionCoefficientDSlip = 0.0;           /// The derivative of the friction coefficient with respect to the slip (length)
    };

    ///@}
    ///@name Protected Operations
    ///@{

    /**
     * @brief This method computes the coefficients of the bristles
     * @param rValues The data of the node
     * @return The coefficients
     */
    virtual BristleData CalculateBristleData(const Values& rValues) const;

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
}; // Class DahlFrictionalLaw

///@}

}  // namespace Kratos.
