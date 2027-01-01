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
 * @class OrthotropicCoulombFrictionalLaw
 * @ingroup ContactStructuralMechanicsApplication
 * @brief This class defines the orthotropic Coulomb frictional law, with an elliptic threshold
 * @details The tangential traction t fulfills (t1/FRICTION_COEFFICIENT)^2 + (t2/FRICTION_COEFFICIENT_2)^2 = p^2, where 1 is the direction FRICTION_DIRECTION projected into the tangent plane and 2 the perpendicular one. The slip is normal to the ellipse with the coefficients SLIP_POTENTIAL_COEFFICIENT_1 and SLIP_POTENTIAL_COEFFICIENT_2, this is, proportional to (t1/nu1^2, t2/nu2^2). They are the friction coefficients by default (associated friction)
 * @author Vicente Mataix Ferrandiz
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) OrthotropicCoulombFrictionalLaw
    : public FrictionalLaw
{
public:

    ///@name Type Definitions
    ///@{

    /// Base class definition
    using BaseType = FrictionalLaw;

    /// Counted pointer of OrthotropicCoulombFrictionalLaw
    KRATOS_CLASS_POINTER_DEFINITION( OrthotropicCoulombFrictionalLaw );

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
     * @brief This method tells if the node cannot transfer any tangential traction
     * @param rNode The node to check
     * @param pProperties The properties of the paired condition, it can be null
     * @param rCurrentProcessInfo The current instance of the process info
     * @return True if any of the friction coefficients is zero, as the ellipse is not defined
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
        return "OrthotropicCoulombFrictionalLaw";
    }

    ///@}
private:
    ///@name Private Operations
    ///@{

    /**
     * @brief This method computes the material directions in the tangent plane
     * @param rValues The data of the node
     * @param rFirstDirection The unitary direction of FRICTION_COEFFICIENT
     * @param rSecondDirection The unitary direction of FRICTION_COEFFICIENT_2
     * @return The norm of the projection of FRICTION_DIRECTION
     */
    static double CalculateMaterialDirections(
        const Values& rValues,
        array_1d<double, 3>& rFirstDirection,
        array_1d<double, 3>& rSecondDirection
        );

    ///@}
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
}; // Class OrthotropicCoulombFrictionalLaw

///@}

}  // namespace Kratos.
