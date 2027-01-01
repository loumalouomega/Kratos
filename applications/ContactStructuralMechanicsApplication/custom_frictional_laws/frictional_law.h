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
#include "includes/node.h"
#include "custom_conditions/paired_condition.h"
#include "includes/process_info.h"
#include "includes/mortar_classes.h"

namespace Kratos
{
///@name Kratos Globals
///@{

///@}
///@name Type Definitions
///@{

///@}
///@name  Enum's
///@{

///@}
///@name  Functions
///@{

///@}
///@name Kratos Classes
///@{

/**
 * @brief Nodal quantities a friction law can depend on. All of them are non negative, except the temperature
 */
struct FrictionalState
{
    double Pressure = 0.0;              /// Contact pressure, positive in compression
    double SlipVelocity = 0.0;          /// Norm of the relative tangential velocity
    double Temperature = 0.0;           /// Temperature of the contact surface
    double PressureSlipIntegral = 0.0;  /// Accumulated integral of pressure times sliding distance (measure of the wear)
};

/**
 * @brief Maximum tangential traction and its derivatives
 */
struct FrictionalThreshold
{
    double Value = 0.0;               /// Maximum tangential traction
    double PressureDerivative = 0.0;  /// Derivative with respect to the contact pressure
    double VelocityDerivative = 0.0;  /// Derivative with respect to the slip velocity
};

/**
 * @class FrictionalLaw
 * @ingroup ContactStructuralMechanicsApplication
 * @brief This class defines the base class for frictional laws
 * @details This class does nothing, define derived frictional laws in order to make use of it
 * @author Vicente Mataix Ferrandiz
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) FrictionalLaw
{
public:

    ///@name Type Definitions
    ///@{

    /// Index type definition
    using IndexType= std::size_t;

    /// Size type definition
    using SizeType = std::size_t;

    /// Zero tolerance
    static constexpr double ZeroTolerance = std::numeric_limits<double>::epsilon();

    /// Counted pointer of FrictionalLaw
    KRATOS_CLASS_POINTER_DEFINITION( FrictionalLaw );

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Default constructor
     */
    FrictionalLaw()
    {
    }

    ///Copy constructor  (not really required)
    FrictionalLaw(const FrictionalLaw& rhs)
    {
    }

    /// Destructor.
    virtual ~FrictionalLaw()
    {
    }

    ///@}
    ///@name Operators
    ///@{

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief This method returns the friction coefficient
     * @param rNode The node where the friction coefficient is obtained
     * @param rCondition The condition where the friction is computed
     * @param rCurrentProcessInfo The current instance of the process info
     */
    virtual double GetFrictionCoefficient(
        const Node& rNode,
        const PairedCondition& rCondition,
        const ProcessInfo& rCurrentProcessInfo
        );

    /**
     * @brief This method computes the threshold value considered for computing friction
     * @param rNode The node where the threshold value is obtained
     * @param rCondition The condition where the friction is computed
     * @param rCurrentProcessInfo The current instance of the process info
     */
    virtual double GetThresholdValue(
        const Node& rNode,
        const PairedCondition& rCondition,
        const ProcessInfo& rCurrentProcessInfo
        );

    /**
     * @brief Maximum tangential traction of a node. This is the method the contact formulations call
     * @details It must not modify the law, which is shared by all the nodes of a contact pair
     * @param rState The pressure, slip velocity, temperature and wear of the node
     * @param rNode The node
     * @param rCurrentProcessInfo The current instance of the process info
     * @return The threshold and its derivatives
     */
    virtual FrictionalThreshold CalculateThreshold(
        const FrictionalState& rState,
        const Node& rNode,
        const ProcessInfo& rCurrentProcessInfo
        ) const;

    /**
     * @brief Friction coefficient given to the nodes before the first evaluation of the law
     * @details Only its sign matters, as a zero coefficient means frictionless contact
     */
    virtual double InitialFrictionCoefficient() const
    {
        return 1.0;
    }

    ///@}
    ///@name Access
    ///@{

    ///@}
    ///@name Inquiry
    ///@{

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    virtual std::string Info() const
    {
        return "FrictionalLaw";
    }

    /// Print information about this object.
    virtual void PrintInfo(std::ostream& rOStream) const
    {
        rOStream << Info() << std::endl;
    }

    /// Print object's data.
    virtual void PrintData(std::ostream& rOStream) const
    {
        rOStream << Info() << std::endl;
    }

    ///@}
    ///@name Friends
    ///@{

    ///@}
protected:

    ///@name Protected static Member Variables
    ///@{

    ///@}
    ///@name Protected member Variables
    ///@{

    ///@}
    ///@name Protected Operators
    ///@{

    ///@}
    ///@name Protected Operations
    ///@{

    ///@}
    ///@name Protected  Access
    ///@{

    ///@}
    ///@name Protected Inquiry
    ///@{

    ///@}
    ///@name Protected LifeCycle
    ///@{
    ///@}

private:
    ///@name Static Member Variables
    ///@{
    ///@}
    ///@name Member Variables
    ///@{

    ///@}
    ///@name Private Operators
    ///@{

    ///@}
    ///@name Private Operations
    ///@{

    ///@}
    ///@name Private  Access
    ///@{
    ///@}

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    virtual void save(Serializer& rSerializer) const
    {
    }

    virtual void load(Serializer& rSerializer)
    {
    }

    ///@}
    ///@name Private Inquiry
    ///@{
    ///@}

    ///@name Unaccessible methods
    ///@{
    ///@}
}; // Class FrictionalLaw

///@}

///@name Type Definitions
///@{


///@}
///@name Input and output
///@{

///@}

}  // namespace Kratos.