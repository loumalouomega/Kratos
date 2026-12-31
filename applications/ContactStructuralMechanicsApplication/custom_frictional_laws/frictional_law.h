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
#include <limits>

// External includes

// Project includes
#include "includes/define.h"
#include "includes/kratos_components.h"
#include "includes/node.h"
#include "includes/process_info.h"
#include "includes/properties.h"
#include "includes/registry.h"
#include "includes/serializer.h"
#include "custom_conditions/paired_condition.h"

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
 * @class FrictionalLaw
 * @ingroup ContactStructuralMechanicsApplication
 * @brief This class defines the base class for frictional laws
 * @details A frictional law provides, for one slave node, the maximum admissible tangential traction (threshold) and its derivatives. The mortar conditions, the active set and the convergence criteria only use this interface, so they do not know which law they are using.
 * - The law objects are stateless and shared between nodes and threads (all the evaluation methods are const). The history of a law, if any, must be stored on the nodes, see FinalizeNodeState
 * - The pressures are negative in compression (convention of the application)
 * - The parameters are looked for in the node (where the contact processes store the value averaged from the properties), then in the properties and finally in the process info
 * Define derived frictional laws in order to make use of it, and register them with KRATOS_REGISTER_FRICTIONAL_LAW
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

    /// The admissible values of a parameter, see CheckParameter
    enum class ParameterRange { ANY, NOT_NEGATIVE, POSITIVE };

    /// Counted pointer of FrictionalLaw
    KRATOS_CLASS_POINTER_DEFINITION( FrictionalLaw );

    /**
     * @brief Data of one slave node exchanged between the law and its callers
     * @details NormalPressure and Threshold are tractions. In the ALM formulation NormalPressure is the augmented pressure (SCALE_FACTOR times the Lagrange multiplier plus the penalty term), not the Lagrange multiplier
     */
    struct Values
    {
        /// Constructor with the constant data
        Values(
            const Node& rNode,
            const Properties* pProperties,
            const ProcessInfo& rCurrentProcessInfo
            ) : mrNode(rNode),
                mpProperties(pProperties),
                mrCurrentProcessInfo(rCurrentProcessInfo)
        {
        }

        const Node& mrNode;                      /// The slave node
        const Properties* mpProperties;          /// The properties of the paired condition. It is null in the loops over nodes
        const ProcessInfo& mrCurrentProcessInfo; /// The current process info

        // Input
        double NormalPressure = 0.0;                             /// The normal pressure (negative in compression)
        double SlipNorm = 0.0;                                   /// The norm of the weighted slip
        array_1d<double, 3> WeightedSlip = ZeroVector(3);        /// The weighted slip
        array_1d<double, 3> TrialTraction = ZeroVector(3);       /// The tangential traction that the node would have in stick
        array_1d<double, 3> Normal = ZeroVector(3);              /// The normal of the node
        array_1d<double, 3> DefaultDirection = ZeroVector(3);    /// The direction of the traction if the one of TrialTraction is not valid
        bool HasLagrangeMultiplier = false;                      /// If the formulation has Lagrange multipliers. Then the direction of TrialTraction is only valid if its norm is bigger than the threshold
        double Weight = 1.0;                                     /// The weight of the slip. The slip (length) is WeightedSlip/Weight. It is constant during the step

        // Output
        double Threshold = 0.0;                                  /// The maximum admissible tangential traction
        double DThresholdDNormalPressure = 0.0;                  /// The derivative of the threshold with respect to NormalPressure
        double DThresholdDSlipNorm = 0.0;                        /// The derivative of the threshold with respect to SlipNorm
        array_1d<double, 3> Traction = ZeroVector(3);                       /// The tangential traction in slip
        array_1d<double, 3> DTractionDNormalPressure = ZeroVector(3);       /// The derivative of the traction with respect to NormalPressure
        BoundedMatrix<double, 3, 3> DTractionDSlip = ZeroMatrix(3, 3);      /// The derivative of the traction (rows) with respect to WeightedSlip (columns)
        BoundedMatrix<double, 3, 3> DTractionDTrial = ZeroMatrix(3, 3);     /// The derivative of the traction with respect to TrialTraction
        BoundedMatrix<double, 3, 3> DTractionDNormal = ZeroMatrix(3, 3);    /// The derivative of the traction with respect to Normal, with the other inputs constant
    };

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
     * @brief This method creates a copy of the law
     * @return A pointer to the new law
     */
    virtual Pointer Clone() const;

    /**
     * @brief This method returns the law assigned to the properties (FRICTIONAL_LAW)
     * @param rProperties The properties of the paired condition
     * @return The law assigned, or the Coulomb law by default
     */
    static const Pointer& pGetLaw(const Properties& rProperties);

    /**
     * @brief This method returns the law to consider in a node (FRICTIONAL_LAW). As the parameters, it is looked for in the node and then in the properties
     * @details All the callers use this method, therefore the conditions and the active set always consider the same law
     * @param rNode The node, the law is transferred from the properties of its conditions by ALMFastInit
     * @param pProperties The properties of the paired condition. It is null in the loops over nodes
     * @return The law assigned, or the Coulomb law by default
     */
    static const FrictionalLaw& GetLaw(
        const Node& rNode,
        const Properties* pProperties = nullptr
        );

    /**
     * @brief This method tells if a node cannot transfer any tangential traction, considering its own law
     * @param rNode The node to check
     * @param rCurrentProcessInfo The current instance of the process info
     * @return True if the threshold is always zero
     */
    static bool IsFrictionlessNode(
        const Node& rNode,
        const ProcessInfo& rCurrentProcessInfo
        );

    /**
     * @brief This method computes the threshold and its derivatives
     * @param rValues The data of the node, both input and output
     */
    virtual void CalculateThreshold(Values& rValues) const;

    /**
     * @brief This method computes the threshold, the tangential traction in slip and its derivatives
     * @details By default the traction has the norm of the threshold and the direction of TrialTraction. It must be overridden by the laws which are not isotropic
     * @param rValues The data of the node, both input and output
     */
    virtual void CalculateTraction(Values& rValues) const;

    /**
     * @brief This method tells if the nodes can be in stick
     * @return False if the active nodes are always in slip, with the traction given by the law
     */
    virtual bool HasStickState() const;

    /**
     * @brief This method computes the threshold that the trial traction must exceed in order to slip
     * @details A node in stick has no slip, so it is the threshold without slip. If the threshold decreases with the slip it is the current one. Without dependence on the slip both are equal
     * @param rValues The data of the node, with the threshold already computed
     * @return The threshold of the stick state
     */
    double CalculateStickThreshold(const Values& rValues) const;

    /**
     * @brief This method tells if the node cannot transfer any tangential traction, whatever its pressure and its slip
     * @param rNode The node to check
     * @param pProperties The properties of the paired condition, it can be null
     * @param rCurrentProcessInfo The current instance of the process info
     * @return True if the threshold is always zero
     */
    virtual bool IsFrictionless(
        const Node& rNode,
        const Properties* pProperties,
        const ProcessInfo& rCurrentProcessInfo
        ) const;

    /**
     * @brief This method updates the internal state of the law, once per active slave node and converged step
     * @details The laws are shared between nodes, so the state must be stored in the node. It does nothing by default
     * @param rNode The node where the state is stored
     * @param rValues The converged data of the node, with the threshold already computed
     */
    virtual void FinalizeNodeState(
        Node& rNode,
        const Values& rValues
        ) const;

    /**
     * @brief This method returns the parameters of the law
     * @details The contact processes accept them in the settings, copy them to the properties of the interface and store the average in the nodes
     * @return The variables. None by default
     */
    virtual std::vector<const Variable<double>*> GetParameterVariables() const;

    /**
     * @brief This method checks the parameters of the law
     * @param rMaterialProperties The properties to check
     * @param rCurrentProcessInfo The current instance of the process info
     * @return 0 if everything is correct
     */
    virtual int Check(
        const Properties& rMaterialProperties,
        const ProcessInfo& rCurrentProcessInfo
        ) const;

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
        ) const;

    /**
     * @brief This method computes the threshold value considered for computing friction
     * @details The normal pressure is the one stored in the node (AUGMENTED_NORMAL_CONTACT_PRESSURE), and the slip is not considered
     * @param rNode The node where the threshold value is obtained
     * @param rCondition The condition where the friction is computed
     * @param rCurrentProcessInfo The current instance of the process info
     */
    virtual double GetThresholdValue(
        const Node& rNode,
        const PairedCondition& rCondition,
        const ProcessInfo& rCurrentProcessInfo
        ) const;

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

    /**
     * @brief This method tells if the direction of the trial traction is the one of the traction in slip
     * @details With pure slip, a node may be in slip with a trial traction lower than the threshold. Then the multiplier can be opposed to the slip, and its direction is not valid
     * @param rValues The data of the node, with the threshold already computed
     * @return True if it is valid
     */
    bool IsTrialDirectionValid(const Values& rValues) const;

    /**
     * @brief This method looks for a parameter in the node, then in the properties and finally in the process info
     * @param rVariable The variable of the parameter
     * @param rNode The node
     * @param pProperties The properties, it can be null
     * @param rCurrentProcessInfo The current instance of the process info
     * @return The value of the parameter, zero if it is not defined
     */
    static double GetParameter(
        const Variable<double>& rVariable,
        const Node& rNode,
        const Properties* pProperties,
        const ProcessInfo& rCurrentProcessInfo
        );

    /**
     * @brief This method returns the state of a node, from the historical database if it is there
     * @param rVariable The variable of the state
     * @param rNode The node
     * @return The value, zero if it is not defined yet
     */
    static double GetState(
        const Variable<double>& rVariable,
        const Node& rNode
        );

    /**
     * @brief This method returns the time step, for the laws which depend on the slip velocity
     * @param rCurrentProcessInfo The current instance of the process info
     * @return DELTA_TIME, there is an error if it is not positive
     */
    static double GetTimeStep(const ProcessInfo& rCurrentProcessInfo);

    /**
     * @brief This method throws an error if a parameter is not valid, looking for it in the properties and then in the process info
     * @param rVariable The variable of the parameter
     * @param rMaterialProperties The properties to check
     * @param rCurrentProcessInfo The current instance of the process info
     * @param IsMandatory If the parameter must be defined
     * @param Range The admissible values
     */
    void CheckParameter(
        const Variable<double>& rVariable,
        const Properties& rMaterialProperties,
        const ProcessInfo& rCurrentProcessInfo,
        const bool IsMandatory,
        const ParameterRange Range
        ) const;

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

/**
 * @brief Registers a frictional law, in the same way that KRATOS_REGISTER_CONSTITUTIVE_LAW does with the constitutive laws
 * @param name The name of the law
 * @param reference The prototype of the law
 */
#ifdef KRATOS_REGISTER_FRICTIONAL_LAW
#undef KRATOS_REGISTER_FRICTIONAL_LAW
#endif
#define KRATOS_REGISTER_FRICTIONAL_LAW(name, reference)                                                             \
    KratosComponents<FrictionalLaw>::Add(name, reference);                                                          \
    if(!Registry::HasItem("frictional_laws."+Registry::GetCurrentSource()+"."+name) &&                              \
       !Registry::HasItem("components."+std::string(name))){                                                        \
        Registry::AddItem<RegistryItem>("frictional_laws."+Registry::GetCurrentSource()+"."+name);                  \
        Registry::AddItem<RegistryItem>("components."+std::string(name));                                           \
    }                                                                                                               \
    Serializer::Register(name, reference);

///@}
///@name Input and output
///@{

/// output stream function
inline std::ostream& operator << (
    std::ostream& rOStream,
    const FrictionalLaw& rThis
    )
{
    rThis.PrintInfo(rOStream);
    rThis.PrintData(rOStream);

    return rOStream;
}

///@}

}  // namespace Kratos.
