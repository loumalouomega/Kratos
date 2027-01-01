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
#include <type_traits>
#include <variant>

// External includes

// Project includes
#include "custom_conditions/paired_condition.h"
#include "custom_utilities/mortar_contact_kernels.h"
#include "includes/mortar_classes.h"
#include "utilities/mortar_line_integration_utility.h"
#include "utilities/mortar_surface_integration_utility.h"

namespace Kratos
{

///@name Kratos Classes
///@{

/**
 * @class QuadraticMortarContactCondition
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Mortar contact between a quadratic slave geometry and a master geometry
 * @details The formulations are the same as in the conditions for the linear geometries, see MortarContactKernels. The integration,
 * with consistent linearization, is done by MortarLineIntegrationUtility and MortarSurfaceIntegrationUtility, always with order 5.
 *
 * The dual shape functions are defined on the overlap of each pair, as in the linear geometries. The basis transformation uses
 * MortarDualBasisUtility::ContactAlpha, so the integrals are positive also on partially covered facets. The dual shape functions
 * change of sign, so on a narrow overlap they extrapolate the gap to the rest of the facet and an open facet can have negative
 * weighted gaps. There, see MortarDualBasisUtility::ContactConditionNumberLimit, the transformed shape functions are used instead,
 * see MortarDualBasisUtility::CalculateSliverAe. D is then lumped in the forces, to condense the multipliers, except with the penalty
 * formulation, which does not have them. The pairs without overlap have the flag ISOLATED.
 *
 * If CONSIDER_NORMAL_VARIATION is ELEMENTAL_DERIVATIVES or NODAL_ELEMENTAL_DERIVATIVES the derivatives of the nodal normals are considered. They are averaged
 * between the facets of each node, so they depend on the displacements of all of them. If the nodes have NEIGHBOUR_CONDITIONS
 * these DoF are added to the condition, after its own DoF. Otherwise only the derivative of the own facet is considered
 *
 * With friction the slip is computed with the mortar operators of the previous step, or with the increment of the positions if the
 * variation of the operators is below OPERATOR_THRESHOLD. The direction of the friction is the one of the multiplier plus the
 * slip multiplied by a stiffness, see ActiveSetUtilities::ComputeSlipStiffness, and it is considered in the linearization.
 * For this reason the FRICTIONAL formulation is also available for the linear geometries, as ALMConsistentFrictionalMortarContactCondition.
 * Also FRICTIONAL_PENALTY, as PenaltyConsistentFrictionalMortarContactCondition, because in PenaltyMethodFrictionalMortarContactCondition the
 * friction is proportional to the variation of the mortar operators in the step
 * @tparam TDim The dimension of work
 * @tparam TNumNodes The number of nodes of the slave
 * @tparam TNumNodesMaster The number of nodes of the master
 * @tparam TFormulation The formulation: FRICTIONLESS, FRICTIONLESS_COMPONENTS, FRICTIONLESS_PENALTY, FRICTIONAL or FRICTIONAL_PENALTY
 */
template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) QuadraticMortarContactCondition
    : public PairedCondition
{
public:
    ///@name Type Definitions
    ///@{

    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION( QuadraticMortarContactCondition );

    using BaseType = PairedCondition;

    using IndexType = std::size_t;

    using KernelsType = MortarContactKernels<TDim, TNumNodes, TNumNodesMaster, TFormulation>;

    /// The mortar operators of the previous step, only with friction
    using PreviousOperatorsType = std::conditional_t<KernelsType::IsFrictional, MortarOperator<TNumNodes, TNumNodesMaster>, std::monostate>;

    /// The integration utility
    using IntegrationUtility = typename std::conditional<TDim == 2, MortarLineIntegrationUtility<TNumNodes, TNumNodesMaster>, MortarSurfaceIntegrationUtility<TNumNodes, TNumNodesMaster>>::type;

    using OperatorData = typename IntegrationUtility::OperatorData;

    /// The derivatives of the nodal normals: first respect to the slave DoF of the condition, then to the exterior ones
    using DeltaNormalsType = std::vector<typename KernelsType::SlaveNodalType>;

    ///@}
    ///@name Life Cycle
    ///@{

    QuadraticMortarContactCondition() : BaseType() {}

    QuadraticMortarContactCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry
        ) : BaseType(NewId, pGeometry)
    {}

    QuadraticMortarContactCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties
        ) : BaseType(NewId, pGeometry, pProperties)
    {}

    QuadraticMortarContactCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties,
        GeometryType::Pointer pMasterGeometry
        ) : BaseType(NewId, pGeometry, pProperties, pMasterGeometry)
    {}

    ~QuadraticMortarContactCondition() override = default;

    ///@}
    ///@name Operations
    ///@{

    Condition::Pointer Create(
        IndexType NewId,
        NodesArrayType const& rThisNodes,
        PropertiesType::Pointer pProperties
        ) const override;

    Condition::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties
        ) const override;

    Condition::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties,
        GeometryType::Pointer pMasterGeometry
        ) const override;

    /**
     * @brief Resets the flag ISOLATED and the operators of the previous step
     */
    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief With friction computes the operators of the previous step, as the nodes have not been moved yet
     */
    void InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief The operators of the previous step must be computed again
     */
    void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLocalSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    void CalculateLeftHandSide(
        MatrixType& rLeftHandSideMatrix,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    void CalculateRightHandSide(
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    /**
     * @brief The contact has no mass
     */
    void CalculateMassMatrix(
        MatrixType& rMassMatrix,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    /**
     * @brief The contact has no damping
     */
    void CalculateDampingMatrix(
        MatrixType& rDampingMatrix,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    /**
     * @brief Adds the contribution of the pair to the WEIGHTED_GAP, and WEIGHTED_SLIP, of the slave nodes, and updates the flag ISOLATED
     */
    void AddExplicitContribution(const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief Adds the integral of the dual shape functions on the pair to the given variable of the slave nodes
     */
    void AddExplicitContribution(
        const VectorType& rRHSVector,
        const Variable<VectorType>& rRHSVariable,
        const Variable<double>& rDestinationVariable,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    using BaseType::AddExplicitContribution;

    /**
     * @brief The order is master displacements, slave displacements, Lagrange multipliers and displacements of the neighbour facets
     */
    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo
        ) const override;

    void GetDofList(
        DofsVectorType& rConditionalDofList,
        const ProcessInfo& rCurrentProcessInfo
        ) const override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    ///@}
    ///@name Inquiry
    ///@{

    bool LinearizesFrictionDirection() const override
    {
        return TFormulation == FrictionalCase::FRICTIONAL;
    }

    ///@}
    ///@name Input and output
    ///@{

    std::string Info() const override
    {
        std::stringstream buffer;
        buffer << "QuadraticMortarContactCondition #" << this->Id();
        return buffer.str();
    }

    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info();
    }

    ///@}

private:
    ///@name Member Variables
    ///@{

    PreviousOperatorsType mPreviousOperators;   /// The operators GapD and M of the previous step, only with friction

    bool mPreviousOperatorsInitialized = false; /// If the operators of the previous step have been computed in this step

    ///@}
    ///@name Private Operations
    ///@{

    /**
     * @brief Computes the mortar operators of the pair on the current configuration
     * @param rDeltaNormals The derivatives of the nodal normals, only used in 2D. It can be empty
     * @param ComputeDerivatives If the derivatives of the operators are needed
     * @param rOperators The resulting operators
     * @return False if the pair does not contribute
     */
    bool CalculateOperators(
        const DeltaNormalsType& rDeltaNormals,
        const bool ComputeDerivatives,
        OperatorData& rOperators
        ) const;

    /**
     * @brief Sets the values of the previous step, needed by the slip
     */
    void SetPreviousState(
        typename KernelsType::NodalData& rData,
        const OperatorData& rOperators,
        const ProcessInfo& rCurrentProcessInfo
        ) const;

    /**
     * @brief Sets the direction of the friction on the sliding nodes, and the values needed by its derivative. Only if the nodes have
     * NUMBER_CONTACT_PAIRS. Otherwise the direction is TANGENT_XI
     */
    void SetFrictionDirection(typename KernelsType::NodalData& rData) const;

    /**
     * @brief Computes the derivatives of the operators respect to the exterior DoF
     * @details Only in 2D, where the projections use the nodal normals. In 3D they do not depend on them
     */
    void CalculateExteriorDerivatives(
        const DeltaNormalsType& rDeltaNormals,
        const OperatorData& rOperators,
        typename KernelsType::OperatorDerivatives& rDerivatives
        ) const;

    /**
     * @brief Computes the derivatives of the nodal normals, in the order of the slave DoF of the condition and then the exterior ones
     */
    void CalculateDeltaNormals(DeltaNormalsType& rDeltaNormals) const;

    /**
     * @brief The nodes of the neighbour facets which are not in the condition, and modify the normals of its nodes
     */
    std::vector<const Node*> GetExteriorNodes(const ProcessInfo& rCurrentProcessInfo) const;

    /**
     * @brief If the derivatives of the normals are considered
     */
    static bool ConsiderNormalVariation(const ProcessInfo& rCurrentProcessInfo);

    /**
     * @brief Computes the local system
     * @param pLeftHandSideMatrix The matrix, not computed if it is a null pointer
     * @param pRightHandSideVector The vector, not computed if it is a null pointer
     */
    void CalculateConditionSystem(
        MatrixType* pLeftHandSideMatrix,
        VectorType* pRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo
        );

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer, PairedCondition );
        if constexpr (KernelsType::IsFrictional) {
            rSerializer.save("PreviousOperators", mPreviousOperators);
            rSerializer.save("PreviousOperatorsInitialized", mPreviousOperatorsInitialized);
        }
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, PairedCondition );
        if constexpr (KernelsType::IsFrictional) {
            rSerializer.load("PreviousOperators", mPreviousOperators);
            rSerializer.load("PreviousOperatorsInitialized", mPreviousOperatorsInitialized);
        }
    }

    ///@}
}; // Class QuadraticMortarContactCondition

///@}

} // namespace Kratos
