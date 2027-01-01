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
#include <unordered_map>
#include <unordered_set>

// External includes

// Project includes
#include "includes/checks.h"
#include "utilities/atomic_utilities.h"
#include "utilities/math_utils.h"
#include "utilities/mortar_utilities.h"
#include "utilities/mortar_dual_basis_utility.h"
#include "custom_conditions/quadratic_mortar_contact_condition.h"
#include "custom_utilities/active_set_utilities.h"

namespace Kratos
{

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
Condition::Pointer QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::Create(
    IndexType NewId,
    NodesArrayType const& rThisNodes,
    PropertiesType::Pointer pProperties
    ) const
{
    return Kratos::make_intrusive<QuadraticMortarContactCondition>(NewId, this->GetParentGeometry().Create(rThisNodes), pProperties);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
Condition::Pointer QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::Create(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties
    ) const
{
    return Kratos::make_intrusive<QuadraticMortarContactCondition>(NewId, pGeometry, pProperties);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
Condition::Pointer QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::Create(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties,
    GeometryType::Pointer pMasterGeometry
    ) const
{
    return Kratos::make_intrusive<QuadraticMortarContactCondition>(NewId, pGeometry, pProperties, pMasterGeometry);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    BaseType::Initialize(rCurrentProcessInfo);

    this->Set(ISOLATED, false);

    if constexpr (KernelsType::IsFrictional) {
        mPreviousOperators.Initialize();
        mPreviousOperatorsInitialized = false;
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    BaseType::InitializeSolutionStep(rCurrentProcessInfo);

    if constexpr (KernelsType::IsFrictional) {
        if (!mPreviousOperatorsInitialized) {
            mPreviousOperators.Initialize();
            OperatorData operators;
            if (CalculateOperators({}, false, operators)) {
                noalias(mPreviousOperators.DOperator) = operators.GapD;
                noalias(mPreviousOperators.MOperator) = operators.M;
            }
            mPreviousOperatorsInitialized = true;
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    BaseType::FinalizeSolutionStep(rCurrentProcessInfo);

    mPreviousOperatorsInitialized = false;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    CalculateConditionSystem(&rLeftHandSideMatrix, &rRightHandSideVector, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    CalculateConditionSystem(&rLeftHandSideMatrix, nullptr, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    CalculateConditionSystem(nullptr, &rRightHandSideVector, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::CalculateMassMatrix(
    MatrixType& rMassMatrix,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    rMassMatrix.resize(0, 0, false);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::CalculateDampingMatrix(
    MatrixType& rDampingMatrix,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    rDampingMatrix.resize(0, 0, false);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::AddExplicitContribution(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    OperatorData operators;
    const bool is_valid = CalculateOperators({}, false, operators);
    this->Set(ISOLATED, !is_valid);
    if (!is_valid) return;

    GeometryType& r_slave_geometry = this->GetParentGeometry();
    typename KernelsType::NodalData data;
    noalias(data.SlaveCoordinates) = MortarUtilities::GetCoordinates<TDim, TNumNodes>(r_slave_geometry);
    noalias(data.MasterCoordinates) = MortarUtilities::GetCoordinates<TDim, TNumNodesMaster>(this->GetPairedGeometry());
    noalias(data.Normals) = MortarUtilities::GetVariableMatrix<TDim, TNumNodes>(r_slave_geometry, NORMAL, 0);
    noalias(data.Multipliers) = ZeroMatrix(data.Multipliers.size1(), data.Multipliers.size2());
    if constexpr (KernelsType::IsFrictional) SetPreviousState(data, operators, rCurrentProcessInfo);
    for (IndexType i_node = 0; i_node < TNumNodes; ++i_node) {
        AtomicAdd(r_slave_geometry[i_node].FastGetSolutionStepValue(WEIGHTED_GAP), KernelsType::CalculateWeightedGap(data, operators.GapD, operators.M, i_node));
        if constexpr (KernelsType::IsFrictional) {
            const auto weighted_slip = KernelsType::CalculateWeightedSlip(data, operators.GapD, operators.M, i_node);
            array_1d<double, 3>& r_weighted_slip = r_slave_geometry[i_node].FastGetSolutionStepValue(WEIGHTED_SLIP);
            for (IndexType i_dim = 0; i_dim < TDim; ++i_dim) AtomicAdd(r_weighted_slip[i_dim], weighted_slip[i_dim]);
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::AddExplicitContribution(
    const VectorType& rRHSVector,
    const Variable<VectorType>& rRHSVariable,
    const Variable<double>& rDestinationVariable,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    KRATOS_TRY

    OperatorData operators;
    if (!CalculateOperators({}, false, operators)) return;

    // The sum of the row, as D is not diagonal
    GeometryType& r_slave_geometry = this->GetParentGeometry();
    for (IndexType i_node = 0; i_node < TNumNodes; ++i_node) {
        AtomicAdd(r_slave_geometry[i_node].GetValue(rDestinationVariable), sum(row(operators.D, i_node)));
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    KRATOS_TRY

    DofsVectorType dofs;
    GetDofList(dofs, rCurrentProcessInfo);
    rResult.resize(dofs.size(), false);
    for (IndexType i = 0; i < dofs.size(); ++i) {
        rResult[i] = dofs[i]->EquationId();
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::GetDofList(
    DofsVectorType& rConditionalDofList,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    KRATOS_TRY

    const auto exterior_nodes = GetExteriorNodes(rCurrentProcessInfo);
    rConditionalDofList.clear();
    rConditionalDofList.reserve(KernelsType::MatrixSize + TDim * exterior_nodes.size());

    const auto add_displacements = [&rConditionalDofList](const Node& rNode) {
        rConditionalDofList.push_back(rNode.pGetDof(DISPLACEMENT_X));
        rConditionalDofList.push_back(rNode.pGetDof(DISPLACEMENT_Y));
        if constexpr (TDim == 3) rConditionalDofList.push_back(rNode.pGetDof(DISPLACEMENT_Z));
    };

    for (const Node& r_node : this->GetPairedGeometry()) add_displacements(r_node);
    for (const Node& r_node : this->GetParentGeometry()) add_displacements(r_node);
    for (const Node& r_node : this->GetParentGeometry()) {
        if constexpr (TFormulation == FrictionalCase::FRICTIONLESS) {
            rConditionalDofList.push_back(r_node.pGetDof(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE));
        } else if constexpr (!KernelsType::IsPenalty) {
            rConditionalDofList.push_back(r_node.pGetDof(VECTOR_LAGRANGE_MULTIPLIER_X));
            rConditionalDofList.push_back(r_node.pGetDof(VECTOR_LAGRANGE_MULTIPLIER_Y));
            if constexpr (TDim == 3) rConditionalDofList.push_back(r_node.pGetDof(VECTOR_LAGRANGE_MULTIPLIER_Z));
        }
    }
    for (const Node* p_node : exterior_nodes) add_displacements(*p_node);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
int QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const int check = BaseType::Check(rCurrentProcessInfo);

    KRATOS_ERROR_IF(this->GetParentGeometry().PointsNumber() != TNumNodes || this->GetPairedGeometry().PointsNumber() != TNumNodesMaster) << "Wrong number of nodes in " << Info() << std::endl;
    for (const Node& r_node : this->GetParentGeometry()) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(NORMAL, r_node)
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(WEIGHTED_GAP, r_node)
        if constexpr (TFormulation == FrictionalCase::FRICTIONLESS) {
            KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE, r_node)
            KRATOS_CHECK_DOF_IN_NODE(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE, r_node)
        } else if constexpr (!KernelsType::IsPenalty) {
            KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(VECTOR_LAGRANGE_MULTIPLIER, r_node)
            KRATOS_CHECK_DOF_IN_NODE(VECTOR_LAGRANGE_MULTIPLIER_X, r_node)
            KRATOS_CHECK_DOF_IN_NODE(VECTOR_LAGRANGE_MULTIPLIER_Y, r_node)
            if constexpr (TDim == 3) KRATOS_CHECK_DOF_IN_NODE(VECTOR_LAGRANGE_MULTIPLIER_Z, r_node)
        }
        if constexpr (KernelsType::IsFrictional) KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(WEIGHTED_SLIP, r_node)
    }

    return check;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
bool QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::CalculateOperators(
    const DeltaNormalsType& rDeltaNormals,
    const bool ComputeDerivatives,
    OperatorData& rOperators
    ) const
{
    const GeometryType& r_slave_geometry = this->GetParentGeometry();
    const auto slave_coordinates = MortarUtilities::GetCoordinates<TDim, TNumNodes>(r_slave_geometry);
    const auto master_coordinates = MortarUtilities::GetCoordinates<TDim, TNumNodesMaster>(this->GetPairedGeometry());

    constexpr double condition_number_limit = KernelsType::IsPenalty ? MortarDualBasisUtility<TNumNodes>::DefaultConditionNumberLimit : MortarDualBasisUtility<TNumNodes>::ContactConditionNumberLimit;
    bool is_valid;
    typename IntegrationUtility::DualData dual_data;
    if constexpr (TDim == 2) {
        typename IntegrationUtility::NormalData normal_data;
        noalias(normal_data.Normals) = MortarUtilities::GetVariableMatrix<TDim, TNumNodes>(r_slave_geometry, NORMAL, 0);
        for (IndexType i_dof = 0; i_dof < normal_data.DeltaNormals.size(); ++i_dof) {
            if (i_dof < rDeltaNormals.size()) {
                noalias(normal_data.DeltaNormals[i_dof]) = rDeltaNormals[i_dof];
            } else {
                noalias(normal_data.DeltaNormals[i_dof]) = ZeroMatrix(TNumNodes, TDim);
            }
        }
        is_valid = IntegrationUtility::CalculatePairOperators(slave_coordinates, normal_data, master_coordinates, dual_data, rOperators, condition_number_limit, MortarDualBasisUtility<TNumNodes>::ContactAlpha);
    } else {
        typename IntegrationUtility::Settings settings;
        settings.ComputeDerivatives = ComputeDerivatives;
        settings.Alpha = TNumNodes == 3 ? 0.0 : MortarDualBasisUtility<TNumNodes>::ContactAlpha; // With 3 nodes that value is the one of the line3, not of the tri3
        settings.ConditionNumberLimit = condition_number_limit;
        is_valid = IntegrationUtility::CalculatePairOperators(slave_coordinates, master_coordinates, settings, dual_data, rOperators);
    }

    // D is only lumped to condense the multipliers. Without them the same operator is used in the gap and in the forces, so these are
    // the derivative of an energy
    if constexpr (KernelsType::IsPenalty) {
        noalias(rOperators.D) = rOperators.GapD;
        rOperators.DeltaD = rOperators.DeltaGapD;
    }

    return is_valid;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::SetPreviousState(
    typename KernelsType::NodalData& rData,
    const OperatorData& rOperators,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    if constexpr (KernelsType::IsFrictional) {
        noalias(rData.PreviousSlaveCoordinates) = MortarUtilities::GetCoordinates<TDim, TNumNodes>(this->GetParentGeometry(), false, 1);
        noalias(rData.PreviousMasterCoordinates) = MortarUtilities::GetCoordinates<TDim, TNumNodesMaster>(this->GetPairedGeometry(), false, 1);
        noalias(rData.PreviousD) = mPreviousOperators.DOperator;
        noalias(rData.PreviousM) = mPreviousOperators.MOperator;
        const double threshold = rCurrentProcessInfo[OPERATOR_THRESHOLD];
        rData.IsObjectiveSlip = norm_frobenius(rOperators.GapD - rData.PreviousD) > threshold && norm_frobenius(rOperators.M - rData.PreviousM) > threshold;
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::SetFrictionDirection(typename KernelsType::NodalData& rData) const
{
    if constexpr (TFormulation == FrictionalCase::FRICTIONAL) {
        for (IndexType i_node = 0; i_node < TNumNodes; ++i_node) {
            const Node& r_node = this->GetParentGeometry()[i_node];
            if (!rData.IsActive[i_node] || !rData.IsSlip[i_node] || !r_node.Has(NUMBER_CONTACT_PAIRS)) continue;

            const double slip_stiffness = ActiveSetUtilities::ComputeSlipStiffness(r_node, rData.PenaltyParameter[i_node]);
            const array_1d<double, 3>& r_normal = r_node.FastGetSolutionStepValue(NORMAL);
            const array_1d<double, 3> scaled_multiplier = rData.ScaleFactor * r_node.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER);
            array_1d<double, 3> z = scaled_multiplier + slip_stiffness * r_node.FastGetSolutionStepValue(WEIGHTED_SLIP);
            z -= inner_prod(z, r_normal) * r_normal;
            const double norm_z = norm_2(z);
            if (!(norm_z > std::numeric_limits<double>::epsilon())) continue;

            for (IndexType i_dim = 0; i_dim < TDim; ++i_dim) rData.Tangents(i_node, i_dim) = z[i_dim] / norm_z;
            rData.TangentNorm[i_node] = norm_z;
            rData.SlipStiffness[i_node] = slip_stiffness;
            rData.TotalPressure[i_node] = r_node.GetValue(NUMBER_CONTACT_PAIRS) * inner_prod(scaled_multiplier, r_normal) + rData.PenaltyParameter[i_node] * r_node.FastGetSolutionStepValue(WEIGHTED_GAP);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::CalculateExteriorDerivatives(
    const DeltaNormalsType& rDeltaNormals,
    const OperatorData& rOperators,
    typename KernelsType::OperatorDerivatives& rDerivatives
    ) const
{
    if constexpr (TDim == 2) {
        constexpr IndexType num_dofs = KernelsType::NumDofs;
        constexpr IndexType num_slave_dofs = KernelsType::NumSlaveDofs;
        const IndexType number_exterior_dofs = rDeltaNormals.size() - num_slave_dofs;
        rDerivatives.DeltaD.reserve(number_exterior_dofs);
        rDerivatives.DeltaM.reserve(number_exterior_dofs);
        rDerivatives.DeltaGapD.reserve(number_exterior_dofs);

        // The derivatives are linear in the ones of the normals. So the ones of the exterior DoF are added to the ones of the pair,
        // and the difference between both results is what we look for
        for (IndexType begin = 0; begin < number_exterior_dofs; begin += num_dofs) {
            const IndexType size = std::min(num_dofs, number_exterior_dofs - begin);
            DeltaNormalsType total_delta_normals(num_dofs, ZeroMatrix(TNumNodes, TDim));
            for (IndexType i = 0; i < num_slave_dofs; ++i) noalias(total_delta_normals[i]) = rDeltaNormals[i];
            for (IndexType i = 0; i < size; ++i) noalias(total_delta_normals[i]) += rDeltaNormals[num_slave_dofs + begin + i];

            OperatorData operators;
            CalculateOperators(total_delta_normals, true, operators);
            for (IndexType i = 0; i < size; ++i) {
                rDerivatives.DeltaD.push_back(operators.DeltaD[i] - rOperators.DeltaD[i]);
                rDerivatives.DeltaM.push_back(operators.DeltaM[i] - rOperators.DeltaM[i]);
                rDerivatives.DeltaGapD.push_back(operators.DeltaGapD[i] - rOperators.DeltaGapD[i]);
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::CalculateDeltaNormals(DeltaNormalsType& rDeltaNormals) const
{
    const GeometryType& r_slave_geometry = this->GetParentGeometry();

    // The column of each node
    std::unordered_map<IndexType, IndexType> columns;
    for (const Node& r_node : r_slave_geometry) columns.insert({r_node.Id(), columns.size()});

    // The normal of a facet in one of its nodes, and its derivatives, added to the ones of a node of the condition
    Matrix local_coordinates, jacobian, gradients;
    const auto add_facet = [&](const GeometryType& rFacet, const IndexType LocalNode, const IndexType Node, array_1d<double, 3>& rSumNormals) {
        array_1d<double, 3> point = ZeroVector(3);
        rFacet.PointsLocalCoordinates(local_coordinates);
        for (IndexType i = 0; i < TDim - 1; ++i) point[i] = local_coordinates(LocalNode, i);
        rFacet.Jacobian(jacobian, point);
        rFacet.ShapeFunctionsLocalGradients(gradients, point);

        array_1d<double, 3> tangent_xi = ZeroVector(3), tangent_eta = ZeroVector(3), delta_xi, delta_eta, normal, delta_normal, aux;
        for (IndexType i = 0; i < TDim; ++i) tangent_xi[i] = jacobian(i, 0);
        if constexpr (TDim == 2) {
            tangent_eta[2] = 1.0;
        } else {
            for (IndexType i = 0; i < TDim; ++i) tangent_eta[i] = jacobian(i, 1);
        }
        MathUtils<double>::CrossProduct(normal, tangent_xi, tangent_eta);
        const double norm_normal = norm_2(normal);
        normal /= norm_normal;
        noalias(rSumNormals) += normal;

        for (IndexType j = 0; j < rFacet.PointsNumber(); ++j) {
            const auto it_column = columns.insert({rFacet[j].Id(), columns.size()}).first;
            if (rDeltaNormals.size() < TDim * columns.size()) rDeltaNormals.resize(TDim * columns.size(), ZeroMatrix(TNumNodes, TDim));
            for (IndexType direction = 0; direction < TDim; ++direction) {
                noalias(delta_xi) = ZeroVector(3);
                noalias(delta_eta) = ZeroVector(3);
                delta_xi[direction] = gradients(j, 0);
                if constexpr (TDim == 3) delta_eta[direction] = gradients(j, 1);
                MathUtils<double>::CrossProduct(delta_normal, delta_xi, tangent_eta);
                MathUtils<double>::CrossProduct(aux, tangent_xi, delta_eta);
                noalias(delta_normal) += aux;
                const double projection = inner_prod(delta_normal, normal);
                for (IndexType i = 0; i < TDim; ++i) {
                    rDeltaNormals[TDim * it_column->second + direction](Node, i) += (delta_normal[i] - projection * normal[i]) / norm_normal;
                }
            }
        }
    };

    // The nodal normals are the normalized sum of the unit normals of the facets
    rDeltaNormals.clear();
    for (IndexType i_node = 0; i_node < TNumNodes; ++i_node) {
        const Node& r_node = r_slave_geometry[i_node];
        array_1d<double, 3> sum_normals = ZeroVector(3);
        if (r_node.Has(NEIGHBOUR_CONDITIONS) && r_node.GetValue(NEIGHBOUR_CONDITIONS).size() > 0) {
            for (const auto& p_neighbour : r_node.GetValue(NEIGHBOUR_CONDITIONS).GetContainer()) {
                const GeometryType& r_facet = p_neighbour->GetGeometry();
                for (IndexType j = 0; j < r_facet.PointsNumber(); ++j) {
                    if (r_facet[j].Id() == r_node.Id()) add_facet(r_facet, j, i_node, sum_normals);
                }
            }
        } else {
            add_facet(r_slave_geometry, i_node, i_node, sum_normals);
        }

        const double norm_sum = norm_2(sum_normals);
        const array_1d<double, 3> normal = sum_normals / norm_sum;
        for (auto& r_delta_normal : rDeltaNormals) {
            double projection = 0.0;
            for (IndexType i = 0; i < TDim; ++i) projection += r_delta_normal(i_node, i) * normal[i];
            for (IndexType i = 0; i < TDim; ++i) r_delta_normal(i_node, i) = (r_delta_normal(i_node, i) - projection * normal[i]) / norm_sum;
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
std::vector<const Node*> QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::GetExteriorNodes(const ProcessInfo& rCurrentProcessInfo) const
{
    std::vector<const Node*> exterior_nodes;
    if (!ConsiderNormalVariation(rCurrentProcessInfo)) return exterior_nodes;

    // NOTE: The order must be the same as in CalculateDeltaNormals
    std::unordered_set<IndexType> ids;
    for (const Node& r_node : this->GetParentGeometry()) ids.insert(r_node.Id());
    for (const Node& r_node : this->GetParentGeometry()) {
        if (!r_node.Has(NEIGHBOUR_CONDITIONS)) continue;
        for (const auto& p_neighbour : r_node.GetValue(NEIGHBOUR_CONDITIONS).GetContainer()) {
            for (const Node& r_other_node : p_neighbour->GetGeometry()) {
                if (ids.insert(r_other_node.Id()).second) exterior_nodes.push_back(&r_other_node);
            }
        }
    }
    return exterior_nodes;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
bool QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::ConsiderNormalVariation(const ProcessInfo& rCurrentProcessInfo)
{
    if (!rCurrentProcessInfo.Has(CONSIDER_NORMAL_VARIATION)) return false;
    const auto normal_variation = static_cast<NormalDerivativesComputation>(rCurrentProcessInfo.GetValue(CONSIDER_NORMAL_VARIATION));
    return normal_variation == NormalDerivativesComputation::ELEMENTAL_DERIVATIVES || normal_variation == NormalDerivativesComputation::NODAL_ELEMENTAL_DERIVATIVES;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::CalculateConditionSystem(
    MatrixType* pLeftHandSideMatrix,
    VectorType* pRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    KRATOS_TRY

    DeltaNormalsType delta_normals;
    if (pLeftHandSideMatrix != nullptr && ConsiderNormalVariation(rCurrentProcessInfo)) CalculateDeltaNormals(delta_normals);
    const DeltaNormalsType slave_delta_normals(delta_normals.begin(), delta_normals.begin() + std::min<IndexType>(delta_normals.size(), KernelsType::NumSlaveDofs));

    OperatorData operators;
    const bool is_valid = this->IsNot(ISOLATED) && CalculateOperators(slave_delta_normals, pLeftHandSideMatrix != nullptr, operators);
    const IndexType size = KernelsType::MatrixSize + TDim * GetExteriorNodes(rCurrentProcessInfo).size();
    if (!is_valid) {
        this->Set(ISOLATED, true);
        if (pLeftHandSideMatrix != nullptr) *pLeftHandSideMatrix = ZeroMatrix(size, size);
        if (pRightHandSideVector != nullptr) *pRightHandSideVector = ZeroVector(size);
        return;
    }

    // The state of the nodes
    const GeometryType& r_slave_geometry = this->GetParentGeometry();
    typename KernelsType::NodalData data;
    noalias(data.SlaveCoordinates) = MortarUtilities::GetCoordinates<TDim, TNumNodes>(r_slave_geometry);
    noalias(data.MasterCoordinates) = MortarUtilities::GetCoordinates<TDim, TNumNodesMaster>(this->GetPairedGeometry());
    noalias(data.Normals) = MortarUtilities::GetVariableMatrix<TDim, TNumNodes>(r_slave_geometry, NORMAL, 0);
    data.ScaleFactor = rCurrentProcessInfo[SCALE_FACTOR];
    for (IndexType i_node = 0; i_node < TNumNodes; ++i_node) {
        const Node& r_node = r_slave_geometry[i_node];
        data.PenaltyParameter[i_node] = r_node.GetValue(INITIAL_PENALTY);
        data.DynamicFactor[i_node] = r_node.GetValue(DYNAMIC_FACTOR);
        data.IsActive[i_node] = r_node.Is(ACTIVE);
        if constexpr (TFormulation == FrictionalCase::FRICTIONLESS) {
            data.Multipliers(i_node, 0) = r_node.FastGetSolutionStepValue(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE);
        } else if constexpr (!KernelsType::IsPenalty) {
            const array_1d<double, 3>& r_multiplier = r_node.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER);
            for (IndexType i_dim = 0; i_dim < TDim; ++i_dim) data.Multipliers(i_node, i_dim) = r_multiplier[i_dim];
        }
        if constexpr (KernelsType::IsFrictional) {
            data.FrictionCoefficient[i_node] = r_node.GetValue(FRICTION_COEFFICIENT);
            data.IsSlip[i_node] = r_node.Is(SLIP);
        }
    }
    if constexpr (KernelsType::IsFrictional) {
        noalias(data.Tangents) = MortarUtilities::ComputeTangentMatrix<TNumNodes, TDim>(r_slave_geometry);
        data.TangentFactor = rCurrentProcessInfo[TANGENT_FACTOR];
        SetPreviousState(data, operators, rCurrentProcessInfo);
        SetFrictionDirection(data);
    }

    if (pLeftHandSideMatrix != nullptr) {
        typename KernelsType::OperatorDerivatives exterior_derivatives;
        if (delta_normals.size() > KernelsType::NumSlaveDofs) CalculateExteriorDerivatives(delta_normals, operators, exterior_derivatives);
        KernelsType::CalculateLHS(data, operators, delta_normals, exterior_derivatives, *pLeftHandSideMatrix);
    }
    if (pRightHandSideVector != nullptr) {
        KernelsType::CalculateRHS(data, operators, *pRightHandSideVector);
        pRightHandSideVector->resize(size, true);
        for (IndexType i = KernelsType::MatrixSize; i < size; ++i) (*pRightHandSideVector)[i] = 0.0;
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template class QuadraticMortarContactCondition<2, 3, 3, FrictionalCase::FRICTIONLESS>;
template class QuadraticMortarContactCondition<2, 3, 2, FrictionalCase::FRICTIONLESS>;
template class QuadraticMortarContactCondition<3, 6, 6, FrictionalCase::FRICTIONLESS>;
template class QuadraticMortarContactCondition<3, 6, 3, FrictionalCase::FRICTIONLESS>;
template class QuadraticMortarContactCondition<3, 8, 8, FrictionalCase::FRICTIONLESS>;
template class QuadraticMortarContactCondition<3, 8, 4, FrictionalCase::FRICTIONLESS>;
template class QuadraticMortarContactCondition<3, 9, 9, FrictionalCase::FRICTIONLESS>;
template class QuadraticMortarContactCondition<3, 9, 4, FrictionalCase::FRICTIONLESS>;
template class QuadraticMortarContactCondition<2, 3, 3, FrictionalCase::FRICTIONLESS_COMPONENTS>;
template class QuadraticMortarContactCondition<2, 3, 2, FrictionalCase::FRICTIONLESS_COMPONENTS>;
template class QuadraticMortarContactCondition<3, 6, 6, FrictionalCase::FRICTIONLESS_COMPONENTS>;
template class QuadraticMortarContactCondition<3, 6, 3, FrictionalCase::FRICTIONLESS_COMPONENTS>;
template class QuadraticMortarContactCondition<3, 8, 8, FrictionalCase::FRICTIONLESS_COMPONENTS>;
template class QuadraticMortarContactCondition<3, 8, 4, FrictionalCase::FRICTIONLESS_COMPONENTS>;
template class QuadraticMortarContactCondition<3, 9, 9, FrictionalCase::FRICTIONLESS_COMPONENTS>;
template class QuadraticMortarContactCondition<3, 9, 4, FrictionalCase::FRICTIONLESS_COMPONENTS>;
template class QuadraticMortarContactCondition<2, 3, 3, FrictionalCase::FRICTIONLESS_PENALTY>;
template class QuadraticMortarContactCondition<2, 3, 2, FrictionalCase::FRICTIONLESS_PENALTY>;
template class QuadraticMortarContactCondition<3, 6, 6, FrictionalCase::FRICTIONLESS_PENALTY>;
template class QuadraticMortarContactCondition<3, 6, 3, FrictionalCase::FRICTIONLESS_PENALTY>;
template class QuadraticMortarContactCondition<3, 8, 8, FrictionalCase::FRICTIONLESS_PENALTY>;
template class QuadraticMortarContactCondition<3, 8, 4, FrictionalCase::FRICTIONLESS_PENALTY>;
template class QuadraticMortarContactCondition<3, 9, 9, FrictionalCase::FRICTIONLESS_PENALTY>;
template class QuadraticMortarContactCondition<3, 9, 4, FrictionalCase::FRICTIONLESS_PENALTY>;
template class QuadraticMortarContactCondition<2, 2, 2, FrictionalCase::FRICTIONAL>;
template class QuadraticMortarContactCondition<3, 3, 3, FrictionalCase::FRICTIONAL>;
template class QuadraticMortarContactCondition<3, 4, 4, FrictionalCase::FRICTIONAL>;
template class QuadraticMortarContactCondition<3, 3, 4, FrictionalCase::FRICTIONAL>;
template class QuadraticMortarContactCondition<3, 4, 3, FrictionalCase::FRICTIONAL>;
template class QuadraticMortarContactCondition<2, 3, 3, FrictionalCase::FRICTIONAL>;
template class QuadraticMortarContactCondition<2, 3, 2, FrictionalCase::FRICTIONAL>;
template class QuadraticMortarContactCondition<3, 6, 6, FrictionalCase::FRICTIONAL>;
template class QuadraticMortarContactCondition<3, 6, 3, FrictionalCase::FRICTIONAL>;
template class QuadraticMortarContactCondition<3, 8, 8, FrictionalCase::FRICTIONAL>;
template class QuadraticMortarContactCondition<3, 8, 4, FrictionalCase::FRICTIONAL>;
template class QuadraticMortarContactCondition<3, 9, 9, FrictionalCase::FRICTIONAL>;
template class QuadraticMortarContactCondition<3, 9, 4, FrictionalCase::FRICTIONAL>;
template class QuadraticMortarContactCondition<2, 2, 2, FrictionalCase::FRICTIONAL_PENALTY>;
template class QuadraticMortarContactCondition<3, 3, 3, FrictionalCase::FRICTIONAL_PENALTY>;
template class QuadraticMortarContactCondition<3, 4, 4, FrictionalCase::FRICTIONAL_PENALTY>;
template class QuadraticMortarContactCondition<3, 3, 4, FrictionalCase::FRICTIONAL_PENALTY>;
template class QuadraticMortarContactCondition<3, 4, 3, FrictionalCase::FRICTIONAL_PENALTY>;
template class QuadraticMortarContactCondition<2, 3, 3, FrictionalCase::FRICTIONAL_PENALTY>;
template class QuadraticMortarContactCondition<2, 3, 2, FrictionalCase::FRICTIONAL_PENALTY>;
template class QuadraticMortarContactCondition<3, 6, 6, FrictionalCase::FRICTIONAL_PENALTY>;
template class QuadraticMortarContactCondition<3, 6, 3, FrictionalCase::FRICTIONAL_PENALTY>;
template class QuadraticMortarContactCondition<3, 8, 8, FrictionalCase::FRICTIONAL_PENALTY>;
template class QuadraticMortarContactCondition<3, 8, 4, FrictionalCase::FRICTIONAL_PENALTY>;
template class QuadraticMortarContactCondition<3, 9, 9, FrictionalCase::FRICTIONAL_PENALTY>;
template class QuadraticMortarContactCondition<3, 9, 4, FrictionalCase::FRICTIONAL_PENALTY>;

} // namespace Kratos
