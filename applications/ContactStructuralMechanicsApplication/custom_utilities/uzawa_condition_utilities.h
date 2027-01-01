// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//

#pragma once

// System includes
#include <cmath>

// External includes

// Project includes
#include "contact_structural_mechanics_application_variables.h"
#include "custom_utilities/mortar_explicit_contribution_utilities.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class UzawaConditionUtilities
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Common operations of the penalty mortar conditions when they are used inside of the Uzawa augmented Lagrangian loop
 * @tparam TDim The working dimension
 * @tparam TNumNodes The number of nodes of the slave
 * @tparam TFrictional If we are solving a frictional or frictionless problem
 * @tparam TNormalVariation If we are considering normal variation
 * @tparam TNumNodesMaster The number of nodes of the master
 */
template<std::size_t TDim, std::size_t TNumNodes, FrictionalCase TFrictional, bool TNormalVariation, std::size_t TNumNodesMaster>
class UzawaConditionUtilities
{
public:
    ///@name Type Definitions
    ///@{

    /// The index type definition
    using IndexType = std::size_t;

    /// The geometry type
    using GeometryType = Geometry<Node>;

    /// The mortar operators, without derivatives
    using MortarOperatorType = MortarOperator<TNumNodes, TNumNodesMaster>;

    /// The size of the displacement DoFs of the slave and the master
    static constexpr IndexType SlaveSize = TDim * TNumNodes;
    static constexpr IndexType MasterSize = TDim * TNumNodesMaster;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Computes the quantities that the pair contributes to each slave node
     * @param rVariable PAIR_NODAL_AREA or PAIR_WEIGHTED_GAP
     * @param rOutput The values, one for each slave node
     * @param pCondition The pair
     * @param AxisymmetricCase If the condition is axisymmetric
     * @param rCurrentProcessInfo The current process information
     * @return False if the variable is not one of the available ones
     */
    static bool CalculatePairVariable(
        const Variable<Vector>& rVariable,
        Vector& rOutput,
        PairedCondition* pCondition,
        const bool AxisymmetricCase,
        const ProcessInfo& rCurrentProcessInfo
        )
    {
        if (rVariable != PAIR_NODAL_AREA && rVariable != PAIR_WEIGHTED_GAP) return false;

        const MortarOperatorType mortar_operator = CalculateMortarOperator(pCondition, AxisymmetricCase, rCurrentProcessInfo);

        if (rOutput.size() != TNumNodes) rOutput.resize(TNumNodes, false);
        if (rVariable == PAIR_NODAL_AREA) {
            for (IndexType i_node = 0; i_node < TNumNodes; ++i_node) {
                rOutput[i_node] = 0.0;
                for (IndexType j_node = 0; j_node < TNumNodes; ++j_node)
                    rOutput[i_node] += mortar_operator.DOperator(i_node, j_node);
            }
        } else { // The same definition of the nodal WEIGHTED_GAP
            const BoundedMatrix<double, TNumNodes, TDim> D_x1_M_x2 = RelativePosition(pCondition, mortar_operator.DOperator, mortar_operator.MOperator);
            for (IndexType i_node = 0; i_node < TNumNodes; ++i_node) {
                const array_1d<double, 3>& r_normal = pCondition->GetParentGeometry()[i_node].FastGetSolutionStepValue(NORMAL);
                rOutput[i_node] = 0.0;
                for (IndexType i_dim = 0; i_dim < TDim; ++i_dim)
                    rOutput[i_node] -= r_normal[i_dim] * D_x1_M_x2(i_node, i_dim);
            }
        }
        return true;
    }

    /**
     * @brief Computes the weighted slip that the pair contributes to each slave node
     * @details The objective slip is the tangent component of (D - Dold) x1 - (M - Mold) x2. The tangent component of D x1 - M x2 is zero, up to the gap multiplied by the angle between the normals, so here it is computed as - (Dold x1 - Mold x2). It is also zero in the rigid body motions, and its derivatives are exact
     * @param rOutput The slips, one row for each slave node and always three columns
     * @param pCondition The pair
     * @param rPreviousMortarOperators The mortar operators of the previous step
     */
    static void CalculatePairWeightedSlip(
        Matrix& rOutput,
        PairedCondition* pCondition,
        const MortarOperatorType& rPreviousMortarOperators
        )
    {
        const BoundedMatrix<double, TNumNodes, TDim> relative_motion = - RelativePosition(pCondition, rPreviousMortarOperators.DOperator, rPreviousMortarOperators.MOperator);

        rOutput = ZeroMatrix(TNumNodes, 3);
        for (IndexType i_node = 0; i_node < TNumNodes; ++i_node) {
            const array_1d<double, 3>& r_normal = pCondition->GetParentGeometry()[i_node].FastGetSolutionStepValue(NORMAL);
            double normal_motion = 0.0;
            for (IndexType i_dim = 0; i_dim < TDim; ++i_dim) normal_motion += r_normal[i_dim] * relative_motion(i_node, i_dim);
            for (IndexType i_dim = 0; i_dim < TDim; ++i_dim) rOutput(i_node, i_dim) = relative_motion(i_node, i_dim) - normal_motion * r_normal[i_dim];
        }
    }

    /**
     * @brief Adds to the local system the virtual work of the traction of a slave node, traction * (D w1 - M w2)
     * @param rLocalLHS The local LHS, only valid if ComputeLHS is true
     * @param rLocalRHS The local RHS, only valid if ComputeRHS is true
     * @param rMortarConditionMatrices The mortar operators (the derivatives are only available if ComputeLHS is true)
     * @param NodeIndex The index of the slave node
     * @param rTraction The traction
     * @param DeltaTraction Function that computes the derivative of the traction with respect to a DoF, which is given in the order of the derivatives ([SLAVE, MASTER])
     * @param ComputeLHS If the LHS contribution must be added
     * @param ComputeRHS If the RHS contribution must be added
     */
    template<class TMortarConditionMatrices, class TDeltaTraction>
    static void AddTraction(
        Matrix& rLocalLHS,
        Vector& rLocalRHS,
        const TMortarConditionMatrices& rMortarConditionMatrices,
        const IndexType NodeIndex,
        const array_1d<double, TDim>& rTraction,
        TDeltaTraction&& DeltaTraction,
        const bool ComputeLHS,
        const bool ComputeRHS
        )
    {
        /* ORDER - [ MASTER, SLAVE ], while the derivatives are ordered [ SLAVE, MASTER ] */
        const auto& r_D = rMortarConditionMatrices.DOperator;
        const auto& r_M = rMortarConditionMatrices.MOperator;

        if (ComputeRHS) {
            for (IndexType i_dim = 0; i_dim < TDim; ++i_dim) {
                for (IndexType i_node = 0; i_node < TNumNodesMaster; ++i_node)
                    rLocalRHS[i_node * TDim + i_dim] -= rTraction[i_dim] * r_M(NodeIndex, i_node);
                for (IndexType i_node = 0; i_node < TNumNodes; ++i_node)
                    rLocalRHS[MasterSize + i_node * TDim + i_dim] += rTraction[i_dim] * r_D(NodeIndex, i_node);
            }
        }

        if (ComputeLHS) { // LHS = - d(RHS)/du
            for (IndexType i_der = 0; i_der < SlaveSize + MasterSize; ++i_der) {
                const IndexType column = i_der < SlaveSize ? MasterSize + i_der : i_der - SlaveSize;
                const auto& r_delta_D = rMortarConditionMatrices.DeltaDOperator[i_der];
                const auto& r_delta_M = rMortarConditionMatrices.DeltaMOperator[i_der];
                const array_1d<double, TDim> delta_traction = DeltaTraction(i_der);

                for (IndexType i_dim = 0; i_dim < TDim; ++i_dim) {
                    for (IndexType i_node = 0; i_node < TNumNodesMaster; ++i_node)
                        rLocalLHS(i_node * TDim + i_dim, column) += r_delta_M(NodeIndex, i_node) * rTraction[i_dim] + r_M(NodeIndex, i_node) * delta_traction[i_dim];
                    for (IndexType i_node = 0; i_node < TNumNodes; ++i_node)
                        rLocalLHS(MasterSize + i_node * TDim + i_dim, column) -= r_delta_D(NodeIndex, i_node) * rTraction[i_dim] + r_D(NodeIndex, i_node) * delta_traction[i_dim];
                }
            }
        }
    }

    ///@}

private:
    ///@name Private Operations
    ///@{

    /**
     * @brief Computes the mortar operators of the pair in the current configuration (zero if there is not any intersection)
     */
    static MortarOperatorType CalculateMortarOperator(
        PairedCondition* pCondition,
        const bool AxisymmetricCase,
        const ProcessInfo& rCurrentProcessInfo
        )
    {
        const auto& r_properties = pCondition->GetProperties();
        const IndexType integration_order = r_properties.Has(INTEGRATION_ORDER_CONTACT) ? r_properties.GetValue(INTEGRATION_ORDER_CONTACT) : 2;
        MortarOperatorType mortar_operator;
        mortar_operator.Initialize();
        MortarExplicitContributionUtilities<TDim, TNumNodes, TFrictional, TNormalVariation, TNumNodesMaster>::ComputePreviousMortarOperators(pCondition, rCurrentProcessInfo, mortar_operator, integration_order, AxisymmetricCase);
        return mortar_operator;
    }

    /**
     * @brief Computes D x1 - M x2 in the current configuration
     */
    static BoundedMatrix<double, TNumNodes, TDim> RelativePosition(
        PairedCondition* pCondition,
        const BoundedMatrix<double, TNumNodes, TNumNodes>& rDOperator,
        const BoundedMatrix<double, TNumNodes, TNumNodesMaster>& rMOperator
        )
    {
        const BoundedMatrix<double, TNumNodes, TDim> x1 = MortarUtilities::GetCoordinates<TDim, TNumNodes>(pCondition->GetParentGeometry());
        const BoundedMatrix<double, TNumNodesMaster, TDim> x2 = MortarUtilities::GetCoordinates<TDim, TNumNodesMaster>(pCondition->GetPairedGeometry());
        return prod(rDOperator, x1) - prod(rMOperator, x2);
    }

    ///@}
}; // class UzawaConditionUtilities

///@}

} // namespace Kratos
