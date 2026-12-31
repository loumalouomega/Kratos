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
#include <algorithm>

// External includes

// Project includes
#include "includes/define.h"
#include "utilities/mortar_utilities.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_frictional_laws/frictional_law.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class FrictionalThresholdUtilities
 * @ingroup ContactStructuralMechanicsApplication
 * @brief This class evaluates the frictional law in the slave nodes of one paired condition
 * @details It computes the same augmented normal pressure and weighted slip than the functionals of automatic_differentiation, and calls the frictional law with them. It is shared by the ALM and penalty frictional mortar conditions
 * @tparam TDim The dimension of work
 * @tparam TNumNodes The number of nodes of the slave
 * @tparam TNumNodesMaster The number of nodes of the master
 * @author Vicente Mataix Ferrandiz
 */
template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
class FrictionalThresholdUtilities
{
public:
    ///@name Type Definitions
    ///@{

    /// Index type definition
    using IndexType = std::size_t;

    /// The threshold of each slave node, and its derivatives. Zero in the nodes which are not in slip
    struct ThresholdData
    {
        array_1d<double, TNumNodes> ThresholdValue = ZeroVector(TNumNodes);                    /// The threshold, in terms of augmented quantities
        array_1d<double, TNumNodes> DThresholdDNormalPressure = ZeroVector(TNumNodes);         /// The derivative with respect to the augmented normal pressure
        array_1d<double, TNumNodes> DThresholdDSlipNorm = ZeroVector(TNumNodes);               /// The derivative with respect to the norm of the weighted slip
        BoundedMatrix<double, TNumNodes, TDim> SlipDirection = ZeroMatrix(TNumNodes, TDim);    /// The derivative of the norm of the weighted slip with respect to the weighted slip. Without slip, the direction of the trial traction if the threshold increases with the slip, zero otherwise
        BoundedMatrix<double, TNumNodes, TDim> TangentSlave = ZeroMatrix(TNumNodes, TDim);     /// The direction of the tangential traction. The one of the trial traction, or TANGENT_XI if it is not valid
        array_1d<double, TNumNodes> InverseTrialNorm = ZeroVector(TNumNodes);                  /// The inverse of the norm of the trial tangential traction. Zero if the direction is TANGENT_XI
    };

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief This method computes the weight of the slip in the slave nodes, so the slip (length) is the weighted slip divided by it
     * @details It is the integral of the shape functions of the Lagrange multiplier in the previous step, therefore it is constant during the step
     * @param rSlaveGeometry The slave geometry
     * @param rPreviousMortarOperators The mortar operators of the previous converged step
     * @return The weight of each node. If the condition was not in contact, it is the area of the node in the condition
     */
    template<class TPreviousOperators>
    static array_1d<double, TNumNodes> CalculateSlipWeights(
        const Geometry<Node>& rSlaveGeometry,
        const TPreviousOperators& rPreviousMortarOperators
        )
    {
        array_1d<double, TNumNodes> weights;
        for (IndexType i_node = 0; i_node < TNumNodes; ++i_node) {
            weights[i_node] = sum(row(rPreviousMortarOperators.DOperator, i_node));
            if (weights[i_node] < FrictionalLaw::ZeroTolerance) weights[i_node] = rSlaveGeometry.Area()/static_cast<double>(TNumNodes);
        }
        return weights;
    }

    /**
     * @brief This method computes the threshold in the slave nodes in slip
     * @param rSlaveGeometry The slave geometry
     * @param rMasterGeometry The master geometry
     * @param rProperties The properties of the paired condition
     * @param rCurrentProcessInfo The current process info
     * @param rMortarOperators The current mortar operators (DOperator and MOperator)
     * @param rPreviousMortarOperators The mortar operators of the previous converged step
     * @param rDerivativeData The kinematics of the condition
     * @param IsObjectiveSlip If the slip is computed with the increment of the mortar operators (objective) or with the increment of the displacements
     * @tparam TLagrangeMultiplier If the formulation has a vector Lagrange multiplier (ALM) or not (penalty)
     * @return The threshold of each node, and its derivatives
     */
    template<bool TLagrangeMultiplier, class TOperators, class TPreviousOperators, class TDerivativeData>
    static ThresholdData CalculateThreshold(
        const Geometry<Node>& rSlaveGeometry,
        const Geometry<Node>& rMasterGeometry,
        const Properties& rProperties,
        const ProcessInfo& rCurrentProcessInfo,
        const TOperators& rMortarOperators,
        const TPreviousOperators& rPreviousMortarOperators,
        const TDerivativeData& rDerivativeData,
        const bool IsObjectiveSlip
        )
    {
        ThresholdData threshold_data;

        const auto& r_D = rMortarOperators.DOperator;
        const auto& r_M = rMortarOperators.MOperator;
        const BoundedMatrix<double, TNumNodes, TDim> x1 = rDerivativeData.X1 + rDerivativeData.u1;
        const BoundedMatrix<double, TNumNodesMaster, TDim> x2 = rDerivativeData.X2 + rDerivativeData.u2;

        // The relative position and its increment
        const BoundedMatrix<double, TNumNodes, TDim> relative_position = prod(r_D, x1) - prod(r_M, x2);
        BoundedMatrix<double, TNumNodes, TDim> relative_motion; // The one of the functional, used in the trial traction
        BoundedMatrix<double, TNumNodes, TDim> law_motion;      // The one of the current step, used by the law
        if (IsObjectiveSlip) {
            noalias(relative_motion) = relative_position - prod(rPreviousMortarOperators.DOperator, x1) + prod(rPreviousMortarOperators.MOperator, x2);
            noalias(law_motion) = relative_motion;
        } else {
            const BoundedMatrix<double, TNumNodes, TDim> delta_u1 = rDerivativeData.u1 - rDerivativeData.u1old;
            const BoundedMatrix<double, TNumNodesMaster, TDim> delta_u2 = rDerivativeData.u2 - rDerivativeData.u2old;
            noalias(relative_motion) = prod(r_M, delta_u2) - prod(r_D, delta_u1);

            // NOTE: From the second step u1old and u2old are the increments of the previous step (see DerivativeDataFrictional), so u1 - u1old is not the increment of the current one. The law needs the real slip
            const BoundedMatrix<double, TNumNodes, TDim> delta_x1 = x1 - MortarUtilities::GetCoordinates<TDim, TNumNodes>(rSlaveGeometry, false, 1);
            const BoundedMatrix<double, TNumNodesMaster, TDim> delta_x2 = x2 - MortarUtilities::GetCoordinates<TDim, TNumNodesMaster>(rMasterGeometry, false, 1);
            noalias(law_motion) = prod(r_M, delta_x2) - prod(r_D, delta_x1);
        }

        const array_1d<double, TNumNodes> weights = CalculateSlipWeights(rSlaveGeometry, rPreviousMortarOperators);

        for (IndexType i_node = 0; i_node < TNumNodes; ++i_node) {
            const Node& r_node = rSlaveGeometry[i_node];

            // The threshold is only considered in slip
            if (r_node.IsNot(ACTIVE) || r_node.IsNot(SLIP)) continue;

            const array_1d<double, TDim> normal = row(rDerivativeData.NormalSlave, i_node);

            FrictionalLaw::Values values(r_node, &rProperties, rCurrentProcessInfo);

            // The augmented normal pressure. NOTE: It is the contact traction, as SCALE_FACTOR only scales the unknowns (the Lagrange multipliers)
            values.NormalPressure = - rDerivativeData.PenaltyParameter[i_node] * inner_prod(row(relative_position, i_node), normal);
            if constexpr (TLagrangeMultiplier) {
                const array_1d<double, 3>& r_lagrange_multiplier = r_node.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER);
                for (IndexType i_dim = 0; i_dim < TDim; ++i_dim) {
                    values.NormalPressure += rDerivativeData.ScaleFactor * r_lagrange_multiplier[i_dim] * normal[i_dim];
                }
            }

            // The weighted slip
            const double normal_motion = inner_prod(row(relative_motion, i_node), normal);
            const double law_normal_motion = inner_prod(row(law_motion, i_node), normal);
            array_1d<double, 3> functional_slip = ZeroVector(3);
            for (IndexType i_dim = 0; i_dim < TDim; ++i_dim) {
                functional_slip[i_dim] = relative_motion(i_node, i_dim) - normal_motion * normal[i_dim];
                values.WeightedSlip[i_dim] = law_motion(i_node, i_dim) - law_normal_motion * normal[i_dim];
            }
            values.SlipNorm = norm_2(values.WeightedSlip);
            values.Weight = weights[i_node];

            // The trial tangential traction, the one that the condition would have in stick
            array_1d<double, 3> trial_traction = rDerivativeData.TangentFactor * rDerivativeData.PenaltyParameter[i_node] * functional_slip;
            if constexpr (TLagrangeMultiplier) {
                const array_1d<double, 3>& r_lagrange_multiplier = r_node.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER);
                double normal_lagrange_multiplier = 0.0;
                for (IndexType i_dim = 0; i_dim < TDim; ++i_dim) {
                    normal_lagrange_multiplier += r_lagrange_multiplier[i_dim] * normal[i_dim];
                }
                for (IndexType i_dim = 0; i_dim < TDim; ++i_dim) {
                    trial_traction[i_dim] += rDerivativeData.ScaleFactor * (r_lagrange_multiplier[i_dim] - normal_lagrange_multiplier * normal[i_dim]);
                }
            }

            // The tangential traction is opposed to the relative motion, so an opposite slip is not a valid one, but the result of an iteration. It is not considered
            if (inner_prod(trial_traction, values.WeightedSlip) <= 0.0) {
                values.WeightedSlip = ZeroVector(3);
                values.SlipNorm = 0.0;
            }

            // Calling the law
            const auto& r_law = FrictionalLaw::GetLaw(r_node, &rProperties);
            r_law.CalculateThreshold(values);

            threshold_data.ThresholdValue[i_node] = values.Threshold;
            threshold_data.DThresholdDNormalPressure[i_node] = values.DThresholdDNormalPressure;
            threshold_data.DThresholdDSlipNorm[i_node] = values.DThresholdDSlipNorm;
            // The direction of the traction
            const double norm_trial = norm_2(trial_traction);
            // NOTE: With pure slip, a node may be in slip with a trial traction lower than the threshold. Then the multiplier can be opposed to the slip, and its direction is not valid
            const bool has_direction = norm_trial > (TLagrangeMultiplier ? std::max(r_law.CalculateStickThreshold(values), FrictionalLaw::ZeroTolerance) : FrictionalLaw::ZeroTolerance);
            if (has_direction) threshold_data.InverseTrialNorm[i_node] = 1.0/norm_trial;
            const array_1d<double, 3> tangent = has_direction ? array_1d<double, 3>(trial_traction/norm_trial) : r_node.GetValue(TANGENT_XI);
            const bool has_slip = values.SlipNorm > FrictionalLaw::ZeroTolerance;
            for (IndexType i_dim = 0; i_dim < TDim; ++i_dim) {
                threshold_data.TangentSlave(i_node, i_dim) = tangent[i_dim];
                if (has_slip) {
                    threshold_data.SlipDirection(i_node, i_dim) = values.WeightedSlip[i_dim]/values.SlipNorm;
                } else if (has_direction && values.DThresholdDSlipNorm > 0.0) { // The node will start to slip in the direction of the traction. A decreasing threshold is not extrapolated, as the Newton method would not be stable
                    threshold_data.SlipDirection(i_node, i_dim) = tangent[i_dim];
                }
            }
        }

        return threshold_data;
    }

    ///@}
}; // Class FrictionalThresholdUtilities

///@}

}  // namespace Kratos.
