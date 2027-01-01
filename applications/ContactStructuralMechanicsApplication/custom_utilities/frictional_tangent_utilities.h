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
#include "contact_structural_mechanics_application_variables.h"

namespace Kratos
{

/**
 * @class FrictionalTangentUtilities
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Adds to the tangent of a frictional mortar condition the derivatives of the effective friction coefficient
 * @details The generated tangent considers a constant coefficient in each node. The right hand side is linear in the
 * coefficients, so its derivative with respect to each one is the difference of two evaluations. This is multiplied by the
 * derivative of the coefficient, which depends on the pressure and the slip velocity of the node. Nothing is done for
 * nodes without a frictional law, in which the coefficient is a constant.
 * Two simplifications: the derivatives of the normal are neglected, and each condition only knows its own degrees of
 * freedom, so its contribution to the nodal values is multiplied by the number of conditions of the node. The second one is
 * exact when all the conditions of a node contribute the same.
 * @author Vicente Mataix Ferrandiz
 */
template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
class FrictionalTangentUtilities
{
public:
    /**
     * @brief Adds the derivatives of the friction coefficient to the left hand side
     * @param rLocalLHS The left hand side. The order is displacements of the master, of the slave, and multipliers of the slave
     * @param rGeometry The slave geometry
     * @param rOperators The mortar operators and their derivatives
     * @param rDerivativeData The data of the condition
     * @param HasMultipliers If the pressure is the multiplier or comes from the gap
     * @param rCurrentProcessInfo The current instance of the process info
     * @param rCalculateRHS Function computing the right hand side for some coefficients (coefficients, right hand side)
     */
    template<class TOperators, class TDerivativeData, class TFunction>
    static void AddFrictionCoefficientDerivatives(
        Matrix& rLocalLHS,
        const Geometry<Node>& rGeometry,
        const TOperators& rOperators,
        const TDerivativeData& rDerivativeData,
        const bool HasMultipliers,
        const ProcessInfo& rCurrentProcessInfo,
        TFunction&& rCalculateRHS
        )
    {
        constexpr std::size_t slave_size = TDim * TNumNodes;
        constexpr std::size_t master_size = TDim * TNumNodesMaster;
        constexpr std::size_t displacement_size = slave_size + master_size;

        const double delta_time = rCurrentProcessInfo.Has(DELTA_TIME) ? rCurrentProcessInfo[DELTA_TIME] : 0.0;

        Vector reference_rhs;
        for (std::size_t i_node = 0; i_node < TNumNodes; ++i_node) {
            const Node& r_node = rGeometry[i_node];
            if (r_node.IsNot(ACTIVE) || r_node.IsNot(SLIP) || !r_node.Has(FRICTION_COEFFICIENT_DERIVATIVES)) continue;
            const array_1d<double, 3>& r_derivatives = r_node.GetValue(FRICTION_COEFFICIENT_DERIVATIVES);
            if (r_derivatives[0] == 0.0 && r_derivatives[1] == 0.0) continue;

            // Derivative of the right hand side with respect to the coefficient
            array_1d<double, TNumNodes> coefficients = ZeroVector(TNumNodes);
            if (reference_rhs.size() == 0) {
                reference_rhs.resize(rLocalLHS.size1(), false);
                rCalculateRHS(coefficients, reference_rhs);
            }
            Vector delta_rhs(rLocalLHS.size1());
            coefficients[i_node] = 1.0;
            rCalculateRHS(coefficients, delta_rhs);
            noalias(delta_rhs) -= reference_rhs;

            // Derivative of the coefficient with respect to the degrees of freedom
            Vector delta_coefficient = ZeroVector(rLocalLHS.size2());
            array_1d<double, TDim> normal;
            for (std::size_t i_dim = 0; i_dim < TDim; ++i_dim) {
                normal[i_dim] = rDerivativeData.NormalSlave(i_node, i_dim);
            }
            const array_1d<double, 3>& r_contributions = r_node.GetValue(FRICTIONAL_CONTRIBUTIONS);

            // The pressure
            if (HasMultipliers) {
                for (std::size_t i_dim = 0; i_dim < TDim; ++i_dim) {
                    delta_coefficient[displacement_size + TDim * i_node + i_dim] -= r_derivatives[0] * rDerivativeData.ScaleFactor * normal[i_dim];
                }
            } else if (r_contributions[0] > 0.0) {
                double area = 0.0;
                for (std::size_t j_node = 0; j_node < TNumNodes; ++j_node) {
                    area += rOperators.DOperator(i_node, j_node);
                }
                const double factor = - r_derivatives[0] * r_contributions[2] * rDerivativeData.PenaltyParameter[i_node] * area / r_contributions[0];
                const BoundedMatrix<double, TNumNodes, TDim> x1 = rDerivativeData.X1 + rDerivativeData.u1;
                const BoundedMatrix<double, TNumNodesMaster, TDim> x2 = rDerivativeData.X2 + rDerivativeData.u2;
                for (std::size_t i_dof = 0; i_dof < displacement_size; ++i_dof) {
                    // The derivatives of the operators have first the slave
                    const bool is_slave = i_dof < slave_size;
                    const std::size_t j_node = (is_slave ? i_dof : i_dof - slave_size) / TDim;
                    const std::size_t j_dim = i_dof % TDim;
                    double delta_gap = - normal[j_dim] * (is_slave ? rOperators.DOperator(i_node, j_node) : - rOperators.MOperator(i_node, j_node));
                    for (std::size_t i_dim = 0; i_dim < TDim; ++i_dim) {
                        for (std::size_t k_node = 0; k_node < TNumNodes; ++k_node) {
                            delta_gap -= normal[i_dim] * rOperators.DeltaDOperator[i_dof](i_node, k_node) * x1(k_node, i_dim);
                        }
                        for (std::size_t k_node = 0; k_node < TNumNodesMaster; ++k_node) {
                            delta_gap += normal[i_dim] * rOperators.DeltaMOperator[i_dof](i_node, k_node) * x2(k_node, i_dim);
                        }
                    }
                    delta_coefficient[is_slave ? master_size + i_dof : i_dof - slave_size] += factor * delta_gap;
                }
            }

            // The slip velocity
            const array_1d<double, 3>& r_slip = r_node.FastGetSolutionStepValue(WEIGHTED_SLIP);
            const double norm_slip = norm_2(r_slip);
            if (r_derivatives[1] != 0.0 && norm_slip > 0.0 && r_contributions[0] > 0.0 && delta_time > 0.0) {
                // The slip is minus the tangent part of the increment of D x1 - M x2. The stored slip is already tangent
                const double factor = - r_derivatives[1] * r_contributions[2] / (norm_slip * r_contributions[0] * delta_time);
                for (std::size_t i_dim = 0; i_dim < TDim; ++i_dim) {
                    for (std::size_t j_node = 0; j_node < TNumNodes; ++j_node) {
                        delta_coefficient[master_size + TDim * j_node + i_dim] += factor * r_slip[i_dim] * rOperators.DOperator(i_node, j_node);
                    }
                    for (std::size_t j_node = 0; j_node < TNumNodesMaster; ++j_node) {
                        delta_coefficient[TDim * j_node + i_dim] -= factor * r_slip[i_dim] * rOperators.MOperator(i_node, j_node);
                    }
                }
            }

            noalias(rLocalLHS) -= outer_prod(delta_rhs, delta_coefficient);
        }
    }
};

} // namespace Kratos
