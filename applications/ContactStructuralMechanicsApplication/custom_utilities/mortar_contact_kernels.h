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
#include <array>
#include <limits>
#include <vector>

// External includes

// Project includes
#include "contact_structural_mechanics_application_variables.h"

namespace Kratos
{

///@name Kratos Classes
///@{

/**
 * @class MortarContactKernels
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Local systems of the mortar contact conditions, written with loops for any number of nodes
 * @details The functionals are the ones of the generated conditions (see automatic_differentiation): with r = GapD x1 - M x2 on
 * each slave node, n its normal and g = - n . r the weighted gap, the residual of an active node is the derivative respect to the
 * test functions of
 *   DynamicFactor (ScaleFactor lambda + PenaltyParameter g) n . (D w1 - M w2) + ScaleFactor g w_lambda
 * The generated conditions have GapD = D. They are only different on very small overlaps, see MortarDualBasisUtility::CalculateSliverAe
 * With friction there is a tangential part too. On a sticking node the slip is constrained to zero, and on a sliding node the
 * tangential multiplier is constrained to - mu p tau, where p is the augmented pressure and tau the direction. It is constant in the
 * generated conditions. Here it can also be tau = z / |z|, with z = ScaleFactor lambda_t + SlipStiffness s, where s is the weighted
 * slip of the node, the sum of the ones of its pairs. The solution is the same, because both terms are parallel.
 * With the penalty formulation the tangential traction is TangentFactor PenaltyParameter s on a sticking node, and - mu p s / |s| on a
 * sliding one, where s is the weighted slip of the pair. It is only the slip of the current step, as in the generated condition, so
 * a body held by the friction creeps. But the tractions are multiplied by D and M, not by their variation in the step, which would be
 * zero without movement.
 * The LHS is minus the derivative of the residual. The generated code grows with the number of nodes, this one does not.
 * D is not supposed to be diagonal, so it can be used with the basis transformation of the quadratic dual shape functions.
 * The order of the DoF of the system is master displacements, slave displacements and Lagrange multipliers.
 * @tparam TDim The dimension of work
 * @tparam TNumNodes The number of nodes of the slave
 * @tparam TNumNodesMaster The number of nodes of the master
 * @tparam TFormulation The formulation: FRICTIONLESS, FRICTIONLESS_COMPONENTS, FRICTIONLESS_PENALTY, FRICTIONAL or FRICTIONAL_PENALTY
 */
template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
class MortarContactKernels
{
public:
    ///@name Type Definitions
    ///@{

    using IndexType = std::size_t;

    static_assert(TFormulation == FrictionalCase::FRICTIONLESS || TFormulation == FrictionalCase::FRICTIONLESS_COMPONENTS || TFormulation == FrictionalCase::FRICTIONLESS_PENALTY || TFormulation == FrictionalCase::FRICTIONAL || TFormulation == FrictionalCase::FRICTIONAL_PENALTY);

    /// If there is friction
    static constexpr bool IsFrictional = TFormulation == FrictionalCase::FRICTIONAL || TFormulation == FrictionalCase::FRICTIONAL_PENALTY;

    /// If there are not multipliers
    static constexpr bool IsPenalty = TFormulation == FrictionalCase::FRICTIONLESS_PENALTY || TFormulation == FrictionalCase::FRICTIONAL_PENALTY;

    /// The number of components of the multiplier on each node
    static constexpr std::size_t MultiplierSize = TFormulation == FrictionalCase::FRICTIONLESS ? 1 : (IsPenalty ? 0 : TDim);

    static constexpr std::size_t NumSlaveDofs = TDim * TNumNodes;
    static constexpr std::size_t NumMasterDofs = TDim * TNumNodesMaster;
    static constexpr std::size_t NumDofs = NumSlaveDofs + NumMasterDofs;
    static constexpr std::size_t MatrixSize = NumDofs + MultiplierSize * TNumNodes;

    using NodalVectorType = array_1d<double, TDim>;
    using SlaveNodalType = BoundedMatrix<double, TNumNodes, TDim>;
    using MasterNodalType = BoundedMatrix<double, TNumNodesMaster, TDim>;
    using SlaveMatrixType = BoundedMatrix<double, TNumNodes, TNumNodes>;
    using MasterMatrixType = BoundedMatrix<double, TNumNodes, TNumNodesMaster>;

    /// The state of the slave nodes
    struct NodalData
    {
        SlaveNodalType SlaveCoordinates;
        MasterNodalType MasterCoordinates;
        SlaveNodalType Normals;
        BoundedMatrix<double, TNumNodes, (MultiplierSize > 0 ? MultiplierSize : 1)> Multipliers;
        array_1d<double, TNumNodes> PenaltyParameter;
        array_1d<double, TNumNodes> DynamicFactor;
        std::array<bool, TNumNodes> IsActive;
        double ScaleFactor;

        /// Only with friction
        SlaveNodalType Tangents;
        array_1d<double, TNumNodes> FrictionCoefficient;
        std::array<bool, TNumNodes> IsSlip;
        array_1d<double, TNumNodes> TangentNorm = ZeroVector(TNumNodes); /// The norm of z. Zero if the direction is constant
        array_1d<double, TNumNodes> SlipStiffness;
        array_1d<double, TNumNodes> TotalPressure;                       /// The sum of the augmented pressures of the pairs of the node
        double TangentFactor;
        bool IsObjectiveSlip;                    /// If the slip is computed with the variation of the operators, or of the positions
        SlaveNodalType PreviousSlaveCoordinates; /// The values of the previous step
        MasterNodalType PreviousMasterCoordinates;
        SlaveMatrixType PreviousD;               /// GapD and M
        MasterMatrixType PreviousM;
    };

    /// Derivatives of the mortar operators
    struct OperatorDerivatives
    {
        std::vector<SlaveMatrixType> DeltaD;
        std::vector<MasterMatrixType> DeltaM;
        std::vector<SlaveMatrixType> DeltaGapD;
    };

    ///@}
    ///@name Life Cycle
    ///@{

    MortarContactKernels() = delete;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Computes the residual
     * @param rData The state of the slave nodes
     * @param rOperators The mortar operators D, M and GapD
     * @param rRHS The resulting vector
     */
    template<class TOperatorData>
    static void CalculateRHS(
        const NodalData& rData,
        const TOperatorData& rOperators,
        Vector& rRHS
        )
    {
        if (rRHS.size() != MatrixSize) rRHS.resize(MatrixSize, false);
        noalias(rRHS) = ZeroVector(MatrixSize);

        for (IndexType i = 0; i < TNumNodes; ++i) {
            const NodeState state(rData, rOperators.GapD, rOperators.M, i);
            NodalVectorType traction;
            ConstraintType constraint;
            CalculateNode(rData, state, i, traction, constraint);

            for (IndexType d = 0; d < TDim; ++d) {
                for (IndexType j = 0; j < TNumNodes; ++j) rRHS[SlaveIndex(j, d)] += traction[d] * rOperators.D(i, j);
                for (IndexType j = 0; j < TNumNodesMaster; ++j) rRHS[MasterIndex(j, d)] -= traction[d] * rOperators.M(i, j);
            }
            for (IndexType d = 0; d < MultiplierSize; ++d) rRHS[MultiplierIndex(i, d)] = constraint[d];
        }
    }

    /**
     * @brief The weighted gap of a slave node
     */
    static double CalculateWeightedGap(
        const NodalData& rData,
        const SlaveMatrixType& rGapD,
        const MasterMatrixType& rM,
        const IndexType Node
        )
    {
        return NodeState(rData, rGapD, rM, Node).Gap;
    }

    /**
     * @brief The weighted slip of a slave node on its tangent plane, only with friction
     */
    static array_1d<double, TDim> CalculateWeightedSlip(
        const NodalData& rData,
        const SlaveMatrixType& rGapD,
        const MasterMatrixType& rM,
        const IndexType Node
        )
    {
        const NodeState state(rData, rGapD, rM, Node);
        return Project(state.Slip, state.Normal);
    }

    /**
     * @brief Computes the tangent matrix
     * @param rData The state of the slave nodes
     * @param rOperators The mortar operators and their derivatives, first respect to the slave displacements and then to the master ones
     * @param rDeltaNormals The derivatives of the nodal normals. The first ones are respect to the slave displacements. The rest,
     * if any, are respect to other DoF, which are added as columns after the ones of the condition. It can be empty
     * @param rExteriorDerivatives The derivatives of the operators respect to these other DoF. Empty if they do not depend on them
     * @param rLHS The resulting matrix. It has as many rows as columns
     */
    template<class TOperatorData>
    static void CalculateLHS(
        const NodalData& rData,
        const TOperatorData& rOperators,
        const std::vector<SlaveNodalType>& rDeltaNormals,
        const OperatorDerivatives& rExteriorDerivatives,
        Matrix& rLHS
        )
    {
        const IndexType number_exterior_dofs = rDeltaNormals.size() > NumSlaveDofs ? rDeltaNormals.size() - NumSlaveDofs : 0;
        const IndexType size = MatrixSize + number_exterior_dofs;
        if (rLHS.size1() != size || rLHS.size2() != size) rLHS.resize(size, size, false);
        noalias(rLHS) = ZeroMatrix(size, size);

        const NodalVectorType zero_vector = ZeroVector(TDim);
        for (IndexType i = 0; i < TNumNodes; ++i) {
            const NodeState state(rData, rOperators.GapD, rOperators.M, i);
            NodalVectorType traction, delta_traction;
            ConstraintType constraint, delta_constraint;
            CalculateNode(rData, state, i, traction, constraint);

            // Adds the column of a DoF, except the derivatives of the operators in the forces
            const auto add_column = [&](const IndexType Column, const NodeVariation& rVariation) {
                CalculateNodeVariation(rData, state, rVariation, i, delta_traction, delta_constraint);
                AddForces(i, Column, delta_traction, rOperators.D, rOperators.M, rLHS);
                for (IndexType d = 0; d < MultiplierSize; ++d) rLHS(MultiplierIndex(i, d), Column) -= delta_constraint[d];
            };
            const auto delta_operators = [&](const auto& rDeltaDi, const auto& rDeltaMi) -> NodalVectorType {
                return prod(row(rDeltaDi, i), rData.SlaveCoordinates) - prod(row(rDeltaMi, i), rData.MasterCoordinates);
            };

            // The displacements of the pair
            NodeVariation variation;
            for (IndexType i_dof = 0; i_dof < NumDofs; ++i_dof) {
                const bool is_slave = i_dof < NumSlaveDofs;
                const IndexType node = (is_slave ? i_dof : i_dof - NumSlaveDofs) / TDim;
                const IndexType direction = i_dof % TDim;
                const IndexType column = is_slave ? SlaveIndex(node, direction) : MasterIndex(node, direction);

                noalias(variation.RelativePosition) = delta_operators(rOperators.DeltaGapD[i_dof], rOperators.DeltaM[i_dof]);
                if constexpr (IsFrictional) {
                    if (rData.IsObjectiveSlip) {
                        noalias(variation.Slip) = variation.RelativePosition;
                        variation.Slip[direction] += is_slave ? rOperators.GapD(i, node) - rData.PreviousD(i, node) : rData.PreviousM(i, node) - rOperators.M(i, node);
                    } else {
                        noalias(variation.Slip) = prod(row(rOperators.DeltaM[i_dof], i), rData.MasterCoordinates - rData.PreviousMasterCoordinates) - prod(row(rOperators.DeltaGapD[i_dof], i), rData.SlaveCoordinates - rData.PreviousSlaveCoordinates);
                        variation.Slip[direction] += is_slave ? - rOperators.GapD(i, node) : rOperators.M(i, node);
                    }
                }
                variation.RelativePosition[direction] += is_slave ? rOperators.GapD(i, node) : - rOperators.M(i, node);
                if (is_slave && !rDeltaNormals.empty()) {
                    noalias(variation.Normal) = row(rDeltaNormals[i_dof], i);
                } else {
                    noalias(variation.Normal) = zero_vector;
                }
                add_column(column, variation);
                AddForces(i, column, traction, rOperators.DeltaD[i_dof], rOperators.DeltaM[i_dof], rLHS);
            }

            // The other displacements which modify the normal
            for (IndexType i_dof = 0; i_dof < number_exterior_dofs; ++i_dof) {
                const IndexType column = MatrixSize + i_dof;
                noalias(variation.Normal) = row(rDeltaNormals[NumSlaveDofs + i_dof], i);
                noalias(variation.RelativePosition) = zero_vector;
                noalias(variation.Slip) = zero_vector;
                if (!rExteriorDerivatives.DeltaD.empty()) {
                    noalias(variation.RelativePosition) = delta_operators(rExteriorDerivatives.DeltaGapD[i_dof], rExteriorDerivatives.DeltaM[i_dof]);
                    if constexpr (IsFrictional) {
                        if (rData.IsObjectiveSlip) {
                            noalias(variation.Slip) = variation.RelativePosition;
                        } else {
                            noalias(variation.Slip) = prod(row(rExteriorDerivatives.DeltaM[i_dof], i), rData.MasterCoordinates - rData.PreviousMasterCoordinates) - prod(row(rExteriorDerivatives.DeltaGapD[i_dof], i), rData.SlaveCoordinates - rData.PreviousSlaveCoordinates);
                        }
                    }
                    AddForces(i, column, traction, rExteriorDerivatives.DeltaD[i_dof], rExteriorDerivatives.DeltaM[i_dof], rLHS);
                }
                add_column(column, variation);
            }

            // The multipliers
            for (IndexType d = 0; d < MultiplierSize; ++d) {
                variation = NodeVariation();
                variation.Multiplier[d] = 1.0;
                add_column(MultiplierIndex(i, d), variation);
            }
        }
    }

    ///@}
private:
    ///@name Private Operations
    ///@{

    static constexpr IndexType MasterIndex(const IndexType Node, const IndexType Direction)
    {
        return Node * TDim + Direction;
    }

    static constexpr IndexType SlaveIndex(const IndexType Node, const IndexType Direction)
    {
        return NumMasterDofs + Node * TDim + Direction;
    }

    static constexpr IndexType MultiplierIndex(const IndexType Node, const IndexType Component)
    {
        return NumDofs + Node * MultiplierSize + Component;
    }

    /// The multiplier of a node. With the penalty method it has one component which is not used
    using ConstraintType = array_1d<double, (MultiplierSize > 0 ? MultiplierSize : 1)>;

    /// The kinematics of a slave node
    struct NodeState
    {
        NodalVectorType Normal;
        NodalVectorType RelativePosition; /// GapD x1 - M x2
        double Gap;                       /// The weighted gap
        NodalVectorType Slip;             /// The weighted slip, before the projection on the tangent plane. Only with friction
        ConstraintType Multiplier;

        NodeState(
            const NodalData& rData,
            const SlaveMatrixType& rGapD,
            const MasterMatrixType& rM,
            const IndexType Node
            )
        {
            noalias(Normal) = row(rData.Normals, Node);
            noalias(RelativePosition) = prod(row(rGapD, Node), rData.SlaveCoordinates) - prod(row(rM, Node), rData.MasterCoordinates);
            noalias(Multiplier) = row(rData.Multipliers, Node);
            Gap = - inner_prod(Normal, RelativePosition);
            if constexpr (IsFrictional) {
                if (rData.IsObjectiveSlip) {
                    noalias(Slip) = prod(row(rGapD, Node) - row(rData.PreviousD, Node), rData.SlaveCoordinates) - prod(row(rM, Node) - row(rData.PreviousM, Node), rData.MasterCoordinates);
                } else {
                    noalias(Slip) = prod(row(rM, Node), rData.MasterCoordinates - rData.PreviousMasterCoordinates) - prod(row(rGapD, Node), rData.SlaveCoordinates - rData.PreviousSlaveCoordinates);
                }
            }
        }
    };

    /// The variation of the kinematics of a slave node
    struct NodeVariation
    {
        NodalVectorType Normal = ZeroVector(TDim);
        NodalVectorType RelativePosition = ZeroVector(TDim);
        NodalVectorType Slip = ZeroVector(TDim);
        ConstraintType Multiplier = ZeroVector(MultiplierSize > 0 ? MultiplierSize : 1);
    };

    /// The projection of a vector on the tangent plane
    static NodalVectorType Project(
        const NodalVectorType& rVector,
        const NodalVectorType& rNormal
        )
    {
        return rVector - inner_prod(rVector, rNormal) * rNormal;
    }

    /// The variation of the projection of a vector on the tangent plane
    static NodalVectorType ProjectVariation(
        const NodalVectorType& rVector,
        const NodalVectorType& rDeltaVector,
        const NodalVectorType& rNormal,
        const NodalVectorType& rDeltaNormal
        )
    {
        return rDeltaVector - (inner_prod(rDeltaVector, rNormal) + inner_prod(rVector, rDeltaNormal)) * rNormal - inner_prod(rVector, rNormal) * rDeltaNormal;
    }

    /**
     * @brief Computes the terms of the functional of a node: rTraction . (D w1 - M w2) + rConstraint . w_lambda
     */
    static void CalculateNode(
        const NodalData& rData,
        const NodeState& rState,
        const IndexType Node,
        NodalVectorType& rTraction,
        ConstraintType& rConstraint
        )
    {
        const double k = rData.ScaleFactor;
        const double epsilon = rData.PenaltyParameter[Node];
        const NodalVectorType& r_normal = rState.Normal;

        if (!rData.IsActive[Node]) {
            noalias(rTraction) = ZeroVector(TDim);
            noalias(rConstraint) = - k * k / epsilon * rState.Multiplier;
            if constexpr (TFormulation == FrictionalCase::FRICTIONAL) { // The tangential part has a different penalty
                noalias(rConstraint) -= k * k / epsilon * (1.0 / rData.TangentFactor - 1.0) * Project(rState.Multiplier, r_normal);
            }
            return;
        }

        noalias(rTraction) = epsilon * rState.Gap * r_normal;
        if constexpr (TFormulation == FrictionalCase::FRICTIONLESS) {
            noalias(rTraction) += k * rState.Multiplier[0] * r_normal;
            rConstraint[0] = k * rState.Gap;
        } else if constexpr (TFormulation == FrictionalCase::FRICTIONLESS_COMPONENTS) {
            noalias(rTraction) += k * rState.Multiplier;
            noalias(rConstraint) = k * rState.Gap * r_normal - k * k / epsilon * Project(rState.Multiplier, r_normal);
        } else if constexpr (TFormulation == FrictionalCase::FRICTIONAL_PENALTY) {
            const NodalVectorType slip = Project(rState.Slip, r_normal);
            if (rData.IsSlip[Node]) {
                const double norm_slip = norm_2(slip);
                if (norm_slip > std::numeric_limits<double>::epsilon()) noalias(rTraction) -= rData.FrictionCoefficient[Node] * epsilon * rState.Gap / norm_slip * slip;
            } else {
                noalias(rTraction) += rData.TangentFactor * epsilon * slip;
            }
        } else if constexpr (TFormulation == FrictionalCase::FRICTIONAL) {
            noalias(rTraction) += k * rState.Multiplier;
            noalias(rConstraint) = k * rState.Gap * r_normal;
            if (rData.IsSlip[Node]) {
                const double pressure = k * inner_prod(rState.Multiplier, r_normal) + epsilon * rState.Gap;
                noalias(rConstraint) -= k / epsilon * Project(k * rState.Multiplier + rData.FrictionCoefficient[Node] * pressure * row(rData.Tangents, Node), r_normal);
            } else {
                const NodalVectorType slip = Project(rState.Slip, r_normal);
                noalias(rTraction) += rData.TangentFactor * epsilon * slip;
                noalias(rConstraint) += k * slip;
            }
        }
        rTraction *= rData.DynamicFactor[Node];
    }

    /**
     * @brief Computes the variation of the terms of CalculateNode
     */
    static void CalculateNodeVariation(
        const NodalData& rData,
        const NodeState& rState,
        const NodeVariation& rVariation,
        const IndexType Node,
        NodalVectorType& rDeltaTraction,
        ConstraintType& rDeltaConstraint
        )
    {
        const double k = rData.ScaleFactor;
        const double epsilon = rData.PenaltyParameter[Node];
        const NodalVectorType& r_normal = rState.Normal;
        const NodalVectorType& r_delta_normal = rVariation.Normal;

        if (!rData.IsActive[Node]) {
            noalias(rDeltaTraction) = ZeroVector(TDim);
            noalias(rDeltaConstraint) = - k * k / epsilon * rVariation.Multiplier;
            if constexpr (TFormulation == FrictionalCase::FRICTIONAL) {
                noalias(rDeltaConstraint) -= k * k / epsilon * (1.0 / rData.TangentFactor - 1.0) * ProjectVariation(rState.Multiplier, rVariation.Multiplier, r_normal, r_delta_normal);
            }
            return;
        }

        const double delta_gap = - inner_prod(r_delta_normal, rState.RelativePosition) - inner_prod(r_normal, rVariation.RelativePosition);
        noalias(rDeltaTraction) = epsilon * (delta_gap * r_normal + rState.Gap * r_delta_normal);
        if constexpr (TFormulation == FrictionalCase::FRICTIONLESS) {
            noalias(rDeltaTraction) += k * (rVariation.Multiplier[0] * r_normal + rState.Multiplier[0] * r_delta_normal);
            rDeltaConstraint[0] = k * delta_gap;
        } else if constexpr (TFormulation == FrictionalCase::FRICTIONLESS_COMPONENTS) {
            noalias(rDeltaTraction) += k * rVariation.Multiplier;
            noalias(rDeltaConstraint) = k * (delta_gap * r_normal + rState.Gap * r_delta_normal)
                - k * k / epsilon * ProjectVariation(rState.Multiplier, rVariation.Multiplier, r_normal, r_delta_normal);
        } else if constexpr (TFormulation == FrictionalCase::FRICTIONAL_PENALTY) {
            const NodalVectorType delta_slip = ProjectVariation(rState.Slip, rVariation.Slip, r_normal, r_delta_normal);
            if (rData.IsSlip[Node]) {
                const NodalVectorType slip = Project(rState.Slip, r_normal);
                const double norm_slip = norm_2(slip);
                if (norm_slip > std::numeric_limits<double>::epsilon()) {
                    const NodalVectorType tangent = slip / norm_slip;
                    noalias(rDeltaTraction) -= rData.FrictionCoefficient[Node] * epsilon * (delta_gap * tangent + rState.Gap / norm_slip * (delta_slip - inner_prod(delta_slip, tangent) * tangent));
                }
            } else {
                noalias(rDeltaTraction) += rData.TangentFactor * epsilon * delta_slip;
            }
        } else if constexpr (TFormulation == FrictionalCase::FRICTIONAL) {
            noalias(rDeltaTraction) += k * rVariation.Multiplier;
            noalias(rDeltaConstraint) = k * (delta_gap * r_normal + rState.Gap * r_delta_normal);
            if (rData.IsSlip[Node]) {
                const double mu = rData.FrictionCoefficient[Node];
                const NodalVectorType tangent = row(rData.Tangents, Node);
                const double pressure = k * inner_prod(rState.Multiplier, r_normal) + epsilon * rState.Gap;
                const double delta_pressure = k * (inner_prod(rVariation.Multiplier, r_normal) + inner_prod(rState.Multiplier, r_delta_normal)) + epsilon * delta_gap;
                NodalVectorType delta_friction = delta_pressure * tangent;
                if (rData.TangentNorm[Node] > 0.0) {
                    // Each pair adds its part: the multiplier is in all of them, but each one only has its own slip
                    const NodalVectorType delta_z = pressure * k * ProjectVariation(rState.Multiplier, rVariation.Multiplier, r_normal, r_delta_normal)
                        + rData.TotalPressure[Node] * rData.SlipStiffness[Node] * ProjectVariation(rState.Slip, rVariation.Slip, r_normal, r_delta_normal);
                    noalias(delta_friction) += (delta_z - inner_prod(delta_z, tangent) * tangent) / rData.TangentNorm[Node];
                }
                noalias(rDeltaConstraint) -= k / epsilon * ProjectVariation(k * rState.Multiplier + mu * pressure * tangent, k * rVariation.Multiplier + mu * delta_friction, r_normal, r_delta_normal);
            } else {
                const NodalVectorType delta_slip = ProjectVariation(rState.Slip, rVariation.Slip, r_normal, r_delta_normal);
                noalias(rDeltaTraction) += rData.TangentFactor * epsilon * delta_slip;
                noalias(rDeltaConstraint) += k * delta_slip;
            }
        }
        rDeltaTraction *= rData.DynamicFactor[Node];
    }

    /// Adds to a column the forces given by a traction on a slave node, with the sign of the LHS
    template<class TMatrixDType, class TMatrixMType>
    static void AddForces(
        const IndexType Node,
        const IndexType Column,
        const NodalVectorType& rTraction,
        const TMatrixDType& rD,
        const TMatrixMType& rM,
        Matrix& rLHS
        )
    {
        for (IndexType d = 0; d < TDim; ++d) {
            for (IndexType j = 0; j < TNumNodes; ++j) rLHS(SlaveIndex(j, d), Column) -= rTraction[d] * rD(Node, j);
            for (IndexType j = 0; j < TNumNodesMaster; ++j) rLHS(MasterIndex(j, d), Column) += rTraction[d] * rM(Node, j);
        }
    }

    ///@}
}; // Class MortarContactKernels

///@}

} // namespace Kratos
