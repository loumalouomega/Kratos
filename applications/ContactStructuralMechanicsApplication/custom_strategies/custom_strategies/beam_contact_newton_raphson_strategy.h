// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ /
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Antigravity
//

#pragma once

// System includes
#include <algorithm>
#include <cmath>

// External includes

// Project includes
#include "includes/variables.h"
#include "solving_strategies/strategies/residualbased_newton_raphson_strategy.h"

namespace Kratos
{

/**
 * @class BeamContactNewtonRaphsonStrategy
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Newton-Raphson strategy with an optional per-iteration nodal displacement increment cap.
 *
 * When mMaxIncrementCap > 0, scales the Newton increment vector rDx uniformly before updating
 * nodal DOFs whenever max_i ||Delta u_i||_2 > mMaxIncrementCap (typically max_increment_ratio * R_min).
 * Prevents beam centrelines from jumping across thin solid surfaces or other beams in a single iteration.
 */
template<class TSparseSpace, class TDenseSpace, class TLinearSolver>
class BeamContactNewtonRaphsonStrategy
    : public ResidualBasedNewtonRaphsonStrategy<TSparseSpace, TDenseSpace, TLinearSolver>
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(BeamContactNewtonRaphsonStrategy);

    using BaseType = ResidualBasedNewtonRaphsonStrategy<TSparseSpace, TDenseSpace, TLinearSolver>;
    using TBuilderAndSolverType = typename BaseType::TBuilderAndSolverType;
    using TConvergenceCriteriaType = typename BaseType::TConvergenceCriteriaType;
    using TSchemeType = typename BaseType::TSchemeType;
    using TSystemMatrixType = typename BaseType::TSystemMatrixType;
    using TSystemVectorType = typename BaseType::TSystemVectorType;

    BeamContactNewtonRaphsonStrategy(
        ModelPart& rModelPart,
        typename TSchemeType::Pointer pScheme,
        typename TConvergenceCriteriaType::Pointer pNewConvergenceCriteria,
        typename TBuilderAndSolverType::Pointer pNewBuilderAndSolver,
        int MaxIterations = 30,
        bool CalculateReactions = false,
        bool ReformDofSetAtEachStep = true,
        bool MoveMeshFlag = true,
        double MaxIncrementCap = 0.0)
        : BaseType(
              rModelPart,
              pScheme,
              pNewConvergenceCriteria,
              pNewBuilderAndSolver,
              MaxIterations,
              CalculateReactions,
              ReformDofSetAtEachStep,
              MoveMeshFlag),
          mMaxIncrementCap(MaxIncrementCap)
    {
    }

    BeamContactNewtonRaphsonStrategy(
        ModelPart& rModelPart,
        typename TSchemeType::Pointer pScheme,
        typename TLinearSolver::Pointer pNewLinearSolver,
        typename TConvergenceCriteriaType::Pointer pNewConvergenceCriteria,
        int MaxIterations = 30,
        bool CalculateReactions = false,
        bool ReformDofSetAtEachStep = true,
        bool MoveMeshFlag = true,
        double MaxIncrementCap = 0.0)
        : BaseType(
              rModelPart,
              pScheme,
              pNewLinearSolver,
              pNewConvergenceCriteria,
              MaxIterations,
              CalculateReactions,
              ReformDofSetAtEachStep,
              MoveMeshFlag),
          mMaxIncrementCap(MaxIncrementCap)
    {
    }

    ~BeamContactNewtonRaphsonStrategy() override = default;

    void SetMaxIncrementCap(const double MaxIncrementCap) { mMaxIncrementCap = MaxIncrementCap; }
    double GetMaxIncrementCap() const { return mMaxIncrementCap; }
    std::size_t GetClipCount() const { return mClipCount; }
    void ResetClipCount() { mClipCount = 0; }

protected:
    void UpdateDatabase(
        TSystemMatrixType& rA,
        TSystemVectorType& rDx,
        TSystemVectorType& rb,
        const bool MoveMesh) override
    {
        if (mMaxIncrementCap > 0.0) {
            const auto eq_size = TSparseSpace::Size(rDx);
            double max_nodal_inc = 0.0;

            const auto& r_nodes = BaseType::GetModelPart().Nodes();
            for (const auto& r_node : r_nodes) {
                if (!r_node.HasDofFor(DISPLACEMENT_X)) {
                    continue;
                }
                double du[3] = {0.0, 0.0, 0.0};
                const auto& dof_x = r_node.GetDof(DISPLACEMENT_X);
                const auto& dof_y = r_node.GetDof(DISPLACEMENT_Y);
                const auto& dof_z = r_node.GetDof(DISPLACEMENT_Z);

                if (!dof_x.IsFixed() && dof_x.EquationId() < eq_size) {
                    du[0] = TSparseSpace::GetValue(rDx, dof_x.EquationId());
                }
                if (!dof_y.IsFixed() && dof_y.EquationId() < eq_size) {
                    du[1] = TSparseSpace::GetValue(rDx, dof_y.EquationId());
                }
                if (!dof_z.IsFixed() && dof_z.EquationId() < eq_size) {
                    du[2] = TSparseSpace::GetValue(rDx, dof_z.EquationId());
                }
                const double norm = std::sqrt(du[0] * du[0] + du[1] * du[1] + du[2] * du[2]);
                max_nodal_inc = std::max(max_nodal_inc, norm);
            }

            if (max_nodal_inc > mMaxIncrementCap) {
                const double scale = mMaxIncrementCap / max_nodal_inc;
                TSparseSpace::InplaceMult(rDx, scale);
                ++mClipCount;
                KRATOS_INFO_IF("BeamContactNewtonRaphsonStrategy", BaseType::GetEchoLevel() > 0)
                    << "Increment capped: max ||Delta u|| = " << max_nodal_inc
                    << " > cap " << mMaxIncrementCap << " (scale = " << scale << ")." << std::endl;
            }
        }

        BaseType::UpdateDatabase(rA, rDx, rb, MoveMesh);
    }

private:
    double mMaxIncrementCap = 0.0;
    std::size_t mClipCount = 0;
};

} // namespace Kratos
