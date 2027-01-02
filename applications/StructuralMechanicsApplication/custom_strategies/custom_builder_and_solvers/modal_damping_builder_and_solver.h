//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once


// System includes
#include <vector>

// Project includes
#include "includes/variables.h"
#include "linear_solvers/direct_solver.h"
#include "solving_strategies/builder_and_solvers/residualbased_block_builder_and_solver.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_strategies/custom_schemes/structural_dynamics_scheme.h"
#include "custom_utilities/modal_basis_utility.h"

namespace Kratos
{

/**
 * @class ModalDampingBuilderAndSolver
 * @ingroup StructuralMechanicsApplication
 * @brief Block builder that adds damping given mode by mode: C = sum_i c_i (M x_i) (M x_i)^T
 * @details With c_i = 2 z_i w_i / m_i the mode i has the damping ratio z_i, and the vectors that are orthogonal to the modes, such as the rigid motions and the modes that are not in the list, do not have any damping from here.
 * C is full, and it is never assembled: the forces are products, and the system (A + U D U^T) x = b is solved with the identity of Woodbury, which needs one more solution for each mode when the matrix changes. Direct linear solvers are
 * the best ones, because their factorisation is done only once.
 *
 * The velocities come from the scheme, which must be a StructuralDynamicsScheme. See E.L. Wilson, J. Penzien, Evaluation of orthogonal damping matrices, International Journal for Numerical Methods in Engineering 4, 1972.
 */
template<class TSparseSpace, class TDenseSpace, class TLinearSolver>
class ModalDampingBuilderAndSolver
    : public ResidualBasedBlockBuilderAndSolver<TSparseSpace, TDenseSpace, TLinearSolver>
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(ModalDampingBuilderAndSolver);

    using BaseType = ResidualBasedBlockBuilderAndSolver<TSparseSpace, TDenseSpace, TLinearSolver>;
    using TSchemeType = typename BaseType::TSchemeType;
    using TSystemMatrixType = typename BaseType::TSystemMatrixType;
    using TSystemVectorType = typename BaseType::TSystemVectorType;
    using DofsArrayType = typename BaseType::DofsArrayType;
    using IndexType = std::size_t;

    ModalDampingBuilderAndSolver(
        typename TLinearSolver::Pointer pLinearSolver,
        Parameters ThisParameters)
        : BaseType(pLinearSolver, ThisParameters)
    {
    }

    /**
     * @param rBasis The utility of the model part of the modes
     * @param rModes One mode in each row, with all the dofs of the utility
     * @param rCoefficients c_i
     */
    void SetModes(
        const ModalBasisUtility& rBasis,
        const Matrix& rModes,
        const Vector& rCoefficients)
    {
        KRATOS_TRY

        KRATOS_ERROR_IF(rModes.size1() != rCoefficients.size()) << "There are " << rModes.size1() << " modes and " << rCoefficients.size() << " coefficients." << std::endl;
        mModalDofs = rBasis.GetDofs();
        mMassModes.clear();
        mCoefficients.clear();
        for (IndexType i = 0; i < rModes.size1(); ++i) {
            if (rCoefficients[i] == 0.0) continue;
            mMassModes.push_back(rBasis.MultiplyMass(row(rModes, i)));
            mCoefficients.push_back(rCoefficients[i]);
        }
        mSolutions.clear();

        KRATOS_CATCH("")
    }

    void Build(
        typename TSchemeType::Pointer pScheme,
        ModelPart& rModelPart,
        TSystemMatrixType& rA,
        TSystemVectorType& rb) override
    {
        BaseType::Build(pScheme, rModelPart, rA, rb);
        mpInterface = &GetInterface(*pScheme);
        mVelocityDerivative = mpInterface->GetDampingVelocityDerivative();
        mSolutions.clear(); // The matrix has changed
        AddDampingForce(*pScheme, rb, -1.0);
    }

    void BuildRHS(
        typename TSchemeType::Pointer pScheme,
        ModelPart& rModelPart,
        TSystemVectorType& rb) override
    {
        BaseType::BuildRHS(pScheme, rModelPart, rb);
        AddDampingForce(*pScheme, rb, -1.0);
        block_for_each(BaseType::mDofSet, [&rb](const Dof<double>& rDof) { if (rDof.IsFixed()) rb[rDof.EquationId()] = 0.0; });
    }

    void CalculateReactions(
        typename TSchemeType::Pointer pScheme,
        ModelPart& rModelPart,
        TSystemMatrixType& rA,
        TSystemVectorType& rDx,
        TSystemVectorType& rb) override
    {
        BaseType::CalculateReactions(pScheme, rModelPart, rA, rDx, rb);
        TSystemVectorType force(rb.size());
        TSparseSpace::SetToZero(force);
        AddDampingForce(*pScheme, force, 1.0);
        block_for_each(BaseType::mDofSet, [&force](Dof<double>& rDof) { rDof.GetSolutionStepReactionValue() += force[rDof.EquationId()]; });
    }

    void FinalizeSolutionStep(
        ModelPart& rModelPart,
        TSystemMatrixType& rA,
        TSystemVectorType& rDx,
        TSystemVectorType& rb) override
    {
        BaseType::FinalizeSolutionStep(rModelPart, rA, rDx, rb);
        if (mpInterface == nullptr) return;
        Vector velocities(mModalDofs.size()), increments(mModalDofs.size());
        IndexPartition<IndexType>(mModalDofs.size()).for_each([&](const IndexType i) {
            const auto& r_dof = *mModalDofs[i];
            velocities[i] = 0.5 * (mpInterface->GetVelocity(r_dof, 0) + mpInterface->GetVelocity(r_dof, 1));
            increments[i] = r_dof.GetSolutionStepValue() - r_dof.GetSolutionStepValue(1);
        });
        for (IndexType i = 0; i < mMassModes.size(); ++i) mDissipatedEnergy += mCoefficients[i] * inner_prod(mMassModes[i], velocities) * inner_prod(mMassModes[i], increments);
    }

    /// Work of the modal damping forces, with the trapezoidal rule as EnergyBalanceUtility
    double GetDissipatedEnergy() const { return mDissipatedEnergy; }

    void Clear() override
    {
        BaseType::Clear();
        mpInterface = nullptr;
        mSolutions.clear();
    }

    std::string Info() const override { return "ModalDampingBuilderAndSolver"; }

protected:
    void SystemSolveWithPhysics(
        TSystemMatrixType& rA,
        TSystemVectorType& rDx,
        TSystemVectorType& rb,
        ModelPart& rModelPart) override
    {
        KRATOS_TRY

        const IndexType number = mMassModes.size();
        if (number == 0 || TSparseSpace::TwoNorm(rb) == 0.0) {
            BaseType::SystemSolveWithPhysics(rA, rDx, rb, rModelPart);
            return;
        }
        auto& r_solver = *BaseType::mpLinearSystemSolver;
        const bool has_constraints = rModelPart.NumberOfMasterSlaveConstraints() > 0;
        if (r_solver.AdditionalPhysicalDataIsNeeded()) r_solver.ProvideAdditionalData(rA, rDx, rb, BaseType::mDofSet, rModelPart);

        TSystemVectorType solution(rb.size());
        TSparseSpace::SetToZero(solution);
        const bool is_direct = dynamic_cast<DirectSolver<TSparseSpace, TDenseSpace>*>(&r_solver) != nullptr;
        const auto solve = [&](TSystemVectorType& rX, TSystemVectorType& rB) {
            const bool success = is_direct ? r_solver.PerformSolutionStep(rA, rX, rB) : r_solver.Solve(rA, rX, rB);
            KRATOS_WARNING_IF("ModalDampingBuilderAndSolver", !success) << "The linear solver has not converged." << std::endl;
        };
        if (is_direct) r_solver.InitializeSolutionStep(rA, solution, rb);
        solve(solution, rb);
        if (mSolutions.empty()) {
            // Vectors in the space of the system: U = T^T (M x), zero where the displacement is given
            mVectors.assign(number, TSystemVectorType(rb.size()));
            mSolutions.assign(number, TSystemVectorType(rb.size()));
            for (IndexType i = 0; i < number; ++i) {
                auto& r_vector = mVectors[i];
                TSparseSpace::SetToZero(r_vector);
                AddVector(i, 1.0, r_vector);
                if (has_constraints) {
                    TSystemVectorType reduced(rb.size());
                    TSparseSpace::SetToZero(reduced);
                    TSparseSpace::TransposeMult(BaseType::mT, r_vector, reduced);
                    TSparseSpace::Copy(reduced, r_vector);
                    for (const IndexType slave : BaseType::mSlaveIds) if (BaseType::mInactiveSlaveDofs.find(slave) == BaseType::mInactiveSlaveDofs.end()) r_vector[slave] = 0.0;
                }
                for (const auto& r_dof : BaseType::mDofSet) if (r_dof.IsFixed()) r_vector[r_dof.EquationId()] = 0.0;
                TSparseSpace::SetToZero(mSolutions[i]);
                TSystemVectorType right_hand_side(r_vector);
                solve(mSolutions[i], right_hand_side);
            }
            Matrix reduced_matrix(number, number);
            for (IndexType i = 0; i < number; ++i) {
                for (IndexType j = 0; j < number; ++j) reduced_matrix(i, j) = TSparseSpace::Dot(mVectors[i], mSolutions[j]);
                reduced_matrix(i, i) += 1.0 / (mCoefficients[i] * mVelocityDerivative);
            }
            double determinant;
            MathUtils<double>::InvertMatrix(reduced_matrix, mInverse, determinant, -1.0);
        }
        if (is_direct) {
            r_solver.FinalizeSolutionStep(rA, solution, rb);
            r_solver.Clear();
        }
        Vector products(number);
        for (IndexType i = 0; i < number; ++i) products[i] = TSparseSpace::Dot(mVectors[i], solution);
        const Vector factors = prod(mInverse, products);
        for (IndexType i = 0; i < number; ++i) TSparseSpace::UnaliasedAdd(solution, -factors[i], mSolutions[i]);

        if (has_constraints) TSparseSpace::Mult(BaseType::mT, solution, rDx);
        else TSparseSpace::Copy(solution, rDx);

        KRATOS_CATCH("")
    }

private:
    std::vector<Dof<double>::Pointer> mModalDofs;
    std::vector<Vector> mMassModes;                     /// M x_i, for the dofs of the basis
    std::vector<double> mCoefficients;
    std::vector<TSystemVectorType> mVectors, mSolutions; /// U and A^-1 U, for the last matrix
    Matrix mInverse;                                    /// ((c D)^-1 + U^T A^-1 U)^-1
    double mVelocityDerivative = 0.0;
    double mDissipatedEnergy = 0.0;
    const DampingVelocityInterface* mpInterface = nullptr;  /// Of the scheme, which the strategy keeps

    static const DampingVelocityInterface& GetInterface(const TSchemeType& rScheme)
    {
        const auto p_interface = dynamic_cast<const DampingVelocityInterface*>(&rScheme);
        KRATOS_ERROR_IF(p_interface == nullptr) << "The modal damping needs a scheme that gives the velocity of the equilibrium, such as StructuralDynamicsScheme (\"generalized_alpha\", \"hht\", \"tr_bdf2\")." << std::endl;
        return *p_interface;
    }

    void AddVector(
        const IndexType Index,
        const double Factor,
        TSystemVectorType& rVector) const
    {
        const Vector& r_mode = mMassModes[Index];
        IndexPartition<IndexType>(mModalDofs.size()).for_each([&](const IndexType i) { if (r_mode[i] != 0.0) rVector[mModalDofs[i]->EquationId()] += Factor * r_mode[i]; });
    }

    /// Adds Factor C v
    void AddDampingForce(
        const TSchemeType& rScheme,
        TSystemVectorType& rVector,
        const double Factor) const
    {
        const auto& r_interface = GetInterface(rScheme);
        Vector velocities(mModalDofs.size());
        IndexPartition<IndexType>(mModalDofs.size()).for_each([&](const IndexType i) { velocities[i] = r_interface.GetDampingVelocity(*mModalDofs[i]); });
        for (IndexType i = 0; i < mMassModes.size(); ++i) AddVector(i, Factor * mCoefficients[i] * inner_prod(mMassModes[i], velocities), rVector);
    }
};

} // namespace Kratos
