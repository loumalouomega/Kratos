// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

// System includes
#include <unordered_map>
#include <algorithm>
#include <cmath>
#include <limits>

// Project includes
#include "includes/variables.h"
#include "linear_solvers/skyline_lu_factorization_solver.h"
#include "solving_strategies/builder_and_solvers/residualbased_block_builder_and_solver.h"
#include "utilities/entities_utilities.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "custom_strategies/custom_schemes/eigensolver_dynamic_scheme.hpp"
#include "custom_utilities/modal_basis_utility.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

ModalBasisUtility::ModalBasisUtility(
    ModelPart& rModelPart,
    LinearSolverType::Pointer pLinearSolver)
    : mrModelPart(rModelPart),
      mpLinearSolver(pLinearSolver)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(rModelPart.IsDistributed()) << "The ModalBasisUtility does not work with MPI." << std::endl;

    if (!mpLinearSolver) {
        mpLinearSolver = Kratos::make_shared<SkylineLUFactorizationSolver<SparseSpaceType, LocalSpaceType>>();
    }

    Assemble();

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ModalBasisUtility::Assemble()
{
    KRATOS_TRY

    using BuilderAndSolverType = ResidualBasedBlockBuilderAndSolver<SparseSpaceType, LocalSpaceType, LinearSolverType>;
    using SchemeType = EigensolverDynamicScheme<SparseSpaceType, LocalSpaceType>;

    auto p_scheme = Kratos::make_shared<SchemeType>();
    BuilderAndSolverType builder_and_solver(mpLinearSolver);
    builder_and_solver.SetEchoLevel(0);

    // The equation ids and the build level are restored at the end, because they may be used by a strategy
    builder_and_solver.SetUpDofSet(p_scheme, mrModelPart);
    auto& r_dof_set = builder_and_solver.GetDofSet();
    const IndexType number_of_dofs = r_dof_set.size();
    KRATOS_ERROR_IF(number_of_dofs == 0) << "The model part " << mrModelPart.FullName() << " has no dofs." << std::endl;
    std::vector<IndexType> previous_equation_ids(number_of_dofs);
    for (IndexType i = 0; i < number_of_dofs; ++i) {
        previous_equation_ids[i] = (r_dof_set.begin() + i)->EquationId();
    }
    auto& r_process_info = mrModelPart.GetProcessInfo();
    const bool has_build_level = r_process_info.Has(BUILD_LEVEL);
    const int previous_build_level = has_build_level ? r_process_info[BUILD_LEVEL] : 0;

    builder_and_solver.SetUpSystem(mrModelPart);

    mDofs.resize(number_of_dofs);
    mIsFixed.resize(number_of_dofs);
    for (IndexType i = 0; i < number_of_dofs; ++i) {
        auto it_dof = r_dof_set.begin() + i;
        mDofs[it_dof->EquationId()] = &(*it_dof);
        mIsFixed[it_dof->EquationId()] = it_dof->IsFixed();
    }
    mIsEliminated = mIsFixed;

    auto p_matrix = SparseSpaceType::CreateEmptyMatrixPointer();
    auto p_dx = SparseSpaceType::CreateEmptyVectorPointer();
    auto p_b = SparseSpaceType::CreateEmptyVectorPointer();
    builder_and_solver.ResizeAndInitializeVectors(p_scheme, p_matrix, p_dx, p_b, mrModelPart);

    const auto build = [&](const int BuildLevel) {
        r_process_info[BUILD_LEVEL] = BuildLevel;
        SparseSpaceType::SetToZero(*p_matrix);
        SparseSpaceType::SetToZero(*p_b);
        builder_and_solver.Build(p_scheme, mrModelPart, *p_matrix, *p_b);
        return SparseMatrixType(*p_matrix);
    };
    EntitiesUtilities::InitializeNonLinearIterationAllEntities(mrModelPart);
    mMass = build(1);
    mStiffness = build(2);
    EntitiesUtilities::FinalizeNonLinearIterationAllEntities(mrModelPart);

    mReducedMass = mMass;
    mReducedStiffness = mStiffness;
    if (mrModelPart.NumberOfMasterSlaveConstraints() != 0) {
        builder_and_solver.ApplyConstraints(p_scheme, mrModelPart, mReducedMass, *p_b);
        builder_and_solver.ApplyConstraints(p_scheme, mrModelPart, mReducedStiffness, *p_b);
        mRelation = builder_and_solver.GetConstraintRelationMatrix();
        // The slaves do not depend on themselves
        const auto& r_relation = mRelation;
        for (IndexType i = 0; i < number_of_dofs; ++i) {
            if (r_relation(i, i) == 0.0) mIsEliminated[i] = true;
        }
    }

    for (IndexType i = 0; i < number_of_dofs; ++i) {
        (r_dof_set.begin() + i)->SetEquationId(previous_equation_ids[i]);
    }
    r_process_info[BUILD_LEVEL] = previous_build_level;

    // A value similar to the other terms of the diagonal keeps the conditioning of the matrix
    double diagonal_sum = 0.0;
    IndexType counter = 0;
    const auto& r_stiffness = mReducedStiffness;
    for (IndexType i = 0; i < number_of_dofs; ++i) {
        if (!mIsEliminated[i]) {
            diagonal_sum += std::abs(r_stiffness(i, i));
            ++counter;
        }
    }
    KRATOS_ERROR_IF(counter == 0) << "All the dofs of the model part " << mrModelPart.FullName() << " are fixed." << std::endl;
    if (diagonal_sum > 0.0) mDiagonalValue = diagonal_sum / static_cast<double>(counter);
    EliminateDofs(mReducedMass, 0.0);
    EliminateDofs(mReducedStiffness, mDiagonalValue);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ModalBasisUtility::EliminateDofs(
    SparseMatrixType& rMatrix,
    const double DiagonalValue) const
{
    // The diagonal terms must exist before the parallel loop
    for (IndexType i = 0; i < mDofs.size(); ++i) {
        if (mIsEliminated[i]) rMatrix(i, i) = 1.0;
    }

    IndexPartition<IndexType>(mDofs.size()).for_each([&](const IndexType Row) {
        for (IndexType k = rMatrix.index1_data()[Row]; k < rMatrix.index1_data()[Row + 1]; ++k) {
            const IndexType col = rMatrix.index2_data()[k];
            if (mIsEliminated[Row] || mIsEliminated[col]) {
                rMatrix.value_data()[k] = (Row == col) ? DiagonalValue : 0.0;
            }
        }
    });
}

/***********************************************************************************/
/***********************************************************************************/

void ModalBasisUtility::CheckSize(const Vector& rVector) const
{
    KRATOS_ERROR_IF(rVector.size() != mDofs.size()) << "The vector has " << rVector.size() << " components, but there are " << mDofs.size() << " dofs." << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

Vector ModalBasisUtility::Expand(const Vector& rVector) const
{
    if (mRelation.size1() == 0) return rVector;
    Vector result(rVector.size());
    SparseSpaceType::Mult(mRelation, rVector, result);
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

Vector ModalBasisUtility::Reduce(const Vector& rVector) const
{
    Vector result(rVector);
    if (mRelation.size1() != 0) {
        SparseSpaceType::TransposeMult(mRelation, rVector, result);
    }
    for (IndexType i = 0; i < mDofs.size(); ++i) {
        if (mIsEliminated[i]) result[i] = 0.0;
    }
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

Matrix ModalBasisUtility::GetModes() const
{
    KRATOS_TRY

    const auto& r_process_info = mrModelPart.GetProcessInfo();
    KRATOS_ERROR_IF_NOT(r_process_info.Has(EIGENVALUE_VECTOR)) << "There are no eigenvalues in the model part " << mrModelPart.FullName()
        << ". An eigenvalue analysis is needed first." << std::endl;
    const IndexType number_of_modes = r_process_info[EIGENVALUE_VECTOR].size();

    Matrix modes = ZeroMatrix(number_of_modes, mDofs.size());
    IndexPartition<IndexType>(mDofs.size()).for_each([&](const IndexType Index) {
        const auto& r_node = mrModelPart.GetNode(mDofs[Index]->Id());
        KRATOS_ERROR_IF_NOT(r_node.Has(EIGENVECTOR_MATRIX)) << "The node " << r_node.Id() << " has no eigenvectors." << std::endl;
        const auto& r_nodal_modes = r_node.GetValue(EIGENVECTOR_MATRIX);
        const auto& r_nodal_dofs = r_node.GetDofs();
        KRATOS_ERROR_IF(r_nodal_modes.size1() != number_of_modes || r_nodal_modes.size2() != r_nodal_dofs.size())
            << "The eigenvectors of the node " << r_node.Id() << " do not have the size of the eigenvalues and the dofs." << std::endl;
        IndexType column = 0;
        for (const auto& rp_dof : r_nodal_dofs) {
            if (rp_dof->GetVariable() == mDofs[Index]->GetVariable()) {
                for (IndexType i = 0; i < number_of_modes; ++i) modes(i, Index) = r_nodal_modes(i, column);
            }
            ++column;
        }
    });
    return modes;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Vector ModalBasisUtility::MultiplyMass(const Vector& rVector) const
{
    CheckSize(rVector);
    Vector result(rVector.size());
    SparseSpaceType::Mult(mMass, rVector, result);
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

Vector ModalBasisUtility::MultiplyStiffness(const Vector& rVector) const
{
    CheckSize(rVector);
    Vector result(rVector.size());
    SparseSpaceType::Mult(mStiffness, rVector, result);
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

ModalBasisUtility::SparseMatrixType ModalBasisUtility::AssembleMatrix(
    ModelPart& rModelPart,
    const std::string& rMatrixName) const
{
    KRATOS_TRY

    const std::vector<std::string> names = {"mass", "stiffness", "damping"};
    const auto it_name = std::find(names.begin(), names.end(), rMatrixName);
    KRATOS_ERROR_IF(it_name == names.end()) << "\"" << rMatrixName << "\" is not a matrix. The options are " << names << std::endl;

    std::unordered_map<const Dof<double>*, IndexType> positions;
    for (IndexType i = 0; i < mDofs.size(); ++i) positions[&*mDofs[i]] = i;

    // The scheme reads the matrix in the process info
    ProcessInfo process_info(rModelPart.GetProcessInfo());
    process_info[BUILD_LEVEL] = static_cast<int>(it_name - names.begin()) + 1;
    EigensolverDynamicScheme<SparseSpaceType, LocalSpaceType> scheme;
    EntitiesUtilities::InitializeNonLinearIterationAllEntities(rModelPart);

    struct Contribution
    {
        Matrix Values;
        std::vector<IndexType> Positions;
    };
    struct LocalStorage
    {
        Vector RightHandSide;
        Element::EquationIdVectorType EquationIds;
        Element::DofsVectorType Dofs;
    };
    std::vector<Contribution> contributions(rModelPart.NumberOfElements() + rModelPart.NumberOfConditions());
    const auto add_entities = [&](auto& rEntities, const IndexType Offset) {
        const auto it_begin = rEntities.begin();
        IndexPartition<IndexType>(rEntities.size()).for_each(LocalStorage(), [&](const IndexType Index, LocalStorage& rLocal) {
            auto& r_entity = *(it_begin + Index);
            if (!r_entity.IsActive()) return;
            Contribution& r_contribution = contributions[Offset + Index];
            scheme.CalculateSystemContributions(r_entity, r_contribution.Values, rLocal.RightHandSide, rLocal.EquationIds, process_info);
            r_entity.GetDofList(rLocal.Dofs, process_info);
            if (r_contribution.Values.size1() != rLocal.Dofs.size()) return; // It does not have this matrix
            for (const auto& rp_dof : rLocal.Dofs) {
                const auto it = positions.find(&*rp_dof);
                KRATOS_ERROR_IF(it == positions.end()) << "The dof " << rp_dof->GetVariable().Name() << " of the node " << rp_dof->Id() << " is not in the model part " << mrModelPart.FullName() << "." << std::endl;
                r_contribution.Positions.push_back(it->second);
            }
        });
    };
    add_entities(rModelPart.Elements(), 0);
    add_entities(rModelPart.Conditions(), rModelPart.NumberOfElements());
    EntitiesUtilities::FinalizeNonLinearIterationAllEntities(rModelPart);

    std::vector<std::vector<std::pair<IndexType, double>>> rows(mDofs.size());
    for (const auto& r_contribution : contributions) {
        for (IndexType i = 0; i < r_contribution.Positions.size(); ++i) {
            for (IndexType j = 0; j < r_contribution.Positions.size(); ++j) rows[r_contribution.Positions[i]].emplace_back(r_contribution.Positions[j], r_contribution.Values(i, j));
        }
    }
    return CreateMatrix(rows);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

ModalBasisUtility::SparseMatrixType ModalBasisUtility::CreateMatrix(std::vector<std::vector<std::pair<IndexType, double>>>& rRows)
{
    IndexPartition<IndexType>(rRows.size()).for_each([&rRows](const IndexType Row) {
        auto& r_row = rRows[Row];
        std::sort(r_row.begin(), r_row.end(), [](const auto& rA, const auto& rB) { return rA.first < rB.first; });
        IndexType size = 0;
        for (const auto& r_entry : r_row) {
            if (size > 0 && r_row[size - 1].first == r_entry.first) r_row[size - 1].second += r_entry.second;
            else r_row[size++] = r_entry;
        }
        r_row.resize(size);
    });
    IndexType number_of_values = 0;
    for (const auto& r_row : rRows) number_of_values += r_row.size();
    SparseMatrixType result(rRows.size(), rRows.size(), number_of_values);
    for (IndexType i = 0; i < rRows.size(); ++i) for (const auto& [column, value] : rRows[i]) result.push_back(i, column, value);
    result.complete_index1_data();
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

ModalBasisUtility::SparseMatrixType ModalBasisUtility::Condense(const SparseMatrixType& rMatrix) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(rMatrix.size1() != mDofs.size() || rMatrix.size2() != mDofs.size()) << "The matrix has " << rMatrix.size1() << " rows, but there are " << mDofs.size() << " dofs." << std::endl;
    std::vector<IndexType> positions(mDofs.size(), 0);
    IndexType number_of_free_dofs = 0;
    for (IndexType i = 0; i < mDofs.size(); ++i) if (!mIsEliminated[i]) positions[i] = number_of_free_dofs++;

    // Free dofs of each dof, with their factors
    std::vector<std::vector<std::pair<IndexType, double>>> masters(mDofs.size()), rows(number_of_free_dofs);
    for (IndexType i = 0; i < mDofs.size(); ++i) {
        if (mRelation.size1() == 0) {
            if (!mIsEliminated[i]) masters[i].emplace_back(positions[i], 1.0);
        } else {
            for (IndexType k = mRelation.index1_data()[i]; k < mRelation.index1_data()[i + 1]; ++k) {
                const IndexType column = mRelation.index2_data()[k];
                if (!mIsEliminated[column] && mRelation.value_data()[k] != 0.0) masters[i].emplace_back(positions[column], mRelation.value_data()[k]);
            }
        }
    }
    for (IndexType i = 0; i < mDofs.size(); ++i) {
        for (IndexType k = rMatrix.index1_data()[i]; k < rMatrix.index1_data()[i + 1]; ++k) {
            const double value = rMatrix.value_data()[k];
            for (const auto& [row, row_factor] : masters[i]) {
                for (const auto& [column, column_factor] : masters[rMatrix.index2_data()[k]]) rows[row].emplace_back(column, row_factor * value * column_factor);
            }
        }
    }
    return CreateMatrix(rows);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

ModalBasisUtility::SparseMatrixType ModalBasisUtility::CombineMatrices(
    const std::vector<const SparseMatrixType*>& rMatrices,
    const std::vector<double>& rFactors)
{
    KRATOS_ERROR_IF(rMatrices.empty() || rMatrices.size() != rFactors.size()) << "There are " << rMatrices.size() << " matrices and " << rFactors.size() << " factors." << std::endl;
    std::vector<std::vector<std::pair<IndexType, double>>> rows(rMatrices.front()->size1());
    for (IndexType m = 0; m < rMatrices.size(); ++m) {
        const auto& r_matrix = *rMatrices[m];
        KRATOS_ERROR_IF(r_matrix.size1() != rows.size() || r_matrix.size2() != rows.size()) << "The matrices must have the same size." << std::endl;
        for (IndexType i = 0; i < rows.size(); ++i) {
            for (IndexType k = r_matrix.index1_data()[i]; k < r_matrix.index1_data()[i + 1]; ++k) rows[i].emplace_back(r_matrix.index2_data()[k], rFactors[m] * r_matrix.value_data()[k]);
        }
    }
    return CreateMatrix(rows);
}

/***********************************************************************************/
/***********************************************************************************/

Vector ModalBasisUtility::CondenseVector(const Vector& rVector) const
{
    CheckSize(rVector);
    const Vector reduced = Reduce(rVector);
    Vector result(std::count(mIsEliminated.begin(), mIsEliminated.end(), false));
    IndexType position = 0;
    for (IndexType i = 0; i < mDofs.size(); ++i) if (!mIsEliminated[i]) result[position++] = reduced[i];
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

Vector ModalBasisUtility::ExpandVector(const Vector& rVector) const
{
    const IndexType number_of_free_dofs = std::count(mIsEliminated.begin(), mIsEliminated.end(), false);
    KRATOS_ERROR_IF(rVector.size() != number_of_free_dofs) << "The vector has " << rVector.size() << " components, but there are " << number_of_free_dofs << " free dofs." << std::endl;
    Vector result = ZeroVector(mDofs.size());
    IndexType position = 0;
    for (IndexType i = 0; i < mDofs.size(); ++i) if (!mIsEliminated[i]) result[i] = rVector[position++];
    return Expand(result);
}

/***********************************************************************************/
/***********************************************************************************/

Vector ModalBasisUtility::SolveStatic(const Vector& rForce) const
{
    KRATOS_TRY

    CheckSize(rForce);
    Vector force = Reduce(rForce);
    Vector displacement = ZeroVector(force.size());
    if (norm_2(force) > 0.0) {
        // On a copy, because some solvers scale the matrix
        SparseMatrixType stiffness(mReducedStiffness);
        mpLinearSolver->Solve(stiffness, displacement, force);
    }
    return Expand(displacement);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Vector ModalBasisUtility::SolveSupportMotion(const Vector& rSupportDisplacement) const
{
    KRATOS_TRY

    CheckSize(rSupportDisplacement);
    Vector support_displacement(rSupportDisplacement);
    for (IndexType i = 0; i < mDofs.size(); ++i) {
        if (!mIsFixed[i]) support_displacement[i] = 0.0;
    }
    support_displacement = Expand(support_displacement);
    return support_displacement + SolveStatic(-MultiplyStiffness(support_displacement));

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Vector ModalBasisUtility::SolveMass(const Vector& rForce) const
{
    KRATOS_TRY

    CheckSize(rForce);

    // Conjugate gradient with the diagonal as preconditioner. The mass matrices are well conditioned with it, and the method also
    // works if the matrix is singular but the force is in its image
    const IndexType size = mDofs.size();
    const auto& r_mass = mReducedMass;
    Vector inverse_diagonal(size);
    for (IndexType i = 0; i < size; ++i) {
        const double value = r_mass(i, i);
        inverse_diagonal[i] = value > 0.0 ? 1.0 / value : 0.0;
    }

    Vector residual = Reduce(rForce);
    Vector solution = ZeroVector(size);
    Vector preconditioned = element_prod(inverse_diagonal, residual);
    Vector direction = preconditioned;
    Vector product(size);
    double rho = inner_prod(residual, preconditioned);
    const double initial_rho = rho;
    const double tolerance = 1.0e-30;
    const IndexType max_iterations = std::max<IndexType>(1000, 10 * size);
    IndexType iteration = 0;
    while (rho > tolerance * initial_rho && iteration < max_iterations) {
        SparseSpaceType::Mult(r_mass, direction, product);
        const double curvature = inner_prod(direction, product);
        if (curvature <= 0.0) break;
        const double alpha = rho / curvature;
        noalias(solution) += alpha * direction;
        noalias(residual) -= alpha * product;
        noalias(preconditioned) = element_prod(inverse_diagonal, residual);
        const double new_rho = inner_prod(residual, preconditioned);
        direction = preconditioned + (new_rho / rho) * direction;
        rho = new_rho;
        ++iteration;
    }
    KRATOS_WARNING_IF("ModalBasisUtility", rho > 1.0e-16 * initial_rho) << "The system with the mass matrix has not been solved accurately." << std::endl;
    return Expand(solution);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Vector ModalBasisUtility::CalculateRigidBodyMotion(
    const IndexType Direction,
    const array_1d<double, 3>& rCenter) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(Direction > 5) << "The direction must be between 0 and 5, but it is " << Direction << "." << std::endl;

    const std::vector<const Variable<double>*> translations = {&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z};
    const std::vector<const Variable<double>*> rotations = {&ROTATION_X, &ROTATION_Y, &ROTATION_Z};

    Vector motion = ZeroVector(mDofs.size());
    IndexPartition<IndexType>(mDofs.size()).for_each([&](const IndexType Index) {
        const auto& r_variable = mDofs[Index]->GetVariable();
        array_1d<double, 3> translation = ZeroVector(3);
        array_1d<double, 3> rotation = ZeroVector(3);
        if (Direction < 3) {
            translation[Direction] = 1.0;
        } else {
            rotation[Direction - 3] = 1.0;
            const array_1d<double, 3> position = mrModelPart.GetNode(mDofs[Index]->Id()).GetInitialPosition().Coordinates() - rCenter;
            MathUtils<double>::CrossProduct(translation, rotation, position);
        }
        for (IndexType i = 0; i < 3; ++i) {
            if (r_variable == *translations[i]) motion[Index] = translation[i];
            if (r_variable == *rotations[i]) motion[Index] = rotation[i];
        }
    });
    return motion;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

ModalBasisUtility::IndexType ModalBasisUtility::CountEigenvaluesBelow(const double Shift) const
{
    KRATOS_TRY

    SparseMatrixType matrix(mReducedStiffness);
    for (IndexType i = 0; i < mDofs.size(); ++i) {
        for (IndexType k = mReducedMass.index1_data()[i]; k < mReducedMass.index1_data()[i + 1]; ++k) {
            const double mass = mReducedMass.value_data()[k];
            if (mass != 0.0) matrix(i, mReducedMass.index2_data()[k]) -= Shift * mass;
        }
    }
    LUSkylineFactorization<SparseSpaceType, LocalSpaceType> factorization;
    factorization.copyFromCSRMatrix(matrix);

    double largest_diagonal = 0.0;
    for (IndexType i = 0; i < mDofs.size(); ++i) largest_diagonal = std::max(largest_diagonal, std::abs(factorization.entriesD[i]));
    factorization.factorize();

    // The matrix is symmetric, so the factorisation is L D L^T, and D has as many negative terms as the matrix has negative eigenvalues.
    // As there is no pivoting, a very small pivot spoils the ones that come later
    IndexType counter = 0;
    double smallest_pivot = std::numeric_limits<double>::max();
    for (IndexType i = 0; i < mDofs.size(); ++i) {
        const double pivot = factorization.entriesD[i];
        KRATOS_ERROR_IF_NOT(std::isfinite(pivot)) << "The factorisation of K - " << Shift << " * M has failed." << std::endl;
        smallest_pivot = std::min(smallest_pivot, std::abs(pivot));
        if (pivot < 0.0) ++counter;
    }
    factorization.clear();
    KRATOS_ERROR_IF(smallest_pivot < 1.0e-13 * largest_diagonal) << "The number of eigenvalues below " << Shift
        << " is not reliable, because the shift is too close to an eigenvalue of the structure or of a part of it. Use a different value." << std::endl;
    return counter;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix ModalBasisUtility::CalculateProducts(
    ModelPart::ElementsContainerType& rElements,
    const Matrix& rLeft,
    const Matrix& rRight,
    const Vector& rEigenvalues,
    const std::function<void(Element&, Matrix&, Matrix&)>& rCalculateMatrices) const
{
    const IndexType number_of_products = rEigenvalues.size();
    KRATOS_ERROR_IF(rLeft.size1() != number_of_products || rRight.size1() != number_of_products) << "The number of vectors and of eigenvalues is not the same." << std::endl;
    KRATOS_ERROR_IF(rLeft.size2() != mDofs.size() || rRight.size2() != mDofs.size()) << "The vectors must have " << mDofs.size() << " components." << std::endl;

    std::unordered_map<const Dof<double>*, IndexType> indices;
    indices.reserve(mDofs.size());
    for (IndexType i = 0; i < mDofs.size(); ++i) {
        indices[&*mDofs[i]] = i;
    }

    struct LocalData
    {
        Matrix Stiffness, Mass;
        Element::DofsVectorType Dofs;
        std::vector<IndexType> Indices;
    };

    Matrix products = ZeroMatrix(number_of_products, rElements.size());
    const auto& r_process_info = mrModelPart.GetProcessInfo();
    IndexPartition<IndexType>(rElements.size()).for_each(LocalData(), [&](const IndexType Index, LocalData& rData) {
        auto& r_element = *(rElements.begin() + Index);
        if (!r_element.IsActive()) return;

        r_element.GetDofList(rData.Dofs, r_process_info);
        const IndexType size = rData.Dofs.size();
        rData.Indices.resize(size);
        for (IndexType i = 0; i < size; ++i) {
            const auto it_index = indices.find(&*rData.Dofs[i]);
            KRATOS_ERROR_IF(it_index == indices.end()) << "The element " << r_element.Id() << " does not belong to " << mrModelPart.FullName() << "." << std::endl;
            rData.Indices[i] = it_index->second;
        }

        rCalculateMatrices(r_element, rData.Stiffness, rData.Mass);
        // Without one of the matrices it can be empty
        if (rData.Stiffness.size1() != size) rData.Stiffness = ZeroMatrix(size, size);
        if (rData.Mass.size1() != size) rData.Mass = ZeroMatrix(size, size);

        for (IndexType n = 0; n < number_of_products; ++n) {
            double product = 0.0;
            for (IndexType i = 0; i < size; ++i) {
                double row = 0.0;
                for (IndexType j = 0; j < size; ++j) {
                    row += (rData.Stiffness(i, j) - rEigenvalues[n] * rData.Mass(i, j)) * rRight(n, rData.Indices[j]);
                }
                product += rLeft(n, rData.Indices[i]) * row;
            }
            products(n, Index) = product;
        }
    });
    return products;
}

/***********************************************************************************/
/***********************************************************************************/

Matrix ModalBasisUtility::CalculateElementProducts(
    ModelPart::ElementsContainerType& rElements,
    const Matrix& rLeft,
    const Matrix& rRight,
    const Vector& rEigenvalues) const
{
    KRATOS_TRY

    const auto& r_process_info = mrModelPart.GetProcessInfo();
    return CalculateProducts(rElements, rLeft, rRight, rEigenvalues, [&r_process_info](Element& rElement, Matrix& rStiffness, Matrix& rMass) {
        rElement.CalculateLeftHandSide(rStiffness, r_process_info);
        rElement.CalculateMassMatrix(rMass, r_process_info);
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix ModalBasisUtility::CalculatePropertySensitivities(
    ModelPart::ElementsContainerType& rElements,
    const Variable<double>& rVariable,
    const Matrix& rLeft,
    const Matrix& rRight,
    const Vector& rEigenvalues,
    const double RelativePerturbation) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(RelativePerturbation <= 0.0) << "The perturbation must be positive." << std::endl;

    const auto& r_process_info = mrModelPart.GetProcessInfo();
    return CalculateProducts(rElements, rLeft, rRight, rEigenvalues, [&](Element& rElement, Matrix& rStiffnessDerivative, Matrix& rMassDerivative) {
        KRATOS_ERROR_IF_NOT(rElement.GetProperties().Has(rVariable)) << "The properties of the element " << rElement.Id() << " do not have " << rVariable.Name() << "." << std::endl;
        const double value = rElement.GetProperties()[rVariable];
        const double increment = RelativePerturbation * (value != 0.0 ? std::abs(value) : 1.0);

        Element::DofsVectorType dofs;
        rElement.GetDofList(dofs, r_process_info);
        const IndexType size = dofs.size();
        rStiffnessDerivative = ZeroMatrix(size, size);
        rMassDerivative = ZeroMatrix(size, size);

        Matrix stiffness, mass;
        for (const double sign : {-1.0, 1.0}) {
            auto p_properties = Kratos::make_shared<Properties>(rElement.GetProperties());
            p_properties->SetValue(rVariable, value + sign * increment);
            auto p_copy = rElement.Create(rElement.Id(), rElement.pGetGeometry(), p_properties);
            p_copy->SetData(rElement.GetData());
            p_copy->Set(Flags(rElement));
            p_copy->Initialize(r_process_info);
            p_copy->CalculateLeftHandSide(stiffness, r_process_info);
            p_copy->CalculateMassMatrix(mass, r_process_info);
            KRATOS_ERROR_IF(stiffness.size1() != size) << "The element " << rElement.Id() << " cannot be copied." << std::endl;
            noalias(rStiffnessDerivative) += 0.5 * sign / increment * stiffness;
            // Without mass the matrix can be empty
            if (mass.size1() == size) noalias(rMassDerivative) += 0.5 * sign / increment * mass;
        }
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ModalBasisUtility::SetSolution(const Vector& rVector) const
{
    KRATOS_TRY

    CheckSize(rVector);
    IndexPartition<IndexType>(mDofs.size()).for_each([&](const IndexType i) { mDofs[i]->GetSolutionStepValue() = rVector[i]; });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Vector ModalBasisUtility::GetSolution() const
{
    Vector result(mDofs.size());
    IndexPartition<IndexType>(mDofs.size()).for_each([&](const IndexType i) { result[i] = mDofs[i]->GetSolutionStepValue(); });
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

void ModalBasisUtility::AssignToNodes(
    const Vector& rVector,
    const Variable<array_1d<double, 3>>& rTranslationVariable,
    const Variable<array_1d<double, 3>>& rRotationVariable) const
{
    KRATOS_TRY

    CheckSize(rVector);
    const std::vector<const Variable<double>*> translations = {&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z};
    const std::vector<const Variable<double>*> rotations = {&ROTATION_X, &ROTATION_Y, &ROTATION_Z};
    const array_1d<double, 3> zero = ZeroVector(3);
    block_for_each(mrModelPart.Nodes(), [&](Node& rNode) {
        rNode.SetValue(rTranslationVariable, zero);
        rNode.SetValue(rRotationVariable, zero);
    });
    for (IndexType i = 0; i < mDofs.size(); ++i) {
        auto& r_node = mrModelPart.GetNode(mDofs[i]->Id());
        for (IndexType j = 0; j < 3; ++j) {
            if (mDofs[i]->GetVariable() == *translations[j]) r_node.GetValue(rTranslationVariable)[j] = rVector[i];
            if (mDofs[i]->GetVariable() == *rotations[j]) r_node.GetValue(rRotationVariable)[j] = rVector[i];
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

ModalBasisUtility::IndexType ModalBasisUtility::GetNumberOfDofs() const
{
    return mDofs.size();
}

/***********************************************************************************/
/***********************************************************************************/

ModalBasisUtility::IndexType ModalBasisUtility::GetDofIndex(
    const IndexType NodeId,
    const Variable<double>& rVariable) const
{
    for (IndexType i = 0; i < mDofs.size(); ++i) {
        if (mDofs[i]->Id() == NodeId && mDofs[i]->GetVariable() == rVariable) return i;
    }
    KRATOS_ERROR << "The node " << NodeId << " has no dof " << rVariable.Name() << "." << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<ModalBasisUtility::IndexType> ModalBasisUtility::GetDofNodeIds() const
{
    std::vector<IndexType> ids;
    ids.reserve(mDofs.size());
    for (const auto& rp_dof : mDofs) ids.push_back(rp_dof->Id());
    return ids;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<std::string> ModalBasisUtility::GetDofVariableNames() const
{
    std::vector<std::string> names;
    names.reserve(mDofs.size());
    for (const auto& rp_dof : mDofs) names.push_back(rp_dof->GetVariable().Name());
    return names;
}

/***********************************************************************************/
/***********************************************************************************/

Vector ModalBasisUtility::GetFixedDofs() const
{
    Vector fixed_dofs(mDofs.size());
    for (IndexType i = 0; i < mDofs.size(); ++i) fixed_dofs[i] = mIsFixed[i] ? 1.0 : 0.0;
    return fixed_dofs;
}

} // namespace Kratos
