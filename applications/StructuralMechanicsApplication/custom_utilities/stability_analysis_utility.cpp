//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//



// System includes
#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_map>

// Project includes
#include "linear_solvers/skyline_lu_factorization_solver.h"
#include "solving_strategies/builder_and_solvers/residualbased_block_builder_and_solver.h"
#include "solving_strategies/schemes/residualbased_incrementalupdate_static_scheme.h"
#include "utilities/entities_utilities.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

// Application includes
#include "custom_elements/solid_elements/axisym_small_displacement.h"
#include "custom_utilities/stability_analysis_utility.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

namespace
{

/// Scheme with the geometric stiffness of the elements that do not have it
class GeometricStiffnessScheme
    : public ResidualBasedIncrementalUpdateStaticScheme<StabilityAnalysisUtility::SparseSpaceType, StabilityAnalysisUtility::LocalSpaceType>
{
public:
    void CalculateSystemContributions(
        Element& rElement,
        Matrix& rLHS,
        Vector& rRHS,
        Element::EquationIdVectorType& rEquationId,
        const ProcessInfo& rProcessInfo) override
    {
        rElement.EquationIdVector(rEquationId, rProcessInfo);
        const std::size_t size = rEquationId.size();
        rLHS = ZeroMatrix(size, size);
        rRHS = ZeroVector(size);

        // Integral of grad N_i . s . grad N_j
        const auto& r_geometry = rElement.GetGeometry();
        const std::size_t number_of_nodes = r_geometry.size();
        Matrix stiffness = ZeroMatrix(number_of_nodes, number_of_nodes), hoop = stiffness;
        if (r_geometry.LocalSpaceDimension() == r_geometry.WorkingSpaceDimension()) {
            AddSolid(rElement, rProcessInfo, stiffness, hoop);
        } else if (r_geometry.LocalSpaceDimension() == 2) {
            AddShell(rElement, rProcessInfo, stiffness);
        } else if (r_geometry.LocalSpaceDimension() == 1) {
            AddLine(rElement, rProcessInfo, stiffness);
        } else {
            return;
        }

        // The displacements can be in any place of the vector of dofs
        Element::DofsVectorType dofs;
        rElement.GetDofList(dofs, rProcessInfo);
        std::vector<std::pair<std::size_t, int>> positions(size, {0, -1});
        for (std::size_t i = 0; i < size; ++i) {
            const auto key = dofs[i]->GetVariable().Key();
            const int direction = key == DISPLACEMENT_X.Key() ? 0 : key == DISPLACEMENT_Y.Key() ? 1 : key == DISPLACEMENT_Z.Key() ? 2 : -1;
            if (direction < 0) continue;
            for (std::size_t j = 0; j < number_of_nodes; ++j) if (r_geometry[j].Id() == dofs[i]->Id()) positions[i] = {j, direction};
        }
        for (std::size_t i = 0; i < size; ++i) {
            if (positions[i].second < 0) continue;
            for (std::size_t j = 0; j < size; ++j) {
                if (positions[i].second != positions[j].second) continue;
                rLHS(i, j) = stiffness(positions[i].first, positions[j].first);
                if (positions[i].second == 0) rLHS(i, j) += hoop(positions[i].first, positions[j].first);
            }
        }
    }

    void CalculateSystemContributions(
        Condition& rCondition,
        Matrix& rLHS,
        Vector& rRHS,
        Condition::EquationIdVectorType& rEquationId,
        const ProcessInfo& rProcessInfo) override
    {
        rCondition.EquationIdVector(rEquationId, rProcessInfo);
        rLHS = ZeroMatrix(rEquationId.size(), rEquationId.size());
        rRHS = ZeroVector(rEquationId.size());
    }

private:
    static void AddSolid(
        Element& rElement,
        const ProcessInfo& rProcessInfo,
        Matrix& rStiffness,
        Matrix& rHoop)
    {
        const auto& r_geometry = rElement.GetGeometry();
        std::vector<Vector> stresses;
        rElement.CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, stresses, rProcessInfo);
        if (stresses.empty() || stresses[0].size() < 3) return;
        std::vector<double> weights;
        rElement.CalculateOnIntegrationPoints(INTEGRATION_WEIGHT, weights, rProcessInfo);

        const auto method = rElement.GetIntegrationMethod();
        Geometry<Node>::ShapeFunctionsGradientsType gradients;
        Vector jacobians;
        r_geometry.ShapeFunctionsIntegrationPointsGradients(gradients, jacobians, method);
        const Matrix& r_functions = r_geometry.ShapeFunctionsValues(method);
        KRATOS_ERROR_IF(stresses.size() != gradients.size()) << "The element " << rElement.Id() << " does not give the stresses in its integration points" << std::endl;
        const std::size_t dimension = r_geometry.WorkingSpaceDimension();
        const bool is_axisymmetric = dynamic_cast<const AxisymSmallDisplacement*>(&rElement) != nullptr;
        Matrix stress(dimension, dimension);
        for (std::size_t point = 0; point < stresses.size(); ++point) {
            const auto& s = stresses[point];
            const double weight = weights.size() == stresses.size() && weights[point] > 0.0 ? weights[point] : r_geometry.IntegrationPoints(method)[point].Weight() * jacobians[point];
            for (std::size_t i = 0; i < dimension; ++i) stress(i, i) = s[i];
            // Axisymmetric stresses have four or six components, with the hoop one in the third place
            stress(0, 1) = stress(1, 0) = s[s.size() == 3 ? 2 : 3];
            if (dimension == 3) {
                stress(1, 2) = stress(2, 1) = s[4];
                stress(0, 2) = stress(2, 0) = s[5];
            }
            const Matrix product = prod(gradients[point], stress);
            noalias(rStiffness) += weight * prod(product, trans(gradients[point]));
            if (is_axisymmetric) {
                double radius = 0.0;
                for (std::size_t i = 0; i < r_geometry.size(); ++i) radius += r_functions(point, i) * r_geometry[i].X();
                noalias(rHoop) += weight * s[2] / (radius * radius) * outer_prod(row(r_functions, point), row(r_functions, point));
            }
        }
    }

    static void AddShell(
        Element& rElement,
        const ProcessInfo& rProcessInfo,
        Matrix& rStiffness)
    {
        std::vector<Matrix> forces;
        rElement.CalculateOnIntegrationPoints(SHELL_FORCE_GLOBAL, forces, rProcessInfo);
        if (forces.empty() || forces[0].size1() != 3) return;
        const auto& r_geometry = rElement.GetGeometry();
        // Mean force, because not all the shells have their points in the order of the geometry
        Matrix force = ZeroMatrix(3, 3);
        for (const auto& r_force : forces) noalias(force) += r_force / static_cast<double>(forces.size());
        const auto method = r_geometry.GetDefaultIntegrationMethod();
        const auto& r_points = r_geometry.IntegrationPoints(method);
        Matrix jacobian;
        for (std::size_t point = 0; point < r_points.size(); ++point) {
            r_geometry.Jacobian(jacobian, point, method);
            const Matrix metric = prod(trans(jacobian), jacobian);
            const double determinant = metric(0, 0) * metric(1, 1) - metric(0, 1) * metric(1, 0);
            Matrix inverse(2, 2);
            inverse(0, 0) = metric(1, 1) / determinant;
            inverse(1, 1) = metric(0, 0) / determinant;
            inverse(0, 1) = inverse(1, 0) = -metric(0, 1) / determinant;
            // Gradients in the tangent plane. The transverse shear forces do not have any effect, because they are normal to it
            const Matrix local = prod(r_geometry.ShapeFunctionLocalGradient(point, method), inverse);
            const Matrix gradients = prod(local, trans(jacobian));
            const Matrix product = prod(gradients, force);
            noalias(rStiffness) += r_points[point].Weight() * std::sqrt(determinant) * prod(product, trans(gradients));
        }
    }

    static void AddLine(
        Element& rElement,
        const ProcessInfo& rProcessInfo,
        Matrix& rStiffness)
    {
        std::vector<double> forces;
        rElement.CalculateOnIntegrationPoints(AXIAL_FORCE, forces, rProcessInfo);
        double force = 0.0;
        for (const double value : forces) force += value / static_cast<double>(forces.size());
        if (force == 0.0) {
            std::vector<array_1d<double, 3>> vectors;
            rElement.CalculateOnIntegrationPoints(FORCE, vectors, rProcessInfo);
            for (const auto& r_vector : vectors) force += r_vector[0] / static_cast<double>(vectors.size());
        }
        if (force == 0.0) return;
        const auto& r_geometry = rElement.GetGeometry();
        const auto method = r_geometry.size() == 2 ? GeometryData::IntegrationMethod::GI_GAUSS_1 : GeometryData::IntegrationMethod::GI_GAUSS_3;
        const auto& r_points = r_geometry.IntegrationPoints(method);
        Matrix jacobian;
        for (std::size_t point = 0; point < r_points.size(); ++point) {
            r_geometry.Jacobian(jacobian, point, method);
            const double length = norm_2(column(jacobian, 0));
            const Vector derivatives = column(r_geometry.ShapeFunctionLocalGradient(point, method), 0) / length;
            noalias(rStiffness) += r_points[point].Weight() * length * force * outer_prod(derivatives, derivatives);
        }
    }
};

/// A v - b = 0 for several b, with one factorisation if it is possible
class RepeatedSolver
{
public:
    using SparseMatrixType = StabilityAnalysisUtility::SparseMatrixType;

    RepeatedSolver(
        const SparseMatrixType& rMatrix,
        StabilityAnalysisUtility::LinearSolverType& rSolver,
        const bool ReuseFactorization)
        : mMatrix(rMatrix), mrSolver(rSolver), mReuse(ReuseFactorization)
    {
        if (!mReuse) return;
        Vector x = ZeroVector(mMatrix.size1()), b = ZeroVector(mMatrix.size1());
        mrSolver.InitializeSolutionStep(mMatrix, x, b);
    }

    ~RepeatedSolver() { if (mReuse) mrSolver.Clear(); }

    Vector Solve(const Vector& rVector)
    {
        Vector x = ZeroVector(rVector.size()), b = rVector;
        if (norm_2(b) == 0.0) return x;
        if (mReuse) {
            mrSolver.PerformSolutionStep(mMatrix, x, b);
        } else {
            SparseMatrixType copy(mMatrix);
            mrSolver.Solve(copy, x, b);
        }
        return x;
    }

private:
    SparseMatrixType mMatrix;
    StabilityAnalysisUtility::LinearSolverType& mrSolver;
    bool mReuse;
};

} // namespace

/***********************************************************************************/
/***********************************************************************************/

StabilityAnalysisUtility::StabilityAnalysisUtility(
    ModelPart& rModelPart,
    const std::string& rFormulation,
    LinearSolverType::Pointer pLinearSolver,
    const bool ReuseFactorization)
    : mrModelPart(rModelPart),
      mpLinearSolver(pLinearSolver),
      mReuseFactorization(ReuseFactorization),
      mIsSmall(rFormulation == "small_displacements")
{
    KRATOS_ERROR_IF_NOT(mIsSmall || rFormulation == "large_displacements") << "The formulation must be \"small_displacements\" or \"large_displacements\", and not \"" << rFormulation << "\"" << std::endl;
    KRATOS_ERROR_IF(rModelPart.IsDistributed()) << "The stability analysis does not work with MPI" << std::endl;
    if (!mpLinearSolver) {
        mpLinearSolver = Kratos::make_shared<SkylineLUFactorizationSolver<SparseSpaceType, LocalSpaceType>>();
        mReuseFactorization = false;
    }
}

/***********************************************************************************/
/***********************************************************************************/

void StabilityAnalysisUtility::Update()
{
    KRATOS_TRY

    using SchemeType = ResidualBasedIncrementalUpdateStaticScheme<SparseSpaceType, LocalSpaceType>;
    auto p_scheme = Kratos::make_shared<SchemeType>();
    ResidualBasedBlockBuilderAndSolver<SparseSpaceType, LocalSpaceType, LinearSolverType> builder(mpLinearSolver);
    builder.SetEchoLevel(0);

    // The equation ids are restored at the end, because they are the ones of the strategy
    builder.SetUpDofSet(p_scheme, mrModelPart);
    auto& r_dof_set = builder.GetDofSet();
    const IndexType number_of_dofs = r_dof_set.size();
    KRATOS_ERROR_IF(number_of_dofs == 0) << "The model part " << mrModelPart.FullName() << " has no dofs" << std::endl;
    std::vector<IndexType> previous_ids(number_of_dofs);
    for (IndexType i = 0; i < number_of_dofs; ++i) previous_ids[i] = (r_dof_set.begin() + i)->EquationId();
    builder.SetUpSystem(mrModelPart);
    mDofs.resize(number_of_dofs);
    mIsEliminated.assign(number_of_dofs, false);
    mIsDisplacement.assign(number_of_dofs, false);
    std::vector<bool> is_secondary(number_of_dofs, true);
    for (auto& r_dof : r_dof_set) {
        const IndexType id = r_dof.EquationId();
        mDofs[id] = &r_dof;
        mIsEliminated[id] = r_dof.IsFixed();
        const auto key = r_dof.GetVariable().Key();
        mIsDisplacement[id] = key == DISPLACEMENT_X.Key() || key == DISPLACEMENT_Y.Key() || key == DISPLACEMENT_Z.Key();
        is_secondary[id] = !mIsDisplacement[id] && key != ROTATION_X.Key() && key != ROTATION_Y.Key() && key != ROTATION_Z.Key();
    }

    auto p_matrix = SparseSpaceType::CreateEmptyMatrixPointer();
    auto p_dx = SparseSpaceType::CreateEmptyVectorPointer();
    auto p_b = SparseSpaceType::CreateEmptyVectorPointer();
    builder.ResizeAndInitializeVectors(p_scheme, p_matrix, p_dx, p_b, mrModelPart);
    const auto build = [&](SchemeType::Pointer pScheme) {
        SparseSpaceType::SetToZero(*p_matrix);
        SparseSpaceType::SetToZero(*p_b);
        builder.Build(pScheme, mrModelPart, *p_matrix, *p_b);
        SparseMatrixType result(*p_matrix);
        if (mrModelPart.NumberOfMasterSlaveConstraints() != 0) builder.ApplyConstraints(pScheme, mrModelPart, result, *p_b);
        return result;
    };
    EntitiesUtilities::InitializeNonLinearIterationAllEntities(mrModelPart);
    SparseMatrixType tangent = build(p_scheme);
    if (mIsSmall) mGeometric = build(Kratos::make_shared<GeometricStiffnessScheme>());
    EntitiesUtilities::FinalizeNonLinearIterationAllEntities(mrModelPart);

    mRelation = SparseMatrixType();
    if (mrModelPart.NumberOfMasterSlaveConstraints() != 0) {
        mRelation = builder.GetConstraintRelationMatrix();
        const auto& r_relation = mRelation;
        for (IndexType i = 0; i < number_of_dofs; ++i) if (r_relation(i, i) == 0.0) mIsEliminated[i] = true;
    }
    for (IndexType i = 0; i < number_of_dofs; ++i) (r_dof_set.begin() + i)->SetEquationId(previous_ids[i]);

    double sum = 0.0;
    IndexType counter = 0;
    mNumberOfSecondaryDofs = 0;
    const auto& r_tangent = tangent;
    for (IndexType i = 0; i < number_of_dofs; ++i) {
        if (mIsEliminated[i]) continue;
        sum += std::abs(r_tangent(i, i));
        ++counter;
        if (is_secondary[i]) ++mNumberOfSecondaryDofs;
    }
    KRATOS_ERROR_IF(counter == 0) << "All the dofs of the model part " << mrModelPart.FullName() << " are fixed" << std::endl;
    Eliminate(tangent, sum > 0.0 ? sum / counter : 1.0);
    if (mIsSmall) Eliminate(mGeometric, 0.0);

    // A multiplier does not have a diagonal, and the factorisation without pivoting needs it. The value is small in comparison with what the other dofs give
    for (IndexType i = 0; i < number_of_dofs; ++i) {
        if (!is_secondary[i] || mIsEliminated[i]) continue;
        double reference = 0.0;
        for (IndexType k = tangent.index1_data()[i]; k < tangent.index1_data()[i + 1]; ++k) {
            const IndexType j = tangent.index2_data()[k];
            const double diagonal = std::abs(r_tangent(j, j));
            if (j != i && diagonal > 0.0) reference = std::max(reference, std::pow(tangent.value_data()[k], 2) / diagonal);
        }
        if (std::abs(r_tangent(i, i)) < 1.0e-12 * reference) tangent(i, i) = -1.0e-9 * reference;
    }

    if (mIsSmall) {
        mTangent = tangent;
        // The constraints can give a different structure to each matrix
        mMatrix = tangent + mGeometric;
    } else {
        mMatrix = tangent;
    }

    const auto& r_matrix = mMatrix;
    struct Maxima { double Value = 0.0, Difference = 0.0; };
    std::vector<Maxima> maxima(number_of_dofs);
    IndexPartition<IndexType>(number_of_dofs).for_each([&](const IndexType Row) {
        for (IndexType k = r_matrix.index1_data()[Row]; k < r_matrix.index1_data()[Row + 1]; ++k) {
            const double value = r_matrix.value_data()[k];
            maxima[Row].Value = std::max(maxima[Row].Value, std::abs(value));
            maxima[Row].Difference = std::max(maxima[Row].Difference, std::abs(value - r_matrix(r_matrix.index2_data()[k], Row)));
        }
    });
    Maxima total;
    for (const auto& r_item : maxima) total = {std::max(total.Value, r_item.Value), std::max(total.Difference, r_item.Difference)};
    mAsymmetry = total.Value > 0.0 ? total.Difference / total.Value : 0.0;
    mModes.resize(0, 0, false);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void StabilityAnalysisUtility::Eliminate(
    SparseMatrixType& rMatrix,
    const double DiagonalValue) const
{
    for (IndexType i = 0; i < mDofs.size(); ++i) if (mIsEliminated[i]) rMatrix(i, i) = 1.0;
    IndexPartition<IndexType>(mDofs.size()).for_each([&](const IndexType Row) {
        for (IndexType k = rMatrix.index1_data()[Row]; k < rMatrix.index1_data()[Row + 1]; ++k) {
            const IndexType column = rMatrix.index2_data()[k];
            if (mIsEliminated[Row] || mIsEliminated[column]) rMatrix.value_data()[k] = Row == column ? DiagonalValue : 0.0;
        }
    });
}

/***********************************************************************************/
/***********************************************************************************/

Vector StabilityAnalysisUtility::Expand(const Vector& rVector) const
{
    if (mRelation.size1() == 0) return rVector;
    Vector result(rVector.size());
    SparseSpaceType::Mult(mRelation, rVector, result);
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<StabilityAnalysisUtility::IndexType> StabilityAnalysisUtility::GetEquations(const Variable<double>& rVariable) const
{
    std::vector<IndexType> equations;
    for (IndexType i = 0; i < mDofs.size(); ++i) if (!mIsEliminated[i] && mDofs[i]->GetVariable().Key() == rVariable.Key()) equations.push_back(i);
    return equations;
}

/***********************************************************************************/
/***********************************************************************************/

Vector StabilityAnalysisUtility::CalculateModes(
    const IndexType NumberOfModes,
    const double Tolerance,
    const IndexType MaxIterations)
{
    KRATOS_TRY

    const IndexType size = mDofs.size();
    KRATOS_ERROR_IF(mMatrix.size1() == 0) << "Update must be called before CalculateModes" << std::endl;
    IndexType number_of_displacements = 0;
    for (IndexType i = 0; i < size; ++i) if (mIsDisplacement[i] && !mIsEliminated[i]) ++number_of_displacements;
    const IndexType subspace = std::min(number_of_displacements, std::max(2 * NumberOfModes, NumberOfModes + 4));
    KRATOS_ERROR_IF(subspace < NumberOfModes) << "There are only " << subspace << " free displacements" << std::endl;

    // Small: -K_g v = (1 / m) K_T v, with the largest values. Large: M v = (1 / m) K_T v, with the largest absolute values
    const auto multiply = [&](const Vector& rVector) {
        Vector result = ZeroVector(size);
        if (mIsSmall) {
            SparseSpaceType::Mult(mGeometric, rVector, result);
            result *= -1.0;
        } else {
            for (IndexType i = 0; i < size; ++i) if (mIsDisplacement[i] && !mIsEliminated[i]) result[i] = rVector[i];
        }
        return result;
    };
    RepeatedSolver solver(mIsSmall ? mTangent : mMatrix, *mpLinearSolver, mReuseFactorization);

    // The initial vectors have all the directions, and they are always the same
    std::vector<Vector> vectors(subspace);
    unsigned int seed = 12345;
    for (auto& r_vector : vectors) {
        r_vector = ZeroVector(size);
        for (IndexType i = 0; i < size; ++i) {
            seed = seed * 1103515245u + 12345u;
            if (mIsDisplacement[i] && !mIsEliminated[i]) r_vector[i] = static_cast<double>((seed >> 16) & 0x7fff) / 16384.0 - 1.0;
        }
        // The smooth vectors are closer to the modes
        r_vector = solver.Solve(r_vector);
    }

    // Rounding error of the values
    double norm = 0.0;
    for (const double value : mMatrix.value_data()) norm = std::max(norm, std::abs(value));
    const double rounding = mIsSmall ? 0.0 : 1.0e-14 * norm;

    Vector previous, values;
    bool is_converged = false;
    for (IndexType iteration = 0; iteration < MaxIterations && !is_converged; ++iteration) {
        // Orthonormal basis in the euclidean product, without the vectors that depend on the others
        std::vector<Vector> basis;
        for (auto& r_vector : vectors) {
            const double initial = norm_2(r_vector);
            if (!(initial > 0.0)) continue;
            r_vector /= initial;
            for (int repetition = 0; repetition < 2; ++repetition) for (const auto& r_other : basis) noalias(r_vector) -= inner_prod(r_other, r_vector) * r_other;
            const double length = norm_2(r_vector);
            if (length > 1.0e-10) basis.push_back(r_vector / length);
        }
        const IndexType n = basis.size();
        if (n == 0) break;
        std::vector<Vector> products(n), images(n);
        for (IndexType i = 0; i < n; ++i) {
            products[i] = multiply(basis[i]);
            images[i] = ZeroVector(size);
            SparseSpaceType::Mult(mIsSmall ? mTangent : mMatrix, basis[i], images[i]);
        }
        // Rayleigh-Ritz: B y = mu A y. In the small case A is positive definite, and in the large one B is semidefinite and A is not, so the problem is A y = m B y if B is definite
        Matrix A(n, n), B(n, n);
        for (IndexType i = 0; i < n; ++i) for (IndexType j = 0; j <= i; ++j) {
            A(i, j) = A(j, i) = 0.5 * (inner_prod(basis[i], images[j]) + inner_prod(basis[j], images[i]));
            B(i, j) = B(j, i) = 0.5 * (inner_prod(basis[i], products[j]) + inner_prod(basis[j], products[i]));
        }
        Matrix& r_definite = mIsSmall ? A : B;
        const Matrix& r_other = mIsSmall ? B : A;
        Matrix L = ZeroMatrix(n, n);
        for (IndexType j = 0; j < n; ++j) {
            double diagonal = r_definite(j, j);
            for (IndexType k = 0; k < j; ++k) diagonal -= L(j, k) * L(j, k);
            if (!(diagonal > 0.0)) {
                KRATOS_WARNING("StabilityAnalysisUtility") << "The tangent stiffness without the geometric part is not positive definite: the material is unstable, and there is no buckling factor" << std::endl;
                mModes.resize(0, size, false);
                return Vector(0);
            }
            L(j, j) = std::sqrt(diagonal);
            for (IndexType i = j + 1; i < n; ++i) {
                double value = r_definite(i, j);
                for (IndexType k = 0; k < j; ++k) value -= L(i, k) * L(j, k);
                L(i, j) = value / L(j, j);
            }
        }
        Matrix inverse = ZeroMatrix(n, n);
        for (IndexType j = 0; j < n; ++j) for (IndexType i = j; i < n; ++i) {
            double value = i == j ? 1.0 : 0.0;
            for (IndexType k = j; k < i; ++k) value -= L(i, k) * inverse(k, j);
            inverse(i, j) = value / L(i, i);
        }
        const Matrix partial = prod(inverse, r_other);
        const Matrix reduced = prod(partial, trans(inverse));
        Matrix eigenvectors(n, n), eigenvalues(n, n);
        MathUtils<double>::GaussSeidelEigenSystem(reduced, eigenvectors, eigenvalues, 1.0e-16, 100);
        const Matrix combinations = prod(trans(inverse), eigenvectors);

        // Order
        std::vector<IndexType> order(n);
        for (IndexType i = 0; i < n; ++i) order[i] = i;
        const auto get_key = [&](const IndexType Index) { return mIsSmall ? -eigenvalues(Index, Index) : std::abs(eigenvalues(Index, Index)); };
        std::sort(order.begin(), order.end(), [&](const IndexType First, const IndexType Second) { return get_key(First) < get_key(Second); });
        values.resize(std::min(n, NumberOfModes), false);
        std::vector<Vector> ritz(n);
        for (IndexType i = 0; i < n; ++i) {
            ritz[i] = ZeroVector(size);
            for (IndexType k = 0; k < n; ++k) noalias(ritz[i]) += combinations(k, order[i]) * basis[k];
            if (i < values.size()) values[i] = eigenvalues(order[i], order[i]);
        }
        is_converged = previous.size() == values.size();
        for (IndexType i = 0; i < values.size() && is_converged; ++i) is_converged = std::abs(values[i] - previous[i]) <= 0.01 * Tolerance * std::abs(values[i]) + rounding;
        previous = values;
        is_converged = is_converged || n == number_of_displacements;
        if (is_converged) vectors = ritz;
        else {
            vectors.resize(n);
            for (IndexType i = 0; i < n; ++i) vectors[i] = solver.Solve(multiply(ritz[i]));
        }
    }
    KRATOS_WARNING_IF("StabilityAnalysisUtility", !is_converged) << "The modes have not converged in " << MaxIterations << " iterations" << std::endl;

    // Only the loads in the current direction
    IndexType number_of_modes = values.size();
    if (mIsSmall) {
        double largest = 0.0;
        for (const double value : values) largest = std::max(largest, std::abs(value));
        number_of_modes = std::count_if(values.begin(), values.end(), [&](const double Value) { return Value > 1.0e-12 * largest && Value > 0.0; });
    }
    Vector factors(number_of_modes);
    mModes.resize(number_of_modes, size, false);
    for (IndexType i = 0; i < number_of_modes; ++i) {
        factors[i] = mIsSmall ? 1.0 / values[i] : values[i];
        const Vector mode = Expand(vectors[i]);
        // Largest displacement of a node
        std::unordered_map<IndexType, double> squares;
        double largest = 0.0, sign = 1.0, largest_component = 0.0;
        for (IndexType j = 0; j < size; ++j) {
            if (!mIsDisplacement[j]) continue;
            double& r_square = squares[mDofs[j]->Id()];
            r_square += mode[j] * mode[j];
            largest = std::max(largest, r_square);
            if (std::abs(mode[j]) > largest_component * (1.0 + 1.0e-6)) {
                largest_component = std::abs(mode[j]);
                sign = mode[j] > 0.0 ? 1.0 : -1.0;
            }
        }
        noalias(row(mModes, i)) = sign / std::sqrt(largest) * mode;
    }
    return factors;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void StabilityAnalysisUtility::AssignMode(
    const IndexType Mode,
    const Variable<array_1d<double, 3>>& rVariable) const
{
    KRATOS_ERROR_IF(Mode >= mModes.size1()) << "There are only " << mModes.size1() << " modes" << std::endl;
    block_for_each(mrModelPart.Nodes(), [&](Node& rNode) { rNode.SetValue(rVariable, ZeroVector(3)); });
    for (IndexType i = 0; i < mDofs.size(); ++i) {
        if (!mIsDisplacement[i]) continue;
        const auto key = mDofs[i]->GetVariable().Key();
        mrModelPart.GetNode(mDofs[i]->Id()).GetValue(rVariable)[key == DISPLACEMENT_X.Key() ? 0 : key == DISPLACEMENT_Y.Key() ? 1 : 2] = mModes(Mode, i);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void StabilityAnalysisUtility::AddMode(
    const IndexType Mode,
    const double Factor,
    const bool MoveMesh) const
{
    KRATOS_ERROR_IF(Mode >= mModes.size1()) << "There are only " << mModes.size1() << " modes" << std::endl;
    for (IndexType i = 0; i < mDofs.size(); ++i) if (!mDofs[i]->IsFixed()) mDofs[i]->GetSolutionStepValue() += Factor * mModes(Mode, i);
    if (MoveMesh) block_for_each(mrModelPart.Nodes(), [](Node& rNode) { noalias(rNode.Coordinates()) = rNode.GetInitialPosition() + rNode.FastGetSolutionStepValue(DISPLACEMENT); });
}

/***********************************************************************************/
/***********************************************************************************/

std::pair<StabilityAnalysisUtility::IndexType, double> StabilityAnalysisUtility::CountNegativePivots(const SparseMatrixType& rMatrix)
{
    KRATOS_TRY

    LUSkylineFactorization<SparseSpaceType, LocalSpaceType> factorization;
    SparseMatrixType matrix(rMatrix);
    factorization.copyFromCSRMatrix(matrix);
    factorization.factorize();
    IndexType counter = 0;
    double smallest = std::numeric_limits<double>::max(), largest = 0.0;
    for (IndexType i = 0; i < rMatrix.size1(); ++i) {
        const double pivot = factorization.entriesD[i];
        KRATOS_ERROR_IF_NOT(std::isfinite(pivot)) << "The factorisation has a zero pivot" << std::endl;
        smallest = std::min(smallest, std::abs(pivot));
        largest = std::max(largest, std::abs(pivot));
        if (pivot < 0.0) ++counter;
    }
    factorization.clear();
    return {counter, smallest / largest};

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

std::pair<double, Vector> StabilityAnalysisUtility::CalculateIrreversibleStability(
    const SparseMatrixType& rMatrix,
    const std::vector<IndexType>& rEquations,
    LinearSolverType::Pointer pLinearSolver,
    const bool ReuseFactorization,
    const double Tolerance,
    const IndexType MaxIterations)
{
    KRATOS_TRY

    const IndexType size = rMatrix.size1(), n = rEquations.size();
    KRATOS_ERROR_IF(n == 0) << "There are no irreversible dofs" << std::endl;
    std::vector<bool> is_irreversible(size, false);
    for (const IndexType i : rEquations) is_irreversible[i] = true;

    // The other dofs, with the same numeration
    SparseMatrixType reduced(rMatrix);
    IndexPartition<IndexType>(size).for_each([&](const IndexType Row) {
        for (IndexType k = reduced.index1_data()[Row]; k < reduced.index1_data()[Row + 1]; ++k) {
            const IndexType column = reduced.index2_data()[k];
            if (is_irreversible[Row] || is_irreversible[column]) reduced.value_data()[k] = Row == column ? 1.0 : 0.0;
        }
    });
    const bool has_solver = pLinearSolver != nullptr;
    if (!has_solver) pLinearSolver = Kratos::make_shared<SkylineLUFactorizationSolver<SparseSpaceType, LocalSpaceType>>();
    RepeatedSolver solver(reduced, *pLinearSolver, has_solver && ReuseFactorization);

    const auto multiply = [&](const Vector& rVector) {
        Vector full = ZeroVector(size), product(size);
        for (IndexType i = 0; i < n; ++i) full[rEquations[i]] = rVector[i];
        SparseSpaceType::Mult(rMatrix, full, product);
        Vector force = -product;
        for (const IndexType i : rEquations) force[i] = 0.0;
        noalias(full) += solver.Solve(force);
        SparseSpaceType::Mult(rMatrix, full, product);
        Vector result(n);
        for (IndexType i = 0; i < n; ++i) result[i] = product[rEquations[i]];
        return result;
    };

    // Bound of the largest eigenvalue. The elimination of the other dofs only reduces it
    double shift = 0.0;
    for (const IndexType i : rEquations) {
        double sum = 0.0;
        for (IndexType k = rMatrix.index1_data()[i]; k < rMatrix.index1_data()[i + 1]; ++k) if (is_irreversible[rMatrix.index2_data()[k]]) sum += std::abs(rMatrix.value_data()[k]);
        shift = std::max(shift, sum);
    }

    // Several starts, because there are local minima: each half of the dofs and all of them
    std::pair<double, Vector> best{std::numeric_limits<double>::max(), Vector()};
    bool all_converged = true;
    for (int start = 0; start < 3; ++start) {
        Vector v(n);
        for (IndexType i = 0; i < n; ++i) {
            const double position = (i + 0.5) / n;
            v[i] = start == 0 ? 1.0 + 0.01 * position : start == 1 ? std::max(1.0 - 2.0 * position, 0.0) + 1.0e-3 : std::max(2.0 * position - 1.0, 0.0) + 1.0e-3;
        }
        v /= norm_2(v);
        Vector w = multiply(v), previous_v, previous_gradient;
        double value = inner_prod(v, w), step = 1.0 / shift, lowest = value;
        Vector lowest_v = v;
        bool is_converged = false;
        for (IndexType iteration = 0; iteration < MaxIterations; ++iteration) {
            // Residual of the condition of minimum in the cone
            const Vector gradient = w - value * v;
            double residual = 0.0;
            for (IndexType i = 0; i < n; ++i) residual += std::pow(v[i] > 0.0 ? gradient[i] : std::min(gradient[i], 0.0), 2);
            if (std::sqrt(residual) < Tolerance * shift) {
                is_converged = true;
                break;
            }
            // The step 1 / shift gives the power iteration, whose value never grows but is slow. The ones between them are longer (Barzilai and Borwein), if the last one was good
            step = 1.0 / shift;
            if (iteration > 0 && iteration % 20 != 0 && value <= lowest + 0.1 * std::abs(lowest) + 1.0e-3 * shift) {
                const Vector delta_v = v - previous_v, delta_gradient = gradient - previous_gradient;
                const double product = inner_prod(delta_v, delta_gradient);
                if (product > 0.0) step = std::max(inner_prod(delta_v, delta_v) / product, step);
            } else if (iteration > 0 && value > lowest) {
                v = lowest_v;
                w = multiply(v);
                value = inner_prod(v, w);
                const Vector lowest_gradient = w - value * v;
                previous_v = v;
                previous_gradient = lowest_gradient;
                for (IndexType i = 0; i < n; ++i) v[i] = std::max(v[i] - step * lowest_gradient[i], 0.0);
                v /= norm_2(v);
                w = multiply(v);
                value = inner_prod(v, w);
                continue;
            }
            previous_v = v;
            previous_gradient = gradient;
            for (IndexType i = 0; i < n; ++i) v[i] = std::max(v[i] - step * gradient[i], 0.0);
            v /= norm_2(v);
            w = multiply(v);
            value = inner_prod(v, w);
            if (value < lowest) {
                lowest = value;
                lowest_v = v;
            }
        }
        all_converged = all_converged && is_converged;
        if (value < best.first) best = {value, v};
    }
    KRATOS_WARNING_IF("StabilityAnalysisUtility", !all_converged) << "The projected power iterations have not converged in " << MaxIterations << " iterations" << std::endl;
    return best;

    KRATOS_CATCH("")
}

} // namespace Kratos
