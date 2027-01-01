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
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "includes/model_part.h"
#include "linear_solvers/linear_solver.h"
#include "spaces/default_spaces.h"

namespace Kratos
{

/**
 * @class StabilityAnalysisUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Stability of the current equilibrium of a model
 * @details The matrices have the dofs of the model part, without the fixed ones and with the constraints applied.
 *
 *   - "small_displacements": the elements do not know that the forces change the stiffness. The problem is (K_T + m K_g(s)) v = 0, where K_g is the geometric stiffness of the current stresses. The state is unstable if
 *     0 < m < 1, and m times the current load is the buckling load with the current tangent. K_g is made for solids (2D, axisymmetric and 3D), bars, beams (with the axial force and the displacements of
 *     the nodes only, so some elements are needed in each half wave) and shells (with their membrane forces).
 *   - "large_displacements": K_T already has the geometric stiffness. The problem is (K_T - m M) v = 0, where M is one in the displacements and zero in the other dofs. The state is unstable if m < 0.
 *
 * The number of negative eigenvalues is the number of negative pivots of the symmetric factorisation (Sylvester's law of inertia). The dofs that are not displacements nor rotations (pressures and Lagrange multipliers)
 * give one negative pivot each one in a stable state, and they must be subtracted.
 * The criterion is only valid for symmetric matrices, see GetAsymmetry.
 *
 * References: K.J. Bathe, Finite Element Procedures, 1996, section 11.4.3 (inertia); Z.P. Bazant, L. Cedolin, Stability of Structures, 1991 (tangent modulus, and stability of inelastic structures).
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) StabilityAnalysisUtility
{
public:
    using IndexType = std::size_t;

    using SparseSpaceType = TDefaultSparseSpace<double>;

    using SparseMatrixType = SparseSpaceType::MatrixType;

    using LocalSpaceType = TDefaultDenseSpace<double>;

    using LinearSolverType = LinearSolver<SparseSpaceType, LocalSpaceType>;

    KRATOS_CLASS_POINTER_DEFINITION(StabilityAnalysisUtility);

    /**
     * @param rFormulation "small_displacements" or "large_displacements"
     * @param pLinearSolver Any solver of symmetric indefinite matrices
     * @param ReuseFactorization If the solver has the factorisation and the solution in different methods
     */
    StabilityAnalysisUtility(
        ModelPart& rModelPart,
        const std::string& rFormulation,
        LinearSolverType::Pointer pLinearSolver = nullptr,
        const bool ReuseFactorization = true);

    /// It makes the matrices of the current state. It must be used before the step is finalized, because after it the tangent of some laws is the one of the unloading
    void Update();

    /// K_T + K_g, or K_T with large displacements. The eliminated dofs have a positive diagonal
    const SparseMatrixType& GetMatrix() const { return mMatrix; }

    /// K_T
    const SparseMatrixType& GetTangent() const { return mIsSmall ? mTangent : mMatrix; }

    /// Largest difference between symmetric terms, relative to the largest term
    double GetAsymmetry() const { return mAsymmetry; }

    /// Number of dofs that are not displacements nor rotations
    IndexType GetNumberOfSecondaryDofs() const { return mNumberOfSecondaryDofs; }

    IndexType GetNumberOfDofs() const { return mDofs.size(); }

    /// Equation of the free dofs of a variable
    std::vector<IndexType> GetEquations(const Variable<double>& rVariable) const;

    /**
     * @brief Critical factors m and modes, by subspace iteration
     * @details With small displacements they are the smallest positive ones (and the ones with the opposite load are ignored). With large displacements, the ones closest to zero.
     * @return The factors. There can be less than the number asked, if the stresses do not buckle the structure
     */
    Vector CalculateModes(
        const IndexType NumberOfModes,
        const double Tolerance = 1.0e-6,
        const IndexType MaxIterations = 200);

    /// One row for each mode. The largest displacement of a node is one
    const Matrix& GetModes() const { return mModes; }

    /// Save a mode in a non historical variable of the nodes, without the rotations
    void AssignMode(
        const IndexType Mode,
        const Variable<array_1d<double, 3>>& rVariable) const;

    /// Add a multiple of a mode to the current values of the dofs that are not fixed nor slaves, and to the slaves with their constraints
    void AddMode(
        const IndexType Mode,
        const double Factor,
        const bool MoveMesh) const;

    /// Number of negative pivots and smallest absolute value of the pivots, relative to the largest one, with a skyline factorisation. It is only efficient for small matrices
    static std::pair<IndexType, double> CountNegativePivots(const SparseMatrixType& rMatrix);

    /**
     * @brief Smallest value of v^T K v / v^T v with v_i >= 0 in some dofs, for models with irreversible unknowns, like the ones of damage
     * @details The other dofs are eliminated with their equilibrium, so the vector has only the irreversible ones and the state is stable if the result is positive. It is a projected power iteration.
     * K without the constrained dofs must be positive definite.
     * Reference: K. Pham, H. Amor, J.J. Marigo, C. Maurini, International Journal of Damage Mechanics 20 (2011) 618-652
     * @param rEquations Equations of the irreversible dofs
     * @param pLinearSolver For the other dofs
     * @return The value, and the vector of the irreversible dofs
     */
    static std::pair<double, Vector> CalculateIrreversibleStability(
        const SparseMatrixType& rMatrix,
        const std::vector<IndexType>& rEquations,
        LinearSolverType::Pointer pLinearSolver = nullptr,
        const bool ReuseFactorization = true,
        const double Tolerance = 1.0e-8,
        const IndexType MaxIterations = 20000);

private:
    ModelPart& mrModelPart;
    LinearSolverType::Pointer mpLinearSolver;
    bool mReuseFactorization, mIsSmall;
    std::vector<Dof<double>*> mDofs;
    std::vector<bool> mIsEliminated;
    std::vector<bool> mIsDisplacement;
    IndexType mNumberOfSecondaryDofs = 0;
    double mAsymmetry = 0.0;
    SparseMatrixType mMatrix, mTangent, mGeometric, mRelation;
    Matrix mModes;

    void Eliminate(
        SparseMatrixType& rMatrix,
        const double DiagonalValue) const;

    Vector Expand(const Vector& rVector) const;
};

} // namespace Kratos
