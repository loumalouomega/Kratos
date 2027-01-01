// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once

// System includes
#include <string>
#include <vector>

// Project includes
#include "includes/model_part.h"
#include "linear_solvers/linear_solver.h"
#include "spaces/default_spaces.h"

namespace Kratos
{

/**
 * @class ModalBasisUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Matrix operations needed after an eigenvalue analysis: products with the mass and stiffness matrices, static solutions,
 * rigid body motions and number of eigenvalues below a value
 * @details The matrices are assembled in the constructor, without the Dirichlet conditions. The vectors of this class have one
 * component per dof of the model part, including the fixed ones and the slaves of the constraints, sorted as in GetDofNodeIds.
 * The number of eigenvalues below a shift is the number of negative pivots of K - shift * M (Sylvester's law of inertia), see
 * K.J. Bathe, Finite Element Procedures, 1996, section 11.4.3.
 * The equation ids of the dofs are not changed, so the utility can be used together with a strategy.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) ModalBasisUtility
{
public:
    ///@name Type Definitions
    ///@{

    using IndexType = std::size_t;

    using SparseSpaceType = TDefaultSparseSpace<double>;

    using SparseMatrixType = SparseSpaceType::MatrixType;

    using LocalSpaceType = TDefaultDenseSpace<double>;

    using LinearSolverType = LinearSolver<SparseSpaceType, LocalSpaceType>;

    KRATOS_CLASS_POINTER_DEFINITION(ModalBasisUtility);

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Constructor. It assembles the matrices
     * @param rModelPart The model part with the elements, the conditions and the supports
     * @param pLinearSolver The solver of the static solutions. By default it is a direct solver that is only efficient for small models
     */
    ModalBasisUtility(
        ModelPart& rModelPart,
        LinearSolverType::Pointer pLinearSolver = nullptr);

    ///@}
    ///@name Operations
    ///@{

    /// Eigenvectors saved in the nodes by the eigenvalue analysis. Each row is one mode
    Matrix GetModes() const;

    Vector MultiplyMass(const Vector& rVector) const;

    Vector MultiplyStiffness(const Vector& rVector) const;

    /**
     * @brief Solves K u = f with zero displacements in the fixed dofs
     * @param rForce The force. The components of the fixed dofs are not used
     */
    Vector SolveStatic(const Vector& rForce) const;

    /**
     * @brief Static displacements caused by the motion of the supports
     * @param rSupportDisplacement The displacement of the fixed dofs. The components of the free dofs are not used
     */
    Vector SolveSupportMotion(const Vector& rSupportDisplacement) const;

    /**
     * @brief Solves M u = f with zero displacements in the fixed dofs
     * @details The dofs without mass have u = 0. The solution is unique if the force comes from the mass matrix
     */
    Vector SolveMass(const Vector& rForce) const;

    /**
     * @brief Displacements of a rigid unit motion
     * @param Direction 0, 1 and 2 are the translations, and 3, 4 and 5 the rotations (linearised)
     * @param rCenter A point of the axis of the rotation
     */
    Vector CalculateRigidBodyMotion(
        const IndexType Direction,
        const array_1d<double, 3>& rCenter) const;

    /**
     * @brief Number of eigenvalues of K phi = lambda M phi that are lower than a value
     * @param Shift The value of lambda, i.e. the square of the angular frequency
     */
    IndexType CountEigenvaluesBelow(const double Shift) const;

    /// Copies a vector to the dofs of the nodes, so that the results of the elements can be computed with it
    void SetSolution(const Vector& rVector) const;

    /// Current values of the dofs
    Vector GetSolution() const;

    /// Copies a vector to a non historical variable of the nodes. The dofs without translation or rotation are ignored
    void AssignToNodes(
        const Vector& rVector,
        const Variable<array_1d<double, 3>>& rTranslationVariable,
        const Variable<array_1d<double, 3>>& rRotationVariable) const;

    ///@}
    ///@name Access
    ///@{

    IndexType GetNumberOfDofs() const;

    /// Component of the vectors that corresponds to a dof
    IndexType GetDofIndex(
        const IndexType NodeId,
        const Variable<double>& rVariable) const;

    /// Node of each component of the vectors
    std::vector<IndexType> GetDofNodeIds() const;

    /// Variable of each component of the vectors
    std::vector<std::string> GetDofVariableNames() const;

    /// 1 for the fixed dofs and 0 for the rest
    Vector GetFixedDofs() const;

    ///@}

private:
    ///@name Member Variables
    ///@{

    ModelPart& mrModelPart;                     /// The model part
    LinearSolverType::Pointer mpLinearSolver;   /// The solver of the static solutions
    std::vector<Dof<double>::Pointer> mDofs;    /// The dof of each component of the vectors
    std::vector<bool> mIsFixed;                 /// If the dof was fixed when the matrices were assembled
    std::vector<bool> mIsEliminated;            /// If the dof is fixed or it is the slave of a constraint

    SparseMatrixType mMass;                     /// Mass matrix with all the dofs
    SparseMatrixType mStiffness;                /// Stiffness matrix with all the dofs
    SparseMatrixType mRelation;                 /// Relation matrix of the constraints. Empty if there are none
    mutable SparseMatrixType mReducedMass;      /// Mass matrix with zero rows and columns in the eliminated dofs
    mutable SparseMatrixType mReducedStiffness; /// Stiffness matrix with a diagonal term in the eliminated dofs
    double mDiagonalValue = 1.0;                /// Diagonal term of the eliminated dofs

    ///@}
    ///@name Private Operations
    ///@{

    void Assemble();

    /// Zeroes the rows and columns of the eliminated dofs
    void EliminateDofs(
        SparseMatrixType& rMatrix,
        const double DiagonalValue) const;

    /// Displacements of all the dofs from the ones of the masters
    Vector Expand(const Vector& rVector) const;

    /// Forces on the masters from the ones of all the dofs, with zeros in the eliminated dofs
    Vector Reduce(const Vector& rVector) const;

    void CheckSize(const Vector& rVector) const;

    ///@}

}; // Class ModalBasisUtility

} // namespace Kratos
