//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ \.
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//

#pragma once

// System includes
#include <functional>
#include <string>
#include <vector>

// Project includes
#include "includes/model_part.h"
#include "includes/kratos_parameters.h"

namespace Kratos
{

/**
 * @struct PathState
 * @ingroup KratosCore
 * @brief The step of a path-following strategy, for the constraints. The vectors have the equation identifiers as indices
 */
struct PathState
{
    ModelPart& rModelPart;
    ModelPart::DofsArrayType& rDofSet;
    const Vector& rReferenceForce;       /// f, the force of a load factor of 1
    const Vector& rInitialSolution;      /// u_0, at the start of the step
    const Vector& rIncrement;            /// du_n, of the step until now
    double InitialLoadFactor;            /// lam_0, at the start of the step
    double LoadFactorIncrement;          /// d_lam_n, of the step until now
    bool HasMovements;                   /// If there are prescribed movements that are proportional to the load factor
    /// Changes the solution to u_0 + the vector
    std::function<void(const Vector&)> SetIncrement;
};

/**
 * @class PathConstraint
 * @ingroup KratosCore
 * @brief Base class of the equations c(u, lam) = 0 that define the size of the steps of PathFollowingStrategy
 * @details In each iteration the correction is du_R + d_lam du_f. The constraint gives the values of d_lam for which the next solution fulfils the equation. By default they come from the linear equation with Value and Derivative.
 */
class KRATOS_API(KRATOS_CORE) PathConstraint
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(PathConstraint);

    PathConstraint() = default;

    virtual ~PathConstraint() = default;

    /// Creates a constraint. "type" is "arc_length", "dof", "strain_increment", "dissipation" or "elastic_predictor"
    static PathConstraint::Pointer Create(
        ModelPart& rModelPart,
        Parameters Settings);

    /// Before the first step, and if the degrees of freedom change
    virtual void Initialize(const PathState& rState) {}

    /// Value of the quantity that is controlled, which is the size of the step. For the present increment
    virtual double CalculateControlledValue(const PathState& rState) = 0;

    /// c = controlled value - step size
    virtual double Value(const PathState& rState) { return CalculateControlledValue(rState) - mStepSize; }

    /// Derivative of c in the direction of a change of the solution and of the load factor
    virtual double Derivative(
        const PathState& rState,
        const Vector& rDirection,
        const double LoadFactorDirection) = 0;

    /// Change of the load factor in the first iteration, one or several values. rSolutionDirection is du_f
    virtual std::vector<double> InitialDirection(
        const PathState& rState,
        const Vector& rResidualCorrection,
        const Vector& rSolutionDirection)
    {
        return CalculateLoadFactorCorrections(rState, rResidualCorrection, rSolutionDirection);
    }

    /// Changes of the load factor that fulfil the constraint after the correction. It is empty if there are not any
    virtual std::vector<double> CalculateLoadFactorCorrections(
        const PathState& rState,
        const Vector& rResidualCorrection,
        const Vector& rSolutionDirection);

    /// If the step size has the value of the controlled quantity. If not, it cannot be calculated from a load factor
    virtual bool HasControlledValue() const { return true; }

    void SetStepSize(const double StepSize) { mStepSize = StepSize; }

    double GetStepSize() const { return mStepSize; }

    virtual std::string Info() const = 0;

protected:
    double mStepSize = 0.0;

}; // Class PathConstraint

} // namespace Kratos
