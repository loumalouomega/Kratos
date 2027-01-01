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

// Project includes
#include "solving_strategies/path_constraints/path_constraint.h"

namespace Kratos
{

/**
 * @class ArcLengthPathConstraint
 * @ingroup KratosCore
 * @brief du . du + psi^2 d_lam^2 f . f = dl^2
 * @details "load_scale" is psi. With "variables", the product only has these degrees of freedom: it is necessary if the model has degrees of freedom with different units.
 * M.A. Crisfield, A fast incremental/iterative solution procedure that handles "snap-through", Comput. Struct. 13, 1981.
 */
class KRATOS_API(KRATOS_CORE) ArcLengthPathConstraint
    : public PathConstraint
{
public:
    explicit ArcLengthPathConstraint(Parameters Settings);

    void Initialize(const PathState& rState) override;

    double CalculateControlledValue(const PathState& rState) override;

    double Derivative(const PathState& rState, const Vector& rDirection, const double LoadFactorDirection) override;

    std::vector<double> InitialDirection(const PathState& rState, const Vector& rResidualCorrection, const Vector& rSolutionDirection) override;

    std::vector<double> CalculateLoadFactorCorrections(const PathState& rState, const Vector& rResidualCorrection, const Vector& rSolutionDirection) override;

    std::string Info() const override { return "arc_length"; }

private:
    double mLoadScale;
    double mSquaredForce = 0.0;
    std::vector<std::string> mVariables;
    Vector mWeights;

    double Product(const Vector& rFirst, const Vector& rSecond) const;
};

/**
 * @class DofPathConstraint
 * @ingroup KratosCore
 * @brief w . du = ds. The movement of a node, or any weighted sum, as the opening of a crack or the mean movement of a side
 * @details "terms" is a list of {"model_part_name", "variable", "weight"}. Each term is the weight times the mean of the nodes of the model part
 */
class KRATOS_API(KRATOS_CORE) DofPathConstraint
    : public PathConstraint
{
public:
    DofPathConstraint(ModelPart& rModelPart, Parameters Settings);

    void Initialize(const PathState& rState) override;

    double CalculateControlledValue(const PathState& rState) override;

    double Derivative(const PathState& rState, const Vector& rDirection, const double LoadFactorDirection) override;

    std::string Info() const override { return "dof"; }

private:
    struct Term { ModelPart* pModelPart; const Variable<double>* pVariable; double Weight; };

    std::vector<Term> mTerms;
    std::vector<std::pair<std::size_t, double>> mWeights;
};

/**
 * @class DissipationPathConstraint
 * @ingroup KratosCore
 * @brief (lam_0 f . du - d_lam f . u_0) / 2 = d_tau. The energy that a step dissipates, if the unloading goes to the origin (damage)
 * @details All the loads must be proportional to the load factor, without prescribed movements. It cannot be used while the response is elastic.
 * M.A. Gutierrez, Energy release control for numerical simulations of failure in quasi-brittle solids, Commun. Numer. Methods Eng. 20, 2004.
 * C.V. Verhoosel, J.J.C. Remmers, M.A. Gutierrez, A dissipation-based arc-length method for robust simulation of brittle and ductile failure, Int. J. Numer. Methods Eng. 77, 2009.
 */
class KRATOS_API(KRATOS_CORE) DissipationPathConstraint
    : public PathConstraint
{
public:
    explicit DissipationPathConstraint(Parameters Settings);

    void Initialize(const PathState& rState) override;

    double CalculateControlledValue(const PathState& rState) override;

    double Derivative(const PathState& rState, const Vector& rDirection, const double LoadFactorDirection) override;

    std::string Info() const override { return "dissipation"; }
};

/**
 * @class IntegrationPointPathConstraint
 * @ingroup KratosCore
 * @brief Base class for max_p g_p = 0, with a value g_p in each integration point that is almost linear with the load factor
 * @details With g_p = a_p + b_p d_lam, the values of d_lam with g_p < 0 in all the points are an interval, and its ends are the solutions. It needs one loop over the points.
 * E. Lorentz, P. Badel, A new path-following constraint for strain-softening finite element simulations, Int. J. Numer. Methods Eng. 60, 2004.
 */
class KRATOS_API(KRATOS_CORE) IntegrationPointPathConstraint
    : public PathConstraint
{
public:
    IntegrationPointPathConstraint(ModelPart& rModelPart, Parameters Settings);

    double Derivative(const PathState& rState, const Vector& rDirection, const double LoadFactorDirection) override;

    std::vector<double> InitialDirection(const PathState& rState, const Vector& rResidualCorrection, const Vector& rSolutionDirection) override;

    std::vector<double> CalculateLoadFactorCorrections(const PathState& rState, const Vector& rResidualCorrection, const Vector& rSolutionDirection) override;

protected:
    ModelPart& mrModelPart; /// The elements of the constraint
    std::size_t mNumberOfCorrections;

    /// g of the points of one element with the present solution. It must be possible to call it in parallel
    virtual void CalculatePointValues(const PathState& rState, Element& rElement, const std::size_t ElementIndex, std::vector<double>& rValues) = 0;

    /// Before the loops of an iteration. rSolutionDirection is du_f
    virtual void Prepare(const PathState& rState, const Vector& rSolutionDirection, const bool IsFirstIteration) {}

    std::vector<std::vector<double>> CalculateAllValues(const PathState& rState);

    /// Largest value of all the points, with the present solution
    double CalculateLargestValue(const PathState& rState);

    /// Changes the solution to the present one plus Factor1 * rFirst + Factor2 * rSecond, gives the values, and restores the solution
    std::vector<std::vector<double>> CalculateTrialValues(const PathState& rState, const Vector& rFirst, const double Factor1, const Vector& rSecond, const double Factor2);

private:
    std::vector<double> Solve(const PathState& rState, const Vector& rResidualCorrection, const Vector& rSolutionDirection);
};

/**
 * @class StrainIncrementPathConstraint
 * @ingroup KratosCore
 * @brief max_p (eps_0 . d_eps) / |eps_0| = ds, with the strain eps_0 at the start of the step
 * @details In the points without strain eps_0, the direction is the one of the first iteration. "strain_variable" is the name of a vector of the elements
 */
class KRATOS_API(KRATOS_CORE) StrainIncrementPathConstraint
    : public IntegrationPointPathConstraint
{
public:
    StrainIncrementPathConstraint(ModelPart& rModelPart, Parameters Settings);

    double CalculateControlledValue(const PathState& rState) override;

    std::string Info() const override { return "strain_increment"; }

private:
    const Variable<Vector>* mpStrainVariable;
    std::vector<std::vector<Vector>> mInitialStrains; /// At the start of the step
    std::vector<std::vector<Vector>> mDirections;     /// Unit vectors

    std::vector<std::vector<Vector>> CalculateStrains();

    void Prepare(const PathState& rState, const Vector& rSolutionDirection, const bool IsFirstIteration) override;

    void CalculatePointValues(const PathState& rState, Element& rElement, const std::size_t ElementIndex, std::vector<double>& rValues) override;
};

/**
 * @class ElasticPredictorPathConstraint
 * @ingroup KratosCore
 * @brief max_p f_el = 0, where f_el is the loading function of the elastic predictor in which the internal variable already has the increment of the step
 * @details It makes the most loaded point advance in its plasticity or damage by the step size, and the other ones less. The law gives ELASTIC_PREDICTOR_FUNCTION, with ELASTIC_PREDICTOR_STEP of the ProcessInfo. In each law:
 *
 *     Plasticity:  f_el = equivalent stress of the elastic predictor / yield stress at the start of the step - 1 - step size
 *     Damage:      f_el = equivalent strain / threshold(damage at the start of the step + step size) - 1
 */
class KRATOS_API(KRATOS_CORE) ElasticPredictorPathConstraint
    : public IntegrationPointPathConstraint
{
public:
    ElasticPredictorPathConstraint(ModelPart& rModelPart, Parameters Settings);

    double Value(const PathState& rState) override;

    double CalculateControlledValue(const PathState& rState) override { return 0.0; }

    bool HasControlledValue() const override { return false; }

    std::string Info() const override { return "elastic_predictor"; }

private:
    void Prepare(const PathState& rState, const Vector& rSolutionDirection, const bool IsFirstIteration) override;

    void CalculatePointValues(const PathState& rState, Element& rElement, const std::size_t ElementIndex, std::vector<double>& rValues) override;
};

} // namespace Kratos
