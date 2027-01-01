//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ \.
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//

// System includes
#include <algorithm>
#include <cmath>
#include <limits>

// Project includes
#include "includes/kratos_components.h"
#include "includes/variables.h"
#include "solving_strategies/path_constraints/path_constraints.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

namespace Kratos
{

namespace
{

ModelPart& GetConstraintModelPart(ModelPart& rModelPart, const std::string& rName)
{
    return (rName.empty() || rName == rModelPart.Name() || rName == rModelPart.FullName()) ? rModelPart : rModelPart.GetSubModelPart(rName);
}

double ParallelDot(const Vector& rFirst, const Vector& rSecond)
{
    return IndexPartition<std::size_t>(rFirst.size()).for_each<SumReduction<double>>([&](const std::size_t i) { return rFirst[i] * rSecond[i]; });
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

PathConstraint::Pointer PathConstraint::Create(
    ModelPart& rModelPart,
    Parameters Settings)
{
    KRATOS_ERROR_IF_NOT(Settings.Has("type")) << "The constraint of the path does not have \"type\":\n" << Settings << std::endl;
    const auto type = Settings["type"].GetString();
    if (type == "arc_length") return Kratos::make_shared<ArcLengthPathConstraint>(Settings);
    if (type == "dof") return Kratos::make_shared<DofPathConstraint>(rModelPart, Settings);
    if (type == "strain_increment") return Kratos::make_shared<StrainIncrementPathConstraint>(rModelPart, Settings);
    if (type == "dissipation") return Kratos::make_shared<DissipationPathConstraint>(Settings);
    if (type == "elastic_predictor") return Kratos::make_shared<ElasticPredictorPathConstraint>(rModelPart, Settings);
    KRATOS_ERROR << "Unknown type of constraint \"" << type << "\". Available options are: \"arc_length\", \"dof\", \"strain_increment\", \"dissipation\", \"elastic_predictor\"" << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<double> PathConstraint::CalculateLoadFactorCorrections(
    const PathState& rState,
    const Vector& rResidualCorrection,
    const Vector& rSolutionDirection)
{
    const double slope = Derivative(rState, rSolutionDirection, 1.0);
    if (slope == 0.0 || !std::isfinite(slope)) return {};
    return {-(Value(rState) + Derivative(rState, rResidualCorrection, 0.0)) / slope};
}

/***********************************************************************************/
/***********************************************************************************/

ArcLengthPathConstraint::ArcLengthPathConstraint(Parameters Settings)
{
    Settings.ValidateAndAssignDefaults(Parameters(R"({
        "type"       : "arc_length",
        "load_scale" : 0.0,
        "variables"  : []
    })"));
    mLoadScale = Settings["load_scale"].GetDouble();
    mVariables = Settings["variables"].GetStringArray();
}

/***********************************************************************************/
/***********************************************************************************/

void ArcLengthPathConstraint::Initialize(const PathState& rState)
{
    mSquaredForce = ParallelDot(rState.rReferenceForce, rState.rReferenceForce);
    mWeights.resize(0, false);
    if (mVariables.empty()) return;
    mWeights = ZeroVector(rState.rReferenceForce.size());
    bool is_found = false;
    for (const auto& r_dof : rState.rDofSet) {
        if (std::find(mVariables.begin(), mVariables.end(), r_dof.GetVariable().Name()) == mVariables.end()) continue;
        mWeights[r_dof.EquationId()] = 1.0;
        is_found = true;
    }
    KRATOS_ERROR_IF_NOT(is_found) << "There are no degrees of freedom with the \"variables\" of the arc length" << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

double ArcLengthPathConstraint::Product(const Vector& rFirst, const Vector& rSecond) const
{
    if (mWeights.size() == 0) return ParallelDot(rFirst, rSecond);
    return IndexPartition<std::size_t>(rFirst.size()).for_each<SumReduction<double>>([&](const std::size_t i) { return mWeights[i] * rFirst[i] * rSecond[i]; });
}

/***********************************************************************************/
/***********************************************************************************/

double ArcLengthPathConstraint::CalculateControlledValue(const PathState& rState)
{
    return std::sqrt(Product(rState.rIncrement, rState.rIncrement) + std::pow(mLoadScale * rState.LoadFactorIncrement, 2) * mSquaredForce);
}

/***********************************************************************************/
/***********************************************************************************/

double ArcLengthPathConstraint::Derivative(
    const PathState& rState,
    const Vector& rDirection,
    const double LoadFactorDirection)
{
    const double length = CalculateControlledValue(rState);
    return length > 0.0 ? (Product(rState.rIncrement, rDirection) + mLoadScale * mLoadScale * mSquaredForce * rState.LoadFactorIncrement * LoadFactorDirection) / length : 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<double> ArcLengthPathConstraint::InitialDirection(
    const PathState& rState,
    const Vector& rResidualCorrection,
    const Vector& rSolutionDirection)
{
    if (CalculateControlledValue(rState) > 0.0) return CalculateLoadFactorCorrections(rState, rResidualCorrection, rSolutionDirection);
    const double value = mStepSize / std::sqrt(Product(rSolutionDirection, rSolutionDirection) + mLoadScale * mLoadScale * mSquaredForce);
    if (!std::isfinite(value)) return {};
    return {value, -value};
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<double> ArcLengthPathConstraint::CalculateLoadFactorCorrections(
    const PathState& rState,
    const Vector& rResidualCorrection,
    const Vector& rSolutionDirection)
{
    const Vector corrected = rState.rIncrement + rResidualCorrection;
    const double scale = mLoadScale * mLoadScale * mSquaredForce;
    const double a = Product(rSolutionDirection, rSolutionDirection) + scale;
    const double b = Product(corrected, rSolutionDirection) + scale * rState.LoadFactorIncrement;
    const double c = Product(corrected, corrected) + scale * std::pow(rState.LoadFactorIncrement, 2) - mStepSize * mStepSize;
    const double discriminant = b * b - a * c;
    // Without a solution, the linear equation moves the iteration towards the sphere
    if (!(discriminant >= 0.0) || a == 0.0) return PathConstraint::CalculateLoadFactorCorrections(rState, rResidualCorrection, rSolutionDirection);
    const double q = -(b + std::copysign(std::sqrt(discriminant), b));
    if (q == 0.0) return {0.0};
    return {q / a, c / q};
}

/***********************************************************************************/
/***********************************************************************************/

DofPathConstraint::DofPathConstraint(
    ModelPart& rModelPart,
    Parameters Settings)
{
    Settings.ValidateAndAssignDefaults(Parameters(R"({
        "type"  : "dof",
        "terms" : []
    })"));
    KRATOS_ERROR_IF(Settings["terms"].size() == 0) << "The constraint \"dof\" needs \"terms\"" << std::endl;
    for (auto term : Settings["terms"]) {
        term.ValidateAndAssignDefaults(Parameters(R"({"model_part_name" : "", "variable" : "", "weight" : 1.0})"));
        mTerms.push_back({&GetConstraintModelPart(rModelPart, term["model_part_name"].GetString()), &KratosComponents<Variable<double>>::Get(term["variable"].GetString()), term["weight"].GetDouble()});
        KRATOS_ERROR_IF(mTerms.back().pModelPart->NumberOfNodes() == 0) << "The model part " << mTerms.back().pModelPart->FullName() << " of the constraint \"dof\" does not have nodes" << std::endl;
    }
}

/***********************************************************************************/
/***********************************************************************************/

void DofPathConstraint::Initialize(const PathState& rState)
{
    mWeights.clear();
    for (const auto& r_term : mTerms) {
        for (const auto& r_node : r_term.pModelPart->Nodes()) {
            mWeights.emplace_back(r_node.GetDof(*r_term.pVariable).EquationId(), r_term.Weight / r_term.pModelPart->NumberOfNodes());
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

double DofPathConstraint::CalculateControlledValue(const PathState& rState)
{
    return Derivative(rState, rState.rIncrement, 0.0);
}

/***********************************************************************************/
/***********************************************************************************/

double DofPathConstraint::Derivative(
    const PathState& rState,
    const Vector& rDirection,
    const double LoadFactorDirection)
{
    double value = 0.0;
    for (const auto& [index, weight] : mWeights) value += weight * rDirection[index];
    return value;
}

/***********************************************************************************/
/***********************************************************************************/

DissipationPathConstraint::DissipationPathConstraint(Parameters Settings)
{
    Settings.ValidateAndAssignDefaults(Parameters(R"({"type" : "dissipation"})"));
}

/***********************************************************************************/
/***********************************************************************************/

void DissipationPathConstraint::Initialize(const PathState& rState)
{
    KRATOS_ERROR_IF(rState.HasMovements) << "The dissipation cannot be calculated with prescribed movements that are proportional to the load factor. Use loads" << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

double DissipationPathConstraint::CalculateControlledValue(const PathState& rState)
{
    return Derivative(rState, rState.rIncrement, rState.LoadFactorIncrement);
}

/***********************************************************************************/
/***********************************************************************************/

double DissipationPathConstraint::Derivative(
    const PathState& rState,
    const Vector& rDirection,
    const double LoadFactorDirection)
{
    return 0.5 * (rState.InitialLoadFactor * ParallelDot(rState.rReferenceForce, rDirection) - LoadFactorDirection * ParallelDot(rState.rReferenceForce, rState.rInitialSolution));
}

/***********************************************************************************/
/***********************************************************************************/

IntegrationPointPathConstraint::IntegrationPointPathConstraint(
    ModelPart& rModelPart,
    Parameters Settings
    ) : mrModelPart(GetConstraintModelPart(rModelPart, Settings["model_part_name"].GetString())),
        mNumberOfCorrections(Settings["number_of_corrections"].GetInt())
{
    KRATOS_ERROR_IF(mrModelPart.NumberOfElements() == 0) << "The model part " << mrModelPart.FullName() << " of the constraint does not have elements" << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<std::vector<double>> IntegrationPointPathConstraint::CalculateAllValues(const PathState& rState)
{
    std::vector<std::vector<double>> values(mrModelPart.NumberOfElements());
    IndexPartition<std::size_t>(values.size()).for_each([&](const std::size_t Index) {
        auto it_element = mrModelPart.ElementsBegin() + Index;
        if (it_element->IsActive()) CalculatePointValues(rState, *it_element, Index, values[Index]);
    });
    return values;
}

/***********************************************************************************/
/***********************************************************************************/

double IntegrationPointPathConstraint::CalculateLargestValue(const PathState& rState)
{
    double largest = std::numeric_limits<double>::lowest();
    for (const auto& r_values : CalculateAllValues(rState)) for (const double value : r_values) largest = std::max(largest, value);
    return largest;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<std::vector<double>> IntegrationPointPathConstraint::CalculateTrialValues(
    const PathState& rState,
    const Vector& rFirst,
    const double Factor1,
    const Vector& rSecond,
    const double Factor2)
{
    const Vector increment = rState.rIncrement + Factor1 * rFirst + Factor2 * rSecond;
    rState.SetIncrement(increment);
    auto values = CalculateAllValues(rState);
    rState.SetIncrement(rState.rIncrement);
    return values;
}

/***********************************************************************************/
/***********************************************************************************/

double IntegrationPointPathConstraint::Derivative(
    const PathState& rState,
    const Vector& rDirection,
    const double LoadFactorDirection)
{
    const double norm = std::sqrt(ParallelDot(rDirection, rDirection));
    if (norm == 0.0) return 0.0;
    const double size = std::sqrt(std::max(ParallelDot(rState.rIncrement, rState.rIncrement), 1.0e-6 * ParallelDot(rState.rInitialSolution, rState.rInitialSolution)));
    const double step = size > 0.0 ? 1.0e-5 * size / norm : 1.0e-5;
    double largest_forward = std::numeric_limits<double>::lowest(), largest = largest_forward;
    const Vector increment = rState.rIncrement + step * rDirection;
    rState.SetIncrement(increment);
    largest_forward = CalculateLargestValue(rState);
    rState.SetIncrement(rState.rIncrement);
    largest = CalculateLargestValue(rState);
    return (largest_forward - largest) / step;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<double> IntegrationPointPathConstraint::InitialDirection(
    const PathState& rState,
    const Vector& rResidualCorrection,
    const Vector& rSolutionDirection)
{
    Prepare(rState, rSolutionDirection, true);
    return Solve(rState, rResidualCorrection, rSolutionDirection);
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<double> IntegrationPointPathConstraint::CalculateLoadFactorCorrections(
    const PathState& rState,
    const Vector& rResidualCorrection,
    const Vector& rSolutionDirection)
{
    Prepare(rState, rSolutionDirection, false);
    return Solve(rState, rResidualCorrection, rSolutionDirection);
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<double> IntegrationPointPathConstraint::Solve(
    const PathState& rState,
    const Vector& rResidualCorrection,
    const Vector& rSolutionDirection)
{
    constexpr double infinity = std::numeric_limits<double>::infinity();

    // The interval with all the values below zero, if they are linear between two load factors
    const auto get_interval = [&](const double First, const double Second) {
        const auto values_1 = CalculateTrialValues(rState, rResidualCorrection, 1.0, rSolutionDirection, First);
        const auto values_2 = CalculateTrialValues(rState, rResidualCorrection, 1.0, rSolutionDirection, Second);
        double lower = -infinity, upper = infinity;
        for (std::size_t i = 0; i < values_1.size(); ++i) {
            for (std::size_t j = 0; j < values_1[i].size(); ++j) {
                const double slope = (values_2[i][j] - values_1[i][j]) / (Second - First);
                const double root = First - values_1[i][j] / slope;
                if (!std::isfinite(root)) continue;
                if (slope > 0.0) upper = std::min(upper, root);
                else lower = std::max(lower, root);
            }
        }
        return std::make_pair(lower, upper);
    };

    // The size of the first change of the load factor, when there is not an increment yet
    const double norm_direction = std::sqrt(ParallelDot(rSolutionDirection, rSolutionDirection));
    if (norm_direction == 0.0) return {};
    double size = std::sqrt(std::max(ParallelDot(rState.rIncrement, rState.rIncrement), 1.0e-4 * ParallelDot(rState.rInitialSolution, rState.rInitialSolution))) / norm_direction;
    if (size == 0.0) size = 1.0;
    // The search starts at the smallest change of the solution: with softening both corrections can be much larger than their sum
    const double center = -ParallelDot(rResidualCorrection, rSolutionDirection) / (norm_direction * norm_direction);

    std::vector<double> solutions;
    for (const double sign : {1.0, -1.0}) {
        const auto get_end = [&](const std::pair<double, double>& rInterval) { return sign > 0.0 ? rInterval.second : rInterval.first; };
        const double end = center + sign * size;
        double solution = get_end(get_interval(center, end));
        // The values are linear only between the two load factors of the interval, so it is repeated close to the solution
        for (std::size_t i = 0; i < mNumberOfCorrections && std::isfinite(solution); ++i) {
            const double change = 1.0e-4 * std::max(std::abs(solution), 1.0e-4 * size);
            const double previous = solution;
            solution = get_end(get_interval(previous, previous - sign * change));
            // Without deformation the values can be constant. In the other end they are not
            if (!std::isfinite(solution) && std::isfinite(get_end(get_interval(center, end)))) solution = get_end(get_interval(end, end - sign * 1.0e-4 * size));
            if (std::abs(solution - previous) < 1.0e-8 * (std::abs(solution) + size)) break;
        }
        if (std::isfinite(solution)) solutions.push_back(solution);
    }
    return solutions;
}

/***********************************************************************************/
/***********************************************************************************/

StrainIncrementPathConstraint::StrainIncrementPathConstraint(
    ModelPart& rModelPart,
    Parameters Settings
    ) : IntegrationPointPathConstraint(rModelPart, [&Settings]() {
            Settings.ValidateAndAssignDefaults(Parameters(R"({
                "type"                  : "strain_increment",
                "model_part_name"       : "",
                "strain_variable"       : "GREEN_LAGRANGE_STRAIN_VECTOR",
                "number_of_corrections" : 0
            })"));
            return Settings;
        }())
{
    mpStrainVariable = &KratosComponents<Variable<Vector>>::Get(Settings["strain_variable"].GetString());
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<std::vector<Vector>> StrainIncrementPathConstraint::CalculateStrains()
{
    std::vector<std::vector<Vector>> strains(mrModelPart.NumberOfElements());
    IndexPartition<std::size_t>(strains.size()).for_each([&](const std::size_t Index) {
        auto it_element = mrModelPart.ElementsBegin() + Index;
        if (it_element->IsActive()) it_element->CalculateOnIntegrationPoints(*mpStrainVariable, strains[Index], mrModelPart.GetProcessInfo());
    });
    return strains;
}

/***********************************************************************************/
/***********************************************************************************/

void StrainIncrementPathConstraint::Prepare(
    const PathState& rState,
    const Vector& rSolutionDirection,
    const bool IsFirstIteration)
{
    if (!IsFirstIteration) return;
    mInitialStrains = CalculateStrains();
    rState.SetIncrement(rSolutionDirection);
    mDirections = CalculateStrains();
    rState.SetIncrement(rState.rIncrement);

    double largest = 0.0;
    for (const auto& r_strains : mInitialStrains) for (const auto& r_strain : r_strains) largest = std::max(largest, norm_2(r_strain));
    for (std::size_t i = 0; i < mDirections.size(); ++i) {
        for (std::size_t j = 0; j < mDirections[i].size(); ++j) {
            auto& r_direction = mDirections[i][j];
            if (norm_2(mInitialStrains[i][j]) > 1.0e-8 * largest) r_direction = mInitialStrains[i][j];
            else r_direction -= mInitialStrains[i][j];
            const double norm = norm_2(r_direction);
            if (norm > 0.0) r_direction /= norm;
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

void StrainIncrementPathConstraint::CalculatePointValues(
    const PathState& rState,
    Element& rElement,
    const std::size_t ElementIndex,
    std::vector<double>& rValues)
{
    std::vector<Vector> strains;
    rElement.CalculateOnIntegrationPoints(*mpStrainVariable, strains, mrModelPart.GetProcessInfo());
    rValues.resize(strains.size());
    for (std::size_t i = 0; i < strains.size(); ++i) rValues[i] = inner_prod(mDirections[ElementIndex][i], strains[i] - mInitialStrains[ElementIndex][i]) - mStepSize;
}

/***********************************************************************************/
/***********************************************************************************/

double StrainIncrementPathConstraint::CalculateControlledValue(const PathState& rState)
{
    return CalculateLargestValue(rState) + mStepSize;
}

/***********************************************************************************/
/***********************************************************************************/

ElasticPredictorPathConstraint::ElasticPredictorPathConstraint(
    ModelPart& rModelPart,
    Parameters Settings
    ) : IntegrationPointPathConstraint(rModelPart, [&Settings]() {
            Settings.ValidateAndAssignDefaults(Parameters(R"({
                "type"                  : "elastic_predictor",
                "model_part_name"       : "",
                "number_of_corrections" : 5
            })"));
            return Settings;
        }())
{
}

/***********************************************************************************/
/***********************************************************************************/

double ElasticPredictorPathConstraint::Value(const PathState& rState)
{
    rState.rModelPart.GetProcessInfo()[ELASTIC_PREDICTOR_STEP] = mStepSize;
    return CalculateLargestValue(rState);
}

/***********************************************************************************/
/***********************************************************************************/

void ElasticPredictorPathConstraint::Prepare(
    const PathState& rState,
    const Vector& rSolutionDirection,
    const bool IsFirstIteration)
{
    rState.rModelPart.GetProcessInfo()[ELASTIC_PREDICTOR_STEP] = mStepSize;
}

/***********************************************************************************/
/***********************************************************************************/

void ElasticPredictorPathConstraint::CalculatePointValues(
    const PathState& rState,
    Element& rElement,
    const std::size_t ElementIndex,
    std::vector<double>& rValues)
{
    rElement.CalculateOnIntegrationPoints(ELASTIC_PREDICTOR_FUNCTION, rValues, mrModelPart.GetProcessInfo());
}

} // namespace Kratos
