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
#include <numeric>

// Project includes
#include "includes/variables.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "custom_utilities/multiaxial_fatigue_utility.h"
#include "custom_utilities/smallest_enclosing_ball.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

namespace
{

using FatigueTensorType = ElementResultsUtilities::SymmetricTensorType;

double CalculateMeanStress(const FatigueTensorType& rTensor)
{
    return (rTensor[0] + rTensor[1] + rTensor[2]) / 3.0;
}

/// Components of the deviator whose norm is sqrt(J2)
std::array<double, 5> CalculateDeviatorComponents(const FatigueTensorType& rTensor)
{
    return {0.5 * std::sqrt(3.0) * (rTensor[0] - CalculateMeanStress(rTensor)), 0.5 * (rTensor[1] - rTensor[2]), rTensor[3], rTensor[4], rTensor[5]};
}

double CalculateLargestShear(const std::array<double, 5>& rDeviator)
{
    BoundedMatrix<double, 3, 3> matrix, vectors, values;
    const double x = 2.0 / std::sqrt(3.0) * rDeviator[0];
    matrix(0, 0) = x; matrix(1, 1) = -0.5 * x + rDeviator[1]; matrix(2, 2) = -0.5 * x - rDeviator[1];
    matrix(0, 1) = matrix(1, 0) = rDeviator[2];
    matrix(1, 2) = matrix(2, 1) = rDeviator[3];
    matrix(0, 2) = matrix(2, 0) = rDeviator[4];
    MathUtils<double>::GaussSeidelEigenSystem(matrix, vectors, values, 1.0e-16, 50);
    return 0.5 * (std::max({values(0, 0), values(1, 1), values(2, 2)}) - std::min({values(0, 0), values(1, 1), values(2, 2)}));
}

/// Two directions of a plane
std::array<array_1d<double, 3>, 2> CalculatePlaneDirections(const array_1d<double, 3>& rNormal)
{
    array_1d<double, 3> axis = ZeroVector(3), first, second;
    axis[std::abs(rNormal[0]) < 0.7 ? 0 : 1] = 1.0;
    MathUtils<double>::CrossProduct(first, rNormal, axis);
    first /= norm_2(first);
    MathUtils<double>::CrossProduct(second, rNormal, first);
    return {first, second};
}

/// Direction of the long side of the rectangle with the smallest area, one of whose sides is in the convex hull
std::array<double, 2> CalculateLongDirection(const std::vector<std::array<double, 2>>& rPoints)
{
    using PointType = std::array<double, 2>;
    std::vector<PointType> points = rPoints, hull;
    std::sort(points.begin(), points.end());
    double size = 0.0;
    for (const auto& r_point : points) size = std::max({size, std::abs(r_point[0] - points.front()[0]), std::abs(r_point[1] - points.front()[1])});
    if (!(size > 0.0)) return {1.0, 0.0};
    const auto area = [](const PointType& rA, const PointType& rB, const PointType& rC) { return (rB[0] - rA[0]) * (rC[1] - rA[1]) - (rB[1] - rA[1]) * (rC[0] - rA[0]); };
    for (std::size_t side = 0; side < 2; ++side) {
        const std::size_t begin = hull.size();
        for (const auto& r_point : points) {
            while (hull.size() >= begin + 2 && area(hull[hull.size() - 2], hull.back(), r_point) <= 1.0e-14 * size * size) hull.pop_back();
            hull.push_back(r_point);
        }
        hull.pop_back();
        std::reverse(points.begin(), points.end());
    }
    PointType result{1.0, 0.0};
    double smallest = std::numeric_limits<double>::max();
    for (std::size_t i = 0; i < hull.size(); ++i) {
        const auto& r_a = hull[i];
        const auto& r_b = hull[(i + 1) % hull.size()];
        PointType direction{r_b[0] - r_a[0], r_b[1] - r_a[1]};
        const double length = std::hypot(direction[0], direction[1]);
        if (!(length > 1.0e-12 * size)) continue;
        direction = {direction[0] / length, direction[1] / length};
        double low_u = 0.0, high_u = 0.0, low_v = 0.0, high_v = 0.0;
        for (const auto& r_point : hull) {
            const double x = r_point[0] - r_a[0], y = r_point[1] - r_a[1];
            const double u = x * direction[0] + y * direction[1], v = y * direction[0] - x * direction[1];
            low_u = std::min(low_u, u); high_u = std::max(high_u, u);
            low_v = std::min(low_v, v); high_v = std::max(high_v, v);
        }
        const double rectangle = (high_u - low_u) * (high_v - low_v);
        if (rectangle < smallest * (1.0 - 1.0e-9)) {
            smallest = rectangle;
            result = high_u - low_u >= high_v - low_v ? direction : PointType{-direction[1], direction[0]};
        }
    }
    return result;
}

/// Rainflow method with the positions of the cycles in the history: the function receives the range, the positions of the beginning, the other extreme and the end, and the count. If a position is larger than the next one, the cycle goes through the end of the history
template<class TFunction>
void CountCyclesWithPositions(const std::vector<double>& rHistory, const bool RepeatHistory, const double MinimumRange, const TFunction& rFunction)
{
    const auto get_range = [&rHistory](const std::size_t A, const std::size_t B) { return std::abs(rHistory[A] - rHistory[B]); };
    std::vector<std::size_t> stack;
    const auto add = [&](const std::size_t Index) {
        // Only the turning points
        if (!stack.empty() && rHistory[stack.back()] == rHistory[Index]) return;
        if (stack.size() > 1 && (rHistory[stack.back()] - rHistory[stack[stack.size() - 2]]) * (rHistory[Index] - rHistory[stack.back()]) > 0.0) stack.back() = Index;
        else stack.push_back(Index);
    };
    const auto close = [&]() {
        while (stack.size() > 3) {
            const std::size_t n = stack.size(), a = stack[n - 4], b = stack[n - 3], c = stack[n - 2], d = stack[n - 1];
            const double range = get_range(b, c);
            if (range > get_range(a, b) || range > get_range(c, d)) break;
            if (range > MinimumRange) rFunction(range, std::array<std::size_t, 3>{b, c, d}, 1.0);
            stack.erase(stack.end() - 3, stack.end() - 1);
        }
    };
    for (std::size_t i = 0; i < rHistory.size(); ++i) {
        add(i);
        close();
    }
    if (RepeatHistory) {
        // The cycles that the next repetition of the residue closes
        const std::vector<std::size_t> residue = stack;
        for (const std::size_t index : residue) {
            add(index);
            close();
        }
    } else {
        for (std::size_t i = 0; i + 1 < stack.size(); ++i) {
            const double range = get_range(stack[i], stack[i + 1]);
            if (range > MinimumRange) rFunction(range, std::array<std::size_t, 3>{stack[i], stack[i + 1], stack[i + 1]}, 0.5);
        }
    }
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

Parameters MultiaxialFatigueCriterion::GetDefaultParameters()
{
    return Parameters(R"({
        "criterion"             : "dang_van",
        "shear_measure"         : "hypersphere",
        "tension_fatigue_limit" : 0.0,
        "torsion_fatigue_limit" : 0.0,
        "damage_settings"       : {},
        "strain_life_settings"  : {
            "shear_modulus"                : 0.0,
            "yield_stress"                 : 0.0,
            "normal_stress_factor"         : 1.0,
            "shear_strength_coefficient"   : 0.0,
            "shear_strength_exponent"      : -0.1,
            "shear_ductility_coefficient"  : 0.0,
            "shear_ductility_exponent"     : -0.5
        },
        "residue"               : "half_cycles",
        "minimum_range"         : 0.0,
        "plane_step"            : 10.0,
        "angular_tolerance"     : 0.1
    })");
}

MultiaxialFatigueCriterion::MultiaxialFatigueCriterion(Parameters ThisParameters)
{
    KRATOS_TRY

    ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters());
    const std::string criterion = ThisParameters["criterion"].GetString(), measure = ThisParameters["shear_measure"].GetString(), residue = ThisParameters["residue"].GetString();
    KRATOS_ERROR_IF(measure != "hypersphere" && measure != "tresca") << "\"shear_measure\" is \"hypersphere\" or \"tresca\", not \"" << measure << "\"." << std::endl;
    KRATOS_ERROR_IF(residue != "half_cycles" && residue != "repeat") << "\"residue\" is \"half_cycles\" or \"repeat\", not \"" << residue << "\"." << std::endl;
    mUseTresca = measure == "tresca";
    mRepeatHistory = residue == "repeat";
    mMinimumRange = ThisParameters["minimum_range"].GetDouble();
    mPlaneStep = ThisParameters["plane_step"].GetDouble();
    mAngularTolerance = ThisParameters["angular_tolerance"].GetDouble();
    KRATOS_ERROR_IF_NOT(mPlaneStep > 0.0 && mPlaneStep <= 30.0 && mAngularTolerance > 0.0) << "\"plane_step\" must be between 0 and 30 degrees, and \"angular_tolerance\" must be positive." << std::endl;

    if (criterion == "fatemi_socie") {
        mType = Type::FatemiSocie;
        mCalculateDamage = true;
        Parameters settings = ThisParameters["strain_life_settings"];
        settings.ValidateAndAssignDefaults(GetDefaultParameters()["strain_life_settings"]);
        mShearModulus = settings["shear_modulus"].GetDouble();
        mYieldStress = settings["yield_stress"].GetDouble();
        mNormalFactor = settings["normal_stress_factor"].GetDouble();
        mStrengthCoefficient = settings["shear_strength_coefficient"].GetDouble();
        mStrengthExponent = settings["shear_strength_exponent"].GetDouble();
        mDuctilityCoefficient = settings["shear_ductility_coefficient"].GetDouble();
        mDuctilityExponent = settings["shear_ductility_exponent"].GetDouble();
        KRATOS_ERROR_IF_NOT(mShearModulus > 0.0 && mYieldStress > 0.0 && mStrengthCoefficient > 0.0 && mDuctilityCoefficient >= 0.0 && mNormalFactor >= 0.0) << "The coefficients of \"strain_life_settings\" must be positive." << std::endl;
        KRATOS_ERROR_IF_NOT(mStrengthExponent < 0.0 && mDuctilityExponent < 0.0) << "The exponents of \"strain_life_settings\" must be negative." << std::endl;
        return;
    }

    mTensionLimit = ThisParameters["tension_fatigue_limit"].GetDouble();
    const double torsion = ThisParameters["torsion_fatigue_limit"].GetDouble();
    KRATOS_ERROR_IF_NOT(mTensionLimit > 0.0 && torsion > 0.0) << "\"tension_fatigue_limit\" and \"torsion_fatigue_limit\" must be positive." << std::endl;
    mLimit = torsion;
    if (criterion == "dang_van" || criterion == "crossland") {
        mType = criterion == "dang_van" ? Type::DangVan : Type::Crossland;
        KRATOS_ERROR_IF(mUseTresca && mType == Type::Crossland) << "The criterion of Crossland uses the \"hypersphere\"." << std::endl;
        mFactor = (torsion - mTensionLimit * (mUseTresca ? 0.5 : 1.0 / std::sqrt(3.0))) / (mTensionLimit / 3.0);
    } else if (criterion == "matake") {
        mType = Type::Matake;
        mFactor = 2.0 * torsion / mTensionLimit - 1.0;
    } else if (criterion == "findley") {
        mType = Type::Findley;
        const double ratio = mTensionLimit / torsion;
        KRATOS_ERROR_IF_NOT(ratio > 1.0) << "The criterion of Findley needs a \"tension_fatigue_limit\" larger than the \"torsion_fatigue_limit\"." << std::endl;
        mFactor = (2.0 - ratio) / (2.0 * std::sqrt(ratio - 1.0));
        mLimit = torsion * std::sqrt(1.0 + mFactor * mFactor);
    } else {
        KRATOS_ERROR << "\"" << criterion << "\" is not an option of \"criterion\". The options are \"dang_van\", \"crossland\", \"matake\", \"findley\" and \"fatemi_socie\"." << std::endl;
    }
    KRATOS_ERROR_IF(mFactor < -1.0e-12) << "The quotient between \"torsion_fatigue_limit\" and \"tension_fatigue_limit\" is " << torsion / mTensionLimit
        << ", and this criterion needs at least " << (mType == Type::DangVan && mUseTresca ? 0.5 : (mType == Type::DangVan || mType == Type::Crossland ? 1.0 / std::sqrt(3.0) : 0.5)) << "." << std::endl;
    mFactor = std::max(mFactor, 0.0);

    if (ThisParameters["damage_settings"].begin() != ThisParameters["damage_settings"].end()) {
        KRATOS_ERROR_IF(mType != Type::Matake && mType != Type::Findley) << "\"damage_settings\" is only for the criteria \"matake\" and \"findley\"." << std::endl;
        mDamageModel.emplace_back(ThisParameters["damage_settings"]);
        mCalculateDamage = true;
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void MultiaxialFatigueCriterion::CalculatePlaneHistory(
    const std::vector<TensorType>& rStresses,
    const std::vector<TensorType>& rStrains,
    const array_1d<double, 3>& rNormal,
    PlaneHistory& rHistory) const
{
    const auto directions = CalculatePlaneDirections(rNormal);
    const auto& n = rNormal;
    const auto get_weights = [&n](const array_1d<double, 3>& rDirection) {
        const auto& d = rDirection;
        return TensorType{n[0] * d[0], n[1] * d[1], n[2] * d[2], n[0] * d[1] + n[1] * d[0], n[1] * d[2] + n[2] * d[1], n[0] * d[2] + n[2] * d[0]};
    };
    const auto multiply = [](const TensorType& rA, const TensorType& rB) { return std::inner_product(rA.begin(), rA.end(), rB.begin(), 0.0); };
    const TensorType normal_weights = get_weights(rNormal);
    std::array<TensorType, 2> shear_weights{get_weights(directions[0]), get_weights(directions[1])};
    const bool use_strains = UsesStrains();
    if (use_strains) {
        // Engineering shear strain, with the strains that have engineering components
        for (auto& r_weights : shear_weights) for (std::size_t i = 0; i < 3; ++i) r_weights[i] *= 2.0;
    }
    rHistory.Shear.resize(rStresses.size());
    rHistory.NormalStress.resize(rStresses.size());
    for (std::size_t i = 0; i < rStresses.size(); ++i) {
        rHistory.NormalStress[i] = multiply(normal_weights, rStresses[i]);
        const TensorType& r_tensor = use_strains ? rStrains[i] : rStresses[i];
        rHistory.Shear[i] = {multiply(shear_weights[0], r_tensor), multiply(shear_weights[1], r_tensor)};
    }
}

/***********************************************************************************/
/***********************************************************************************/

array_1d<double, 3> MultiaxialFatigueCriterion::FindPlane(const std::function<double(const array_1d<double, 3>&)>& rFunction) const
{
    struct Candidate
    {
        double Value;
        array_1d<double, 3> Normal;
    };
    std::vector<Candidate> candidates;
    const double step = mPlaneStep * Globals::Pi / 180.0;
    const std::size_t rings = static_cast<std::size_t>(std::ceil(0.5 * Globals::Pi / step - 1.0e-9));
    for (std::size_t i = 0; i <= rings; ++i) {
        const double polar = 0.5 * Globals::Pi * i / rings;
        // In the equator a normal and its opposite are the same plane
        const double length = (i == rings ? 1.0 : 2.0) * Globals::Pi;
        const std::size_t number = i == 0 ? 1 : static_cast<std::size_t>(std::ceil(length * std::sin(polar) / step - 1.0e-9));
        for (std::size_t j = 0; j < number; ++j) {
            const double angle = length * j / number;
            array_1d<double, 3> normal;
            normal[0] = std::sin(polar) * std::cos(angle); normal[1] = std::sin(polar) * std::sin(angle); normal[2] = std::cos(polar);
            candidates.push_back({rFunction(normal), normal});
        }
    }
    std::stable_sort(candidates.begin(), candidates.end(), [](const Candidate& rA, const Candidate& rB) { return rA.Value > rB.Value; });

    // Refinement from the best ones, which are in different zones
    std::vector<Candidate> refined;
    Candidate best = candidates.front();
    for (const auto& r_candidate : candidates) {
        if (refined.size() == 4) break;
        if (std::any_of(refined.begin(), refined.end(), [&](const Candidate& rOther) { return std::abs(inner_prod(rOther.Normal, r_candidate.Normal)) > std::cos(2.1 * step); })) continue;
        refined.push_back(r_candidate);
        Candidate current = r_candidate;
        for (double size = 0.5 * step; size > mAngularTolerance * Globals::Pi / 360.0; ) {
            const auto directions = CalculatePlaneDirections(current.Normal);
            Candidate next = current;
            for (std::size_t k = 0; k < 8; ++k) {
                const double angle = 0.25 * Globals::Pi * k;
                array_1d<double, 3> normal = current.Normal + std::tan(size) * (std::cos(angle) * directions[0] + std::sin(angle) * directions[1]);
                normal /= norm_2(normal);
                const double value = rFunction(normal);
                if (value > next.Value) next = {value, normal};
            }
            if (next.Value > current.Value) current = next;
            else size *= 0.5;
        }
        if (current.Value > best.Value) best = current;
    }
    return best.Normal;
}

/***********************************************************************************/
/***********************************************************************************/

double MultiaxialFatigueCriterion::CalculateStrainLife(const double Amplitude) const
{
    // The equation is decreasing and convex in the logarithms, so Newton converges from the left
    if (!(Amplitude > 0.0)) return std::numeric_limits<double>::infinity();
    const double elastic = mStrengthCoefficient / mShearModulus;
    double x = (std::log(Amplitude) - std::log(elastic)) / mStrengthExponent; // ln(2 N)
    if (mDuctilityCoefficient > 0.0) x = std::max(x, (std::log(Amplitude) - std::log(mDuctilityCoefficient)) / mDuctilityExponent);
    for (std::size_t iteration = 0; iteration < 100; ++iteration) {
        const double a = elastic * std::exp(mStrengthExponent * x), b = mDuctilityCoefficient > 0.0 ? mDuctilityCoefficient * std::exp(mDuctilityExponent * x) : 0.0;
        const double increment = (std::log(a + b) - std::log(Amplitude)) * (a + b) / (mStrengthExponent * a + mDuctilityExponent * b);
        x -= increment;
        if (std::abs(increment) < 1.0e-13 * std::max(1.0, std::abs(x))) break;
    }
    return 0.5 * std::exp(x);
}

/***********************************************************************************/
/***********************************************************************************/

double MultiaxialFatigueCriterion::CalculatePlaneDamage(const PlaneHistory& rHistory) const
{
    const auto direction = CalculateLongDirection(rHistory.Shear);
    std::vector<double> projection(rHistory.Shear.size());
    double damage = 0.0;
    for (std::size_t side = 0; side < 2; ++side) {
        const PlaneVectorType axis = side == 0 ? direction : PlaneVectorType{-direction[1], direction[0]};
        for (std::size_t i = 0; i < projection.size(); ++i) projection[i] = axis[0] * rHistory.Shear[i][0] + axis[1] * rHistory.Shear[i][1];
        double sum = 0.0;
        CountCyclesWithPositions(projection, mRepeatHistory, mMinimumRange, [&](const double Range, const std::array<std::size_t, 3>& rPositions, const double Count) {
            double normal_stress = 0.0; // A compression is not a benefit
            for (std::size_t half = 0; half < 2; ++half) {
                for (std::size_t i = rPositions[half]; ; i = (i + 1) % projection.size()) {
                    normal_stress = std::max(normal_stress, rHistory.NormalStress[i]);
                    if (i == rPositions[half + 1]) break;
                }
            }
            if (mType == Type::FatemiSocie) {
                sum += Count / CalculateStrainLife(0.5 * Range * (1.0 + mNormalFactor * normal_stress / mYieldStress));
            } else {
                const double amplitude = (0.5 * Range + mFactor * normal_stress) * mTensionLimit / mLimit;
                mDamageModel.front().AddCycle(FatigueDamageModel::Cycle{-amplitude, amplitude, Count}, sum);
            }
        });
        damage = std::max(damage, mType == Type::FatemiSocie ? sum : mDamageModel.front().CalculateDamage(sum));
    }
    return damage;
}

/***********************************************************************************/
/***********************************************************************************/

MultiaxialFatigueCriterion::Result MultiaxialFatigueCriterion::Calculate(
    const std::vector<TensorType>& rStresses,
    const std::vector<TensorType>& rStrains) const
{
    KRATOS_TRY

    Result result;
    if (rStresses.empty()) return result;
    KRATOS_ERROR_IF(UsesStrains() && rStrains.size() != rStresses.size()) << "There are " << rStrains.size() << " strains and " << rStresses.size() << " stresses." << std::endl;

    if (mType == Type::DangVan || mType == Type::Crossland) {
        std::vector<std::array<double, 5>> deviators(rStresses.size());
        std::transform(rStresses.begin(), rStresses.end(), deviators.begin(), CalculateDeviatorComponents);
        const SmallestEnclosingBall<5> ball(deviators);
        for (std::size_t i = 0; i < rStresses.size(); ++i) {
            double shear = ball.Radius();
            if (mType == Type::DangVan) {
                auto shifted = deviators[i];
                for (std::size_t j = 0; j < 5; ++j) shifted[j] -= ball.Center()[j];
                shear = mUseTresca ? CalculateLargestShear(shifted) : std::sqrt(std::inner_product(shifted.begin(), shifted.end(), shifted.begin(), 0.0));
            }
            result.Index = std::max(result.Index, (shear + mFactor * CalculateMeanStress(rStresses[i])) / mLimit);
        }
        return result;
    }

    PlaneHistory history;
    const auto calculate_amplitudes = [&](const array_1d<double, 3>& rNormal) {
        CalculatePlaneHistory(rStresses, rStrains, rNormal, history);
        return std::array<double, 2>{SmallestEnclosingBall<2>(history.Shear).Radius(), *std::max_element(history.NormalStress.begin(), history.NormalStress.end())};
    };
    if (mType != Type::FatemiSocie) {
        // With the same shear amplitude, the plane of Matake is the one with more normal stress
        const double factor = mType == Type::Matake ? 1.0e-5 : mFactor;
        result.Normal = FindPlane([&](const array_1d<double, 3>& rNormal) {
            const auto amplitudes = calculate_amplitudes(rNormal);
            return amplitudes[0] + factor * amplitudes[1];
        });
        const auto amplitudes = calculate_amplitudes(result.Normal);
        result.Index = std::max((amplitudes[0] + mFactor * amplitudes[1]) / mLimit, 0.0);
    }
    if (mCalculateDamage) {
        if (mType != Type::Matake) {
            result.Normal = FindPlane([&](const array_1d<double, 3>& rNormal) {
                CalculatePlaneHistory(rStresses, rStrains, rNormal, history);
                return CalculatePlaneDamage(history);
            });
        }
        CalculatePlaneHistory(rStresses, rStrains, result.Normal, history);
        result.Damage = CalculatePlaneDamage(history);
    }
    return result;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

double MultiaxialFatigueCriterion::CalculateUpperBound(const std::vector<TensorType>& rStresses) const
{
    if (rStresses.empty() || mType == Type::FatemiSocie) return std::numeric_limits<double>::max();
    // The ball is inside the one of the box, and no shear stress is larger than sqrt(J2)
    auto low = CalculateDeviatorComponents(rStresses.front()), high = low;
    double normal_stress = std::numeric_limits<double>::lowest();
    const bool use_planes = mType == Type::Matake || mType == Type::Findley;
    for (const auto& r_stress : rStresses) {
        const auto deviator = CalculateDeviatorComponents(r_stress);
        double square = 0.0;
        for (std::size_t i = 0; i < 5; ++i) {
            low[i] = std::min(low[i], deviator[i]);
            high[i] = std::max(high[i], deviator[i]);
            square += deviator[i] * deviator[i];
        }
        normal_stress = std::max(normal_stress, CalculateMeanStress(r_stress) + (use_planes ? 2.0 * std::sqrt(square / 3.0) : 0.0));
    }
    double square = 0.0;
    for (std::size_t i = 0; i < 5; ++i) square += (high[i] - low[i]) * (high[i] - low[i]);
    return std::max((0.5 * std::sqrt(square) + mFactor * normal_stress) / mLimit, 0.0);
}

/***********************************************************************************/
/***********************************************************************************/

Parameters MultiaxialFatigueUtility::GetDefaultParameters()
{
    Parameters defaults = MultiaxialFatigueCriterion::GetDefaultParameters();
    defaults.AddEmptyValue("only_worst_point").SetBool(false);
    return defaults;
}

namespace
{
Parameters GetCriterionParameters(Parameters ThisParameters)
{
    ThisParameters.ValidateAndAssignDefaults(MultiaxialFatigueUtility::GetDefaultParameters());
    Parameters result = ThisParameters.Clone();
    result.RemoveValue("only_worst_point");
    return result;
}
} // namespace

MultiaxialFatigueUtility::MultiaxialFatigueUtility(
    ModelPart& rModelPart,
    Parameters ThisParameters)
    : mrModelPart(rModelPart),
      mCriterion(GetCriterionParameters(ThisParameters)),
      mOnlyWorstPoint(ThisParameters["only_worst_point"].GetBool())
{
    KRATOS_ERROR_IF(mOnlyWorstPoint && mCriterion.CalculatesDamage()) << "\"only_worst_point\" is not available with the calculation of the damage." << std::endl;
    mOffsets.assign(1, 0);
    for (auto& r_element : mrModelPart.GetCommunicator().LocalMesh().Elements()) {
        mOffsets.push_back(mOffsets.back() + r_element.GetGeometry().IntegrationPointsNumber(r_element.GetIntegrationMethod()));
    }
}

/***********************************************************************************/
/***********************************************************************************/

void MultiaxialFatigueUtility::Update()
{
    KRATOS_TRY

    auto& r_elements = mrModelPart.GetCommunicator().LocalMesh().Elements();
    KRATOS_ERROR_IF(r_elements.size() + 1 != mOffsets.size()) << "The elements of the model part have changed." << std::endl;
    const auto it_begin = r_elements.begin();
    const ProcessInfo& r_process_info = mrModelPart.GetProcessInfo();
    std::vector<TensorType> stresses(mOffsets.back(), TensorType{}), strains;
    if (mCriterion.UsesStrains()) strains.assign(mOffsets.back(), TensorType{});
    struct LocalStorage
    {
        std::vector<TensorType> Stresses;
        std::vector<Vector> Strains;
    };
    IndexPartition<std::size_t>(r_elements.size()).for_each(LocalStorage(), [&](const std::size_t Index, LocalStorage& rLocal) {
        Element& r_element = *(it_begin + Index);
        if (!r_element.IsActive()) return;
        const std::size_t begin = mOffsets[Index], size = mOffsets[Index + 1] - begin;
        ElementResultsUtilities::CalculateStresses(r_element, rLocal.Stresses, r_process_info);
        KRATOS_ERROR_IF(rLocal.Stresses.size() != size) << "The element " << r_element.Id() << " gives the stress in " << rLocal.Stresses.size() << " points instead of " << size << "." << std::endl;
        std::copy(rLocal.Stresses.begin(), rLocal.Stresses.end(), stresses.begin() + begin);
        if (strains.empty()) return;

        r_element.CalculateOnIntegrationPoints(GREEN_LAGRANGE_STRAIN_VECTOR, rLocal.Strains, r_process_info);
        KRATOS_ERROR_IF(rLocal.Strains.size() != size) << "The element " << r_element.Id() << " gives the strain in " << rLocal.Strains.size() << " points instead of " << size << "." << std::endl;
        for (std::size_t i = 0; i < size; ++i) {
            const Vector& r_strain = rLocal.Strains[i];
            TensorType& r_result = strains[begin + i];
            if (r_strain.size() == 6) {
                std::copy(r_strain.begin(), r_strain.end(), r_result.begin());
            } else if (r_strain.size() == 4) {
                r_result = {r_strain[0], r_strain[1], r_strain[2], r_strain[3], 0.0, 0.0};
            } else {
                KRATOS_ERROR_IF(r_strain.size() != 3) << "The element " << r_element.Id() << " has " << r_strain.size() << " components of the strain." << std::endl;
                r_result = {r_strain[0], r_strain[1], 0.0, r_strain[2], 0.0, 0.0};
                const TensorType& r_stress = rLocal.Stresses[i];
                if (r_stress[2] == 0.0) {
                    // Plane stress: the elastic strain of the thickness, and the plastic one that keeps the volume
                    const double young = r_element.GetProperties()[YOUNG_MODULUS], poisson = r_element.GetProperties()[POISSON_RATIO], sum = r_stress[0] + r_stress[1];
                    r_result[2] = -poisson * sum / young - (r_strain[0] + r_strain[1] - (1.0 - poisson) * sum / young);
                }
            }
        }
    });
    mStresses.push_back(std::move(stresses));
    if (!strains.empty()) mStrains.push_back(std::move(strains));

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void MultiaxialFatigueUtility::GetHistory(
    const std::vector<std::vector<TensorType>>& rCases,
    const std::size_t Index,
    std::vector<TensorType>& rHistory) const
{
    if (mFactors.size1() == 0) {
        rHistory.resize(rCases.size());
        for (std::size_t i = 0; i < rCases.size(); ++i) rHistory[i] = rCases[i][Index];
        return;
    }
    rHistory.assign(rCases.empty() ? 0 : mFactors.size1(), TensorType{});
    for (std::size_t i = 0; i < rHistory.size(); ++i) {
        for (std::size_t j = 0; j < rCases.size(); ++j) for (std::size_t k = 0; k < 6; ++k) rHistory[i][k] += mFactors(i, j) * rCases[j][Index][k];
    }
}

/***********************************************************************************/
/***********************************************************************************/

MultiaxialFatigueUtility::Summary MultiaxialFatigueUtility::Calculate()
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mFactors.size1() > 0 && mFactors.size2() != mStresses.size()) << "There are " << mStresses.size() << " unit cases and " << mFactors.size2() << " columns of factors." << std::endl;
    const std::size_t number_of_points = mOffsets.back();
    using ResultType = MultiaxialFatigueCriterion::Result;
    struct LocalStorage
    {
        std::vector<TensorType> Stresses, Strains;
    };
    std::vector<ResultType> results(number_of_points);
    const auto calculate = [&](const std::size_t Point, LocalStorage& rLocal) {
        GetHistory(mStresses, Point, rLocal.Stresses);
        GetHistory(mStrains, Point, rLocal.Strains);
        results[Point] = mCriterion.Calculate(rLocal.Stresses, rLocal.Strains);
    };
    Summary summary;
    if (!mOnlyWorstPoint) {
        IndexPartition<std::size_t>(number_of_points).for_each(LocalStorage(), calculate);
        summary.EvaluatedPoints = number_of_points;
    } else {
        IndexPartition<std::size_t>(number_of_points).for_each(LocalStorage(), [&](const std::size_t Point, LocalStorage& rLocal) {
            GetHistory(mStresses, Point, rLocal.Stresses);
            results[Point].Index = mCriterion.CalculateUpperBound(rLocal.Stresses);
        });
        std::vector<std::size_t> order(number_of_points);
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&results](const std::size_t A, const std::size_t B) { return results[A].Index > results[B].Index; });
        double largest = -1.0;
        const std::size_t block_size = 16 * ParallelUtilities::GetNumThreads();
        for (std::size_t begin = 0; begin < number_of_points && results[order[begin]].Index > largest; begin += block_size) {
            const std::size_t size = std::min(block_size, number_of_points - begin);
            IndexPartition<std::size_t>(size).for_each(LocalStorage(), [&](const std::size_t I, LocalStorage& rLocal) { calculate(order[begin + I], rLocal); });
            for (std::size_t i = 0; i < size; ++i) largest = std::max(largest, results[order[begin + i]].Index);
            summary.EvaluatedPoints += size;
        }
    }

    const bool use_damage = mCriterion.CalculatesDamage();
    const auto get_value = [use_damage](const ResultType& rResult) { return use_damage ? rResult.Damage : rResult.Index; };
    const auto it_begin = mrModelPart.GetCommunicator().LocalMesh().ElementsBegin();
    for (std::size_t i = 0; i + 1 < mOffsets.size(); ++i) {
        Element& r_element = *(it_begin + i);
        ResultType worst;
        double largest_index = 0.0;
        for (std::size_t j = mOffsets[i]; j < mOffsets[i + 1]; ++j) {
            if (j == mOffsets[i] || get_value(results[j]) > get_value(worst)) worst = results[j];
            largest_index = std::max(largest_index, results[j].Index);
        }
        r_element.SetValue(FATIGUE_INDEX, largest_index);
        r_element.SetValue(FATIGUE_PLANE_NORMAL, worst.Normal);
        if (use_damage) {
            r_element.SetValue(FATIGUE_DAMAGE, worst.Damage);
            // The output formats do not have infinite numbers
            r_element.SetValue(FATIGUE_LIFE, worst.Damage > 1.0e-30 ? 1.0 / worst.Damage : 1.0e30);
        }
        if (summary.ElementId == 0 || get_value(worst) > summary.Value) {
            summary.Value = get_value(worst);
            summary.ElementId = r_element.Id();
        }
    }
    const auto& r_communicator = mrModelPart.GetCommunicator().GetDataCommunicator();
    const double largest = r_communicator.MaxAll(summary.Value);
    if (summary.Value < largest) summary.ElementId = 0;
    summary.ElementId = r_communicator.MaxAll(static_cast<unsigned int>(summary.ElementId));
    summary.Value = largest;
    return summary;

    KRATOS_CATCH("")
}

} // namespace Kratos
