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
#include <array>
#include <cmath>
#include <limits>

// Project includes
#include "custom_utilities/concrete_section_design.h"

namespace Kratos
{

namespace
{
// With 100 steps in each half, the limits of the pieces of the curve are in the states
constexpr std::size_t NumberOfDesignStates = 202;
constexpr double DesignStateStep = 2.0 / (NumberOfDesignStates - 2);

/// The coordinate goes from 0 to 1 in the first half of the states, and from 2 to 3 in the other one
double GetDesignStateCoordinate(const std::size_t Index)
{
    constexpr std::size_t half = NumberOfDesignStates / 2;
    return Index < half ? std::min(Index * DesignStateStep, 1.0) : 2.0 + std::min((Index - half) * DesignStateStep, 1.0);
}
}

Parameters ConcreteSectionDesign::GetDefaultParameters()
{
    return Parameters(R"({
        "top_cover"                       : 0.0,
        "bottom_cover"                    : 0.0,
        "concrete_strength"               : 0.0,
        "concrete_safety_factor"          : 1.5,
        "concrete_long_term_factor"       : 1.0,
        "concrete_peak_strain"            : 0.002,
        "concrete_ultimate_strain"        : 0.0035,
        "concrete_exponent"               : 2.0,
        "steel_yield_stress"              : 0.0,
        "steel_safety_factor"             : 1.15,
        "steel_young_modulus"             : 2.0e11,
        "steel_hardening_modulus"         : 0.0,
        "steel_ultimate_strain"           : 0.045,
        "service_concrete_stress_factor"  : 0.6,
        "service_steel_stress_factor"     : 0.8,
        "modular_ratio"                   : 15.0,
        "maximum_steel_ratio"             : 0.04,
        "maximum_neutral_axis_ratio"      : 0.0
    })");
}

/***********************************************************************************/
/***********************************************************************************/

ConcreteSectionDesign::ConcreteSectionDesign(
    Parameters Settings,
    const double Thickness,
    const LimitState State)
    : mThickness(Thickness),
      mState(State)
{
    KRATOS_TRY

    Settings.ValidateAndAssignDefaults(GetDefaultParameters());
    const double strength = Settings["concrete_strength"].GetDouble();
    const double yield_stress = Settings["steel_yield_stress"].GetDouble();
    KRATOS_ERROR_IF(strength <= 0.0 || yield_stress <= 0.0) << "The reinforcement design needs \"concrete_strength\" and \"steel_yield_stress\"." << std::endl;
    const double top_cover = Settings["top_cover"].GetDouble();
    const double bottom_cover = Settings["bottom_cover"].GetDouble();
    KRATOS_ERROR_IF(Thickness <= top_cover + bottom_cover || top_cover < 0.0 || bottom_cover < 0.0) << "The covers, " << top_cover << " and " << bottom_cover
        << ", do not fit in the thickness " << Thickness << "." << std::endl;
    mTopPosition = 0.5 * Thickness - top_cover;
    mBottomPosition = -0.5 * Thickness + bottom_cover;
    mSteelModulus = Settings["steel_young_modulus"].GetDouble();
    mMaximumArea = Settings["maximum_steel_ratio"].GetDouble() * Thickness;
    mMaximumNeutralAxisRatio = Settings["maximum_neutral_axis_ratio"].GetDouble();

    if (State == LimitState::Ultimate) {
        mConcreteStrength = Settings["concrete_long_term_factor"].GetDouble() * strength / Settings["concrete_safety_factor"].GetDouble();
        mPeakStrain = Settings["concrete_peak_strain"].GetDouble();
        mUltimateStrain = Settings["concrete_ultimate_strain"].GetDouble();
        mExponent = Settings["concrete_exponent"].GetDouble();
        mYieldStress = yield_stress / Settings["steel_safety_factor"].GetDouble();
        mHardeningModulus = Settings["steel_hardening_modulus"].GetDouble();
        mSteelLimitStrain = Settings["steel_ultimate_strain"].GetDouble();
    } else {
        // Elastic materials until the limits
        mConcreteStrength = Settings["service_concrete_stress_factor"].GetDouble() * strength;
        mPeakStrain = mConcreteStrength * Settings["modular_ratio"].GetDouble() / mSteelModulus;
        mUltimateStrain = mPeakStrain;
        mExponent = 1.0;
        mYieldStress = Settings["service_steel_stress_factor"].GetDouble() * yield_stress;
        mHardeningModulus = 0.0;
        mSteelLimitStrain = mYieldStress / mSteelModulus;
    }
    KRATOS_ERROR_IF(mUltimateStrain < mPeakStrain || mPeakStrain <= 0.0 || mSteelLimitStrain <= 0.0) << "The limits of the strains are not valid." << std::endl;

    mStates.resize(NumberOfDesignStates);
    for (std::size_t i = 0; i < NumberOfDesignStates; ++i) mStates[i] = CalculateState(GetDesignStateCoordinate(i));

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

double ConcreteSectionDesign::ConcreteStress(const double Strain) const
{
    if (Strain >= 0.0) return 0.0;
    if (-Strain >= mPeakStrain) return -mConcreteStrength;
    return -mConcreteStrength * (1.0 - std::pow(1.0 + Strain / mPeakStrain, mExponent));
}

/***********************************************************************************/
/***********************************************************************************/

double ConcreteSectionDesign::SteelStress(const double Strain) const
{
    const double yield_strain = mYieldStress / mSteelModulus;
    const double value = std::abs(Strain);
    const double stress = value <= yield_strain ? mSteelModulus * value : mYieldStress + mHardeningModulus * (value - yield_strain);
    return Strain < 0.0 ? -stress : stress;
}

/***********************************************************************************/
/***********************************************************************************/

std::pair<double, double> ConcreteSectionDesign::CalculateLimitStrains(
    const double Coordinate,
    const double Height,
    const double EffectiveDepth) const
{
    double compressed, curvature;

    // Equal parts of the curve for: limit of the steel, limit of the compressed face with the steel in tension, the same with the steel in compression, and all the section in compression.
    // The three first ones go from the pure tension to the pure compression
    const double limit_curvature = (mSteelLimitStrain + mUltimateStrain) / EffectiveDepth;
    if (Coordinate < 0.35) {
        const double x = Coordinate / 0.35;
        compressed = mSteelLimitStrain - x * (mSteelLimitStrain + mUltimateStrain);
        curvature = (mSteelLimitStrain - compressed) / EffectiveDepth;
    } else if (Coordinate < 0.85) {
        // The depth of the neutral axis changes linearly until the other face
        const double x = (Coordinate - 0.35) / 0.5;
        const double first_depth = mUltimateStrain / limit_curvature;
        compressed = -mUltimateStrain;
        curvature = mUltimateStrain / (first_depth + x * (Height - first_depth));
    } else {
        // The fibre with the strain of the peak stress is the pivot
        const double x = (Coordinate - 0.85) / 0.15;
        const double pivot = Height * (1.0 - mPeakStrain / mUltimateStrain);
        curvature = (1.0 - x) * mUltimateStrain / Height;
        compressed = -mPeakStrain - curvature * pivot;
    }
    return {compressed, curvature};
}

/***********************************************************************************/
/***********************************************************************************/

ConcreteSectionDesign::StateData ConcreteSectionDesign::CalculateState(const double Coordinate) const
{
    // Half of the curve has the compression in the bottom face, and the other half in the top one
    const bool compression_in_bottom = Coordinate < 1.5;
    const double s = compression_in_bottom ? Coordinate : Coordinate - 2.0;
    const double half = 0.5 * mThickness;

    // z goes from the compressed face, and the distance of the bars in tension to it is d
    const double d = compression_in_bottom ? mTopPosition + half : half - mBottomPosition;
    const auto limit_strains = CalculateLimitStrains(s, mThickness, d);
    const double compressed = limit_strains.first, curvature = limit_strains.second;

    // In the coordinate z of the section
    StateData state;
    const double slope = compression_in_bottom ? curvature : -curvature;
    const double mean = compressed + curvature * half;
    state.TopStrain = mean + slope * half;
    state.BottomStrain = mean - slope * half;
    state.TopStress = SteelStress(mean + slope * mTopPosition);
    state.BottomStress = SteelStress(mean + slope * mBottomPosition);
    const double neutral_axis_depth = compressed >= 0.0 ? 0.0 : (curvature > 0.0 ? -compressed / curvature : std::numeric_limits<double>::max());
    state.IsAllowed = mMaximumNeutralAxisRatio <= 0.0 || neutral_axis_depth <= mMaximumNeutralAxisRatio * d * (1.0 + 1.0e-12);

    // Concrete: a piece with the constant stress and another one with the parabola
    static constexpr std::array<double, 5> points{-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831, 0.9061798459386640};
    static constexpr std::array<double, 5> weights{0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
    double force = 0.0, first_moment = 0.0; // The moment is with respect to the compressed face
    auto add_piece = [&](const double Begin, const double End) {
        for (std::size_t i = 0; i < 5; ++i) {
            const double distance = 0.5 * (Begin + End) + 0.5 * (End - Begin) * points[i];
            const double contribution = 0.5 * (End - Begin) * weights[i] * ConcreteStress(compressed + curvature * distance);
            force += contribution;
            first_moment += contribution * distance;
        }
    };
    if (compressed < 0.0) {
        const double end = std::min(neutral_axis_depth, mThickness);
        double change = compressed >= -mPeakStrain ? 0.0 : (curvature > 0.0 ? (-mPeakStrain - compressed) / curvature : mThickness);
        change = std::clamp(change, 0.0, end);
        add_piece(0.0, change);
        add_piece(change, end);
    }
    state.ConcreteForce = force;
    state.ConcreteMoment = compression_in_bottom ? first_moment - half * force : half * force - first_moment;
    return state;
}

/***********************************************************************************/
/***********************************************************************************/

std::array<double, 2> ConcreteSectionDesign::CalculateLayerForces(
    const StateData& rState,
    const double AxialForce,
    const double Moment) const
{
    // Moments with respect to the bottom layer
    const double force = AxialForce - rState.ConcreteForce;
    const double moment = Moment - rState.ConcreteMoment;
    const double top_force = (moment - mBottomPosition * force) / LeverArm();
    return {top_force, force - top_force};
}

/***********************************************************************************/
/***********************************************************************************/

bool ConcreteSectionDesign::CalculateAreas(
    const StateData& rState,
    const double AxialForce,
    const double Moment,
    double& rTop,
    double& rBottom) const
{
    const auto [top_force, bottom_force] = CalculateLayerForces(rState, AxialForce, Moment);
    const double tolerance = 1.0e-12 * mConcreteStrength * mThickness;
    auto divide = [tolerance](const double Force, const double Stress) {
        if (std::abs(Force) <= tolerance) return 0.0;
        return Stress == 0.0 ? std::numeric_limits<double>::max() : Force / Stress;
    };
    rTop = divide(top_force, rState.TopStress);
    rBottom = divide(bottom_force, rState.BottomStress);
    return rState.IsAllowed && rTop >= 0.0 && rBottom >= 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

bool ConcreteSectionDesign::IsInsideConcreteDomain(
    const double AxialForce,
    const double Moment) const
{
    // The domain is convex, and the curve goes around it always in the same sense
    const double tolerance = 1.0e-10 * std::pow(mConcreteStrength * mThickness, 2) * mThickness;
    if (std::abs(AxialForce) <= 1.0e-10 * mConcreteStrength * mThickness && std::abs(Moment) <= 1.0e-10 * mConcreteStrength * mThickness * mThickness) return true;
    bool has_positive = false, has_negative = false;
    auto check = [&](const StateData& rA, const StateData& rB) {
        const double product = (rB.ConcreteForce - rA.ConcreteForce) * (Moment - rA.ConcreteMoment) - (rB.ConcreteMoment - rA.ConcreteMoment) * (AxialForce - rA.ConcreteForce);
        has_positive |= product > tolerance;
        has_negative |= product < -tolerance;
    };
    // One half goes from tension to compression and the other one also, so the second one is used backwards
    const std::size_t half = mStates.size() / 2;
    for (std::size_t i = 0; i + 1 < half; ++i) check(mStates[i], mStates[i + 1]);
    check(mStates[half - 1], mStates[2 * half - 1]);
    for (std::size_t i = 2 * half - 1; i > half; --i) check(mStates[i], mStates[i - 1]);
    return !(has_positive && has_negative);
}

/***********************************************************************************/
/***********************************************************************************/

ConcreteSectionDesign::Result ConcreteSectionDesign::Calculate(
    const double AxialForce,
    const double Moment) const
{
    KRATOS_TRY

    Result result;
    if (IsInsideConcreteDomain(AxialForce, Moment)) return result;

    double best = std::numeric_limits<double>::max(), best_coordinate = -1.0;
    auto evaluate = [&](const double Coordinate) {
        double top, bottom;
        if (!CalculateAreas(CalculateState(Coordinate), AxialForce, Moment, top, bottom)) return std::numeric_limits<double>::max();
        const double sum = top + bottom;
        if (sum < best) {
            best = sum;
            best_coordinate = Coordinate;
            result.Top = top;
            result.Bottom = bottom;
        }
        return sum;
    };

    const std::size_t half = mStates.size() / 2;
    for (std::size_t i = 0; i < mStates.size(); ++i) {
        double top, bottom;
        const bool is_valid = CalculateAreas(mStates[i], AxialForce, Moment, top, bottom);
        if (is_valid && top + bottom < best) {
            best = top + bottom;
            best_coordinate = GetDesignStateCoordinate(i);
            result.Top = top;
            result.Bottom = bottom;
        }
        if (i + 1 == half || i + 1 == mStates.size()) continue;
        double next_top, next_bottom;
        const bool next_is_valid = CalculateAreas(mStates[i + 1], AxialForce, Moment, next_top, next_bottom);
        if (is_valid != next_is_valid) {
            double valid = GetDesignStateCoordinate(is_valid ? i : i + 1), invalid = GetDesignStateCoordinate(is_valid ? i + 1 : i);
            for (std::size_t j = 0; j < 40; ++j) {
                const double middle = 0.5 * (valid + invalid);
                if (evaluate(middle) < std::numeric_limits<double>::max()) valid = middle;
                else invalid = middle;
            }
        }

        // The best state is often the one where a layer has no force, and the valid states next to it can be a very small part of the curve
        const auto forces = CalculateLayerForces(mStates[i], AxialForce, Moment);
        const auto next_forces = CalculateLayerForces(mStates[i + 1], AxialForce, Moment);
        for (std::size_t layer = 0; layer < 2; ++layer) {
            if (forces[layer] * next_forces[layer] > 0.0) continue;
            double a = GetDesignStateCoordinate(i), b = GetDesignStateCoordinate(i + 1);
            for (std::size_t j = 0; j < 50; ++j) {
                const double middle = 0.5 * (a + b);
                if (CalculateLayerForces(CalculateState(middle), AxialForce, Moment)[layer] * forces[layer] > 0.0) a = middle;
                else b = middle;
            }
            const double coordinate = 0.5 * (a + b);
            const auto state = CalculateState(coordinate);
            const double other_force = CalculateLayerForces(state, AxialForce, Moment)[1 - layer];
            const double other_stress = layer == 0 ? state.BottomStress : state.TopStress;
            if (!state.IsAllowed || other_force * other_stress <= 0.0) continue;
            const double area = other_force / other_stress;
            if (area < best) {
                best = area;
                best_coordinate = coordinate;
                result.Top = layer == 0 ? 0.0 : area;
                result.Bottom = layer == 0 ? area : 0.0;
            }
        }
    }

    // Smallest sum near the best state
    if (best_coordinate >= 0.0) {
        const double begin = best_coordinate < 1.5 ? 0.0 : 2.0;
        double lower = std::max(begin, best_coordinate - DesignStateStep), upper = std::min(begin + 1.0, best_coordinate + DesignStateStep);
        constexpr double ratio = 0.6180339887498949;
        double a = upper - ratio * (upper - lower), b = lower + ratio * (upper - lower);
        double value_a = evaluate(a), value_b = evaluate(b);
        for (std::size_t j = 0; j < 40; ++j) {
            // Without solution in both points, the interval goes to the best state
            const bool take_lower = value_a < value_b || (value_a == value_b && best_coordinate < a);
            if (take_lower) {
                upper = b; b = a; value_b = value_a;
                a = upper - ratio * (upper - lower); value_a = evaluate(a);
            } else {
                lower = a; a = b; value_a = value_b;
                b = lower + ratio * (upper - lower); value_b = evaluate(b);
            }
        }
    }

    if (best > mMaximumArea) {
        result.IsPossible = false;
        if (best == std::numeric_limits<double>::max()) {
            result.Top = result.Bottom = 0.5 * mMaximumArea;
        } else {
            result.Top *= mMaximumArea / best;
            result.Bottom *= mMaximumArea / best;
        }
    }
    return result;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix ConcreteSectionDesign::CalculateInteractionCurve(
    const double TopArea,
    const double BottomArea) const
{
    // More states than in the design, because the steel makes corners in the curve where it yields
    constexpr std::size_t half = 1001;
    Matrix result(2 * half, 4);
    for (std::size_t i = 0; i < 2 * half; ++i) {
        // The second half backwards, for a closed curve
        const auto state = CalculateState(i < half ? static_cast<double>(i) / (half - 1) : 2.0 + static_cast<double>(2 * half - 1 - i) / (half - 1));
        result(i, 0) = state.ConcreteForce + TopArea * state.TopStress + BottomArea * state.BottomStress;
        result(i, 1) = state.ConcreteMoment + TopArea * state.TopStress * mTopPosition + BottomArea * state.BottomStress * mBottomPosition;
        result(i, 2) = state.TopStrain;
        result(i, 3) = state.BottomStrain;
    }
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

std::pair<double, bool> ConcreteSectionDesign::CalculateUtilisation(
    const double TopArea,
    const double BottomArea,
    const std::array<double, 2>& rPermanentLoad,
    const std::array<double, 2>& rLoad,
    const std::size_t Stride) const
{
    // Forces of a state from the permanent load
    auto get_forces = [&](const StateData& rState) {
        const double top = TopArea * rState.TopStress, bottom = BottomArea * rState.BottomStress;
        return std::array<double, 2>{rState.ConcreteForce + top + bottom - rPermanentLoad[0], rState.ConcreteMoment + top * mTopPosition + bottom * mBottomPosition - rPermanentLoad[1]};
    };
    // Without path, any direction says if the permanent load is inside
    const double force_scale = mConcreteStrength * mThickness, moment_scale = force_scale * mThickness;
    std::array<double, 2> path{(rLoad[0] - rPermanentLoad[0]) / force_scale, (rLoad[1] - rPermanentLoad[1]) / moment_scale};
    const double length = std::hypot(path[0], path[1]);
    const bool is_still = length < 1.0e-12;
    if (is_still) path = {1.0, 0.0};
    auto get_side = [&](const std::array<double, 2>& rForces) { return path[0] * rForces[1] / moment_scale - path[1] * rForces[0] / force_scale; };
    auto get_distance = [&](const std::array<double, 2>& rForces) { return (path[0] * rForces[0] / force_scale + path[1] * rForces[1] / moment_scale) / (path[0] * path[0] + path[1] * path[1]); };

    // The path meets the curve forwards an odd number of times only if it starts inside
    std::size_t number_of_crossings = 0;
    double distance = std::numeric_limits<double>::max();
    const std::size_t half = mStates.size() / 2;
    for (std::size_t begin : {std::size_t(0), half}) {
        // The two halves have the same ends, without the differences of rounding. If not, a path through them could meet the curve two times or never
        auto forces = get_forces(mStates[0]);
        double side = get_side(forces);
        const std::size_t last = begin + half - 1, step = std::max<std::size_t>(Stride, 1);
        for (std::size_t i = begin; i < last; i += step) {
            const std::size_t next = std::min(i + step, last);
            const auto next_forces = get_forces(mStates[next == last ? half - 1 : next]);
            const double next_side = get_side(next_forces);
            if ((side >= 0.0) != (next_side >= 0.0)) {
                auto interpolate = [](const std::array<double, 2>& rA, const double SideA, const std::array<double, 2>& rB, const double SideB) {
                    const double x = SideA / (SideA - SideB);
                    return std::array<double, 2>{rA[0] + x * (rB[0] - rA[0]), rA[1] + x * (rB[1] - rA[1])};
                };
                double crossing = get_distance(interpolate(forces, side, next_forces, next_side));
                if (Stride == 0) {
                    double a = GetDesignStateCoordinate(i), b = GetDesignStateCoordinate(i + 1);
                    for (std::size_t j = 0; j < 45; ++j) {
                        const double middle = 0.5 * (a + b);
                        const auto middle_forces = get_forces(CalculateState(middle));
                        crossing = get_distance(middle_forces);
                        if ((get_side(middle_forces) >= 0.0) == (side >= 0.0)) a = middle;
                        else b = middle;
                    }
                }
                if (crossing > 0.0) {
                    ++number_of_crossings;
                    distance = std::min(distance, crossing);
                }
            }
            forces = next_forces;
            side = next_side;
        }
    }
    if (number_of_crossings % 2 == 0) return {0.0, false};
    return {is_still ? 0.0 : 1.0 / distance, true};
}

} // namespace Kratos
