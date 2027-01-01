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
#include <tuple>

// Project includes
#include "includes/global_variables.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"
#include "custom_utilities/reinforcement_design_utility.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

Parameters ReinforcementDesignUtility::GetDefaultParameters()
{
    Parameters defaults(R"({
        "method"                  : "facets",
        "limit_state"             : "ultimate",
        "reference_axis"          : [1.0, 0.0, 0.0],
        "second_reference_axis"   : [0.0, 0.0, 1.0],
        "angle_increment"         : 5.0,
        "minimum_steel_ratio"     : 0.0,
        "cracked_concrete_factor" : 0.6,
        "section"                 : {},
        "shear"                   : {
            "check"                    : true,
            "only_principal_direction" : false,
            "steel_strength"           : 0.0,
            "strength_factor"          : 0.12,
            "minimum_strength_factor"  : 0.035,
            "axial_force_factor"       : 0.15,
            "strut_factor"             : 0.6,
            "lever_arm_factor"         : 0.9,
            "minimum_cotangent"        : 1.0,
            "maximum_cotangent"        : 2.5
        },
        "megapascal"              : 1.0e6,
        "millimetre"              : 1.0e-3
    })");
    defaults.SetValue("section", ConcreteSectionDesign::GetDefaultParameters());
    return defaults;
}

/***********************************************************************************/
/***********************************************************************************/

ReinforcementDesignUtility::ReinforcementDesignUtility(
    ModelPart& rModelPart,
    Parameters ThisParameters)
    : mrModelPart(rModelPart)
{
    KRATOS_TRY

    ThisParameters.RecursivelyValidateAndAssignDefaults(GetDefaultParameters());
    mSectionSettings = ThisParameters["section"].Clone();

    const std::string method = ThisParameters["method"].GetString();
    KRATOS_ERROR_IF(method != "facets" && method != "sandwich") << "The method of the reinforcement design can be \"facets\" or \"sandwich\", not \"" << method << "\"." << std::endl;
    mIsSandwich = method == "sandwich";
    const std::string state = ThisParameters["limit_state"].GetString();
    KRATOS_ERROR_IF(state != "ultimate" && state != "service") << "The limit state of the reinforcement design can be \"ultimate\" or \"service\", not \"" << state << "\"." << std::endl;
    mState = state == "ultimate" ? ConcreteSectionDesign::LimitState::Ultimate : ConcreteSectionDesign::LimitState::Service;

    auto get_axis = [&ThisParameters](const std::string& rName) {
        const Vector axis = ThisParameters[rName].GetVector();
        KRATOS_ERROR_IF(axis.size() != 3 || norm_2(axis) < 1.0e-12) << "\"" << rName << "\" must have three components, and not all of them zero." << std::endl;
        return array_1d<double, 3>(axis / norm_2(axis));
    };
    mAxis = get_axis("reference_axis");
    mSecondAxis = get_axis("second_reference_axis");
    KRATOS_ERROR_IF(norm_2(MathUtils<double>::CrossProduct(mAxis, mSecondAxis)) < 1.0e-3) << "The two reference axes are parallel." << std::endl;

    // From 0 to 180 degrees, always with the two directions of the bars
    const double increment = ThisParameters["angle_increment"].GetDouble();
    KRATOS_ERROR_IF(increment <= 0.0 || increment > 45.0) << "\"angle_increment\" must be between 0 and 45 degrees." << std::endl;
    const std::size_t number_in_quarter = static_cast<std::size_t>(std::ceil(90.0 / increment - 1.0e-9));
    for (std::size_t i = 0; i < 2 * number_in_quarter; ++i) {
        const double angle = 0.5 * Globals::Pi * i / number_in_quarter;
        array_1d<double, 2> direction;
        direction[0] = i == number_in_quarter ? 0.0 : std::cos(angle);
        direction[1] = std::sin(angle);
        mDirections.push_back(direction);
    }

    mMinimumRatio = ThisParameters["minimum_steel_ratio"].GetDouble();
    mCrackedFactor = ThisParameters["cracked_concrete_factor"].GetDouble();
    mMegapascal = ThisParameters["megapascal"].GetDouble();
    mMillimetre = ThisParameters["millimetre"].GetDouble();
    mCharacteristicStrength = mSectionSettings["concrete_strength"].GetDouble();

    const Parameters shear = ThisParameters["shear"];
    mCheckShear = shear["check"].GetBool() && mState == ConcreteSectionDesign::LimitState::Ultimate;
    mOnlyPrincipalShear = shear["only_principal_direction"].GetBool();
    mShearStrength = shear["steel_strength"].GetDouble();
    if (mShearStrength <= 0.0) mShearStrength = mSectionSettings["steel_yield_stress"].GetDouble();
    mShearStrength /= mSectionSettings["steel_safety_factor"].GetDouble();
    mShearFactor = shear["strength_factor"].GetDouble();
    mMinimumShearFactor = shear["minimum_strength_factor"].GetDouble();
    mAxialFactor = shear["axial_force_factor"].GetDouble();
    mStrutFactor = shear["strut_factor"].GetDouble();
    mLeverArmFactor = shear["lever_arm_factor"].GetDouble();
    mMinimumCotangent = shear["minimum_cotangent"].GetDouble();
    mMaximumCotangent = shear["maximum_cotangent"].GetDouble();
    KRATOS_ERROR_IF(mMinimumCotangent < 1.0 || mMaximumCotangent < mMinimumCotangent) << "The cotangents of the struts must be 1 or more, and in order." << std::endl;

    for (const auto& r_element : mrModelPart.Elements()) {
        const double thickness = GetThickness(r_element);
        if (mSections.find(thickness) == mSections.end()) mSections.emplace(thickness, ConcreteSectionDesign(mSectionSettings.Clone(), thickness, mState));
    }
    Clear();

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

double ReinforcementDesignUtility::GetThickness(const Element& rElement) const
{
    KRATOS_ERROR_IF_NOT(rElement.GetProperties().Has(THICKNESS)) << "The reinforcement design needs THICKNESS in the properties " << rElement.GetProperties().Id()
        << " of the element " << rElement.Id() << "." << std::endl;
    return rElement.GetProperties()[THICKNESS];
}

/***********************************************************************************/
/***********************************************************************************/

array_1d<double, 2> ReinforcementDesignUtility::CombineFacets(const std::vector<double>& rAreas) const
{
    // Smallest Ay for each Ax is a convex line with straight pieces, each one from the condition of a facet. The point goes along it from the smallest Ax, while the sum decreases
    const std::size_t n = mDirections.size();
    array_1d<double, 2> result;
    double x = std::max(rAreas[0], 0.0);

    auto get_y = [&](const std::size_t i, const double X) {
        const double c2 = mDirections[i][0] * mDirections[i][0], s2 = mDirections[i][1] * mDirections[i][1];
        return (rAreas[i] - X * c2) / s2;
    };
    auto get_slope = [&](const std::size_t i) { return -std::pow(mDirections[i][0] / mDirections[i][1], 2); };

    // The direction 0 only limits Ax. Index n is the limit Ay = 0
    std::size_t active = n;
    double y = 0.0, slope = 0.0;
    for (std::size_t i = 1; i < n; ++i) {
        const double value = get_y(i, x);
        if (value > y || (value == y && get_slope(i) > slope)) {
            y = value;
            active = i;
            slope = get_slope(i);
        }
    }
    // End of the straight piece, where another condition becomes the largest one
    auto get_end = [&]() {
        double next_x = x - y / slope, next_slope = 0.0;
        std::size_t next = n;
        for (std::size_t i = 1; i < n; ++i) {
            const double other_slope = get_slope(i);
            if (other_slope <= slope + 1.0e-12) continue;
            const double crossing = x + (y - get_y(i, x)) / (other_slope - slope);
            if (crossing < next_x || (crossing == next_x && other_slope > next_slope)) {
                next_x = crossing;
                next = i;
                next_slope = other_slope;
            }
        }
        return std::make_tuple(next_x, next == n ? 0.0 : y + slope * (next_x - x), next_slope, next);
    };
    while (active != n && slope < -1.0 - 1.0e-12) std::tie(x, y, slope, active) = get_end();

    // With the facet at 45 degrees all the piece has the same sum. The middle does not depend on the order of the directions
    if (active != n && slope < -1.0 + 1.0e-12) {
        const auto end = get_end();
        x = 0.5 * (x + std::get<0>(end));
        y = 0.5 * (y + std::get<1>(end));
    }
    result[0] = x;
    result[1] = y;
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcementDesignUtility::CalculateFacets(
    const ForcesType& rForces,
    const ConcreteSectionDesign& rSection,
    Result& rResult) const
{
    const std::size_t n = mDirections.size();
    std::vector<double> top(n), bottom(n);
    double largest = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double c = mDirections[i][0], s = mDirections[i][1];
        const double axial_force = rForces[0] * c * c + rForces[1] * s * s + 2.0 * rForces[2] * s * c;
        const double moment = rForces[3] * c * c + rForces[4] * s * s + 2.0 * rForces[5] * s * c;
        const auto section_result = rSection.Calculate(axial_force, moment);
        top[i] = section_result.Top;
        bottom[i] = section_result.Bottom;
        if (!section_result.IsPossible) rResult.Code |= SECTION_TOO_SMALL;
        if (std::max(top[i], bottom[i]) > largest) {
            largest = std::max(top[i], bottom[i]);
            rResult.Angle = std::atan2(s, c) * 180.0 / Globals::Pi;
        }
    }
    const auto areas_top = CombineFacets(top);
    const auto areas_bottom = CombineFacets(bottom);
    rResult.Areas[0] = areas_top[0];
    rResult.Areas[1] = areas_top[1];
    rResult.Areas[2] = areas_bottom[0];
    rResult.Areas[3] = areas_bottom[1];
}

/***********************************************************************************/
/***********************************************************************************/

namespace
{

struct ReinforcedMembraneResult
{
    double X, Y;            // Forces of the steel
    double Compression;     // Of the concrete, positive
    bool IsCracked;
};

/// Smallest steel of a membrane with a field of compressions in the concrete
ReinforcedMembraneResult DesignReinforcedMembrane(
    const double Nx,
    const double Ny,
    const double Nxy)
{
    const double shear = std::abs(Nxy);
    if (Nx < 0.0 && Ny < 0.0 && Nx * Ny >= Nxy * Nxy) return {0.0, 0.0, -0.5 * (Nx + Ny) + std::sqrt(0.25 * (Nx - Ny) * (Nx - Ny) + Nxy * Nxy), false};
    if (Nx >= -shear && Ny >= -shear) return {Nx + shear, Ny + shear, 2.0 * shear, true};
    // Here the product of the forces is smaller than the square of the shear, so the second force is not negative
    if (Nx < Ny) return {0.0, Ny - Nxy * Nxy / Nx, -Nx - Nxy * Nxy / Nx, Ny - Nxy * Nxy / Nx > 0.0};
    return {Nx - Nxy * Nxy / Ny, 0.0, -Ny - Nxy * Nxy / Ny, Nx - Nxy * Nxy / Ny > 0.0};
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

void ReinforcementDesignUtility::CalculateSandwich(
    const ForcesType& rForces,
    const ConcreteSectionDesign& rSection,
    Result& rResult) const
{
    const double thickness = rSection.Thickness();
    const double top_cover = 0.5 * thickness - rSection.TopPosition();
    const double bottom_cover = 0.5 * thickness + rSection.BottomPosition();

    // The layers are around the bars. They become thicker only if the concrete does not resist
    constexpr std::size_t number_of_steps = 20;
    const double half = 0.5 * thickness;
    const double first_top = std::min(std::max(2.0 * top_cover, 0.1 * thickness), half), first_bottom = std::min(std::max(2.0 * bottom_cover, 0.1 * thickness), half);
    std::size_t top_step = 0, bottom_step = 0;
    while (true) {
        const double top_thickness = first_top + (half - first_top) * top_step / number_of_steps;
        const double bottom_thickness = first_bottom + (half - first_bottom) * bottom_step / number_of_steps;
        const double z_top = half - 0.5 * top_thickness, z_bottom = half - 0.5 * bottom_thickness;
        const double arm = z_top + z_bottom;
        array_1d<double, 3> top, bottom;
        for (std::size_t i = 0; i < 3; ++i) {
            top[i] = (rForces[i] * z_bottom + rForces[i + 3]) / arm;
            bottom[i] = (rForces[i] * z_top - rForces[i + 3]) / arm;
        }
        const auto top_result = DesignReinforcedMembrane(top[0], top[1], top[2]);
        const auto bottom_result = DesignReinforcedMembrane(bottom[0], bottom[1], bottom[2]);
        auto is_crushed = [&](const ReinforcedMembraneResult& rLayer, const double LayerThickness) {
            return rLayer.Compression > (rLayer.IsCracked ? mCrackedFactor : 1.0) * rSection.DesignConcreteStrength() * LayerThickness * (1.0 + 1.0e-10);
        };
        const bool top_is_crushed = is_crushed(top_result, top_thickness), bottom_is_crushed = is_crushed(bottom_result, bottom_thickness);
        const bool is_last = (top_is_crushed && top_step == number_of_steps) || (bottom_is_crushed && bottom_step == number_of_steps);
        if ((top_is_crushed || bottom_is_crushed) && !is_last) {
            top_step += top_is_crushed;
            bottom_step += bottom_is_crushed;
            continue;
        }
        if (is_last) rResult.Code |= CONCRETE_CRUSHING;

        // The bars are not in the middle of the layers, so their forces change to keep the moment
        auto move_to_bars = [&](const double Top, const double Bottom, double& rTop, double& rBottom) {
            const double top_force = (Top * (z_top - rSection.BottomPosition()) - Bottom * (z_bottom + rSection.BottomPosition())) / rSection.LeverArm();
            const double sum = Top + Bottom;
            const double limited = std::clamp(top_force, 0.0, sum);
            rTop = limited / rSection.DesignSteelStrength();
            rBottom = (sum - limited) / rSection.DesignSteelStrength();
        };
        move_to_bars(top_result.X, bottom_result.X, rResult.Areas[0], rResult.Areas[2]);
        move_to_bars(top_result.Y, bottom_result.Y, rResult.Areas[1], rResult.Areas[3]);
        break;
    }
    for (std::size_t i = 0; i < 2; ++i) {
        if (rResult.Areas[i] + rResult.Areas[i + 2] > rSection.MaximumArea()) rResult.Code |= SECTION_TOO_SMALL;
    }
    rResult.Angle = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

double ReinforcementDesignUtility::CalculateShear(
    const double Shear,
    const double AxialForce,
    const double LongitudinalRatio,
    const ConcreteSectionDesign& rSection,
    Result& rResult) const
{
    // Without transverse steel
    const double thickness = rSection.Thickness();
    const double depth = std::min(0.5 * thickness + rSection.TopPosition(), 0.5 * thickness - rSection.BottomPosition());
    const double size_factor = std::min(1.0 + std::sqrt(200.0 * mMillimetre / depth), 2.0);
    const double strength = mCharacteristicStrength / mMegapascal;
    const double compression = std::min(-AxialForce / thickness, 0.2 * rSection.DesignConcreteStrength());
    const double from_steel = mShearFactor * size_factor * std::cbrt(100.0 * std::min(LongitudinalRatio * thickness / depth, 0.02) * strength);
    const double smallest = mMinimumShearFactor * std::pow(size_factor, 1.5) * std::sqrt(strength);
    const double resistance = (std::max(from_steel, smallest) * mMegapascal + mAxialFactor * compression) * depth;
    if (Shear <= resistance) return 0.0;

    // Struts with the smallest angle that the concrete resists
    const double arm = mLeverArmFactor * depth;
    const double strut = mStrutFactor * rSection.DesignConcreteStrength() * arm;
    const double ratio = 2.0 * Shear / strut; // Sine of two times the angle
    double cotangent = mMinimumCotangent;
    if (ratio <= 1.0) cotangent = std::clamp((1.0 + std::sqrt(1.0 - ratio * ratio)) / ratio, mMinimumCotangent, mMaximumCotangent);
    if (Shear > strut / (cotangent + 1.0 / cotangent) * (1.0 + 1.0e-10)) rResult.Code |= SHEAR_CRUSHING;
    rResult.ShearSteel = std::max(rResult.ShearSteel, Shear / (arm * mShearStrength * cotangent));
    return cotangent;
}

/***********************************************************************************/
/***********************************************************************************/

ReinforcementDesignUtility::Result ReinforcementDesignUtility::Calculate(
    const ForcesType& rForces,
    const ConcreteSectionDesign& rSection) const
{
    Result result;
    auto calculate_areas = [&](const ForcesType& rValues) {
        if (mIsSandwich) CalculateSandwich(rValues, rSection, result);
        else CalculateFacets(rValues, rSection, result);
        for (double& r_area : result.Areas) r_area = std::max(r_area, mMinimumRatio * rSection.Thickness());
    };
    calculate_areas(rForces);

    ForcesType forces = rForces;
    if (AddShear(forces, rSection, result)) {
        const auto areas = result.Areas;
        calculate_areas(forces);
        for (std::size_t i = 0; i < 4; ++i) result.Areas[i] = std::max(result.Areas[i], areas[i]);
    }

    // The facets do not see the inclined compression of the cracked concrete
    if (!mIsSandwich) {
        if (IsConcreteCrushed(rForces, rSection)) result.Code |= CONCRETE_CRUSHING;
    }
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

bool ReinforcementDesignUtility::AddShear(
    ForcesType& rForces,
    const ConcreteSectionDesign& rSection,
    Result& rResult) const
{
    const double shear = std::sqrt(rForces[6] * rForces[6] + rForces[7] * rForces[7]);
    if (!mCheckShear || !(shear > 0.0)) return false;
    auto check = [&](const double Cosine, const double Sine) {
        const double c2 = Cosine * Cosine, s2 = Sine * Sine;
        const double axial_force = rForces[0] * c2 + rForces[1] * s2 + 2.0 * rForces[2] * Sine * Cosine;
        const double moment = rForces[3] * c2 + rForces[4] * s2 + 2.0 * rForces[5] * Sine * Cosine;
        // Bars of the face in tension
        const std::size_t face = moment >= 0.0 ? 0 : 2;
        const double ratio = (rResult.Areas[face] * c2 * c2 + rResult.Areas[face + 1] * s2 * s2) / rSection.Thickness();
        return CalculateShear(std::abs(rForces[6] * Cosine + rForces[7] * Sine), axial_force, ratio, rSection, rResult);
    };
    const double c = rForces[6] / shear, s = rForces[7] / shear;
    const double cotangent = check(c, s);
    if (!mOnlyPrincipalShear) {
        for (const auto& r_direction : mDirections) check(r_direction[0], r_direction[1]);
    }
    if (!(cotangent > 0.0)) return false;
    rForces[0] += shear * cotangent * c * c;
    rForces[1] += shear * cotangent * s * s;
    rForces[2] += shear * cotangent * s * c;
    return true;
}

/***********************************************************************************/
/***********************************************************************************/

bool ReinforcementDesignUtility::IsConcreteCrushed(
    const ForcesType& rForces,
    const ConcreteSectionDesign& rSection) const
{
    const auto membrane = DesignReinforcedMembrane(rForces[0], rForces[1], rForces[2]);
    return membrane.IsCracked && membrane.Compression > mCrackedFactor * rSection.DesignConcreteStrength() * rSection.Thickness();
}

/***********************************************************************************/
/***********************************************************************************/

ReinforcementDesignUtility::Result ReinforcementDesignUtility::Calculate(
    const ForcesType& rForces,
    const double Thickness) const
{
    return Calculate(rForces, ConcreteSectionDesign(mSectionSettings.Clone(), Thickness, mState));
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<std::vector<ReinforcementDesignUtility::ForcesType>> ReinforcementDesignUtility::GetCurrentForces() const
{
    KRATOS_TRY

    std::vector<std::vector<ForcesType>> result(mrModelPart.NumberOfElements());
    const auto& r_process_info = mrModelPart.GetProcessInfo();
    const auto it_begin = mrModelPart.ElementsBegin();

    struct TLS
    {
        std::vector<Matrix> Forces, Moments;
        std::vector<array_1d<double, 3>> Axis1, Axis2;
    };
    IndexPartition<std::size_t>(result.size()).for_each(TLS(), [&](const std::size_t Index, TLS& rTLS) {
        auto& r_element = *(it_begin + Index);
        r_element.CalculateOnIntegrationPoints(SHELL_FORCE_GLOBAL, rTLS.Forces, r_process_info);
        r_element.CalculateOnIntegrationPoints(SHELL_MOMENT_GLOBAL, rTLS.Moments, r_process_info);
        r_element.CalculateOnIntegrationPoints(LOCAL_AXIS_1, rTLS.Axis1, r_process_info);
        r_element.CalculateOnIntegrationPoints(LOCAL_AXIS_2, rTLS.Axis2, r_process_info);
        const std::size_t n = rTLS.Forces.size();
        KRATOS_ERROR_IF(n == 0 || rTLS.Moments.size() != n || rTLS.Axis1.size() != n || rTLS.Axis2.size() != n || rTLS.Forces[0].size1() != 3)
            << "The element " << r_element.Id() << " does not give SHELL_FORCE_GLOBAL, SHELL_MOMENT_GLOBAL and its local axes, so its reinforcement cannot be designed." << std::endl;
        result[Index].resize(n);
        for (std::size_t i = 0; i < n; ++i) {
            // Some shells have one system for all the element, and they only give it in the first point
            const std::size_t axis_point = norm_2(rTLS.Axis1[i]) > 0.0 ? i : 0;
            array_1d<double, 3> normal = MathUtils<double>::CrossProduct(rTLS.Axis1[axis_point], rTLS.Axis2[axis_point]);
            normal /= norm_2(normal);
            array_1d<double, 3> x = mAxis - inner_prod(mAxis, normal) * normal;
            if (norm_2(x) < 1.0e-2) x = mSecondAxis - inner_prod(mSecondAxis, normal) * normal;
            x /= norm_2(x);
            const array_1d<double, 3> y = MathUtils<double>::CrossProduct(normal, x);
            auto& r_forces = result[Index][i];
            auto component = [](const Matrix& rTensor, const array_1d<double, 3>& rA, const array_1d<double, 3>& rB) { return inner_prod(rA, prod(rTensor, rB)); };
            r_forces[0] = component(rTLS.Forces[i], x, x);
            r_forces[1] = component(rTLS.Forces[i], y, y);
            r_forces[2] = component(rTLS.Forces[i], x, y);
            r_forces[3] = component(rTLS.Moments[i], x, x);
            r_forces[4] = component(rTLS.Moments[i], y, y);
            r_forces[5] = component(rTLS.Moments[i], x, y);
            r_forces[6] = component(rTLS.Forces[i], x, normal);
            r_forces[7] = component(rTLS.Forces[i], y, normal);
        }
    });
    return result;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcementDesignUtility::AddForces(const std::vector<std::vector<ForcesType>>& rForces)
{
    KRATOS_TRY

    const auto it_begin = mrModelPart.ElementsBegin();
    const int combination = mNumberOfCombinations++;
    IndexPartition<std::size_t>(rForces.size()).for_each([&](const std::size_t Index) {
        const auto& r_section = mSections.at(GetThickness(*(it_begin + Index)));
        auto& r_result = mResults[Index];
        for (const auto& r_forces : rForces[Index]) {
            KRATOS_ERROR_IF_NOT(std::isfinite(norm_2(r_forces))) << "The forces of the element " << (it_begin + Index)->Id() << " are not finite." << std::endl;
            const auto values = Calculate(r_forces, r_section);
            double sum = 0.0;
            for (std::size_t i = 0; i < 4; ++i) {
                sum += values.Areas[i];
                r_result.Values.Areas[i] = std::max(r_result.Values.Areas[i], values.Areas[i]);
            }
            r_result.Values.ShearSteel = std::max(r_result.Values.ShearSteel, values.ShearSteel);
            r_result.Values.Code |= values.Code;
            if (sum > r_result.LargestSum) {
                r_result.LargestSum = sum;
                r_result.Combination = combination;
                r_result.Values.Angle = values.Angle;
            }
        }
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcementDesignUtility::AddCurrentForces()
{
    AddForces(GetCurrentForces());
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcementDesignUtility::StoreUnitCase()
{
    mCases.push_back(GetCurrentForces());
}

/***********************************************************************************/
/***********************************************************************************/

Matrix ReinforcementDesignUtility::GetUnitCase(const std::size_t Index) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(Index >= mCases.size()) << "There are only " << mCases.size() << " load cases." << std::endl;
    std::size_t size = 0;
    for (const auto& r_points : mCases[Index]) size += r_points.size();
    Matrix result(size, 8);
    std::size_t position = 0;
    for (const auto& r_points : mCases[Index]) for (const auto& r_forces : r_points) noalias(row(result, position++)) = r_forces;
    return result;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcementDesignUtility::AddForces(const Matrix& rForces)
{
    KRATOS_TRY

    auto forces = mCases.empty() ? GetCurrentForces() : mCases[0]; // For the number of points
    std::size_t size = 0;
    for (const auto& r_points : forces) size += r_points.size();
    KRATOS_ERROR_IF(rForces.size1() != size || rForces.size2() != 8) << "The forces must have " << size << " rows and 8 columns." << std::endl;
    std::size_t position = 0;
    for (auto& r_points : forces) for (auto& r_forces : r_points) noalias(r_forces) = row(rForces, position++);
    AddForces(forces);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcementDesignUtility::AddCombinations(const Matrix& rFactors)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(rFactors.size2() != mCases.size()) << "The combinations have " << rFactors.size2() << " factors, and there are " << mCases.size() << " load cases." << std::endl;
    if (mCases.empty()) return;
    for (std::size_t i = 0; i < rFactors.size1(); ++i) {
        auto forces = mCases[0];
        IndexPartition<std::size_t>(forces.size()).for_each([&](const std::size_t Index) {
            for (std::size_t point = 0; point < forces[Index].size(); ++point) {
                forces[Index][point] *= rFactors(i, 0);
                for (std::size_t j = 1; j < mCases.size(); ++j) noalias(forces[Index][point]) += rFactors(i, j) * mCases[j][Index][point];
            }
        });
        AddForces(forces);
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcementDesignUtility::WriteResults() const
{
    const auto it_begin = mrModelPart.ElementsBegin();
    IndexPartition<std::size_t>(mResults.size()).for_each([&](const std::size_t Index) {
        auto& r_element = *(it_begin + Index);
        const auto& r_result = mResults[Index];
        r_element.SetValue(STEEL_AREA_X_TOP, r_result.Values.Areas[0]);
        r_element.SetValue(STEEL_AREA_Y_TOP, r_result.Values.Areas[1]);
        r_element.SetValue(STEEL_AREA_X_BOTTOM, r_result.Values.Areas[2]);
        r_element.SetValue(STEEL_AREA_Y_BOTTOM, r_result.Values.Areas[3]);
        r_element.SetValue(SHEAR_STEEL_RATIO, r_result.Values.ShearSteel);
        r_element.SetValue(REINFORCEMENT_STATUS, r_result.Values.Code);
        r_element.SetValue(REINFORCEMENT_COMBINATION, r_result.Combination);
        r_element.SetValue(REINFORCEMENT_ANGLE, r_result.Values.Angle);
    });
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcementDesignUtility::Clear()
{
    mCases.clear();
    mResults.assign(mrModelPart.NumberOfElements(), ElementResult());
    mNumberOfCombinations = 0;
}

} // namespace Kratos
