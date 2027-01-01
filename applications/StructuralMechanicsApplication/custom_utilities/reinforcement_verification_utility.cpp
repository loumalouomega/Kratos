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

// Project includes
#include "includes/global_variables.h"
#include "utilities/parallel_utilities.h"
#include "custom_utilities/reinforcement_verification_utility.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

ReinforcementVerificationUtility::ReinforcementVerificationUtility(
    ModelPart& rModelPart,
    Parameters ThisParameters)
    : ReinforcementDesignUtility(rModelPart, ThisParameters)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mIsSandwich) << "The verification of the reinforcement only has the method \"facets\"." << std::endl;

    mAreas.reserve(rModelPart.NumberOfElements());
    const std::array<const Variable<double>*, 4> variables{&STEEL_AREA_X_TOP, &STEEL_AREA_Y_TOP, &STEEL_AREA_X_BOTTOM, &STEEL_AREA_Y_BOTTOM};
    for (const auto& r_element : rModelPart.Elements()) {
        array_1d<double, 4> areas;
        for (std::size_t i = 0; i < 4; ++i) {
            const auto& r_variable = *variables[i];
            KRATOS_ERROR_IF_NOT(r_element.Has(r_variable) || r_element.GetProperties().Has(r_variable)) << "The element " << r_element.Id() << " does not have " << r_variable.Name()
                << ", and its properties do not have it either." << std::endl;
            areas[i] = r_element.Has(r_variable) ? r_element.GetValue(r_variable) : r_element.GetProperties()[r_variable];
            KRATOS_ERROR_IF(areas[i] < 0.0) << r_variable.Name() << " is negative in the element " << r_element.Id() << "." << std::endl;
        }
        mAreas.push_back(areas);
        mShearSteel.push_back(r_element.Has(SHEAR_STEEL_RATIO) ? r_element.GetValue(SHEAR_STEEL_RATIO) : r_element.GetProperties().Has(SHEAR_STEEL_RATIO) ? r_element.GetProperties()[SHEAR_STEEL_RATIO] : 0.0);
    }
    mVerifications.resize(mAreas.size());

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

ReinforcementVerificationUtility::Verification ReinforcementVerificationUtility::Verify(
    const ForcesType& rPermanentForces,
    const ForcesType& rForces,
    const array_1d<double, 4>& rAreas,
    const double ShearSteel,
    const ConcreteSectionDesign& rSection) const
{
    // Transverse shear, and the tension of its struts
    Verification result;
    ForcesType permanent_forces = rPermanentForces, forces = rForces;
    Result shear, permanent_shear;
    shear.Areas = permanent_shear.Areas = rAreas;
    AddShear(forces, rSection, shear);
    AddShear(permanent_forces, rSection, permanent_shear);
    result.ShearSteel = shear.ShearSteel;
    if (shear.ShearSteel > ShearSteel * (1.0 + 1.0e-9)) result.Code |= SHEAR_STEEL_TOO_SMALL;
    if (shear.Code & SHEAR_CRUSHING) result.Code |= CRUSHING_BY_SHEAR;

    auto get_facet_forces = [](const ForcesType& rValues, const double c, const double s) {
        return std::array<double, 2>{rValues[0] * c * c + rValues[1] * s * s + 2.0 * rValues[2] * s * c, rValues[3] * c * c + rValues[4] * s * s + 2.0 * rValues[5] * s * c};
    };
    auto calculate = [&](const array_1d<double, 2>& rDirection, const std::size_t Stride) {
        const double c = rDirection[0], s = rDirection[1];
        return rSection.CalculateUtilisation(rAreas[0] * c * c + rAreas[1] * s * s, rAreas[2] * c * c + rAreas[3] * s * s, get_facet_forces(permanent_forces, c, s), get_facet_forces(forces, c, s), Stride);
    };

    // The straight lines give almost an upper bound, so only the facets that can be the worst need the exact value
    std::vector<std::pair<double, std::size_t>> bounds;
    bounds.reserve(mDirections.size());
    for (std::size_t i = 0; i < mDirections.size(); ++i) {
        auto value = calculate(mDirections[i], 25);
        if (!value.second) value = calculate(mDirections[i], 0);
        if (!value.second) {
            result.Code |= PERMANENT_LOAD_OUTSIDE;
            result.Angle = std::atan2(mDirections[i][1], mDirections[i][0]) * 180.0 / Globals::Pi;
            break;
        }
        bounds.emplace_back(value.first, i);
    }
    if (!(result.Code & PERMANENT_LOAD_OUTSIDE)) {
        std::sort(bounds.begin(), bounds.end(), [](const auto& rA, const auto& rB) { return rA.first > rB.first || (rA.first == rB.first && rA.second < rB.second); });
        double largest = -1.0;
        std::size_t worst = 0;
        for (const auto& r_bound : bounds) {
            if (1.001 * r_bound.first <= largest) break; // The curve is not exactly convex where the material that gives the limit changes
            const double value = calculate(mDirections[r_bound.second], 0).first;
            if (value > largest) {
                largest = value;
                worst = r_bound.second;
            }
        }
        result.Margin = 1.0 - largest;
        result.Angle = std::atan2(mDirections[worst][1], mDirections[worst][0]) * 180.0 / Globals::Pi;
    }
    if (IsConcreteCrushed(rForces, rSection)) result.Code |= CRUSHING_OF_CONCRETE;
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

ReinforcementVerificationUtility::Verification ReinforcementVerificationUtility::Verify(
    const ForcesType& rPermanentForces,
    const ForcesType& rForces,
    const array_1d<double, 4>& rAreas,
    const double ShearSteel,
    const double Thickness) const
{
    return Verify(rPermanentForces, rForces, rAreas, ShearSteel, ConcreteSectionDesign(mSectionSettings.Clone(), Thickness, mState));
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcementVerificationUtility::SetCurrentPermanentForces()
{
    mPermanentForces = GetCurrentForces();
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcementVerificationUtility::SetPermanentForces(const Vector& rFactors)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(rFactors.size() != mCases.size()) << "The permanent load has " << rFactors.size() << " factors, and there are " << mCases.size() << " load cases." << std::endl;
    mPermanentForces.clear();
    if (mCases.empty()) return;
    mPermanentForces = mCases[0];
    for (std::size_t index = 0; index < mPermanentForces.size(); ++index) {
        for (std::size_t point = 0; point < mPermanentForces[index].size(); ++point) {
            mPermanentForces[index][point] *= rFactors[0];
            for (std::size_t j = 1; j < mCases.size(); ++j) noalias(mPermanentForces[index][point]) += rFactors[j] * mCases[j][index][point];
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcementVerificationUtility::AddForces(const std::vector<std::vector<ForcesType>>& rForces)
{
    KRATOS_TRY

    const auto it_begin = mrModelPart.ElementsBegin();
    const int combination = mNumberOfCombinations++;
    const ForcesType zero = ZeroVector(8);
    IndexPartition<std::size_t>(rForces.size()).for_each([&](const std::size_t Index) {
        const auto& r_section = mSections.at(GetThickness(*(it_begin + Index)));
        auto& r_result = mVerifications[Index];
        for (std::size_t point = 0; point < rForces[Index].size(); ++point) {
            const auto& r_forces = rForces[Index][point];
            KRATOS_ERROR_IF_NOT(std::isfinite(norm_2(r_forces))) << "The forces of the element " << (it_begin + Index)->Id() << " are not finite." << std::endl;
            const auto values = Verify(mPermanentForces.empty() ? zero : mPermanentForces[Index][point], r_forces, mAreas[Index], mShearSteel[Index], r_section);
            r_result.Values.Code |= values.Code;
            if (values.Code & PERMANENT_LOAD_OUTSIDE) continue;
            if (values.Margin < r_result.Values.Margin || r_result.Combination < 0) {
                r_result.Values.Margin = values.Margin;
                r_result.Values.Angle = values.Angle;
                r_result.Combination = combination;
            }
        }
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcementVerificationUtility::WriteResults() const
{
    const auto it_begin = mrModelPart.ElementsBegin();
    IndexPartition<std::size_t>(mVerifications.size()).for_each([&](const std::size_t Index) {
        auto& r_element = *(it_begin + Index);
        const auto& r_result = mVerifications[Index];
        r_element.SetValue(REINFORCEMENT_MARGIN, r_result.Combination < 0 ? 0.0 : r_result.Values.Margin);
        r_element.SetValue(REINFORCEMENT_STATUS, r_result.Values.Code);
        r_element.SetValue(REINFORCEMENT_COMBINATION, r_result.Combination);
        r_element.SetValue(REINFORCEMENT_ANGLE, r_result.Values.Angle);
    });
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcementVerificationUtility::Clear()
{
    ReinforcementDesignUtility::Clear();
    mPermanentForces.clear();
    mVerifications.assign(mAreas.size(), ElementVerification());
}

} // namespace Kratos
