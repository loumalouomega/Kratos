//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: ConstitutiveLawsApplication/license.txt
//

// System includes
#include <algorithm>
#include <cmath>
#include <limits>

// Project includes
#include "includes/global_variables.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"
#include "custom_utilities/material_stability_utility.h"
#include "constitutive_laws_application_variables.h"

namespace Kratos
{

namespace
{

/// det(n . D . n)
double CalculateAcousticDeterminant(
    const Matrix& rTangent,
    const array_1d<double, 3>& rN)
{
    const std::size_t size = rTangent.size1();
    if (size == 6) {
        BoundedMatrix<double, 6, 3> operator_matrix = ZeroMatrix(6, 3);
        operator_matrix(0, 0) = operator_matrix(3, 1) = operator_matrix(5, 2) = rN[0];
        operator_matrix(1, 1) = operator_matrix(3, 0) = operator_matrix(4, 2) = rN[1];
        operator_matrix(2, 2) = operator_matrix(4, 1) = operator_matrix(5, 0) = rN[2];
        const BoundedMatrix<double, 6, 3> product = prod(rTangent, operator_matrix);
        const BoundedMatrix<double, 3, 3> acoustic = prod(trans(operator_matrix), product);
        return MathUtils<double>::Det3(acoustic);
    }
    const std::size_t shear = size - 1;
    const double x = rN[0], y = rN[1];
    const double a = x * (rTangent(0, 0) * x + rTangent(0, shear) * y) + y * (rTangent(shear, 0) * x + rTangent(shear, shear) * y);
    const double b = x * (rTangent(0, 1) * y + rTangent(0, shear) * x) + y * (rTangent(shear, 1) * y + rTangent(shear, shear) * x);
    const double c = y * (rTangent(1, 0) * x + rTangent(1, shear) * y) + x * (rTangent(shear, 0) * x + rTangent(shear, shear) * y);
    const double d = y * (rTangent(1, 1) * y + rTangent(1, shear) * x) + x * (rTangent(shear, 1) * y + rTangent(shear, shear) * x);
    return a * d - b * c;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

MaterialStabilityUtility::Localization MaterialStabilityUtility::CalculateLocalization(
    const Matrix& rTangent,
    const Matrix& rReference)
{
    KRATOS_TRY

    const std::size_t size = rTangent.size1();
    KRATOS_ERROR_IF(size != 3 && size != 4 && size != 6) << "The localization indicator needs a matrix of 3, 4 or 6 components, and it has " << size << "." << std::endl;
    KRATOS_ERROR_IF(rTangent.size2() != size || rReference.size1() != size || rReference.size2() != size) << "The matrices of the localization indicator have different sizes." << std::endl;

    auto get_direction = [size](const double Polar, const double Azimuth) {
        array_1d<double, 3> n;
        n[0] = std::cos(Polar) * std::cos(Azimuth);
        n[1] = std::cos(Polar) * std::sin(Azimuth);
        n[2] = size == 6 ? std::sin(Polar) : 0.0;
        return n;
    };
    auto evaluate = [&](const double Polar, const double Azimuth) {
        const auto n = get_direction(Polar, Azimuth);
        return CalculateAcousticDeterminant(rTangent, n) / CalculateAcousticDeterminant(rReference, n);
    };

    // Opposite normals are the same. Coarse grid, with the three best points far from each other
    struct Point { double Value, Polar, Azimuth; };
    const double step = (size == 6 ? 7.5 : 3.0) * Globals::Pi / 180.0;
    const std::size_t number_of_azimuths = std::lround(Globals::Pi / step);
    const std::size_t number_of_polars = size == 6 ? std::lround(0.5 * Globals::Pi / step) : 0;
    std::vector<Point> points;
    for (std::size_t i = 0; i <= 2 * number_of_polars; ++i) {
        const double polar = (static_cast<double>(i) - number_of_polars) * step;
        for (std::size_t j = 0; j < number_of_azimuths; ++j) points.push_back({evaluate(polar, j * step), polar, j * step});
    }
    std::sort(points.begin(), points.end(), [](const Point& rA, const Point& rB) { return rA.Value < rB.Value; });
    std::vector<Point> seeds;
    for (const auto& r_point : points) {
        const auto n = get_direction(r_point.Polar, r_point.Azimuth);
        const bool is_new = std::all_of(seeds.begin(), seeds.end(), [&](const Point& rSeed) { return std::abs(inner_prod(n, get_direction(rSeed.Polar, rSeed.Azimuth))) < 0.9; });
        if (is_new) seeds.push_back(r_point);
        if (seeds.size() == 3) break;
    }

    // Search around each one with smaller and smaller steps. The function is smooth, so the error of the value is the square of the one of the angle
    Point best = seeds[0];
    for (auto point : seeds) {
        for (double increment = 0.5 * step; increment > 1.0e-7; ) {
            Point candidate = point;
            for (int i = (size == 6 ? -1 : 0); i <= (size == 6 ? 1 : 0); ++i) {
                for (int j = -1; j <= 1; ++j) {
                    const double polar = point.Polar + i * increment;
                    // The circles are smaller near the pole
                    const double azimuth = point.Azimuth + j * increment / std::max(std::abs(std::cos(point.Polar)), 1.0e-2);
                    const double value = evaluate(polar, azimuth);
                    if (value < candidate.Value) candidate = {value, polar, azimuth};
                }
            }
            if (candidate.Value < point.Value) point = candidate;
            else increment *= 0.5;
        }
        if (point.Value < best.Value) best = point;
    }
    return {best.Value, get_direction(best.Polar, best.Azimuth)};

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

double MaterialStabilityUtility::CalculateStressPathIndicator(
    const Vector& rOldStress,
    const Vector& rNewStress)
{
    if (rOldStress.size() != rNewStress.size()) return 0.0;
    const std::size_t normal_components = rNewStress.size() == 3 ? 2 : 3;
    double product = 0.0, norm_stress = 0.0, norm_increment = 0.0, norm_new = 0.0;
    for (std::size_t i = 0; i < rNewStress.size(); ++i) {
        const double weight = i < normal_components ? 1.0 : 2.0;
        const double increment = rNewStress[i] - rOldStress[i];
        product += weight * rOldStress[i] * increment;
        norm_stress += weight * rOldStress[i] * rOldStress[i];
        norm_increment += weight * increment * increment;
        norm_new += weight * rNewStress[i] * rNewStress[i];
    }
    norm_stress = std::sqrt(norm_stress);
    norm_increment = std::sqrt(norm_increment);
    const double tolerance = 1.0e-9 * std::sqrt(norm_new);
    if (norm_stress <= tolerance || norm_increment <= 1.0e-9 * norm_stress || norm_increment <= tolerance) return 0.0;
    return 1.0 - product / (norm_stress * norm_increment);
}

/***********************************************************************************/
/***********************************************************************************/

void MaterialStabilityUtility::Initialize()
{
    KRATOS_TRY

    const auto& r_process_info = mrModelPart.GetProcessInfo();
    const auto it_begin = mrModelPart.ElementsBegin();
    mData.assign(mrModelPart.NumberOfElements(), {});
    IndexPartition<std::size_t>(mData.size()).for_each([&](const std::size_t Index) {
        auto& r_element = *(it_begin + Index);
        std::vector<Matrix> tangents;
        std::vector<Vector> stresses;
        r_element.CalculateOnIntegrationPoints(CONSTITUTIVE_MATRIX, tangents, r_process_info);
        r_element.CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, stresses, r_process_info);
        auto& r_data = mData[Index];
        r_data.resize(std::max(tangents.size(), stresses.size()));
        for (std::size_t i = 0; i < tangents.size(); ++i) {
            const std::size_t size = tangents[i].size1();
            if (size == 3 || size == 4 || size == 6) r_data[i].InitialTangent = tangents[i];
        }
        for (std::size_t i = 0; i < stresses.size(); ++i) r_data[i].Stress = stresses[i];
        r_element.SetValue(LOCALIZATION_INDICATOR, 1.0);
        r_element.SetValue(LOCALIZATION_DIRECTION, ZeroVector(3));
        r_element.SetValue(STRESS_PATH_INDICATOR, 0.0);
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void MaterialStabilityUtility::Update()
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mData.size() != mrModelPart.NumberOfElements()) << "MaterialStabilityUtility needs Initialize, and the same elements in all the steps." << std::endl;
    const auto& r_process_info = mrModelPart.GetProcessInfo();
    const auto it_begin = mrModelPart.ElementsBegin();
    IndexPartition<std::size_t>(mData.size()).for_each([&](const std::size_t Index) {
        auto& r_element = *(it_begin + Index);
        auto& r_data = mData[Index];
        if (!r_element.IsActive() || r_data.empty()) return;
        std::vector<Matrix> tangents;
        std::vector<Vector> stresses;
        r_element.CalculateOnIntegrationPoints(CONSTITUTIVE_MATRIX, tangents, r_process_info);
        r_element.CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, stresses, r_process_info);

        Localization worst{std::numeric_limits<double>::max(), ZeroVector(3)};
        for (std::size_t i = 0; i < std::min(tangents.size(), r_data.size()); ++i) {
            if (r_data[i].InitialTangent.size1() == 0 || r_data[i].InitialTangent.size1() != tangents[i].size1()) continue;
            const auto point = CalculateLocalization(tangents[i], r_data[i].InitialTangent);
            if (point.Value < worst.Value) worst = point;
        }
        if (worst.Value < std::numeric_limits<double>::max()) {
            r_element.SetValue(LOCALIZATION_INDICATOR, worst.Value);
            r_element.SetValue(LOCALIZATION_DIRECTION, worst.Direction);
        }

        double path = r_element.GetValue(STRESS_PATH_INDICATOR);
        for (std::size_t i = 0; i < std::min(stresses.size(), r_data.size()); ++i) {
            path = std::max(path, CalculateStressPathIndicator(r_data[i].Stress, stresses[i]));
            r_data[i].Stress = stresses[i];
        }
        r_element.SetValue(STRESS_PATH_INDICATOR, path);
    });

    KRATOS_CATCH("")
}

} // namespace Kratos
