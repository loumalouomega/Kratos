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

// Project includes
#include "includes/global_variables.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"
#include "custom_utilities/concrete_section_interaction.h"

namespace Kratos
{

namespace
{
constexpr std::size_t NumberOfSurfaceCoordinates = 101; // The limits of the parts of CalculateLimitStrains are in it
}

Parameters ConcreteSectionInteraction::GetDefaultParameters()
{
    Parameters defaults(R"({
        "section"              : {},
        "steel_properties_ids" : [],
        "materials"            : {},
        "number_of_angles"     : 72
    })");
    return defaults;
}

/***********************************************************************************/
/***********************************************************************************/

ConcreteSectionInteraction::ConcreteSectionInteraction(
    Parameters Settings,
    const ConcreteSectionDesign::LimitState State)
    : mMaterials([&Settings]() {
          Settings.ValidateAndAssignDefaults(GetDefaultParameters());
          return Settings["materials"].Clone(); }(), 1.0, State)
{
    KRATOS_TRY

    const Parameters section_settings = Settings["section"].Clone();
    const FiberSection section(Settings["section"].Clone());
    const Vector steel_ids = Settings["steel_properties_ids"].GetVector();
    KRATOS_ERROR_IF(steel_ids.size() == 0) << "\"steel_properties_ids\" needs the identifiers of the materials of the bars." << std::endl;
    for (const auto& r_fiber : section.GetFibers()) {
        const double id = section.GetMaterials()[r_fiber.Material];
        const bool is_steel = std::find(steel_ids.begin(), steel_ids.end(), id) != steel_ids.end();
        (is_steel ? mSteel : mConcrete).push_back({r_fiber.Y, r_fiber.Z, r_fiber.Area});
    }
    KRATOS_ERROR_IF(mSteel.empty() || mConcrete.empty()) << "The section needs fibres of concrete and of steel." << std::endl;

    // Corners of the concrete
    auto add_corner = [this](const double Y, const double Z) {
        array_1d<double, 2> corner;
        corner[0] = Y;
        corner[1] = Z;
        mCorners.push_back(corner);
    };
    if (section_settings.Has("patches")) {
        for (const auto& r_patch : section_settings["patches"]) {
            const std::string type = r_patch["type"].GetString();
            if (type == "rectangle") {
                for (const double y : r_patch["y"].GetVector()) for (const double z : r_patch["z"].GetVector()) add_corner(y, z);
            } else if (type == "quadrilateral") {
                for (const auto& r_point : r_patch["points"]) add_corner(r_point[0].GetDouble(), r_point[1].GetDouble());
            } else {
                const Vector center = r_patch.Has("center") ? r_patch["center"].GetVector() : ZeroVector(2);
                const double radius = r_patch["radius"].GetDouble();
                for (std::size_t i = 0; i < 360; ++i) add_corner(center[0] + radius * std::cos(i * Globals::Pi / 180.0), center[1] + radius * std::sin(i * Globals::Pi / 180.0));
            }
        }
    }
    for (const auto& r_fiber : mConcrete) if (r_fiber.Area > 0.0) add_corner(r_fiber.Y, r_fiber.Z);

    const int number_of_angles = Settings["number_of_angles"].GetInt();
    KRATOS_ERROR_IF(number_of_angles < 8 || number_of_angles % 4 != 0) << "\"number_of_angles\" must be a multiple of 4, and at least 8." << std::endl;
    mAngles.resize(number_of_angles);
    for (int i = 0; i < number_of_angles; ++i) mAngles[i] = 2.0 * Globals::Pi * i / number_of_angles;
    mSurface.resize(mAngles.size() * NumberOfSurfaceCoordinates);
    IndexPartition<std::size_t>(mSurface.size()).for_each([this](const std::size_t Index) {
        mSurface[Index] = CalculateForces(mAngles[Index / NumberOfSurfaceCoordinates], static_cast<double>(Index % NumberOfSurfaceCoordinates) / (NumberOfSurfaceCoordinates - 1));
    });
    // The pure tension and compression do not depend on the angle, so the surface is closed without errors of rounding
    for (std::size_t i = 1; i < mAngles.size(); ++i) {
        mSurface[i * NumberOfSurfaceCoordinates] = mSurface[0];
        mSurface[(i + 1) * NumberOfSurfaceCoordinates - 1] = mSurface[NumberOfSurfaceCoordinates - 1];
    }
    for (std::size_t i = 0; i < 3; ++i) {
        mScale[i] = 0.0;
        for (const auto& r_forces : mSurface) mScale[i] = std::max(mScale[i], std::abs(r_forces[i]));
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

ConcreteSectionInteraction::ForcesType ConcreteSectionInteraction::CalculateForces(
    const double Angle,
    const double Coordinate) const
{
    const double c = std::cos(Angle), s = std::sin(Angle);
    double compressed_face = std::numeric_limits<double>::lowest(), other_face = std::numeric_limits<double>::max(), farthest_bar = std::numeric_limits<double>::max();
    for (const auto& r_corner : mCorners) {
        const double position = r_corner[0] * c + r_corner[1] * s;
        compressed_face = std::max(compressed_face, position);
        other_face = std::min(other_face, position);
    }
    for (const auto& r_fiber : mSteel) farthest_bar = std::min(farthest_bar, r_fiber.Y * c + r_fiber.Z * s);

    const auto [compressed, curvature] = mMaterials.CalculateLimitStrains(Coordinate, compressed_face - other_face, compressed_face - farthest_bar);
    const double strain_at_origin = compressed + curvature * compressed_face;
    ForcesType forces = ZeroVector(3);
    auto add = [&](const Fiber& rFiber, const double Stress) {
        forces[0] += Stress * rFiber.Area;
        forces[1] += Stress * rFiber.Area * rFiber.Z;
        forces[2] -= Stress * rFiber.Area * rFiber.Y;
    };
    for (const auto& r_fiber : mConcrete) add(r_fiber, mMaterials.ConcreteStress(strain_at_origin - curvature * (r_fiber.Y * c + r_fiber.Z * s)));
    for (const auto& r_fiber : mSteel) add(r_fiber, mMaterials.SteelStress(strain_at_origin - curvature * (r_fiber.Y * c + r_fiber.Z * s)));
    return forces;
}

/***********************************************************************************/
/***********************************************************************************/

ConcreteSectionInteraction::Utilisation ConcreteSectionInteraction::CalculateUtilisation(
    const ForcesType& rPermanentLoad,
    const ForcesType& rLoad,
    const bool Refine) const
{
    // Two directions perpendicular to the path, in forces without dimensions
    ForcesType path;
    for (std::size_t i = 0; i < 3; ++i) path[i] = (rLoad[i] - rPermanentLoad[i]) / mScale[i];
    const double length = norm_2(path);
    const bool is_still = length < 1.0e-12;
    if (is_still) {
        path[0] = 1.0;
        path[1] = path[2] = 0.0;
    }
    ForcesType direction = path / norm_2(path), normal_1, normal_2, auxiliary = ZeroVector(3);
    auxiliary[std::abs(direction[0]) < 0.6 ? 0 : 1] = 1.0;
    MathUtils<double>::UnitCrossProduct(normal_1, direction, auxiliary);
    MathUtils<double>::CrossProduct(normal_2, direction, normal_1);

    // Coordinates in the two perpendicular directions, and along the path
    auto project = [&](const ForcesType& rForces) {
        ForcesType relative, result;
        for (std::size_t i = 0; i < 3; ++i) relative[i] = (rForces[i] - rPermanentLoad[i]) / mScale[i];
        result[0] = inner_prod(relative, normal_1);
        result[1] = inner_prod(relative, normal_2);
        result[2] = inner_prod(relative, direction);
        return result;
    };
    // Position along the path where it meets a triangle, or a negative number. A path through a side or a corner of several triangles has to meet only one, and the loads in the axes of a
    // symmetric section do it. Then the path is moved an infinitesimal distance, always the same one (H. Edelsbrunner, E. P. Mucke, ACM Transactions on Graphics 9 (1990) 66-104)
    auto intersect = [](const ForcesType& rA, const ForcesType& rB, const ForcesType& rC) {
        auto side = [](const ForcesType& rP, const ForcesType& rQ) { return rP[0] * rQ[1] - rP[1] * rQ[0]; };
        auto is_positive = [](const double Side, const ForcesType& rP, const ForcesType& rQ) {
            if (Side != 0.0) return Side > 0.0;
            return rP[0] != rQ[0] ? rP[0] < rQ[0] : rP[1] > rQ[1];
        };
        const double a = side(rB, rC), b = side(rC, rA), c = side(rA, rB);
        const bool sign = is_positive(a, rB, rC);
        if (sign != is_positive(b, rC, rA) || sign != is_positive(c, rA, rB)) return -1.0;
        const double sum = a + b + c;
        return sum != 0.0 ? (a * rA[2] + b * rB[2] + c * rC[2]) / sum : -1.0;
    };

    Utilisation result;
    const std::size_t n = mAngles.size(), m = NumberOfSurfaceCoordinates;
    std::vector<ForcesType> points(mSurface.size());
    std::transform(mSurface.begin(), mSurface.end(), points.begin(), project);
    std::size_t number_of_crossings = 0;
    double distance = std::numeric_limits<double>::max();
    std::array<double, 2> cell{0.0, 0.0}; // Angle and coordinate of the corner of the cell
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j + 1 < m; ++j) {
            const auto& r_a = points[i * m + j];
            const auto& r_b = points[((i + 1) % n) * m + j];
            const auto& r_c = points[((i + 1) % n) * m + j + 1];
            const auto& r_d = points[i * m + j + 1];
            for (const double crossing : {intersect(r_a, r_b, r_c), intersect(r_a, r_c, r_d)}) {
                if (crossing <= 0.0) continue;
                ++number_of_crossings;
                if (crossing < distance) {
                    distance = crossing;
                    cell = {mAngles[i], static_cast<double>(j) / (m - 1)};
                }
            }
        }
    }
    result.IsInside = number_of_crossings % 2 == 1;
    if (!result.IsInside) return result;
    result.Angle = cell[0] * 180.0 / Globals::Pi;
    if (is_still) return result;

    // The exact point of the surface, with Newton from the centre of the cell. In the pure tension and compression the angle has no effect, and the corner is already exact
    if (Refine) {
        const double angle_size = 2.0 * Globals::Pi / n, coordinate_size = 1.0 / (m - 1);
        double angle = cell[0] + 0.5 * angle_size, coordinate = cell[1] + 0.5 * coordinate_size;
        auto point = project(CalculateForces(angle, coordinate));
        for (std::size_t iteration = 0; iteration < 30; ++iteration) {
            const double error = std::hypot(point[0], point[1]);
            if (error < 1.0e-11) break;
            const double angle_step = 1.0e-4 * angle_size, coordinate_step = (coordinate > 0.5 ? -1.0e-4 : 1.0e-4) * coordinate_size;
            const ForcesType da = (project(CalculateForces(angle + angle_step, coordinate)) - point) / angle_step;
            const ForcesType dc = (project(CalculateForces(angle, coordinate + coordinate_step)) - point) / coordinate_step;
            const double determinant = da[0] * dc[1] - da[1] * dc[0];
            if (determinant == 0.0) break;
            const double angle_change = std::clamp(-(point[0] * dc[1] - point[1] * dc[0]) / determinant, -angle_size, angle_size);
            const double coordinate_change = std::clamp(-(da[0] * point[1] - da[1] * point[0]) / determinant, -3.0 * coordinate_size, 3.0 * coordinate_size);
            double factor = 1.0;
            ForcesType new_point = point;
            for (; factor > 1.0e-3; factor *= 0.5) {
                new_point = project(CalculateForces(angle + factor * angle_change, std::clamp(coordinate + factor * coordinate_change, 0.0, 1.0)));
                if (std::hypot(new_point[0], new_point[1]) < error) break;
            }
            if (factor <= 1.0e-3) break;
            angle += factor * angle_change;
            coordinate = std::clamp(coordinate + factor * coordinate_change, 0.0, 1.0);
            point = new_point;
        }
        // The flat cells are close to the surface, so another solution is not accepted
        if (std::hypot(point[0], point[1]) < 1.0e-8 && std::abs(point[2] / distance - 1.0) < 0.05) {
            distance = point[2];
            cell[0] = angle;
        }
    }
    result.Value = length / distance;
    result.Angle = cell[0] * 180.0 / Globals::Pi;
    return result;
}

} // namespace Kratos
