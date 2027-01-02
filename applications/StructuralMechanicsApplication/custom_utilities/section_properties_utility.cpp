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
#include <unordered_map>

// Project includes
#include "includes/variables.h"
#include "linear_solvers/skyline_lu_factorization_solver.h"
#include "spaces/ublas_space.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "custom_utilities/section_properties_utility.h"

namespace Kratos
{

SectionPropertiesUtility::SectionPropertiesUtility(
    ModelPart& rModelPart,
    const double ReferenceYoungModulus,
    const double ReferencePoissonRatio)
    : mrModelPart(rModelPart),
      mReferenceYoungModulus(ReferenceYoungModulus),
      mReferencePoissonRatio(ReferencePoissonRatio)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(rModelPart.IsDistributed()) << "The SectionPropertiesUtility does not work with MPI." << std::endl;
    KRATOS_ERROR_IF(rModelPart.NumberOfElements() == 0) << "The model part of the section " << rModelPart.FullName() << " does not have elements." << std::endl;
    Calculate();

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<SectionPropertiesUtility::Point> SectionPropertiesUtility::CalculatePoints() const
{
    KRATOS_TRY

    std::unordered_map<std::size_t, std::size_t> indices;
    for (const auto& r_node : mrModelPart.Nodes()) indices.emplace(r_node.Id(), indices.size());

    std::vector<Point> points;
    for (const auto& r_element : mrModelPart.Elements()) {
        const auto& r_geometry = r_element.GetGeometry();
        KRATOS_ERROR_IF(r_geometry.LocalSpaceDimension() != 2) << "The element " << r_element.Id() << " of the section is not a surface." << std::endl;
        Point point;
        point.ElasticFactor = point.ShearFactor = 1.0;
        point.Density = 0.0;
        point.PropertiesId = r_element.GetProperties().Id();
        const auto& r_properties = r_element.GetProperties();
        if (r_properties.Has(DENSITY)) point.Density = r_properties[DENSITY];
        if (mReferenceYoungModulus > 0.0) {
            KRATOS_ERROR_IF_NOT(r_properties.Has(YOUNG_MODULUS) && r_properties.Has(POISSON_RATIO)) << "The properties " << r_properties.Id() << " of the section do not have YOUNG_MODULUS and POISSON_RATIO." << std::endl;
            point.ElasticFactor = r_properties[YOUNG_MODULUS] / mReferenceYoungModulus;
            point.ShearFactor = point.ElasticFactor * (1.0 + mReferencePoissonRatio) / (1.0 + r_properties[POISSON_RATIO]);
        }
        for (const auto& r_node : r_geometry) point.Indices.push_back(indices.at(r_node.Id()));

        // The products of the functions of second order need more points than the default ones
        const auto method = GeometryData::IntegrationMethod::GI_GAUSS_4;
        KRATOS_ERROR_IF_NOT(r_geometry.HasIntegrationMethod(method)) << "The geometry of the element " << r_element.Id() << " of the section does not have the integration GI_GAUSS_4." << std::endl;
        const auto& r_integration_points = r_geometry.IntegrationPoints(method);
        const Matrix& r_N = r_geometry.ShapeFunctionsValues(method);
        const std::size_t number_of_nodes = r_geometry.size();
        Matrix coordinates(number_of_nodes, 2);
        for (std::size_t i = 0; i < number_of_nodes; ++i) for (std::size_t j = 0; j < 2; ++j) coordinates(i, j) = r_geometry[i].GetInitialPosition()[j];
        for (std::size_t g = 0; g < r_integration_points.size(); ++g) {
            const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(g, method);
            const Matrix jacobian = prod(trans(coordinates), r_DN_De);
            const double determinant = jacobian(0, 0) * jacobian(1, 1) - jacobian(0, 1) * jacobian(1, 0);
            KRATOS_ERROR_IF(determinant == 0.0) << "The element " << r_element.Id() << " of the section does not have area." << std::endl;
            Matrix inverse(2, 2);
            inverse(0, 0) = jacobian(1, 1) / determinant;
            inverse(0, 1) = -jacobian(0, 1) / determinant;
            inverse(1, 0) = -jacobian(1, 0) / determinant;
            inverse(1, 1) = jacobian(0, 0) / determinant;
            point.N = row(r_N, g);
            point.DN = prod(r_DN_De, inverse);
            point.Y = inner_prod(point.N, column(coordinates, 0));
            point.Z = inner_prod(point.N, column(coordinates, 1));
            point.Weight = r_integration_points[g].Weight() * std::abs(determinant);
            points.push_back(point);
        }
    }
    return points;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void SectionPropertiesUtility::Calculate()
{
    KRATOS_TRY

    using SparseSpaceType = UblasSpace<double, CompressedMatrix, Vector>;
    using LocalSpaceType = UblasSpace<double, Matrix, Vector>;

    auto points = CalculatePoints();
    const std::size_t size = mrModelPart.NumberOfNodes();

    for (const auto& r_point : points) {
        const double weight = r_point.Weight * r_point.ElasticFactor;
        mResults.Area += weight;
        mResults.ShearAreaSum += r_point.Weight * r_point.ShearFactor;
        mResults.Mass += r_point.Weight * r_point.Density;
        mResults.Centroid[0] += weight * r_point.Y;
        mResults.Centroid[1] += weight * r_point.Z;
    }
    mResults.Centroid /= mResults.Area;
    for (auto& r_point : points) {
        const double weight = r_point.Weight * r_point.ElasticFactor;
        r_point.Y -= mResults.Centroid[0];
        r_point.Z -= mResults.Centroid[1];
        mResults.Iyy += weight * r_point.Z * r_point.Z;
        mResults.Izz += weight * r_point.Y * r_point.Y;
        mResults.Iyz += weight * r_point.Y * r_point.Z;
    }
    const double Iyy = mResults.Iyy, Izz = mResults.Izz, Iyz = mResults.Iyz;
    const double determinant = Iyy * Izz - Iyz * Iyz;
    KRATOS_ERROR_IF(determinant <= 0.0) << "The inertia of the section is not positive." << std::endl;
    const double radius = std::sqrt(0.25 * (Iyy - Izz) * (Iyy - Izz) + Iyz * Iyz);
    mResults.LargestInertia = 0.5 * (Iyy + Izz) + radius;
    mResults.SmallestInertia = 0.5 * (Iyy + Izz) - radius;
    mResults.PrincipalAngle = radius > 1.0e-12 * (Iyy + Izz) ? 0.5 * std::atan2(-2.0 * Iyz, Iyy - Izz) : 0.0;

    // Warping, and the functions of the unit shear forces
    std::vector<std::unordered_map<std::size_t, double>> rows(size);
    std::array<Vector, 3> right_hand_sides;
    for (auto& r_vector : right_hand_sides) r_vector = ZeroVector(size);
    for (const auto& r_point : points) {
        const double elastic_weight = r_point.Weight * r_point.ElasticFactor;
        const double shear_weight = r_point.Weight * r_point.ShearFactor;
        // Derivatives of the bending stress along the beam for unit shear forces: the integral of their product by y and z is (1, 0) and (0, 1)
        const double stress_y = (Iyy * r_point.Y - Iyz * r_point.Z) / determinant;
        const double stress_z = (Izz * r_point.Z - Iyz * r_point.Y) / determinant;
        for (std::size_t i = 0; i < r_point.Indices.size(); ++i) {
            const std::size_t index = r_point.Indices[i];
            right_hand_sides[0][index] += shear_weight * (r_point.DN(i, 0) * r_point.Z - r_point.DN(i, 1) * r_point.Y);
            right_hand_sides[1][index] += elastic_weight * r_point.N[i] * stress_y;
            right_hand_sides[2][index] += elastic_weight * r_point.N[i] * stress_z;
            for (std::size_t j = 0; j < r_point.Indices.size(); ++j) {
                rows[index][r_point.Indices[j]] += shear_weight * (r_point.DN(i, 0) * r_point.DN(j, 0) + r_point.DN(i, 1) * r_point.DN(j, 1));
            }
        }
    }
    // The functions have an arbitrary constant, so the first node is fixed
    std::size_t number_of_values = 0;
    for (std::size_t i = 0; i < size; ++i) {
        KRATOS_ERROR_IF(rows[i].empty()) << "The node " << (mrModelPart.NodesBegin() + i)->Id() << " of the section does not belong to any element." << std::endl;
        if (i == 0) {
            rows[i] = {{0, 1.0}};
            for (auto& r_vector : right_hand_sides) r_vector[0] = 0.0;
        } else {
            rows[i].erase(0);
        }
        number_of_values += rows[i].size();
    }
    CompressedMatrix matrix(size, size, number_of_values);
    std::vector<std::pair<std::size_t, double>> ordered;
    for (std::size_t i = 0; i < size; ++i) {
        ordered.assign(rows[i].begin(), rows[i].end());
        std::sort(ordered.begin(), ordered.end());
        for (const auto& r_entry : ordered) matrix.push_back(i, r_entry.first, r_entry.second);
    }
    std::array<Vector, 3> functions;
    SkylineLUFactorizationSolver<SparseSpaceType, LocalSpaceType> solver;
    for (std::size_t k = 0; k < 3; ++k) {
        functions[k] = ZeroVector(size);
        CompressedMatrix copy(matrix);
        solver.Solve(copy, functions[k], right_hand_sides[k]);
    }

    // Torsion constant, shear centre and shear areas
    double warping_integral = 0.0, warping_y = 0.0, warping_z = 0.0, flexibility_y = 0.0, flexibility_z = 0.0;
    for (const auto& r_point : points) {
        const double elastic_weight = r_point.Weight * r_point.ElasticFactor;
        const double shear_weight = r_point.Weight * r_point.ShearFactor;
        std::array<double, 3> values{};
        BoundedMatrix<double, 3, 2> derivatives = ZeroMatrix(3, 2);
        for (std::size_t k = 0; k < 3; ++k) for (std::size_t i = 0; i < r_point.Indices.size(); ++i) {
            const double value = functions[k][r_point.Indices[i]];
            values[k] += r_point.N[i] * value;
            derivatives(k, 0) += r_point.DN(i, 0) * value;
            derivatives(k, 1) += r_point.DN(i, 1) * value;
        }
        mResults.TorsionConstant += shear_weight * (r_point.Y * r_point.Y + r_point.Z * r_point.Z + r_point.Y * derivatives(0, 1) - r_point.Z * derivatives(0, 0));
        warping_integral += elastic_weight * values[0];
        warping_y += elastic_weight * values[0] * r_point.Y;
        warping_z += elastic_weight * values[0] * r_point.Z;
        flexibility_y += shear_weight * (derivatives(1, 0) * derivatives(1, 0) + derivatives(1, 1) * derivatives(1, 1));
        flexibility_z += shear_weight * (derivatives(2, 0) * derivatives(2, 0) + derivatives(2, 1) * derivatives(2, 1));
        mResults.ShearCoupling += shear_weight * (derivatives(1, 0) * derivatives(2, 0) + derivatives(1, 1) * derivatives(2, 1));
    }
    mResults.ShearAreaY = 1.0 / flexibility_y;
    mResults.ShearAreaZ = 1.0 / flexibility_z;
    // The warping around the shear centre, w - z_s y + y_s z, has no bending moments
    const double center_y = (warping_y * Iyz - warping_z * Izz) / determinant;
    const double center_z = (warping_y * Iyy - warping_z * Iyz) / determinant;
    mResults.ShearCenter[0] = mResults.Centroid[0] + center_y;
    mResults.ShearCenter[1] = mResults.Centroid[1] + center_z;
    mWarping.resize(size, false);
    for (std::size_t i = 0; i < size; ++i) {
        const auto& r_position = (mrModelPart.NodesBegin() + i)->GetInitialPosition();
        mWarping[i] = functions[0][i] - warping_integral / mResults.Area - center_z * (r_position[0] - mResults.Centroid[0]) + center_y * (r_position[1] - mResults.Centroid[1]);
    }
    for (const auto& r_point : points) {
        double value = 0.0;
        for (std::size_t i = 0; i < r_point.Indices.size(); ++i) value += r_point.N[i] * mWarping[r_point.Indices[i]];
        const double weight = r_point.Weight * r_point.ElasticFactor, square = r_point.Y * r_point.Y + r_point.Z * r_point.Z;
        mResults.WarpingConstant += weight * value * value;
        mResults.WagnerCoefficientY += weight * r_point.Z * square / Iyy;
        mResults.WagnerCoefficientZ += weight * r_point.Y * square / Izz;
    }
    mResults.WagnerCoefficientY -= 2.0 * center_z;
    mResults.WagnerCoefficientZ -= 2.0 * center_y;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix SectionPropertiesUtility::GetFibers(const int Order, const bool WithWarping) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(Order < 1 || Order > 5) << "The order of the fibres must be between 1 and 5." << std::endl;
    const auto method = static_cast<GeometryData::IntegrationMethod>(Order - 1);
    std::vector<array_1d<double, 5>> fibers;
    std::unordered_map<std::size_t, std::size_t> indices;
    for (const auto& r_node : mrModelPart.Nodes()) indices.emplace(r_node.Id(), indices.size());
    Vector jacobians;
    array_1d<double, 3> coordinates;
    for (const auto& r_element : mrModelPart.Elements()) {
        const auto& r_geometry = r_element.GetGeometry();
        const auto& r_points = r_geometry.IntegrationPoints(method);
        r_geometry.DeterminantOfJacobian(jacobians, method);
        for (std::size_t g = 0; g < r_points.size(); ++g) {
            r_geometry.GlobalCoordinates(coordinates, r_points[g].Coordinates());
            array_1d<double, 5> fiber;
            fiber[0] = coordinates[0] - mResults.Centroid[0];
            fiber[1] = coordinates[1] - mResults.Centroid[1];
            fiber[2] = std::abs(jacobians[g]) * r_points[g].Weight();
            fiber[3] = static_cast<double>(r_element.GetProperties().Id());
            fiber[4] = 0.0;
            const Matrix& r_N = r_geometry.ShapeFunctionsValues(method);
            for (std::size_t i = 0; i < r_geometry.size(); ++i) fiber[4] += r_N(g, i) * mWarping[indices.at(r_geometry[i].Id())];
            fibers.push_back(fiber);
        }
    }
    Matrix result(fibers.size(), WithWarping ? 5 : 4);
    for (std::size_t i = 0; i < result.size1(); ++i) for (std::size_t j = 0; j < result.size2(); ++j) result(i, j) = fibers[i][j];
    return result;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Vector SectionPropertiesUtility::InterpolateVariable(
    const ModelPart& rModelPart,
    const Variable<double>& rVariable,
    const Matrix& rPoints)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(rPoints.size2() < 2) << "The points of the section need two coordinates." << std::endl;

    // Only the elements where the point is in the box of their nodes are checked
    const std::size_t number_of_elements = rModelPart.NumberOfElements();
    std::vector<std::array<double, 4>> boxes(number_of_elements);
    IndexPartition<std::size_t>(number_of_elements).for_each([&](const std::size_t Index) {
        const auto& r_geometry = (rModelPart.ElementsBegin() + Index)->GetGeometry();
        auto& r_box = boxes[Index];
        r_box = {r_geometry[0].X(), r_geometry[0].X(), r_geometry[0].Y(), r_geometry[0].Y()};
        for (const auto& r_node : r_geometry) {
            r_box[0] = std::min(r_box[0], r_node.X());
            r_box[1] = std::max(r_box[1], r_node.X());
            r_box[2] = std::min(r_box[2], r_node.Y());
            r_box[3] = std::max(r_box[3], r_node.Y());
        }
        const double margin = 0.1 * std::max(r_box[1] - r_box[0], r_box[3] - r_box[2]); // For curved sides
        r_box[0] -= margin;
        r_box[1] += margin;
        r_box[2] -= margin;
        r_box[3] += margin;
    });

    Vector result(rPoints.size1());
    IndexPartition<std::size_t>(rPoints.size1()).for_each([&](const std::size_t Index) {
        array_1d<double, 3> point = ZeroVector(3), local_coordinates;
        point[0] = rPoints(Index, 0);
        point[1] = rPoints(Index, 1);
        Vector N;
        for (std::size_t i = 0; i < number_of_elements; ++i) {
            const auto& r_box = boxes[i];
            if (point[0] < r_box[0] || point[0] > r_box[1] || point[1] < r_box[2] || point[1] > r_box[3]) continue;
            const auto& r_geometry = (rModelPart.ElementsBegin() + i)->GetGeometry();
            if (!r_geometry.IsInside(point, local_coordinates, 1.0e-6)) continue;
            r_geometry.ShapeFunctionsValues(N, local_coordinates);
            result[Index] = 0.0;
            for (std::size_t j = 0; j < N.size(); ++j) result[Index] += N[j] * r_geometry[j].FastGetSolutionStepValue(rVariable);
            return;
        }
        KRATOS_ERROR << "The point (" << point[0] << ", " << point[1] << ") is not in the section " << rModelPart.FullName() << "." << std::endl;
    });
    return result;

    KRATOS_CATCH("")
}

} // namespace Kratos
