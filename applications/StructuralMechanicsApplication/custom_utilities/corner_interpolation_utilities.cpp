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
#include <array>

// Application includes
#include "custom_utilities/corner_interpolation_utilities.h"

namespace Kratos::CornerInterpolationUtilities
{

namespace
{
constexpr std::array<double, 8> CornerSignsX{-1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0, -1.0}, CornerSignsY{-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0}, CornerSignsZ{-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0};
}

std::size_t GetNumberOfCorners(const Geometry<Node>& rGeometry)
{
    if (rGeometry.LocalSpaceDimension() == 2) return rGeometry.EdgesNumber();
    return rGeometry.EdgesNumber() == 6 ? 4 : rGeometry.EdgesNumber() == 9 ? 6 : 8;
}

/***********************************************************************************/
/***********************************************************************************/

void CalculateFunctions(
    const Geometry<Node>& rGeometry,
    const array_1d<double, 3>& rLocalCoordinates,
    FunctionsType& rFunctions)
{
    const double x = rLocalCoordinates[0], y = rLocalCoordinates[1], z = rLocalCoordinates[2];
    noalias(rFunctions) = ZeroVector(8);
    const std::size_t number_of_corners = GetNumberOfCorners(rGeometry);
    if (number_of_corners == 3) {
        rFunctions[0] = 1.0 - x - y;
        rFunctions[1] = x;
        rFunctions[2] = y;
    } else if (number_of_corners == 4 && rGeometry.LocalSpaceDimension() == 2) {
        for (std::size_t i = 0; i < 4; ++i) rFunctions[i] = 0.25 * (1.0 + CornerSignsX[i] * x) * (1.0 + CornerSignsY[i] * y);
    } else if (number_of_corners == 4) {
        rFunctions[0] = 1.0 - x - y - z;
        rFunctions[1] = x;
        rFunctions[2] = y;
        rFunctions[3] = z;
    } else if (number_of_corners == 6) { // The third coordinate of the prisms goes from 0 to 1
        for (std::size_t i = 0; i < 2; ++i) {
            const double factor = i == 0 ? 1.0 - z : z;
            rFunctions[3 * i] = factor * (1.0 - x - y);
            rFunctions[3 * i + 1] = factor * x;
            rFunctions[3 * i + 2] = factor * y;
        }
    } else {
        for (std::size_t i = 0; i < 8; ++i) rFunctions[i] = 0.125 * (1.0 + CornerSignsX[i] * x) * (1.0 + CornerSignsY[i] * y) * (1.0 + CornerSignsZ[i] * z);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void CalculateLocalGradients(
    const Geometry<Node>& rGeometry,
    const array_1d<double, 3>& rLocalCoordinates,
    GradientsType& rGradients)
{
    const double x = rLocalCoordinates[0], y = rLocalCoordinates[1], z = rLocalCoordinates[2];
    noalias(rGradients) = ZeroMatrix(8, 3);
    const std::size_t number_of_corners = GetNumberOfCorners(rGeometry), dimension = rGeometry.LocalSpaceDimension();
    if (number_of_corners == dimension + 1) {
        for (std::size_t j = 0; j < dimension; ++j) {
            rGradients(0, j) = -1.0;
            rGradients(j + 1, j) = 1.0;
        }
    } else if (number_of_corners == 4) {
        for (std::size_t i = 0; i < 4; ++i) {
            rGradients(i, 0) = 0.25 * CornerSignsX[i] * (1.0 + CornerSignsY[i] * y);
            rGradients(i, 1) = 0.25 * CornerSignsY[i] * (1.0 + CornerSignsX[i] * x);
        }
    } else if (number_of_corners == 6) {
        const std::array<double, 3> functions{1.0 - x - y, x, y}, derivatives_x{-1.0, 1.0, 0.0}, derivatives_y{-1.0, 0.0, 1.0};
        for (std::size_t i = 0; i < 2; ++i) for (std::size_t j = 0; j < 3; ++j) {
            const double factor = i == 0 ? 1.0 - z : z;
            rGradients(3 * i + j, 0) = factor * derivatives_x[j];
            rGradients(3 * i + j, 1) = factor * derivatives_y[j];
            rGradients(3 * i + j, 2) = (i == 0 ? -1.0 : 1.0) * functions[j];
        }
    } else {
        for (std::size_t i = 0; i < 8; ++i) {
            const double factor_x = 1.0 + CornerSignsX[i] * x, factor_y = 1.0 + CornerSignsY[i] * y, factor_z = 1.0 + CornerSignsZ[i] * z;
            rGradients(i, 0) = 0.125 * CornerSignsX[i] * factor_y * factor_z;
            rGradients(i, 1) = 0.125 * CornerSignsY[i] * factor_x * factor_z;
            rGradients(i, 2) = 0.125 * CornerSignsZ[i] * factor_x * factor_y;
        }
    }
}

} // namespace Kratos::CornerInterpolationUtilities
