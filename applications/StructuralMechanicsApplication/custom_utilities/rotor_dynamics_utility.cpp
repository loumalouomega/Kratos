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
#include <cmath>
#include <map>
#include <unordered_map>

// Application includes
#include "custom_utilities/rotor_dynamics_utility.h"

namespace Kratos::RotorDynamicsUtility
{

CompressedMatrix CalculateCirculatoryMatrix(
    const CompressedMatrix& rDamping,
    const std::vector<std::size_t>& rDofNodeIds,
    const std::vector<std::string>& rDofNames,
    const array_1d<double, 3>& rAxis)
{
    KRATOS_TRY

    const std::size_t size = rDofNames.size();
    KRATOS_ERROR_IF(rDamping.size1() != size || rDamping.size2() != size || rDofNodeIds.size() != size) << "The matrix and the degrees of freedom do not have the same size." << std::endl;
    const double norm = norm_2(rAxis);
    KRATOS_ERROR_IF_NOT(norm > 0.0) << "The axis is zero." << std::endl;
    const array_1d<double, 3> axis = rAxis / norm;
    BoundedMatrix<double, 3, 3> generator = ZeroMatrix(3, 3);
    for (std::size_t i = 0; i < 3; ++i) {
        const std::size_t j = (i + 1) % 3, k = (i + 2) % 3;
        generator(i, j) = -axis[k];
        generator(i, k) = axis[j];
    }

    // Position of each component in its node: 0 to 5, and 6 for other variables
    const std::array<std::string, 6> names{"DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z", "ROTATION_X", "ROTATION_Y", "ROTATION_Z"};
    std::vector<std::size_t> components(size);
    std::unordered_map<std::size_t, std::array<std::size_t, 6>> nodes;
    for (std::size_t i = 0; i < size; ++i) {
        components[i] = std::distance(names.begin(), std::find(names.begin(), names.end(), rDofNames[i]));
        if (components[i] == 6) continue;
        auto& r_node = nodes.try_emplace(rDofNodeIds[i], std::array<std::size_t, 6>{size, size, size, size, size, size}).first->second;
        r_node[components[i]] = i;
    }

    std::vector<std::map<std::size_t, double>> rows(size);
    std::size_t number_of_values = 0;
    for (std::size_t i = 0; i + 1 < rDamping.filled1(); ++i) {
        for (std::size_t k = rDamping.index1_data()[i]; k < rDamping.index1_data()[i + 1]; ++k) {
            const std::size_t column = rDamping.index2_data()[k];
            const double value = rDamping.value_data()[k];
            if (components[column] == 6 || value == 0.0) continue;
            const std::size_t triad = 3 * (components[column] / 3);
            const auto& r_node = nodes.at(rDofNodeIds[column]);
            for (std::size_t j = 0; j < 3; ++j) {
                const double factor = generator(components[column] - triad, j);
                if (factor != 0.0 && r_node[triad + j] < size) rows[i][r_node[triad + j]] -= value * factor;
            }
        }
        number_of_values += rows[i].size();
    }
    CompressedMatrix result(size, size, number_of_values);
    for (std::size_t i = 0; i < size; ++i) for (const auto& r_value : rows[i]) result.push_back(i, r_value.first, r_value.second);
    result.complete_index1_data();
    return result;

    KRATOS_CATCH("")
}

} // namespace Kratos::RotorDynamicsUtility
