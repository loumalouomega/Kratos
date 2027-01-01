// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

// System includes
#include <cmath>
#include <limits>

// Project includes
#include "includes/variables.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "custom_utilities/element_results_utilities.h"
#include "custom_utilities/notch_energy_utility.h"

namespace Kratos
{

namespace NotchEnergyUtility
{

Vector CalculateNotchEnergy(
    ModelPart& rModelPart,
    Parameters ThisParameters)
{
    KRATOS_TRY

    ThisParameters.ValidateAndAssignDefaults(Parameters(R"({
        "center"          : [0.0, 0.0, 0.0],
        "direction"       : [1.0, 0.0, 0.0],
        "normal"          : [0.0, 1.0, 0.0],
        "radius"          : 1.0,
        "lengths"         : [],
        "front_length"    : 1.0,
        "symmetry_factor" : 1.0,
        "only_tension"    : true
    })"));
    const array_1d<double, 3> center = ThisParameters["center"].GetVector();
    array_1d<double, 3> direction = ThisParameters["direction"].GetVector();
    array_1d<double, 3> normal = ThisParameters["normal"].GetVector();
    KRATOS_ERROR_IF(norm_2(direction) == 0.0 || norm_2(normal) == 0.0) << "\"direction\" and \"normal\" can't be zero." << std::endl;
    direction /= norm_2(direction);
    normal /= norm_2(normal);
    KRATOS_ERROR_IF(std::abs(inner_prod(direction, normal)) > 1.0e-8) << "\"direction\" and \"normal\" must be orthogonal." << std::endl;
    const double radius = ThisParameters["radius"].GetDouble();
    const Vector lengths = ThisParameters["lengths"].GetVector();
    KRATOS_ERROR_IF(lengths.size() == 0) << "\"lengths\" is empty." << std::endl;
    for (const double length : lengths) KRATOS_ERROR_IF_NOT(length > 0.0) << "The lengths of the strips must be positive." << std::endl;

    const double minimum_strain = ThisParameters["only_tension"].GetBool() ? 0.0 : -std::numeric_limits<double>::max();
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
    const double largest_length = norm_inf(lengths);
    auto& r_elements = rModelPart.GetCommunicator().LocalMesh().Elements();
    const auto it_begin = r_elements.begin();

    // Distance to the round end and energy of the points in the longest strip
    std::vector<std::vector<std::pair<double, double>>> points(r_elements.size());
    IndexPartition<std::size_t>(r_elements.size()).for_each([&](const std::size_t Index) {
        Element& r_element = *(it_begin + Index);
        if (!r_element.IsActive()) return;
        const auto& r_geometry = r_element.GetGeometry();
        const Matrix& r_N = r_geometry.ShapeFunctionsValues(r_element.GetIntegrationMethod());
        std::vector<std::pair<std::size_t, double>> selected;
        for (std::size_t i = 0; i < r_N.size1(); ++i) {
            array_1d<double, 3> position = -center;
            for (std::size_t j = 0; j < r_geometry.size(); ++j) noalias(position) += r_N(i, j) * r_geometry[j].GetInitialPosition().Coordinates();
            const double height = inner_prod(position, normal);
            if (std::abs(height) >= radius) continue;
            const double distance = inner_prod(position, direction) - std::sqrt(radius * radius - height * height);
            if (distance > 0.0 && distance < largest_length) selected.push_back({i, distance});
        }
        if (selected.empty()) return;

        const auto weights = ElementResultsUtilities::CalculateWeights(r_element, r_process_info);
        std::vector<ElementResultsUtilities::SymmetricTensorType> stresses;
        ElementResultsUtilities::CalculateStresses(r_element, stresses, r_process_info);
        KRATOS_ERROR_IF(weights.size() != r_N.size1() || stresses.size() != r_N.size1()) << "The element " << r_element.Id() << " is not a solid element." << std::endl;
        const Properties& r_properties = r_element.GetProperties();
        const double young_modulus = r_properties[YOUNG_MODULUS], poisson_ratio = r_properties[POISSON_RATIO];
        const double mu = 0.5 * young_modulus / (1.0 + poisson_ratio);
        const double lambda = young_modulus * poisson_ratio / ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
        for (const auto& [i, distance] : selected) {
            // The principal directions of the elastic strain are the ones of the stress
            const auto& s = stresses[i];
            BoundedMatrix<double, 3, 3> stress, vectors, values;
            stress(0, 0) = s[0]; stress(1, 1) = s[1]; stress(2, 2) = s[2];
            stress(0, 1) = stress(1, 0) = s[3];
            stress(1, 2) = stress(2, 1) = s[4];
            stress(0, 2) = stress(2, 0) = s[5];
            MathUtils<double>::GaussSeidelEigenSystem(stress, vectors, values, 1.0e-16, 50);
            const double trace = s[0] + s[1] + s[2];
            const double volumetric_strain = std::max((1.0 - 2.0 * poisson_ratio) / young_modulus * trace, minimum_strain);
            double energy = 0.5 * lambda * volumetric_strain * volumetric_strain;
            for (std::size_t j = 0; j < 3; ++j) {
                const double strain = std::max(((1.0 + poisson_ratio) * values(j, j) - poisson_ratio * trace) / young_modulus, minimum_strain);
                energy += mu * strain * strain;
            }
            points[Index].push_back({distance, energy * weights[i]});
        }
    });

    std::vector<double> energies(lengths.size(), 0.0);
    for (const auto& r_points : points) {
        for (const auto& [distance, energy] : r_points) {
            for (std::size_t i = 0; i < lengths.size(); ++i) if (distance < lengths[i]) energies[i] += energy;
        }
    }
    energies = rModelPart.GetCommunicator().GetDataCommunicator().SumAll(energies);
    Vector result(lengths.size());
    const double factor = ThisParameters["symmetry_factor"].GetDouble() / ThisParameters["front_length"].GetDouble();
    for (std::size_t i = 0; i < lengths.size(); ++i) result[i] = factor * energies[i] / lengths[i];
    return result;

    KRATOS_CATCH("")
}

} // namespace NotchEnergyUtility

} // namespace Kratos
