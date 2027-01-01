// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes
#include <unordered_map>

// External includes

// Project includes
#include "contact_structural_mechanics_application_variables.h"
#include "custom_utilities/frictional_heat_utilities.h"
#include "utilities/variable_utils.h"

namespace Kratos
{
namespace FrictionalHeatUtilities
{

double ComputeFrictionalHeatFlux(
    ModelPart& rContactModelPart,
    const ModelPart& rThermalModelPart,
    const double SlavePart
    )
{
    KRATOS_TRY

    using IndexType = std::size_t;
    using MapType = std::unordered_map<IndexType, double>;

    KRATOS_ERROR_IF(SlavePart < 0.0 || SlavePart > 1.0) << "The part of the heat of the slave surface must be between zero and one. Current value: " << SlavePart << std::endl;
    const ProcessInfo& r_process_info = rContactModelPart.GetProcessInfo();
    const double delta_time = r_process_info[DELTA_TIME];
    KRATOS_ERROR_IF(delta_time <= 0.0) << "DELTA_TIME is not positive" << std::endl;

    auto& r_contact_nodes = rContactModelPart.GetSubModelPart("Contact").Nodes();
    VariableUtils().SetNonHistoricalVariableToZero(FRICTIONAL_HEAT_FLUX, r_contact_nodes);
    if (!rContactModelPart.HasSubModelPart("ComputingContact")) return 0.0;
    auto& r_conditions = rContactModelPart.GetSubModelPart("ComputingContact").Conditions();

    // The force of the contact in the slave nodes, and the weights of their master nodes in the previous step. The sum of the weights is the one of the slip
    const std::size_t dimension = r_process_info[DOMAIN_SIZE];
    MapType master_weights;
    std::unordered_map<IndexType, array_1d<double, 3>> forces;
    std::vector<std::pair<Condition*, Matrix>> frictional_conditions;
    Vector rhs;
    for (auto& r_cond : r_conditions) {
        const auto& r_geometry = r_cond.GetGeometry();
        if (r_cond.Is(ISOLATED) || r_geometry.NumberOfGeometryParts() == 0) continue;
        const auto& r_slave_geometry = r_geometry.GetGeometryPart(0);
        const std::size_t first_slave_dof = dimension * r_geometry.GetGeometryPart(1).size(); // The order is master, slave and Lagrange multipliers
        Matrix weights;
        r_cond.Calculate(MASTER_SLIP_WEIGHTS, weights, r_process_info);
        if (weights.size1() == 0) continue;
        r_cond.CalculateRightHandSide(rhs, r_process_info);
        for (IndexType i_node = 0; i_node < r_slave_geometry.size(); ++i_node) {
            const IndexType id = r_slave_geometry[i_node].Id();
            master_weights[id] += sum(row(weights, i_node));
            auto& r_force = forces.try_emplace(id, ZeroVector(3)).first->second;
            for (IndexType i_dim = 0; i_dim < dimension; ++i_dim) {
                r_force[i_dim] += rhs[first_slave_dof + dimension * i_node + i_dim];
            }
        }
        frictional_conditions.push_back({&r_cond, weights});
    }

    // The power of the slave nodes, the force by the slip velocity. The slip is tangent, so only the friction is considered
    MapType generated_power, power;
    double total_power = 0.0;
    for (auto& r_node : r_contact_nodes) {
        if (r_node.Is(SLAVE) && r_node.Is(ACTIVE) && r_node.Is(SLIP)) {
            const auto it_force = forces.find(r_node.Id());
            if (it_force == forces.end()) continue;
            const double weight = master_weights[r_node.Id()];
            if (weight <= 0.0) continue; // It was not in contact in the previous step, so its slip is not known

            const double node_power = inner_prod(it_force->second, r_node.FastGetSolutionStepValue(WEIGHTED_SLIP))/(weight * delta_time);
            generated_power[r_node.Id()] = node_power;
            total_power += node_power;
            power[r_node.Id()] += SlavePart * node_power;
        }
    }

    // The power of the master nodes
    for (const auto& r_pair : frictional_conditions) {
        const auto& r_slave_geometry = r_pair.first->GetGeometry().GetGeometryPart(0);
        const auto& r_master_geometry = r_pair.first->GetGeometry().GetGeometryPart(1);
        for (IndexType i_node = 0; i_node < r_slave_geometry.size(); ++i_node) {
            const auto it_power = generated_power.find(r_slave_geometry[i_node].Id());
            if (it_power == generated_power.end()) continue;
            const double weight = master_weights[it_power->first];
            for (IndexType j_node = 0; j_node < r_master_geometry.size(); ++j_node) {
                power[r_master_geometry[j_node].Id()] += (1.0 - SlavePart) * it_power->second * r_pair.second(i_node, j_node)/weight;
            }
        }
    }

    // The area of the nodes, with the integration of the thermal faces
    MapType areas;
    for (const auto& r_cond : rThermalModelPart.Conditions()) {
        const auto& r_geometry = r_cond.GetGeometry();
        const auto integration_method = r_cond.GetIntegrationMethod();
        const auto& r_integration_points = r_geometry.IntegrationPoints(integration_method);
        const Matrix& r_N = r_geometry.ShapeFunctionsValues(integration_method);
        for (IndexType i_point = 0; i_point < r_integration_points.size(); ++i_point) {
            const double weight = r_integration_points[i_point].Weight() * r_geometry.DeterminantOfJacobian(i_point, integration_method);
            for (IndexType i_node = 0; i_node < r_geometry.size(); ++i_node) {
                areas[r_geometry[i_node].Id()] += weight * r_N(i_point, i_node);
            }
        }
    }

    // The flux
    for (auto& r_node : r_contact_nodes) {
        const auto it_power = power.find(r_node.Id());
        if (it_power != power.end()) {
            const auto it_area = areas.find(r_node.Id());
            KRATOS_ERROR_IF(it_area == areas.end()) << "The node " << r_node.Id() << " does not belong to any thermal face" << std::endl;
            r_node.SetValue(FRICTIONAL_HEAT_FLUX, it_power->second/it_area->second);
        }
    }

    return total_power;

    KRATOS_CATCH("")
}

} // namespace FrictionalHeatUtilities
} // namespace Kratos
