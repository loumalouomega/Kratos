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
#include "includes/variables.h"
#include "custom_conditions/paired_condition.h"
#include "custom_processes/mesh_tying_initial_configuration_process.h"

namespace Kratos
{

MeshTyingInitialConfigurationProcess::MeshTyingInitialConfigurationProcess(
    ModelPart& rConditionsModelPart,
    Parameters ThisParameters
    ) : mrConditionsModelPart(rConditionsModelPart)
{
    ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters());
    mRelativeTolerance = ThisParameters["relative_tolerance"].GetDouble();
    mMaxIterations = ThisParameters["max_iterations"].GetInt();
}

/***********************************************************************************/
/***********************************************************************************/

void MeshTyingInitialConfigurationProcess::Execute()
{
    KRATOS_TRY

    /// The rows of a slave node in the operators, assembled
    struct NodalData
    {
        Node* pNode = nullptr;
        double Size = 0.0;                                 /// Reference length
        array_1d<double, 3> MasterTerm = ZeroVector(3);    /// M X_M
        std::unordered_map<Node*, double> D;               /// The row of D
    };

    const ProcessInfo& r_process_info = mrConditionsModelPart.GetProcessInfo();

    // Assemble D and M X_M. The rows of the Lagrange multipliers in the LHS are [-M, D, 0], with a common factor
    std::unordered_map<IndexType, NodalData> nodal_data;
    Matrix lhs;
    for (auto& r_condition : mrConditionsModelPart.Conditions()) {
        if (!r_condition.IsActive()) { // The pairs that do not overlap are not active
            continue;
        }
        auto* p_pair = dynamic_cast<PairedCondition*>(&r_condition);
        KRATOS_ERROR_IF(p_pair == nullptr) << "The condition " << r_condition.Id() << " is not a paired condition" << std::endl;

        // The operators of some conditions are computed at the beginning of the step
        p_pair->InitializeSolutionStep(r_process_info);
        if (!r_condition.IsActive()) {
            continue;
        }

        p_pair->CalculateLeftHandSide(lhs, r_process_info);
        auto& r_slave_geometry = p_pair->GetParentGeometry();
        const auto& r_master_geometry = p_pair->GetPairedGeometry();
        const IndexType num_slave = r_slave_geometry.size();
        const IndexType num_master = r_master_geometry.size();
        const IndexType dof_size = lhs.size1() / (2 * num_slave + num_master);
        const double size = norm_2(r_slave_geometry[0].GetInitialPosition().Coordinates() - r_slave_geometry[1].GetInitialPosition().Coordinates());
        for (IndexType i = 0; i < num_slave; ++i) {
            const IndexType row = dof_size * (num_master + num_slave + i);
            auto& r_data = nodal_data[r_slave_geometry[i].Id()];
            r_data.pNode = &r_slave_geometry[i];
            r_data.Size = std::max(r_data.Size, size);
            for (IndexType j = 0; j < num_master; ++j) {
                noalias(r_data.MasterTerm) -= lhs(row, dof_size * j) * r_master_geometry[j].GetInitialPosition().Coordinates();
            }
            for (IndexType j = 0; j < num_slave; ++j) {
                r_data.D[&r_slave_geometry[j]] += lhs(row, dof_size * (num_master + j));
            }
        }
    }

    // Jacobi iterations. D is diagonal, or triangular with the basis transformation, so a few iterations are enough
    double maximum_movement = 0.0;
    for (IndexType iteration = 0; iteration < mMaxIterations; ++iteration) {
        maximum_movement = 0.0;
        std::vector<std::pair<Node*, array_1d<double, 3>>> movements;
        movements.reserve(nodal_data.size());
        for (const auto& [id, r_data] : nodal_data) {
            const double diagonal = r_data.D.at(r_data.pNode);
            KRATOS_ERROR_IF(std::abs(diagonal) < std::numeric_limits<double>::min()) << "The diagonal term of D is zero in the node " << id << std::endl;
            array_1d<double, 3> movement = r_data.MasterTerm;
            for (const auto& [p_node, value] : r_data.D) {
                noalias(movement) -= value * p_node->GetInitialPosition().Coordinates();
            }
            movement /= diagonal;
            maximum_movement = std::max(maximum_movement, norm_2(movement)/r_data.Size);
            movements.push_back({r_data.pNode, movement});
        }
        for (const auto& [p_node, r_movement] : movements) {
            noalias(p_node->GetInitialPosition().Coordinates()) += r_movement;
            noalias(p_node->Coordinates()) += r_movement;
        }
        if (maximum_movement < mRelativeTolerance) {
            KRATOS_INFO("MeshTyingInitialConfigurationProcess") << "Converged in " << iteration + 1 << " iterations" << std::endl;
            return;
        }
    }

    KRATOS_ERROR << "The initial configuration does not converge in " << mMaxIterations << " iterations. Last relative movement: " << maximum_movement << std::endl;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

const Parameters MeshTyingInitialConfigurationProcess::GetDefaultParameters() const
{
    return Parameters(R"(
    {
        "relative_tolerance" : 1.0e-12,
        "max_iterations"     : 20
    })");
}

} // namespace Kratos
