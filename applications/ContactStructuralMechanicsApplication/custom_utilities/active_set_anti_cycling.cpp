// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//

// System includes

// External includes

// Project includes
#include "contact_structural_mechanics_application_variables.h"
#include "custom_utilities/active_set_anti_cycling.h"
#include "utilities/parallel_utilities.h"

namespace Kratos
{
namespace
{

/// Returns the state of each node
std::vector<char> GetActiveSet(const ModelPart::NodesContainerType& rNodes)
{
    std::vector<char> active_set(rNodes.size());
    IndexPartition<std::size_t>(rNodes.size()).for_each([&](const std::size_t Index) {
        const auto it_node = rNodes.begin() + Index;
        active_set[Index] = it_node->Is(ACTIVE) ? (it_node->Is(SLIP) ? 2 : 1) : 0;
    });
    return active_set;
}

/// Copies the multipliers, as they are modified in the nodes that are activated
template<class TDataType>
std::vector<TDataType> GetMultiplier(
    const ModelPart::NodesContainerType& rNodes,
    const Variable<TDataType>& rVariable
    )
{
    std::vector<TDataType> multiplier(rNodes.size());
    IndexPartition<std::size_t>(rNodes.size()).for_each([&](const std::size_t Index) {
        multiplier[Index] = (rNodes.begin() + Index)->FastGetSolutionStepValue(rVariable);
    });
    return multiplier;
}

} // namespace

std::size_t ActiveSetAntiCycling::Compute(
    ModelPart& rModelPart,
    const int Window,
    const std::function<std::size_t()>& rComputeActiveSet
    )
{
    KRATOS_TRY

    if (Window < 1) return rComputeActiveSet();

    const auto& r_data_communicator = rModelPart.GetCommunicator().GetDataCommunicator();
    ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
    auto& r_nodes = rModelPart.GetSubModelPart("Contact").Nodes();

    if (r_process_info[NL_ITERATION_NUMBER] == 1) {
        mPreviousSets.clear();
        mRemainingFrozenIterations = 0;
    }

    // The set is always computed, to know if it is the right one
    const bool has_scalar_multiplier = rModelPart.HasNodalSolutionStepVariable(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE);
    const bool has_vector_multiplier = rModelPart.HasNodalSolutionStepVariable(VECTOR_LAGRANGE_MULTIPLIER);
    std::vector<char> frozen_set;
    std::vector<double> scalar_multiplier;
    std::vector<array_1d<double, 3>> vector_multiplier;
    if (IsFrozen()) {
        frozen_set = GetActiveSet(r_nodes);
        if (has_scalar_multiplier) scalar_multiplier = GetMultiplier(r_nodes, LAGRANGE_MULTIPLIER_CONTACT_PRESSURE);
        if (has_vector_multiplier) vector_multiplier = GetMultiplier(r_nodes, VECTOR_LAGRANGE_MULTIPLIER);
    }

    r_process_info[ACTIVE_SET_IS_FROZEN] = false;
    const std::size_t number_of_changes = rComputeActiveSet();
    if (r_data_communicator.SumAll(static_cast<unsigned long>(number_of_changes)) == 0) return number_of_changes;

    if (IsFrozen()) {
        IndexPartition<std::size_t>(r_nodes.size()).for_each([&](const std::size_t Index) {
            auto it_node = r_nodes.begin() + Index;
            if (it_node->Is(SLAVE)) {
                it_node->Set(ACTIVE, frozen_set[Index] > 0);
                it_node->Set(SLIP, frozen_set[Index] == 2);
                if (has_scalar_multiplier) it_node->FastGetSolutionStepValue(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE) = scalar_multiplier[Index];
                if (has_vector_multiplier) noalias(it_node->FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER)) = vector_multiplier[Index];
            }
        });
        --mRemainingFrozenIterations;

        // In the Uzawa outer loop the multiplier can be updated with this solution
        if (r_process_info.Has(UZAWA_OUTER_ITERATION) && r_process_info[UZAWA_OUTER_ITERATION] > 0) {
            r_process_info[ACTIVE_SET_IS_FROZEN] = true;
            return 0;
        }
        return number_of_changes;
    }

    // Check if the set is repeated. The last one is always different, as there are changes
    const std::vector<char> active_set = GetActiveSet(r_nodes);
    for (const auto& r_previous_set : mPreviousSets) {
        if (r_data_communicator.AndReduceAll(r_previous_set == active_set)) {
            KRATOS_INFO("ActiveSetAntiCycling") << "The active set is repeated in the iteration " << r_process_info[NL_ITERATION_NUMBER] << ". It is kept during " << Window << " iterations at most" << std::endl;
            mRemainingFrozenIterations = Window;
            mPreviousSets.clear();
            break;
        }
    }
    mPreviousSets.push_back(active_set);
    if (mPreviousSets.size() > static_cast<std::size_t>(Window)) mPreviousSets.pop_front();

    return number_of_changes;

    KRATOS_CATCH("")
}

} // namespace Kratos
