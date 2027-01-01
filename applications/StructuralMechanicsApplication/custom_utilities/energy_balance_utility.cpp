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
#include <unordered_set>

// Project includes
#include "containers/model.h"
#include "includes/global_variables.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"
#include "custom_utilities/element_results_utilities.h"
#include "custom_utilities/energy_balance_utility.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

namespace
{

/// Work of the mean of two forces
double CalculateWork(
    const Vector& rOldForce,
    const Vector& rNewForce,
    const Vector& rOldDisplacement,
    const Vector& rNewDisplacement)
{
    if (rOldForce.size() != rNewDisplacement.size() || rNewForce.size() != rNewDisplacement.size()) return 0.0;
    double work = 0.0;
    for (std::size_t i = 0; i < rNewForce.size(); ++i) work += 0.5 * (rOldForce[i] + rNewForce[i]) * (rNewDisplacement[i] - rOldDisplacement[i]);
    return work;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

double EnergyBalanceUtility::Energies::Scale() const
{
    double scale = 0.0;
    for (const double value : {Kinetic, Internal, Strain, Dissipated, Damping, External, Contact}) scale = std::max(scale, std::abs(value));
    return scale;
}

/***********************************************************************************/
/***********************************************************************************/

Parameters EnergyBalanceUtility::GetDefaultParameters()
{
    return Parameters(R"({
        "contact_model_part_name" : ""
    })");
}

/***********************************************************************************/
/***********************************************************************************/

EnergyBalanceUtility::EnergyBalanceUtility(
    ModelPart& rModelPart,
    Parameters ThisParameters)
    : mrModelPart(rModelPart)
{
    ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters());
    mContactModelPartName = ThisParameters["contact_model_part_name"].GetString();
}

/***********************************************************************************/
/***********************************************************************************/

void EnergyBalanceUtility::Advance(const bool IsFirst)
{
    KRATOS_TRY

    const auto& r_process_info = mrModelPart.GetProcessInfo();
    const auto& r_communicator = mrModelPart.GetCommunicator().GetDataCommunicator();
    using ReductionType = CombinedReduction<SumReduction<double>, SumReduction<double>, SumReduction<double>, SumReduction<double>, SumReduction<double>, SumReduction<double>>;

    // Elements
    const auto it_element = mrModelPart.ElementsBegin();
    const auto [kinetic, internal, body, damping, strain, dissipated] = IndexPartition<std::size_t>(mElements.size()).for_each<ReductionType>([&](const std::size_t Index) {
        auto& r_element = *(it_element + Index);
        auto& r_data = mElements[Index];
        double kinetic_energy = 0.0, internal_work = 0.0, body_work = 0.0, damping_work = 0.0, strain_energy = 0.0, dissipated_energy = 0.0;
        if (r_element.IsActive()) {
            EntityData data;
            EntityForcesUtilities::CalculateForces(r_element, mIsDynamic, data, r_process_info);
            kinetic_energy = data.KineticEnergy;
            if (!IsFirst) {
                body_work = CalculateWork(r_data.BodyForce, data.BodyForce, r_data.Displacement, data.Displacement);
                internal_work = body_work - CalculateWork(r_data.Force, data.Force, r_data.Displacement, data.Displacement);
                damping_work = CalculateWork(r_data.DampingForce, data.DampingForce, r_data.Displacement, data.Displacement);
            }
            data.InternalWork = r_data.InternalWork + internal_work;

            // Only the elements that give it in their points
            std::vector<double> values;
            r_element.CalculateOnIntegrationPoints(STRAIN_ENERGY, values, r_process_info);
            const auto weights = values.empty() ? std::vector<double>() : ElementResultsUtilities::CalculateWeights(r_element, r_process_info);
            if (!values.empty() && values.size() == weights.size()) {
                for (std::size_t i = 0; i < values.size(); ++i) strain_energy += weights[i] * values[i];
                data.InitialStrainEnergy = IsFirst ? strain_energy : r_data.InitialStrainEnergy;
                strain_energy -= data.InitialStrainEnergy;
                dissipated_energy = data.InternalWork - strain_energy;
            }
            r_data = std::move(data);
        } else {
            // It starts again without work if it becomes active
            r_data.Displacement.resize(0, false);
            r_data.Force.resize(0, false);
            dissipated_energy = r_data.InternalWork;
        }
        return std::make_tuple(kinetic_energy, internal_work, body_work, damping_work, strain_energy, dissipated_energy);
    });

    // Conditions
    const auto it_condition = mrModelPart.ConditionsBegin();
    const auto [condition_kinetic, load_work, contact_work, condition_damping] = IndexPartition<std::size_t>(mConditions.size()).for_each<CombinedReduction<SumReduction<double>, SumReduction<double>, SumReduction<double>, SumReduction<double>>>([&](const std::size_t Index) {
        auto& r_condition = *(it_condition + Index);
        auto& r_data = mConditions[Index];
        double kinetic_energy = 0.0, work = 0.0, damping_work = 0.0;
        if (r_condition.IsActive()) {
            EntityData data;
            EntityForcesUtilities::CalculateForces(r_condition, mIsDynamic, data, r_process_info);
            kinetic_energy = data.KineticEnergy;
            if (!IsFirst) {
                work = CalculateWork(r_data.Force, data.Force, r_data.Displacement, data.Displacement);
                damping_work = CalculateWork(r_data.DampingForce, data.DampingForce, r_data.Displacement, data.Displacement);
            }
            r_data = std::move(data);
        } else {
            r_data.Displacement.resize(0, false);
            r_data.Force.resize(0, false);
        }
        return std::make_tuple(kinetic_energy, mIsContact[Index] ? 0.0 : work, mIsContact[Index] ? work : 0.0, damping_work);
    });

    // Reactions
    auto& r_nodes = mrModelPart.GetCommunicator().LocalMesh().Nodes();
    if (IsFirst) mReactions.assign(r_nodes.size(), {});
    KRATOS_ERROR_IF(mReactions.size() != r_nodes.size()) << "The energy balance needs the same nodes, elements and conditions in all the steps." << std::endl;
    const auto it_node = r_nodes.begin();
    const double reaction_work = IndexPartition<std::size_t>(mReactions.size()).for_each<SumReduction<double>>([&](const std::size_t Index) {
        const auto& r_dofs = (it_node + Index)->GetDofs();
        auto& r_old = mReactions[Index];
        const bool is_new = r_old.size() != r_dofs.size();
        if (is_new) r_old.assign(r_dofs.size(), {0.0, 0.0});
        double work = 0.0;
        for (std::size_t i = 0; i < r_dofs.size(); ++i) {
            const auto& r_dof = *r_dofs[i];
            if (EntityForcesUtilities::GetMechanicalComponent(r_dof) < 0) continue;
            const double displacement = r_dof.GetSolutionStepValue();
            const double reaction = r_dof.IsFixed() && r_dof.HasReaction() ? r_dof.GetSolutionStepReactionValue() : 0.0;
            if (!is_new) work += 0.5 * (r_old[i][1] + reaction) * (displacement - r_old[i][0]);
            r_old[i] = {displacement, reaction};
        }
        return work;
    });

    const std::vector<double> sums = r_communicator.SumAll(std::vector<double>{kinetic + condition_kinetic, internal, body + load_work + (IsFirst ? 0.0 : reaction_work), damping + condition_damping, strain, dissipated, contact_work});
    if (IsFirst) {
        mEnergies = Energies();
        mInitialKineticEnergy = sums[0];
        return;
    }
    mEnergies.Kinetic = sums[0] - mInitialKineticEnergy;
    mEnergies.Internal += sums[1];
    mEnergies.External += sums[2];
    mEnergies.Damping += sums[3];
    mEnergies.Strain = sums[4];
    mEnergies.Dissipated = sums[5];
    mEnergies.Contact -= sums[6];

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void EnergyBalanceUtility::Initialize()
{
    KRATOS_TRY

    mIsDynamic = mrModelPart.HasNodalSolutionStepVariable(VELOCITY) && mrModelPart.HasNodalSolutionStepVariable(ACCELERATION);
    mElements.assign(mrModelPart.NumberOfElements(), EntityData());
    mConditions.assign(mrModelPart.NumberOfConditions(), EntityData());
    mIsContact.assign(mrModelPart.NumberOfConditions(), 0);
    if (!mContactModelPartName.empty()) {
        auto& r_model = mrModelPart.GetModel();
        std::unordered_set<std::size_t> ids;
        for (const auto& r_condition : r_model.GetModelPart(mContactModelPartName).Conditions()) ids.insert(r_condition.Id());
        const auto it_condition = mrModelPart.ConditionsBegin();
        IndexPartition<std::size_t>(mIsContact.size()).for_each([&](const std::size_t Index) { mIsContact[Index] = ids.count((it_condition + Index)->Id()); });
    }
    Advance(true);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

const EnergyBalanceUtility::Energies& EnergyBalanceUtility::Update()
{
    KRATOS_ERROR_IF(mElements.size() != mrModelPart.NumberOfElements() || mConditions.size() != mrModelPart.NumberOfConditions())
        << "The energy balance needs Initialize, and the same nodes, elements and conditions in all the steps." << std::endl;
    Advance(false);
    return mEnergies;
}

} // namespace Kratos
