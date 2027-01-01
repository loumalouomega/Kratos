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

// Project includes
#include "includes/variables.h"
#include "custom_utilities/entity_forces_utilities.h"

namespace Kratos::EntityForcesUtilities
{

int GetMechanicalComponent(const Node::DofType& rDof)
{
    const auto& r_variable = rDof.GetVariable();
    if (r_variable == DISPLACEMENT_X) return 0;
    if (r_variable == DISPLACEMENT_Y) return 1;
    if (r_variable == DISPLACEMENT_Z) return 2;
    if (r_variable == ROTATION_X) return 3;
    if (r_variable == ROTATION_Y) return 4;
    if (r_variable == ROTATION_Z) return 5;
    return -1;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TEntity>
void CalculateForces(
    TEntity& rEntity,
    const bool IsDynamic,
    EntityForces& rForces,
    const ProcessInfo& rProcessInfo)
{
    KRATOS_TRY

    typename TEntity::DofsVectorType dofs;
    rEntity.GetDofList(dofs, rProcessInfo);
    const std::size_t size = dofs.size();
    const auto& r_geometry = rEntity.GetGeometry();

    rForces.NodeIds.resize(size);
    rForces.Components.resize(size);
    for (auto p_vector : {&rForces.Displacement, &rForces.BodyForce, &rForces.DampingForce, &rForces.InertiaForce}) {
        p_vector->resize(size, false);
        noalias(*p_vector) = ZeroVector(size);
    }
    rForces.KineticEnergy = 0.0;

    // Values of the nodes. The elements give the body forces and the internal ones together, and the first ones are the ones of the mass with the acceleration of the field
    Vector field = ZeroVector(size), velocity = ZeroVector(size), acceleration = ZeroVector(size);
    bool has_field = false, has_velocity = false, has_acceleration = false;
    array_1d<double, 3> constant_field = ZeroVector(3);
    if constexpr (std::is_same_v<TEntity, Element>) {
        if (rEntity.GetProperties().Has(VOLUME_ACCELERATION)) constant_field = rEntity.GetProperties()[VOLUME_ACCELERATION];
    }
    for (std::size_t i = 0; i < size; ++i) {
        const int component = GetMechanicalComponent(*dofs[i]);
        rForces.NodeIds[i] = dofs[i]->Id();
        rForces.Components[i] = component;
        if (component < 0) continue;
        rForces.Displacement[i] = dofs[i]->GetSolutionStepValue();
        const auto it_node = std::find_if(r_geometry.begin(), r_geometry.end(), [&](const Node& rNode) { return rNode.Id() == dofs[i]->Id(); });
        if (it_node == r_geometry.end()) continue;
        if constexpr (std::is_same_v<TEntity, Element>) {
            if (component < 3) {
                field[i] = constant_field[component];
                if (it_node->SolutionStepsDataHas(VOLUME_ACCELERATION)) field[i] += it_node->FastGetSolutionStepValue(VOLUME_ACCELERATION)[component];
            }
        }
        if (IsDynamic) {
            const auto& r_velocity = component < 3 ? VELOCITY : ANGULAR_VELOCITY;
            const auto& r_acceleration = component < 3 ? ACCELERATION : ANGULAR_ACCELERATION;
            if (it_node->SolutionStepsDataHas(r_velocity)) velocity[i] = it_node->FastGetSolutionStepValue(r_velocity)[component % 3];
            if (it_node->SolutionStepsDataHas(r_acceleration)) acceleration[i] = it_node->FastGetSolutionStepValue(r_acceleration)[component % 3];
        }
        has_field |= field[i] != 0.0;
        has_velocity |= velocity[i] != 0.0;
        has_acceleration |= acceleration[i] != 0.0;
    }

    rEntity.CalculateRightHandSide(rForces.Force, rProcessInfo);
    KRATOS_ERROR_IF(rForces.Force.size() != 0 && rForces.Force.size() != size) << rEntity.Info() << " has " << size << " degrees of freedom and " << rForces.Force.size() << " forces." << std::endl;
    if (rForces.Force.size() != size) {
        rForces.Force.resize(size, false);
        noalias(rForces.Force) = ZeroVector(size);
    }

    Matrix matrix;
    if (has_field || has_velocity || has_acceleration) {
        rEntity.CalculateMassMatrix(matrix, rProcessInfo);
        if (matrix.size1() == size) {
            noalias(rForces.BodyForce) = prod(matrix, field);
            noalias(rForces.InertiaForce) = prod(matrix, acceleration);
            rForces.KineticEnergy = 0.5 * inner_prod(velocity, prod(matrix, velocity));
        }
    }
    if (has_velocity) {
        rEntity.CalculateDampingMatrix(matrix, rProcessInfo);
        if (matrix.size1() == size) noalias(rForces.DampingForce) = prod(matrix, velocity);
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template void KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CalculateForces<Element>(Element&, const bool, EntityForces&, const ProcessInfo&);
template void KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CalculateForces<Condition>(Condition&, const bool, EntityForces&, const ProcessInfo&);

} // namespace Kratos::EntityForcesUtilities
