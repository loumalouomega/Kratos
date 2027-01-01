//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ \.
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//

// System includes
#include <algorithm>

// Project includes
#include "includes/kratos_components.h"
#include "utilities/parallel_utilities.h"
#include "utilities/proportional_loads_utility.h"

namespace Kratos
{

namespace
{

template<class TValueType>
void SaveProportionalValues(
    ModelPart& rModelPart,
    const Variable<TValueType>& rVariable,
    std::vector<TValueType>& rNodalValues,
    std::vector<TValueType>& rConditionValues)
{
    rNodalValues.clear();
    rConditionValues.clear();
    if (rModelPart.HasNodalSolutionStepVariable(rVariable)) {
        rNodalValues.resize(rModelPart.NumberOfNodes());
        IndexPartition<std::size_t>(rNodalValues.size()).for_each([&](const std::size_t Index) {
            rNodalValues[Index] = (rModelPart.NodesBegin() + Index)->FastGetSolutionStepValue(rVariable);
        });
    }

    const auto& r_conditions = rModelPart.Conditions();
    if (std::any_of(r_conditions.begin(), r_conditions.end(), [&](const Condition& rCondition) { return rCondition.Has(rVariable); })) {
        rConditionValues.resize(rModelPart.NumberOfConditions());
        IndexPartition<std::size_t>(rConditionValues.size()).for_each([&](const std::size_t Index) {
            const auto it_condition = rModelPart.ConditionsBegin() + Index;
            rConditionValues[Index] = it_condition->Has(rVariable) ? it_condition->GetValue(rVariable) : rVariable.Zero();
        });
    }
}

template<class TValueType>
void ApplyProportionalValues(
    ModelPart& rModelPart,
    const Variable<TValueType>& rVariable,
    const std::vector<TValueType>& rNodalValues,
    const std::vector<TValueType>& rConditionValues,
    const double LoadFactor)
{
    if (!rNodalValues.empty()) {
        KRATOS_ERROR_IF(rNodalValues.size() != rModelPart.NumberOfNodes()) << "The number of nodes of " << rModelPart.FullName() << " changed. The reference loads are not valid" << std::endl;
        IndexPartition<std::size_t>(rNodalValues.size()).for_each([&](const std::size_t Index) {
            (rModelPart.NodesBegin() + Index)->FastGetSolutionStepValue(rVariable) = LoadFactor * rNodalValues[Index];
        });
    }

    if (!rConditionValues.empty()) {
        KRATOS_ERROR_IF(rConditionValues.size() != rModelPart.NumberOfConditions()) << "The number of conditions of " << rModelPart.FullName() << " changed. The reference loads are not valid" << std::endl;
        IndexPartition<std::size_t>(rConditionValues.size()).for_each([&](const std::size_t Index) {
            (rModelPart.ConditionsBegin() + Index)->SetValue(rVariable, LoadFactor * rConditionValues[Index]);
        });
    }
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

ProportionalLoadsUtility::ProportionalLoadsUtility(
    ModelPart& rModelPart,
    const std::vector<std::string>& rModelPartNames,
    const std::vector<std::string>& rVariableNames)
{
    KRATOS_ERROR_IF(rModelPartNames.size() != rVariableNames.size()) << "For each SubModelPart there must be a corresponding nodal Variable" << std::endl;
    for (std::size_t i = 0; i < rVariableNames.size(); ++i) {
        Load load;
        const auto& r_name = rModelPartNames[i];
        load.pModelPart = (r_name.empty() || r_name == rModelPart.Name() || r_name == rModelPart.FullName()) ? &rModelPart : &rModelPart.GetSubModelPart(r_name);
        if (KratosComponents<Variable<double>>::Has(rVariableNames[i])) {
            load.pScalarVariable = &KratosComponents<Variable<double>>::Get(rVariableNames[i]);
        } else if (KratosComponents<Variable<array_1d<double, 3>>>::Has(rVariableNames[i])) {
            load.pVectorVariable = &KratosComponents<Variable<array_1d<double, 3>>>::Get(rVariableNames[i]);
        } else {
            KRATOS_ERROR << "One variable of the applied loads has a non supported type. Variable: " << rVariableNames[i] << std::endl;
        }
        mLoads.push_back(std::move(load));
    }
}

/***********************************************************************************/
/***********************************************************************************/

void ProportionalLoadsUtility::SaveReferenceValues()
{
    for (auto& r_load : mLoads) {
        if (r_load.pVectorVariable) {
            SaveProportionalValues(*r_load.pModelPart, *r_load.pVectorVariable, r_load.NodalVectors, r_load.ConditionVectors);
            continue;
        }

        SaveProportionalValues(*r_load.pModelPart, *r_load.pScalarVariable, r_load.NodalScalars, r_load.ConditionScalars);
        std::size_t number_of_dofs = 0;
        for (const auto& r_node : r_load.pModelPart->Nodes()) {
            if (!r_node.HasDofFor(*r_load.pScalarVariable)) continue;
            ++number_of_dofs;
            KRATOS_ERROR_IF_NOT(r_node.IsFixed(*r_load.pScalarVariable)) << "The movement " << r_load.pScalarVariable->Name() << " of the node " << r_node.Id() << " cannot be proportional to the load factor because it is not fixed" << std::endl;
        }
        KRATOS_ERROR_IF(number_of_dofs != 0 && number_of_dofs != r_load.pModelPart->NumberOfNodes()) << "Only some nodes of " << r_load.pModelPart->FullName() << " have the degree of freedom " << r_load.pScalarVariable->Name() << std::endl;
        r_load.IsMovement = number_of_dofs != 0;
    }
}

/***********************************************************************************/
/***********************************************************************************/

void ProportionalLoadsUtility::Apply(const Load& rLoad, const double LoadFactor) const
{
    if (rLoad.pScalarVariable) {
        ApplyProportionalValues(*rLoad.pModelPart, *rLoad.pScalarVariable, rLoad.NodalScalars, rLoad.ConditionScalars, LoadFactor);
    } else {
        ApplyProportionalValues(*rLoad.pModelPart, *rLoad.pVectorVariable, rLoad.NodalVectors, rLoad.ConditionVectors, LoadFactor);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void ProportionalLoadsUtility::ApplyLoads(const double LoadFactor) const
{
    for (const auto& r_load : mLoads) if (!r_load.IsMovement) Apply(r_load, LoadFactor);
}

/***********************************************************************************/
/***********************************************************************************/

void ProportionalLoadsUtility::ApplyMovements(const double LoadFactor) const
{
    for (const auto& r_load : mLoads) if (r_load.IsMovement) Apply(r_load, LoadFactor);
}

/***********************************************************************************/
/***********************************************************************************/

bool ProportionalLoadsUtility::HasMovements() const
{
    return std::any_of(mLoads.begin(), mLoads.end(), [](const Load& rLoad) { return rLoad.IsMovement; });
}

/***********************************************************************************/
/***********************************************************************************/

void ProportionalLoadsUtility::AddMovements(Vector& rValues) const
{
    for (const auto& r_load : mLoads) {
        if (!r_load.IsMovement) continue;
        IndexPartition<std::size_t>(r_load.NodalScalars.size()).for_each([&](const std::size_t Index) {
            const auto it_node = r_load.pModelPart->NodesBegin() + Index;
            rValues[it_node->GetDof(*r_load.pScalarVariable).EquationId()] += r_load.NodalScalars[Index];
        });
    }
}

} // namespace Kratos
