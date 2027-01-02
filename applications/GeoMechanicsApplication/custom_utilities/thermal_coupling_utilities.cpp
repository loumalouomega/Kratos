// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_utilities/thermal_coupling_utilities.h"
#include "custom_elements/U_Pw_base_element.h"
#include "custom_elements/thermal_coupling_element.h"
#include "geo_mechanics_application_variables.h"
#include "utilities/parallel_utilities.h"

#include <algorithm>
#include <unordered_set>

namespace Kratos
{

namespace
{

/// The containers are copies, because the ones of a model part are empty after its deletion
void InitializeAuxiliaryModelPart(ModelPart& rModelPart, ModelPart& rAuxiliaryModelPart)
{
    KRATOS_ERROR_IF(rAuxiliaryModelPart.IsSubModelPart() || rAuxiliaryModelPart.NumberOfNodes() != 0) << "The auxiliary model part " << rAuxiliaryModelPart.FullName() << " has to be new" << std::endl;
    auto& r_root = rModelPart.GetRootModelPart();
    rAuxiliaryModelPart.SetNodalSolutionStepVariablesList(r_root.pGetNodalSolutionStepVariablesList());
    rAuxiliaryModelPart.SetBufferSize(r_root.GetBufferSize());
    rAuxiliaryModelPart.SetProcessInfo(r_root.pGetProcessInfo());
    rAuxiliaryModelPart.SetProperties(Kratos::make_shared<ModelPart::PropertiesContainerType>(r_root.rProperties()));
}

bool IsThermal(const Condition& rCondition, const ProcessInfo& rProcessInfo)
{
    Condition::DofsVectorType dofs;
    rCondition.GetDofList(dofs, rProcessInfo);
    return !dofs.empty() && std::ranges::all_of(dofs, [](const auto& pDof) { return pDof->GetVariable() == TEMPERATURE; });
}

/// Identifiers that the elements of the model do not use. The one of each new element is this plus the one of its U-Pw element
ModelPart::IndexType CalculateOffset(const ModelPart& rModelPart)
{
    ModelPart::IndexType result = 0;
    for (const auto& r_element : rModelPart.GetRootModelPart().Elements()) result = std::max(result, r_element.Id());
    return result;
}

void CopyConstraints(ModelPart& rModelPart, ModelPart& rAuxiliaryModelPart)
{
    for (auto it = rModelPart.MasterSlaveConstraints().ptr_begin(); it != rModelPart.MasterSlaveConstraints().ptr_end(); ++it) rAuxiliaryModelPart.AddMasterSlaveConstraint(*it);
}

} // namespace

void ThermalCouplingUtilities::CreateThermalModelPart(ModelPart& rModelPart, ModelPart& rThermalModelPart)
{
    KRATOS_TRY

    InitializeAuxiliaryModelPart(rModelPart, rThermalModelPart);
    const auto                               offset = CalculateOffset(rModelPart);
    std::unordered_set<ModelPart::IndexType> nodes;
    ModelPart::ElementsContainerType         elements;
    for (const auto& r_element : rModelPart.Elements()) {
        const auto p_u_pw = dynamic_cast<const UPwBaseElement*>(&r_element);
        const auto p_new  = p_u_pw ? p_u_pw->CreateThermalElement(offset + r_element.Id()) : nullptr;
        if (!p_new) continue;
        elements.push_back(p_new);
        for (const auto& r_node : p_new->GetGeometry()) nodes.insert(r_node.Id());
    }
    KRATOS_ERROR_IF(elements.empty()) << "There are no U-Pw elements in " << rModelPart.FullName() << std::endl;
    ModelPart::ConditionsContainerType conditions;
    for (auto it = rModelPart.Conditions().ptr_begin(); it != rModelPart.Conditions().ptr_end(); ++it) {
        if (!IsThermal(**it, rModelPart.GetProcessInfo())) continue;
        conditions.push_back(*it);
        for (const auto& r_node : (*it)->GetGeometry()) {
            KRATOS_ERROR_IF_NOT(nodes.count(r_node.Id())) << "The thermal condition " << (*it)->Id() << " has the node " << r_node.Id() << ", that is not a corner of the elements. Only the corners have temperature" << std::endl;
        }
    }
    ModelPart::NodesContainerType node_container;
    for (auto it = rModelPart.Nodes().ptr_begin(); it != rModelPart.Nodes().ptr_end(); ++it) if (nodes.count((*it)->Id())) node_container.push_back(*it);
    rThermalModelPart.SetNodes(Kratos::make_shared<ModelPart::NodesContainerType>(node_container));
    rThermalModelPart.SetElements(Kratos::make_shared<ModelPart::ElementsContainerType>(elements));
    rThermalModelPart.SetConditions(Kratos::make_shared<ModelPart::ConditionsContainerType>(conditions));

    KRATOS_CATCH("")
}

void ThermalCouplingUtilities::CreateMechanicalModelPart(ModelPart& rModelPart, ModelPart& rMechanicalModelPart)
{
    KRATOS_TRY

    InitializeAuxiliaryModelPart(rModelPart, rMechanicalModelPart);
    rMechanicalModelPart.SetNodes(Kratos::make_shared<ModelPart::NodesContainerType>(rModelPart.Nodes()));
    rMechanicalModelPart.SetElements(Kratos::make_shared<ModelPart::ElementsContainerType>(rModelPart.Elements()));
    ModelPart::ConditionsContainerType conditions;
    for (auto it = rModelPart.Conditions().ptr_begin(); it != rModelPart.Conditions().ptr_end(); ++it) {
        if (!IsThermal(**it, rModelPart.GetProcessInfo())) conditions.push_back(*it);
    }
    rMechanicalModelPart.SetConditions(Kratos::make_shared<ModelPart::ConditionsContainerType>(conditions));
    CopyConstraints(rModelPart, rMechanicalModelPart);

    KRATOS_CATCH("")
}

void ThermalCouplingUtilities::CreateCoupledModelPart(ModelPart& rModelPart, ModelPart& rCoupledModelPart)
{
    KRATOS_TRY

    InitializeAuxiliaryModelPart(rModelPart, rCoupledModelPart);
    const auto                       offset = CalculateOffset(rModelPart);
    ModelPart::ElementsContainerType elements(rModelPart.Elements());
    for (auto it = rModelPart.Elements().ptr_begin(); it != rModelPart.Elements().ptr_end(); ++it) {
        const auto p_u_pw = dynamic_cast<UPwBaseElement*>(&**it);
        if (!p_u_pw || !p_u_pw->CreateThermalElement(0)) continue;
        elements.push_back(make_intrusive<ThermalCouplingElement>(offset + (*it)->Id(), UPwBaseElement::Pointer(p_u_pw)));
    }
    KRATOS_ERROR_IF(elements.size() == rModelPart.NumberOfElements()) << "There are no U-Pw elements in " << rModelPart.FullName() << std::endl;
    rCoupledModelPart.SetNodes(Kratos::make_shared<ModelPart::NodesContainerType>(rModelPart.Nodes()));
    rCoupledModelPart.SetElements(Kratos::make_shared<ModelPart::ElementsContainerType>(elements));
    rCoupledModelPart.SetConditions(Kratos::make_shared<ModelPart::ConditionsContainerType>(rModelPart.Conditions()));
    CopyConstraints(rModelPart, rCoupledModelPart);

    KRATOS_CATCH("")
}

void ThermalCouplingUtilities::SynchroniseActivity(ModelPart& rModelPart, ModelPart& rAuxiliaryModelPart)
{
    const auto offset = CalculateOffset(rModelPart);
    block_for_each(rAuxiliaryModelPart.Elements(), [&](Element& rElement) {
        if (rElement.Id() <= offset) return;
        const auto& r_element = rModelPart.GetRootModelPart().Elements().find(rElement.Id() - offset);
        rElement.Set(ACTIVE, r_element->IsNotDefined(ACTIVE) || r_element->Is(ACTIVE));
    });
}

} // namespace Kratos
