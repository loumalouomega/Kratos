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
#include <map>
#include <typeindex>
#include <unordered_map>
#include <unordered_set>

// Project includes
#include "includes/kratos_components.h"
#include "utilities/compare_elements_and_conditions_utility.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "custom_utilities/simplex_mesh_editor.h"

namespace Kratos
{

std::vector<std::vector<int>> SimplexMeshEditor::GetFaces(const std::vector<int>& rNodes)
{
    if (rNodes.size() == 3) return {{rNodes[0], rNodes[1]}, {rNodes[1], rNodes[2]}, {rNodes[2], rNodes[0]}};
    return {{rNodes[0], rNodes[2], rNodes[1]}, {rNodes[0], rNodes[1], rNodes[3]}, {rNodes[1], rNodes[2], rNodes[3]}, {rNodes[0], rNodes[3], rNodes[2]}};
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<int> SimplexMeshEditor::GetSorted(std::vector<int> Nodes)
{
    std::sort(Nodes.begin(), Nodes.end());
    return Nodes;
}

/***********************************************************************************/
/***********************************************************************************/

bool SimplexMeshEditor::Contains(const std::vector<int>& rNodes, const int NodeIndex)
{
    return std::find(rNodes.begin(), rNodes.end(), NodeIndex) != rNodes.end();
}

/***********************************************************************************/
/***********************************************************************************/

std::string SimplexMeshEditor::GetQuadraticName(const std::string& rName, const int LocalDimension)
{
    if (LocalDimension == 0) return rName;
    const std::string linear = LocalDimension == 3 ? "3D4N" : (LocalDimension == 2 ? "D3N" : "D2N");
    const std::string quadratic = LocalDimension == 3 ? "3D10N" : (LocalDimension == 2 ? "D6N" : "D3N");
    const std::size_t position = rName.rfind(linear);
    KRATOS_ERROR_IF(position == std::string::npos) << "The quadratic version of " << rName << " is not known." << std::endl;
    return rName.substr(0, position) + quadratic + rName.substr(position + linear.size());
}

/***********************************************************************************/
/***********************************************************************************/

SimplexMeshEditor::IndexType SimplexMeshEditor::RefineMesh(const std::vector<double>& rNodalSizes)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(rNodalSizes.size() != mrModelPart.NumberOfNodes()) << "There are " << rNodalSizes.size() << " sizes for " << mrModelPart.NumberOfNodes() << " nodes." << std::endl;
    KRATOS_ERROR_IF_NOT(mNodes.empty()) << "The mesh has already been changed." << std::endl;
    mDimension = mrModelPart.ElementsBegin()->GetGeometry().WorkingSpaceDimension();
    ReadMesh();
    const IndexType old_size = mNodes.size();
    Refine([&](const int ElementIndex, const double Length) {
        const auto& r_nodes = mEntities[BODY][ElementIndex].Nodes;
        double size = 0.0;
        for (const int i : r_nodes) for (const auto& [old_node, weight] : mNodeWeights[i]) size += weight * rNodalSizes[old_node] / r_nodes.size();
        // The bisection divides the length by less than two
        return Length > 1.4 * size;
    });
    mMinimumQuality = 1.0;
    for (const auto& r_entity : mEntities[BODY]) mMinimumQuality = std::min(mMinimumQuality, CalculateQuality(r_entity));
    if (mNodes.size() > old_size) WriteMesh(true);
    return mNodes.size() - old_size;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void SimplexMeshEditor::ReadMesh()
{
    std::unordered_map<IndexType, int> indices;
    for (auto& r_node : mrModelPart.Nodes()) {
        indices[r_node.Id()] = mNodes.size();
        mNodes.push_back(r_node.GetInitialPosition().Coordinates());
        mOldNodes.push_back(&r_node);
        mNodeWeights.push_back({{static_cast<int>(mNodes.size()) - 1, 1.0}});
    }
    mFreeParts.resize(mNodes.size());
    for (auto& r_lists : mNodeEntities) r_lists.resize(mNodes.size());

    std::unordered_map<IndexType, std::pair<EntityType, int>> element_positions;
    std::unordered_map<IndexType, int> condition_positions;
    const auto add_entity = [&](const Geometry<Node>& rGeometry, const EntityType Type, const int Origin) {
        KRATOS_ERROR_IF(rGeometry.size() != rGeometry.LocalSpaceDimension() + 1) << "Only the meshes of linear triangles or tetrahedra can be changed, but there is an entity with the geometry:\n" << rGeometry << std::endl;
        Entity entity;
        for (const auto& r_node : rGeometry) entity.Nodes.push_back(indices.at(r_node.Id()));
        entity.Origin = Origin;
        for (const int i : entity.Nodes) mNodeEntities[Type][i].push_back(mEntities[Type].size());
        mEntities[Type].push_back(std::move(entity));
    };
    for (auto& r_element : mrModelPart.Elements()) {
        const bool is_body = static_cast<int>(r_element.GetGeometry().LocalSpaceDimension()) == mDimension;
        auto& r_list = is_body ? mOldElements : mOldLowerElements;
        element_positions[r_element.Id()] = {is_body ? BODY : LOWER, static_cast<int>(r_list.size())};
        add_entity(r_element.GetGeometry(), is_body ? BODY : LOWER, r_list.size());
        r_list.push_back(&r_element);
    }
    for (auto& r_condition : mrModelPart.Conditions()) {
        condition_positions[r_condition.Id()] = mOldConditions.size();
        add_entity(r_condition.GetGeometry(), CONDITION, mOldConditions.size());
        mOldConditions.push_back(&r_condition);
    }
    KRATOS_ERROR_IF(mOldElements.empty()) << "The model part " << mrModelPart.FullName() << " does not have elements of dimension " << mDimension << "." << std::endl;

    // Sub model parts
    mEntityParts[BODY].resize(mOldElements.size());
    mEntityParts[LOWER].resize(mOldLowerElements.size());
    mEntityParts[CONDITION].resize(mOldConditions.size());
    const std::function<void(ModelPart&)> add_parts = [&](ModelPart& rModelPart) {
        for (auto& r_part : rModelPart.SubModelParts()) {
            const int part = mParts.size();
            mParts.push_back(&r_part);
            std::unordered_set<IndexType> used_nodes;
            for (const auto& r_element : r_part.Elements()) {
                const auto& r_position = element_positions.at(r_element.Id());
                mEntityParts[r_position.first][r_position.second].push_back(part);
                for (const auto& r_node : r_element.GetGeometry()) used_nodes.insert(r_node.Id());
            }
            for (const auto& r_condition : r_part.Conditions()) {
                mEntityParts[CONDITION][condition_positions.at(r_condition.Id())].push_back(part);
                for (const auto& r_node : r_condition.GetGeometry()) used_nodes.insert(r_node.Id());
            }
            for (const auto& r_node : r_part.Nodes()) if (used_nodes.count(r_node.Id()) == 0) mFreeParts[indices.at(r_node.Id())].push_back(part);
            add_parts(r_part);
        }
    };
    add_parts(mrModelPart);

    // Boundaries of the body and of the materials
    // The materials are assigned after the mesh is read, to sub model parts
    const auto is_same_material = [&](const int First, const int Second) {
        return mOldElements[First]->GetProperties().Id() == mOldElements[Second]->GetProperties().Id() && mEntityParts[BODY][First] == mEntityParts[BODY][Second];
    };
    std::map<std::vector<int>, std::pair<std::vector<int>, int>> faces;
    for (IndexType e = 0; e < mEntities[BODY].size(); ++e) {
        for (const auto& r_face : GetFaces(mEntities[BODY][e].Nodes)) {
            const auto key = GetSorted(r_face);
            const auto it_face = faces.find(key);
            if (it_face == faces.end()) faces[key] = {r_face, static_cast<int>(e)};
            else if (is_same_material(it_face->second.second, e)) faces.erase(it_face);
        }
    }
    for (const auto& r_face : faces) {
        const auto& r_nodes = r_face.second.first;
        const Array3 first = mNodes[r_nodes[1]] - mNodes[r_nodes[0]];
        Array3 normal = ZeroVector(3);
        if (mDimension == 2) {
            normal[0] = -first[1];
            normal[1] = first[0];
        } else {
            normal = MathUtils<double>::CrossProduct(first, Array3(mNodes[r_nodes[2]] - mNodes[r_nodes[0]]));
        }
        for (const int i : r_nodes) mNodeEntities[SKIN][i].push_back(mEntities[SKIN].size());
        mEntities[SKIN].push_back({r_nodes, static_cast<int>(mSkinNormals.size()), false});
        mSkinNormals.push_back(norm_2(normal) > 0.0 ? Array3(normal / norm_2(normal)) : normal);
    }
}

/***********************************************************************************/
/***********************************************************************************/

double SimplexMeshEditor::CalculateQuality(const Entity& rEntity) const
{
    const auto& r_nodes = rEntity.Nodes;
    double length = 0.0;
    const auto edges = GetEdges(r_nodes);
    for (const auto& [i, j] : edges) length += std::pow(CalculateLength(i, j), 2) / edges.size();
    const Array3 a = mNodes[r_nodes[1]] - mNodes[r_nodes[0]], b = mNodes[r_nodes[2]] - mNodes[r_nodes[0]];
    if (r_nodes.size() == 3) return (a[0] * b[1] - a[1] * b[0]) * 2.0 / std::sqrt(3.0) / length;
    return inner_prod(MathUtils<double>::CrossProduct(a, b), mNodes[r_nodes[3]] - mNodes[r_nodes[0]]) * std::sqrt(2.0) / std::pow(length, 1.5);
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<int> SimplexMeshEditor::GetEntities(const EntityType Type, const int First, const int Second) const
{
    std::vector<int> result;
    for (const int e : mNodeEntities[Type][First]) if (Contains(mEntities[Type][e].Nodes, Second)) result.push_back(e);
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<SimplexMeshEditor::EdgeType> SimplexMeshEditor::GetEdges(const std::vector<int>& rNodes) const
{
    std::vector<EdgeType> edges;
    for (IndexType i = 0; i < rNodes.size(); ++i) for (IndexType j = i + 1; j < rNodes.size(); ++j) edges.push_back(std::minmax(rNodes[i], rNodes[j]));
    return edges;
}

/***********************************************************************************/
/***********************************************************************************/

bool SimplexMeshEditor::HasPart(const int NodeIndex, const int Part) const
{
    if (Contains(mFreeParts[NodeIndex], Part)) return true;
    for (const auto type : {CONDITION, LOWER, BODY}) {
        for (const int e : mNodeEntities[type][NodeIndex]) if (Contains(mEntityParts[type][mEntities[type][e].Origin], Part)) return true;
    }
    return false;
}

/***********************************************************************************/
/***********************************************************************************/

int SimplexMeshEditor::AddNode(const int First, const int Second, const double Ratio)
{
    const int index = mNodes.size();

    // The sub model parts that do not have an entity in the edge
    std::vector<int> parts;
    if (!mParts.empty() && !GetEntities(SKIN, First, Second).empty()) {
        for (int p = 0; p < static_cast<int>(mParts.size()); ++p) if (HasPart(First, p) && HasPart(Second, p)) parts.push_back(p);
    } else {
        for (const int p : mFreeParts[First]) if (Contains(mFreeParts[Second], p) && mParts[p]->NumberOfNodes() == mrModelPart.NumberOfNodes()) parts.push_back(p);
    }
    for (const auto type : {CONDITION, LOWER, BODY}) {
        for (const int e : GetEntities(type, First, Second)) {
            for (const int p : mEntityParts[type][mEntities[type][e].Origin]) parts.erase(std::remove(parts.begin(), parts.end(), p), parts.end());
        }
    }

    std::vector<std::pair<int, double>> weights;
    for (const auto& [node, factor] : {std::make_pair(First, 1.0 - Ratio), std::make_pair(Second, Ratio)}) {
        for (const auto& [old_node, weight] : mNodeWeights[node]) {
            const auto it_weight = std::find_if(weights.begin(), weights.end(), [&, id = old_node](const auto& rItem) { return rItem.first == id; });
            if (it_weight == weights.end()) weights.emplace_back(old_node, factor * weight);
            else it_weight->second += factor * weight;
        }
    }
    const Array3 coordinates = (1.0 - Ratio) * mNodes[First] + Ratio * mNodes[Second];
    mNodes.push_back(coordinates);
    mOldNodes.push_back(nullptr);
    mNodeWeights.push_back(std::move(weights));
    mFreeParts.push_back(std::move(parts));
    for (auto& r_lists : mNodeEntities) r_lists.emplace_back();
    return index;
}

/***********************************************************************************/
/***********************************************************************************/

int SimplexMeshEditor::Bisect(const int First, const int Second, const double Ratio)
{
    const int node = AddNode(First, Second, Ratio);
    for (int type = 0; type < NUMBER_OF_TYPES; ++type) {
        for (const int e : GetEntities(static_cast<EntityType>(type), First, Second)) {
            Entity second = mEntities[type][e];
            second.IsModified = true;
            std::replace(second.Nodes.begin(), second.Nodes.end(), First, node);
            auto& r_first = mEntities[type][e];
            r_first.IsModified = true;
            std::replace(r_first.Nodes.begin(), r_first.Nodes.end(), Second, node);
            auto& r_list = mNodeEntities[type][Second];
            r_list.erase(std::find(r_list.begin(), r_list.end(), e));
            mNodeEntities[type][node].push_back(e);
            for (const int i : second.Nodes) mNodeEntities[type][i].push_back(mEntities[type].size());
            mEntities[type].push_back(std::move(second));
        }
    }
    return node;
}

/***********************************************************************************/
/***********************************************************************************/

void SimplexMeshEditor::Refine(const std::function<bool(const int, const double)>& rIsLarge)
{
    const auto get_longest_edge = [&](const int ElementIndex) {
        std::pair<double, EdgeType> longest(-1.0, EdgeType());
        for (const auto& r_edge : GetEdges(mEntities[BODY][ElementIndex].Nodes)) longest = std::max(longest, std::make_pair(CalculateLength(r_edge.first, r_edge.second), r_edge));
        return longest;
    };
    const auto is_large = [&](const int ElementIndex) { return rIsLarge(ElementIndex, get_longest_edge(ElementIndex).first); };

    std::vector<char> is_large_element(mEntities[BODY].size());
    IndexPartition<IndexType>(is_large_element.size()).for_each([&](const IndexType i) { is_large_element[i] = is_large(i); });
    std::vector<int> pending;
    for (IndexType i = 0; i < is_large_element.size(); ++i) if (is_large_element[i]) pending.push_back(i);
    while (!pending.empty()) {
        const int element = pending.back();
        if (!is_large(element)) {
            pending.pop_back();
            continue;
        }
        KRATOS_ERROR_IF(mEntities[BODY].size() > 20000000) << "The refinement of the mesh needs too many elements." << std::endl;
        auto longest = get_longest_edge(element);
        bool is_terminal = false;
        while (!is_terminal) {
            is_terminal = true;
            for (const int neighbour : GetEntities(BODY, longest.second.first, longest.second.second)) {
                const auto candidate = get_longest_edge(neighbour);
                if (candidate > longest) {
                    longest = candidate;
                    is_terminal = false;
                }
            }
        }
        const int node = Bisect(longest.second.first, longest.second.second, 0.5);
        for (const int new_element : mNodeEntities[BODY][node]) pending.push_back(new_element);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void SimplexMeshEditor::TransferElementState(
    Element& rOld,
    Element& rNew) const
{
    const ProcessInfo& r_process_info = mrModelPart.GetProcessInfo();
    rNew.Initialize(r_process_info);
    std::vector<Vector> old_values, new_values;
    rOld.CalculateOnIntegrationPoints(INTERNAL_VARIABLES, old_values, r_process_info);
    if (old_values.empty() || old_values[0].size() == 0) return;

    // The nearest integration point
    const auto get_points = [](const Element& rElement) {
        std::vector<Array3> result;
        for (const auto& r_point : rElement.GetGeometry().IntegrationPoints(rElement.GetIntegrationMethod())) {
            Array3 coordinates;
            rElement.GetGeometry().GlobalCoordinates(coordinates, r_point);
            result.push_back(coordinates);
        }
        return result;
    };
    const auto old_points = get_points(rOld), new_points = get_points(rNew);
    if (old_points.size() != old_values.size()) return;
    for (const auto& r_point : new_points) {
        IndexType nearest = 0;
        for (IndexType i = 1; i < old_points.size(); ++i) if (norm_2(old_points[i] - r_point) < norm_2(old_points[nearest] - r_point)) nearest = i;
        new_values.push_back(old_values[nearest]);
    }
    rNew.SetValuesOnIntegrationPoints(INTERNAL_VARIABLES, new_values, r_process_info);
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<Node::Pointer> SimplexMeshEditor::WriteMesh(const bool TransferState)
{
    KRATOS_TRY

    // Nodes
    IndexType node_id = 0, element_id = 0, condition_id = 0;
    for (const auto& r_node : mrModelPart.Nodes()) node_id = std::max(node_id, r_node.Id());
    for (const auto& r_element : mrModelPart.Elements()) element_id = std::max(element_id, r_element.Id());
    for (const auto& r_condition : mrModelPart.Conditions()) condition_id = std::max(condition_id, r_condition.Id());
    std::vector<Node::Pointer> nodes(mNodes.size());
    std::vector<const Variable<double>*> scalar_variables;
    std::vector<const Variable<Array3>*> vector_variables;
    for (const auto& r_variable : mrModelPart.GetNodalSolutionStepVariablesList()) {
        if (KratosComponents<Variable<double>>::Has(r_variable.Name())) scalar_variables.push_back(&KratosComponents<Variable<double>>::Get(r_variable.Name()));
        else if (KratosComponents<Variable<Array3>>::Has(r_variable.Name())) vector_variables.push_back(&KratosComponents<Variable<Array3>>::Get(r_variable.Name()));
    }
    for (IndexType i = 0; i < mNodes.size(); ++i) {
        if (mOldNodes[i] != nullptr) {
            nodes[i] = mrModelPart.pGetNode(mOldNodes[i]->Id());
            const Array3 movement = mNodes[i] - nodes[i]->GetInitialPosition().Coordinates();
            nodes[i]->GetInitialPosition().Coordinates() = mNodes[i];
            nodes[i]->Coordinates() += movement;
            continue;
        }
        nodes[i] = mrModelPart.CreateNewNode(++node_id, mNodes[i][0], mNodes[i][1], mNodes[i][2]);
        for (const auto& [old_node, weight] : mNodeWeights[i]) nodes[i]->Coordinates() += weight * (mOldNodes[old_node]->Coordinates() - mOldNodes[old_node]->GetInitialPosition().Coordinates());
        for (const auto& rp_dof : mOldNodes[mNodeWeights[i].front().first]->GetDofs()) {
            const auto& r_variable = rp_dof->GetVariable();
            auto p_dof = nodes[i]->pAddDof(*rp_dof);
            if (std::all_of(mNodeWeights[i].begin(), mNodeWeights[i].end(), [&](const auto& rItem) { return mOldNodes[rItem.first]->IsFixed(r_variable); })) p_dof->FixDof();
            else p_dof->FreeDof();
        }
        for (IndexType step = 0; step < mrModelPart.GetBufferSize(); ++step) {
            for (const auto* p_variable : scalar_variables) {
                double value = 0.0;
                for (const auto& [old_node, weight] : mNodeWeights[i]) value += weight * mOldNodes[old_node]->FastGetSolutionStepValue(*p_variable, step);
                nodes[i]->FastGetSolutionStepValue(*p_variable, step) = value;
            }
            for (const auto* p_variable : vector_variables) {
                Array3 value = ZeroVector(3);
                for (const auto& [old_node, weight] : mNodeWeights[i]) value += weight * mOldNodes[old_node]->FastGetSolutionStepValue(*p_variable, step);
                nodes[i]->FastGetSolutionStepValue(*p_variable, step) = value;
            }
        }
    }

    // Entities
    std::vector<std::vector<IndexType>> part_nodes(mParts.size()), part_elements(mParts.size()), part_conditions(mParts.size());
    for (IndexType i = 0; i < mNodes.size(); ++i) if (mOldNodes[i] == nullptr) for (const int p : mFreeParts[i]) part_nodes[p].push_back(nodes[i]->Id());
    const auto get_nodes = [&](const Entity& rEntity) {
        Element::NodesArrayType result;
        for (const int i : rEntity.Nodes) result.push_back(nodes[i]);
        return result;
    };
    // The search of the name is slow, so it is only done once for each type
    std::map<std::pair<std::type_index, std::type_index>, std::string> names;
    const auto get_quadratic_name = [&](const auto& rOld) {
        const auto& r_geometry = rOld.GetGeometry();
        auto& r_name = names[{std::type_index(typeid(rOld)), std::type_index(typeid(r_geometry))}];
        if (r_name.empty()) {
            CompareElementsAndConditionsUtility::GetRegisteredName(rOld, r_name);
            r_name = GetQuadraticName(r_name, r_geometry.LocalSpaceDimension());
        }
        return r_name;
    };
    const auto create = [&](auto& rOld, const Entity& rEntity, const IndexType Id, const auto& rComponents) {
        auto p_new = mIsQuadratic ? rComponents.Create(Id, get_nodes(rEntity), rOld.pGetProperties()) : rOld.Create(Id, get_nodes(rEntity), rOld.pGetProperties());
        p_new->SetData(rOld.GetData());
        p_new->AssignFlags(rOld);
        return p_new;
    };
    std::vector<Element::Pointer> new_elements;
    std::vector<Condition::Pointer> new_conditions;
    std::vector<Element*> removed_elements;
    std::vector<Condition*> removed_conditions;
    for (const auto type : {BODY, LOWER}) {
        for (const auto& r_entity : mEntities[type]) {
            if (!r_entity.IsModified) continue;
            Element& r_old = type == BODY ? *mOldElements[r_entity.Origin] : *mOldLowerElements[r_entity.Origin];
            const Element* p_component = &r_old;
            if (mIsQuadratic) p_component = &KratosComponents<Element>::Get(get_quadratic_name(r_old));
            new_elements.push_back(create(r_old, r_entity, ++element_id, *p_component));
            if (TransferState) TransferElementState(r_old, *new_elements.back());
            removed_elements.push_back(&r_old);
            for (const int p : mEntityParts[type][r_entity.Origin]) {
                part_elements[p].push_back(element_id);
                for (const int i : r_entity.Nodes) if (mOldNodes[i] == nullptr) part_nodes[p].push_back(nodes[i]->Id());
            }
        }
    }
    const IndexType first_new = mOldConditions.size() - mNewConditionProperties.size();
    for (const auto& r_entity : mEntities[CONDITION]) {
        if (!r_entity.IsModified) continue;
        const IndexType origin = r_entity.Origin;
        if (origin >= first_new) {
            const std::string name = mIsQuadratic ? GetQuadraticName(mNewConditionName, mDimension - 1) : mNewConditionName;
            new_conditions.push_back(KratosComponents<Condition>::Get(name).Create(++condition_id, get_nodes(r_entity), mNewConditionProperties[origin - first_new]));
        } else {
            Condition& r_old = *mOldConditions[origin];
            const Condition* p_component = &r_old;
            if (mIsQuadratic) p_component = &KratosComponents<Condition>::Get(get_quadratic_name(r_old));
            new_conditions.push_back(create(r_old, r_entity, ++condition_id, *p_component));
            if (TransferState) new_conditions.back()->Initialize(mrModelPart.GetProcessInfo());
            removed_conditions.push_back(&r_old);
        }
        for (const int p : mEntityParts[CONDITION][origin]) {
            part_conditions[p].push_back(condition_id);
            for (const int i : r_entity.Nodes) if (mOldNodes[i] == nullptr) part_nodes[p].push_back(nodes[i]->Id());
        }
    }
    for (auto* p_element : removed_elements) p_element->Set(TO_ERASE, true);
    for (auto* p_condition : removed_conditions) p_condition->Set(TO_ERASE, true);
    mrModelPart.RemoveElementsFromAllLevels(TO_ERASE);
    mrModelPart.RemoveConditionsFromAllLevels(TO_ERASE);
    mrModelPart.AddElements(new_elements.begin(), new_elements.end());
    mrModelPart.AddConditions(new_conditions.begin(), new_conditions.end());
    for (IndexType p = 0; p < mParts.size(); ++p) {
        for (auto* p_ids : {&part_nodes[p], &part_elements[p], &part_conditions[p]}) {
            std::sort(p_ids->begin(), p_ids->end());
            p_ids->erase(std::unique(p_ids->begin(), p_ids->end()), p_ids->end());
        }
        mParts[p]->AddNodes(part_nodes[p]);
        mParts[p]->AddElements(part_elements[p]);
        mParts[p]->AddConditions(part_conditions[p]);
    }
    return nodes;

    KRATOS_CATCH("")
}

} // namespace Kratos
