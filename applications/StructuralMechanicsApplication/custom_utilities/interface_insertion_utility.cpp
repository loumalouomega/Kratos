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
#include <functional>
#include <map>
#include <numeric>
#include <unordered_map>
#include <unordered_set>

// Project includes
#include "includes/kratos_components.h"

// Application includes
#include "custom_utilities/interface_insertion_utility.h"

namespace Kratos
{

namespace
{

using KeyType = std::vector<std::size_t>;
using GeometryType = Geometry<Node>;

KeyType GetSortedIds(const GeometryType& rGeometry)
{
    KeyType ids;
    for (const auto& r_node : rGeometry) ids.push_back(r_node.Id());
    std::sort(ids.begin(), ids.end());
    return ids;
}

/// Order of the nodes of a side to change its normal
std::vector<std::size_t> GetReversedOrder(const std::size_t Dimension, const std::size_t NumberOfNodes)
{
    if (Dimension == 2) {
        if (NumberOfNodes == 2) return {1, 0};
        if (NumberOfNodes == 3) return {1, 0, 2};
    } else {
        if (NumberOfNodes == 3) return {0, 2, 1};
        if (NumberOfNodes == 4) return {0, 3, 2, 1};
        if (NumberOfNodes == 6) return {0, 2, 1, 5, 4, 3};
        if (NumberOfNodes == 8) return {0, 3, 2, 1, 7, 6, 5, 4};
    }
    KRATOS_ERROR << "There are no interface elements for sides with " << NumberOfNodes << " nodes in " << Dimension << "D." << std::endl;
}

/// Normal of a plane side with its first nodes
array_1d<double, 3> CalculateSideNormal(const GeometryType& rSide, const std::size_t Dimension)
{
    const array_1d<double, 3> a = rSide[1].Coordinates() - rSide[0].Coordinates();
    if (Dimension == 2) {
        array_1d<double, 3> normal = ZeroVector(3);
        normal[0] = -a[1];
        normal[1] = a[0];
        return normal;
    }
    const array_1d<double, 3> b = rSide[2].Coordinates() - rSide[0].Coordinates();
    return MathUtils<double>::CrossProduct(a, b);
}

struct SideData
{
    GeometryType::Pointer pSide;
    std::size_t LowerElement, UpperElement;
};

} // namespace

std::size_t InterfaceInsertionUtility::Insert(
    ModelPart& rLowerModelPart,
    ModelPart& rUpperModelPart,
    ModelPart& rInterfaceModelPart,
    const std::string& rElementName,
    Properties::Pointer pProperties)
{
    KRATOS_TRY

    ModelPart& r_root = rLowerModelPart.GetRootModelPart();
    KRATOS_ERROR_IF(&r_root != &rUpperModelPart.GetRootModelPart() || &r_root != &rInterfaceModelPart.GetRootModelPart()) << "The model parts of an interface must be parts of the same model part." << std::endl;
    KRATOS_ERROR_IF(&r_root == &rInterfaceModelPart) << "The model part of the new elements must be a sub model part." << std::endl;
    KRATOS_ERROR_IF(r_root.IsDistributed()) << "The interface must be created before the partition of the mesh." << std::endl;
    KRATOS_ERROR_IF(rLowerModelPart.NumberOfElements() == 0 || rUpperModelPart.NumberOfElements() == 0) << "Both sides of the interface must have elements." << std::endl;
    const std::size_t dimension = rLowerModelPart.ElementsBegin()->GetGeometry().WorkingSpaceDimension();

    // The sides that are in both groups
    std::map<KeyType, std::size_t> lower_sides;
    for (auto& r_element : rLowerModelPart.Elements()) {
        KRATOS_ERROR_IF(rUpperModelPart.HasElement(r_element.Id())) << "The element " << r_element.Id() << " is in both sides of the interface." << std::endl;
        if (r_element.GetGeometry().LocalSpaceDimension() != dimension) continue;
        for (const auto& r_side : r_element.GetGeometry().GenerateBoundariesEntities()) lower_sides[GetSortedIds(r_side)] = r_element.Id();
    }
    std::map<KeyType, SideData> sides;
    std::unordered_set<std::size_t> interface_nodes;
    for (auto& r_element : rUpperModelPart.Elements()) {
        if (r_element.GetGeometry().LocalSpaceDimension() != dimension) continue;
        auto boundaries = r_element.GetGeometry().GenerateBoundariesEntities();
        for (std::size_t i = 0; i < boundaries.size(); ++i) {
            const KeyType key = GetSortedIds(boundaries[i]);
            const auto it_side = lower_sides.find(key);
            if (it_side == lower_sides.end()) continue;
            sides[key] = {boundaries(i), it_side->second, r_element.Id()};
            interface_nodes.insert(key.begin(), key.end());
        }
    }
    lower_sides.clear();
    KRATOS_ERROR_IF(sides.empty()) << "The elements of " << rLowerModelPart.FullName() << " and " << rUpperModelPart.FullName() << " do not have any side in common." << std::endl;

    // The elements around these nodes, and the ones that are joined by other sides
    std::unordered_map<std::size_t, std::vector<std::size_t>> node_elements;
    std::map<KeyType, std::vector<std::size_t>> other_sides;
    std::vector<Element::Pointer> lower_dimension_elements;
    for (auto it_element = r_root.Elements().ptr_begin(); it_element != r_root.Elements().ptr_end(); ++it_element) {
        const auto& r_geometry = (*it_element)->GetGeometry();
        if (std::none_of(r_geometry.begin(), r_geometry.end(), [&](const Node& rNode) { return interface_nodes.count(rNode.Id()) > 0; })) continue;
        if (r_geometry.LocalSpaceDimension() != dimension) {
            lower_dimension_elements.push_back(*it_element);
            continue;
        }
        for (const auto& r_node : r_geometry) {
            if (interface_nodes.count(r_node.Id()) > 0) node_elements[r_node.Id()].push_back((*it_element)->Id());
        }
        for (const auto& r_side : r_geometry.GenerateBoundariesEntities()) {
            const KeyType key = GetSortedIds(r_side);
            if (sides.count(key) == 0 && std::any_of(key.begin(), key.end(), [&](const std::size_t Id) { return interface_nodes.count(Id) > 0; })) other_sides[key].push_back((*it_element)->Id());
        }
    }
    std::unordered_map<std::size_t, std::vector<std::pair<std::size_t, std::size_t>>> node_connections;
    for (const auto& [r_key, r_elements] : other_sides) {
        if (r_elements.size() < 2) continue;
        for (const std::size_t id : r_key) {
            if (interface_nodes.count(id) == 0) continue;
            for (std::size_t i = 1; i < r_elements.size(); ++i) node_connections[id].emplace_back(r_elements[0], r_elements[i]);
        }
    }

    // The elements that use the new node, for each one of the old ones
    std::map<std::size_t, std::unordered_set<std::size_t>> moved_elements;
    for (const auto& [id, r_elements] : node_elements) {
        std::unordered_map<std::size_t, std::size_t> parents;
        for (const std::size_t element : r_elements) parents[element] = element;
        const std::function<std::size_t(std::size_t)> find = [&](const std::size_t Element) { return parents[Element] == Element ? Element : parents[Element] = find(parents[Element]); };
        for (const auto& [first, second] : node_connections[id]) parents[find(first)] = find(second);
        std::unordered_set<std::size_t> lower_groups, upper_groups;
        for (const std::size_t element : r_elements) {
            if (rLowerModelPart.HasElement(element)) lower_groups.insert(find(element));
            if (rUpperModelPart.HasElement(element)) upper_groups.insert(find(element));
        }
        std::unordered_set<std::size_t> moved;
        for (const std::size_t element : r_elements) {
            const std::size_t group = find(element);
            if (upper_groups.count(group) > 0 && lower_groups.count(group) == 0) moved.insert(element);
        }
        if (!moved.empty()) moved_elements[id] = std::move(moved);
    }

    // The other entities follow their element
    const auto is_moved = [&](const KeyType& rIds) {
        const auto it_node = std::find_if(rIds.begin(), rIds.end(), [&](const std::size_t Id) { return moved_elements.count(Id) > 0; });
        if (it_node == rIds.end()) return false;
        bool has_parent = false;
        for (const std::size_t element : node_elements[*it_node]) {
            const KeyType element_ids = GetSortedIds(r_root.GetElement(element).GetGeometry());
            if (!std::includes(element_ids.begin(), element_ids.end(), rIds.begin(), rIds.end())) continue;
            has_parent = true;
            for (const std::size_t id : rIds) {
                const auto it_moved = moved_elements.find(id);
                if (it_moved != moved_elements.end() && it_moved->second.count(element) == 0) return false;
            }
        }
        return has_parent;
    };
    std::vector<GeometryType*> moved_geometries;
    for (auto& rp_element : lower_dimension_elements) {
        if (is_moved(GetSortedIds(rp_element->GetGeometry()))) moved_geometries.push_back(&rp_element->GetGeometry());
    }
    for (auto& r_condition : r_root.Conditions()) {
        if (is_moved(GetSortedIds(r_condition.GetGeometry()))) moved_geometries.push_back(&r_condition.GetGeometry());
    }
    for (const auto& r_constraint : r_root.MasterSlaveConstraints()) {
        for (const auto& r_dofs : {r_constraint.GetMasterDofsVector(), r_constraint.GetSlaveDofsVector()}) {
            for (const auto& rp_dof : r_dofs) KRATOS_WARNING_IF("InterfaceInsertionUtility", moved_elements.count(rp_dof->Id()) > 0) << "The constraint " << r_constraint.Id() << " has the node " << rp_dof->Id() << ", and now it only affects the lower side." << std::endl;
        }
    }

    // The sub model parts where each node is used by an entity
    using UsedNodesType = std::unordered_set<std::size_t>;
    const auto get_used_nodes = [](ModelPart& rModelPart) {
        UsedNodesType nodes;
        for (const auto& r_element : rModelPart.Elements()) for (const auto& r_node : r_element.GetGeometry()) nodes.insert(r_node.Id());
        for (const auto& r_condition : rModelPart.Conditions()) for (const auto& r_node : r_condition.GetGeometry()) nodes.insert(r_node.Id());
        return nodes;
    };
    std::vector<std::pair<ModelPart*, UsedNodesType>> model_parts;
    const std::function<void(ModelPart&)> add_model_parts = [&](ModelPart& rModelPart) {
        for (auto& r_sub_model_part : rModelPart.SubModelParts()) {
            if (&r_sub_model_part == &rInterfaceModelPart) continue;
            model_parts.emplace_back(&r_sub_model_part, get_used_nodes(r_sub_model_part));
            add_model_parts(r_sub_model_part);
        }
    };
    add_model_parts(r_root);

    // The new nodes
    std::size_t node_id = 0;
    for (const auto& r_node : r_root.Nodes()) node_id = std::max(node_id, r_node.Id());
    std::unordered_map<std::size_t, Node::Pointer> new_nodes;
    for (const auto& [id, r_elements] : moved_elements) {
        auto p_node = r_root.GetNode(id).Clone(++node_id);
        new_nodes[id] = p_node;
        r_root.AddNode(p_node);
    }

    // The nodes of the interface, with the normal to the upper side
    std::vector<KeyType> connectivities;
    for (const auto& [r_key, r_side] : sides) {
        const auto& r_geometry = *r_side.pSide;
        const std::size_t size = r_geometry.size();
        const array_1d<double, 3> direction = r_root.GetElement(r_side.UpperElement).GetGeometry().Center() - r_geometry.Center();
        std::vector<std::size_t> order = GetReversedOrder(dimension, size);
        if (inner_prod(CalculateSideNormal(r_geometry, dimension), direction) > 0.0) std::iota(order.begin(), order.end(), 0);
        KeyType ids(2 * size);
        for (std::size_t i = 0; i < size; ++i) {
            const std::size_t id = r_geometry[order[i]].Id(), upper_position = 2 * size == 4 ? 3 - i : size + i;
            ids[i] = id;
            const auto it_node = new_nodes.find(id);
            ids[upper_position] = it_node == new_nodes.end() ? id : it_node->second->Id();
        }
        connectivities.push_back(std::move(ids));
    }

    // The elements and conditions of the upper side
    for (const auto& [id, r_elements] : moved_elements) {
        for (const std::size_t element : r_elements) {
            auto& r_geometry = r_root.GetElement(element).GetGeometry();
            for (std::size_t i = 0; i < r_geometry.size(); ++i) if (r_geometry[i].Id() == id) r_geometry(i) = new_nodes[id];
        }
    }
    for (auto* p_geometry : moved_geometries) {
        for (std::size_t i = 0; i < p_geometry->size(); ++i) {
            const auto it_node = new_nodes.find((*p_geometry)[i].Id());
            if (it_node != new_nodes.end()) (*p_geometry)(i) = it_node->second;
        }
    }

    // The nodes of the sub model parts
    for (const auto& [p_model_part, r_old_nodes] : model_parts) {
        const UsedNodesType used_nodes = get_used_nodes(*p_model_part);
        for (const auto& [id, rp_node] : new_nodes) {
            if (!p_model_part->HasNode(id)) continue;
            const bool was_used = r_old_nodes.count(id) > 0;
            if (!was_used || used_nodes.count(rp_node->Id()) > 0) p_model_part->AddNode(rp_node);
            if (was_used && used_nodes.count(id) == 0) p_model_part->RemoveNode(id);
        }
    }

    // The new elements, also in the sub model parts that have both sides
    const std::string name = rElementName + std::to_string(dimension) + "D" + std::to_string(connectivities[0].size()) + "N";
    std::size_t element_id = 0;
    for (const auto& r_element : r_root.Elements()) element_id = std::max(element_id, r_element.Id());
    std::vector<std::size_t> node_ids, element_ids;
    for (const auto& r_ids : connectivities) node_ids.insert(node_ids.end(), r_ids.begin(), r_ids.end());
    std::sort(node_ids.begin(), node_ids.end());
    node_ids.erase(std::unique(node_ids.begin(), node_ids.end()), node_ids.end());
    rInterfaceModelPart.AddNodes(node_ids);
    for (const auto& r_ids : connectivities) {
        KRATOS_ERROR_IF(r_ids.size() != connectivities[0].size()) << "All the sides of an interface must have the same number of nodes." << std::endl;
        rInterfaceModelPart.CreateNewElement(name, ++element_id, r_ids, pProperties);
        element_ids.push_back(element_id);
    }
    for (const auto& [p_model_part, r_old_nodes] : model_parts) {
        std::vector<std::size_t> ids;
        std::size_t index = 0;
        for (const auto& [r_key, r_side] : sides) {
            if (p_model_part->HasElement(r_side.LowerElement) && p_model_part->HasElement(r_side.UpperElement)) ids.push_back(element_ids[index]);
            ++index;
        }
        if (!ids.empty()) p_model_part->AddElements(ids);
    }
    return connectivities.size();

    KRATOS_CATCH("")
}

} // namespace Kratos
