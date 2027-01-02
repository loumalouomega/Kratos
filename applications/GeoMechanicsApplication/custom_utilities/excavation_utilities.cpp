// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_utilities/excavation_utilities.h"
#include "includes/variables.h"
#include "utilities/math_utils.h"

#include <algorithm>
#include <array>
#include <map>
#include <unordered_map>
#include <unordered_set>

namespace Kratos
{

ExcavationUtilities::WallForces ExcavationUtilities::CalculateWallForces(ModelPart& rExcavatedModelPart)
{
    KRATOS_TRY

    std::unordered_set<std::size_t> excavated_elements, excavated_nodes, other_nodes;
    for (const auto& r_element : rExcavatedModelPart.Elements()) {
        if (!r_element.IsActive()) continue;
        excavated_elements.insert(r_element.Id());
        for (const auto& r_node : r_element.GetGeometry()) excavated_nodes.insert(r_node.Id());
    }
    for (const auto& r_element : rExcavatedModelPart.GetRootModelPart().Elements()) {
        if (!r_element.IsActive() || excavated_elements.count(r_element.Id()) > 0) continue;
        for (const auto& r_node : r_element.GetGeometry()) other_nodes.insert(r_node.Id());
    }

    WallForces result;
    for (const auto id : excavated_nodes) {
        if (other_nodes.count(id) > 0) result.NodeIds.push_back(id);
    }
    std::sort(result.NodeIds.begin(), result.NodeIds.end());
    std::unordered_map<std::size_t, std::size_t> rows;
    for (std::size_t i = 0; i < result.NodeIds.size(); ++i) rows[result.NodeIds[i]] = i;
    result.Forces  = ZeroMatrix(rows.size(), 3);
    result.Normals = ZeroMatrix(rows.size(), 3);

    const auto& r_process_info = rExcavatedModelPart.GetProcessInfo();
    const std::array<std::size_t, 3> displacements = {DISPLACEMENT_X.Key(), DISPLACEMENT_Y.Key(), DISPLACEMENT_Z.Key()};
    const auto is_in_wall = [&rows](const Node& rNode) { return rows.count(rNode.Id()) > 0; };
    const auto get_key = [](const Geometry<Node>& rGeometry) {
        std::vector<std::size_t> ids;
        for (const auto& r_node : rGeometry) ids.push_back(r_node.Id());
        std::sort(ids.begin(), ids.end());
        return ids;
    };
    const auto generate_boundaries = [](const Geometry<Node>& rGeometry) {
        return rGeometry.LocalSpaceDimension() == 2 ? rGeometry.GenerateEdges() : rGeometry.GenerateFaces();
    };
    std::map<std::vector<std::size_t>, std::size_t> boundary_count;
    for (const auto& r_element : rExcavatedModelPart.Elements()) {
        const auto& r_geometry = r_element.GetGeometry();
        if (!r_element.IsActive() || r_geometry.LocalSpaceDimension() != r_geometry.WorkingSpaceDimension()) continue;
        for (const auto& r_boundary : generate_boundaries(r_geometry)) {
            if (std::all_of(r_boundary.begin(), r_boundary.end(), is_in_wall)) ++boundary_count[get_key(r_boundary)];
        }
    }
    for (auto& r_element : rExcavatedModelPart.Elements()) {
        const auto& r_geometry = r_element.GetGeometry();
        if (!r_element.IsActive() || std::none_of(r_geometry.begin(), r_geometry.end(), is_in_wall)) continue;

        Vector                  right_hand_side;
        Element::DofsVectorType dofs;
        r_element.CalculateRightHandSide(right_hand_side, r_process_info);
        r_element.GetDofList(dofs, r_process_info);
        for (std::size_t i = 0; i < dofs.size(); ++i) {
            const auto it = rows.find(dofs[i]->Id());
            if (it == rows.end()) continue;
            for (std::size_t k = 0; k < 3; ++k) {
                if (dofs[i]->GetVariable().Key() == displacements[k])
                    result.Forces(it->second, k) += right_hand_side[i];
            }
        }

        if (r_geometry.LocalSpaceDimension() != r_geometry.WorkingSpaceDimension()) continue;
        const bool is_plane   = r_geometry.LocalSpaceDimension() == 2;
        const auto boundaries = generate_boundaries(r_geometry);
        const array_1d<double, 3> centre = r_geometry.Center();
        for (const auto& r_boundary : boundaries) {
            if (!std::all_of(r_boundary.begin(), r_boundary.end(), is_in_wall)) continue;
            // In a corner all the nodes of an internal face can be in the wall
            if (boundary_count.at(get_key(r_boundary)) > 1) continue;
            const auto   method   = GeometryData::IntegrationMethod::GI_GAUSS_3;
            const auto&  r_points = r_boundary.IntegrationPoints(method);
            const Matrix values   = r_boundary.ShapeFunctionsValues(method);
            Matrix       derivatives;
            for (std::size_t g = 0; g < r_points.size(); ++g) {
                r_boundary.ShapeFunctionsLocalGradients(derivatives, r_points[g]);
                array_1d<double, 3> first = ZeroVector(3), second = ZeroVector(3), position = ZeroVector(3), normal;
                for (std::size_t i = 0; i < r_boundary.size(); ++i) {
                    noalias(first) += derivatives(i, 0) * r_boundary[i].Coordinates();
                    if (!is_plane) noalias(second) += derivatives(i, 1) * r_boundary[i].Coordinates();
                    noalias(position) += values(g, i) * r_boundary[i].Coordinates();
                }
                if (is_plane) second[2] = 1.0;
                MathUtils<double>::CrossProduct(normal, first, second);
                if (inner_prod(normal, position - centre) < 0.0) normal *= -1.0;
                normal *= r_points[g].Weight();
                result.Area += norm_2(normal);
                for (std::size_t i = 0; i < r_boundary.size(); ++i) {
                    for (std::size_t k = 0; k < 3; ++k)
                        result.Normals(rows[r_boundary[i].Id()], k) += values(g, i) * normal[k];
                }
            }
        }
    }
    return result;

    KRATOS_CATCH("")
}

} // namespace Kratos
