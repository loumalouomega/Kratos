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
#include <array>
#include <limits>
#include <map>
#include <set>
#include <string>

// Project includes
#include "constraints/linear_master_slave_constraint.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_utilities/embedded_entity_utility.h"
#include "custom_utilities/junction_utility.h"

namespace Kratos
{

namespace JunctionUtilityInternals
{

using IndexType = std::size_t;
using Array3 = array_1d<double, 3>;
using Matrix3 = BoundedMatrix<double, 3, 3>;
using GeometryType = Geometry<Node>;

const std::array<const Variable<double>*, 3> displacements = {&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z};
const std::array<const Variable<double>*, 3> rotations = {&ROTATION_X, &ROTATION_Y, &ROTATION_Z};

/// Also if the mesh does not move
Array3 GetPosition(const Node& rNode)
{
    return rNode.GetInitialPosition().Coordinates() + rNode.FastGetSolutionStepValue(DISPLACEMENT);
}

/// The matrix of the product x (cross) v
Matrix3 GetCrossProductMatrix(const Array3& rX)
{
    Matrix3 result = ZeroMatrix(3, 3);
    result(0, 1) = -rX[2]; result(0, 2) = rX[1];
    result(1, 0) = rX[2];  result(1, 2) = -rX[0];
    result(2, 0) = -rX[1]; result(2, 1) = rX[0];
    return result;
}

Array3 Interpolate(
    const Matrix& rValues,
    const IndexType Point,
    const std::vector<Array3>& rPositions)
{
    Array3 result = ZeroVector(3);
    for (IndexType i = 0; i < rPositions.size(); ++i) noalias(result) += rValues(Point, i) * rPositions[i];
    return result;
}

std::array<Array3, 2> CalculateTangents(
    const Matrix& rDerivatives,
    const std::vector<Array3>& rPositions)
{
    std::array<Array3, 2> result = {ZeroVector(3), ZeroVector(3)};
    for (IndexType i = 0; i < rPositions.size(); ++i) {
        for (IndexType k = 0; k < rDerivatives.size2(); ++k) noalias(result[k]) += rDerivatives(i, k) * rPositions[i];
    }
    return result;
}

std::vector<Array3> GetPositions(const GeometryType& rGeometry)
{
    std::vector<Array3> positions;
    for (const auto& r_node : rGeometry) positions.push_back(GetPosition(r_node));
    return positions;
}

/// Normal of a shell in its centre
Array3 CalculateNormal(const GeometryType& rGeometry)
{
    Matrix derivatives;
    const bool is_triangle = rGeometry.GetGeometryFamily() == GeometryData::KratosGeometryFamily::Kratos_Triangle;
    Array3 centre = ZeroVector(3);
    if (is_triangle) centre[0] = centre[1] = 1.0 / 3.0;
    rGeometry.ShapeFunctionsLocalGradients(derivatives, centre);
    const auto tangents = CalculateTangents(derivatives, GetPositions(rGeometry));
    Array3 normal = MathUtils<double>::CrossProduct(tangents[0], tangents[1]);
    const double norm = norm_2(normal);
    KRATOS_ERROR_IF(norm <= std::numeric_limits<double>::min()) << "A shell element does not have area." << std::endl;
    return normal / norm;
}

/// A part of a section
struct Entity
{
    GeometryType::Pointer pGeometry;
    const GeometryType* pShell = nullptr; /// The shell of an edge
    double Thickness = 1.0;               /// Of the edges and of the shells
};

std::set<IndexType> GetNodeIds(const ModelPart& rModelPart)
{
    std::set<IndexType> ids;
    for (const auto& r_node : rModelPart.Nodes()) ids.insert(r_node.Id());
    return ids;
}

/// Boundaries of the elements, or the elements, that have all the nodes in the set. Each one is only one time, also if several elements share it
std::vector<Entity> FindEntities(
    ModelPart& rHostModelPart,
    const std::set<IndexType>& rNodeIds,
    const bool IsEdge)
{
    std::vector<Entity> entities;
    std::set<std::vector<IndexType>> found;
    const auto is_in_section = [&](const GeometryType& rGeometry) {
        return std::all_of(rGeometry.begin(), rGeometry.end(), [&](const Node& rNode) { return rNodeIds.count(rNode.Id()) > 0; });
    };
    const auto add = [&](GeometryType::Pointer pGeometry, const GeometryType* pShell, const double Thickness) {
        std::vector<IndexType> ids;
        for (const auto& r_node : *pGeometry) ids.push_back(r_node.Id());
        std::sort(ids.begin(), ids.end());
        if (found.insert(ids).second) entities.push_back({pGeometry, pShell, Thickness});
    };
    for (auto& r_element : rHostModelPart.Elements()) {
        auto& r_geometry = r_element.GetGeometry();
        if (std::none_of(r_geometry.begin(), r_geometry.end(), [&](const Node& rNode) { return rNodeIds.count(rNode.Id()) > 0; })) continue;
        KRATOS_ERROR_IF(r_geometry.WorkingSpaceDimension() != 3 || r_geometry.LocalSpaceDimension() < 2) << "The element " << r_element.Id() << " of the junction is not a solid in 3D nor a shell." << std::endl;
        if (r_geometry.LocalSpaceDimension() == 3) {
            auto faces = r_geometry.GenerateFaces();
            for (IndexType i = 0; i < faces.size(); ++i) {
                if (is_in_section(faces[i])) add(faces(i), nullptr, 1.0);
            }
        } else {
            KRATOS_ERROR_IF_NOT(r_element.GetProperties().Has(THICKNESS)) << "The shell " << r_element.Id() << " of the junction does not have THICKNESS." << std::endl;
            const double thickness = r_element.GetProperties()[THICKNESS];
            if (!IsEdge) {
                if (is_in_section(r_geometry)) add(r_element.pGetGeometry(), nullptr, thickness);
            } else {
                auto edges = r_geometry.GenerateEdges();
                for (IndexType i = 0; i < edges.size(); ++i) {
                    if (is_in_section(edges[i])) add(edges(i), &r_geometry, thickness);
                }
            }
        }
    }
    return entities;
}

/// Calls a function with the shape functions (a row of the matrix), the position and the area of each integration point
template<class TFunction>
void LoopOnPoints(
    const Entity& rEntity,
    TFunction&& rFunction)
{
    const auto& r_geometry = *rEntity.pGeometry;
    const auto positions = GetPositions(r_geometry);
    const bool is_line = r_geometry.LocalSpaceDimension() == 1;
    // The products of two interpolations, and the area
    const bool is_linear = is_line ? r_geometry.size() == 2 : r_geometry.size() <= 4;
    const auto method = is_linear ? GeometryData::IntegrationMethod::GI_GAUSS_2 : GeometryData::IntegrationMethod::GI_GAUSS_4;
    const auto& r_points = r_geometry.IntegrationPoints(method);
    const Matrix& r_values = r_geometry.ShapeFunctionsValues(method);
    Matrix derivatives;
    for (IndexType g = 0; g < r_points.size(); ++g) {
        r_geometry.ShapeFunctionsLocalGradients(derivatives, r_points[g]);
        const auto tangents = CalculateTangents(derivatives, positions);
        const double size = is_line ? norm_2(tangents[0]) : norm_2(MathUtils<double>::CrossProduct(tangents[0], tangents[1]));
        rFunction(r_values, g, Interpolate(r_values, g, positions), r_points[g].Weight() * size * rEntity.Thickness);
    }
}

/// Area and centroid
array_1d<double, 4> CalculateCentroid(const std::vector<Entity>& rEntities)
{
    array_1d<double, 4> result = ZeroVector(4);
    for (const auto& r_entity : rEntities) {
        LoopOnPoints(r_entity, [&](const Matrix&, const IndexType, const Array3& rPosition, const double Area) {
            result[0] += Area;
            for (IndexType k = 0; k < 3; ++k) result[k + 1] += Area * rPosition[k];
        });
    }
    for (IndexType k = 1; k < 4; ++k) result[k] /= result[0];
    return result;
}

/// The displacement and the rotation of a point from the displacements of the nodes of a section, and the rotations if there are any
Matrix CalculateMeanMotion(
    const std::vector<Entity>& rEntities,
    const std::map<IndexType, IndexType>& rPositions,
    const bool HasRotations,
    const Array3& rPoint)
{
    const IndexType block = HasRotations ? 6 : 3;
    const auto centroid = CalculateCentroid(rEntities);
    Array3 centre;
    for (IndexType k = 0; k < 3; ++k) centre[k] = centroid[k + 1];

    Matrix moments = ZeroMatrix(3, block * rPositions.size()), relation = ZeroMatrix(6, block * rPositions.size());
    Matrix3 inertia = ZeroMatrix(3, 3);
    for (const auto& r_entity : rEntities) {
        // The thickness of the edges also has inertia, except around the normal
        Matrix3 projection = ZeroMatrix(3, 3);
        if (r_entity.pShell) {
            const Array3 normal = CalculateNormal(*r_entity.pShell);
            noalias(projection) = std::pow(r_entity.Thickness, 2) / 12.0 * (IdentityMatrix(3) - outer_prod(normal, normal));
        }
        LoopOnPoints(r_entity, [&](const Matrix& rValues, const IndexType Point, const Array3& rPosition, const double Area) {
            const Array3 x = rPosition - centre;
            const Matrix3 cross_product = GetCrossProductMatrix(x);
            noalias(inertia) += Area * (inner_prod(x, x) * IdentityMatrix(3) - outer_prod(x, x) + projection);
            for (IndexType i = 0; i < rValues.size2(); ++i) {
                const IndexType column = block * rPositions.at((*r_entity.pGeometry)[i].Id());
                const double factor = Area * rValues(Point, i);
                for (IndexType k = 0; k < 3; ++k) {
                    relation(k, column + k) += factor / centroid[0];
                    for (IndexType l = 0; l < 3; ++l) {
                        moments(k, column + l) += factor * cross_product(k, l);
                        if (r_entity.pShell) moments(k, column + 3 + l) += factor * projection(k, l);
                    }
                }
            }
        });
    }
    Matrix3 inverse;
    double determinant;
    MathUtils<double>::InvertMatrix(inertia, inverse, determinant, -1.0);
    KRATOS_ERROR_IF(determinant <= 1.0e-18 * std::pow(inertia(0, 0) + inertia(1, 1) + inertia(2, 2), 3)) << "The section of a junction is a line without inertia." << std::endl;
    const Matrix rotation = prod(inverse, moments);
    const Matrix3 offset = GetCrossProductMatrix(rPoint - centre);
    for (IndexType j = 0; j < relation.size2(); ++j) {
        for (IndexType k = 0; k < 3; ++k) {
            relation(3 + k, j) = rotation(k, j);
            // Theta (cross) d
            for (IndexType l = 0; l < 3; ++l) relation(k, j) -= offset(k, l) * rotation(l, j);
        }
    }
    return relation;
}

/// Shape functions of the lines and their derivatives
void CalculateLineFunctions(
    const IndexType NumberOfNodes,
    const double Xi,
    std::array<double, 3>& rValues,
    std::array<double, 3>& rDerivatives)
{
    if (NumberOfNodes == 2) {
        rValues = {0.5 * (1.0 - Xi), 0.5 * (1.0 + Xi), 0.0};
        rDerivatives = {-0.5, 0.5, 0.0};
    } else {
        rValues = {0.5 * Xi * (Xi - 1.0), 0.5 * Xi * (Xi + 1.0), 1.0 - Xi * Xi};
        rDerivatives = {Xi - 0.5, Xi + 0.5, -2.0 * Xi};
    }
}

/// A point of the section between a shell and a solid
struct SectionPoint
{
    IndexType Entity;
    std::array<double, 3> Values, DualValues;
    double Z, Area;
    EmbeddedEntityUtility::Host Host;
};

} // namespace JunctionUtilityInternals

using namespace JunctionUtilityInternals;

/***********************************************************************************/
/***********************************************************************************/

void JunctionUtility::AddJunction(
    const DofsVectorType& rMasters,
    const DofsVectorType& rSlaves,
    std::function<Matrix()> CalculateRelation)
{
    KRATOS_TRY

    const auto get_key = [](const Dof<double>& rDof) { return std::make_pair(rDof.Id(), rDof.GetVariable().Key()); };
    std::set<std::pair<IndexType, IndexType>> slaves, masters;
    for (const auto& rp_dof : rSlaves) {
        KRATOS_ERROR_IF(rp_dof->IsFixed()) << "The node " << rp_dof->Id() << " follows the junction, and " << rp_dof->GetVariable().Name() << " is fixed." << std::endl;
        slaves.insert(get_key(*rp_dof));
    }
    for (const auto& rp_dof : rMasters) {
        KRATOS_ERROR_IF(slaves.count(get_key(*rp_dof))) << "The node " << rp_dof->Id() << " is in both sides of the junction." << std::endl;
        masters.insert(get_key(*rp_dof));
    }
    IndexType id = 0;
    for (const auto& r_constraint : mrModelPart.GetRootModelPart().MasterSlaveConstraints()) {
        id = std::max(id, r_constraint.Id());
        for (const auto& rp_dof : r_constraint.GetSlaveDofsVector()) {
            KRATOS_ERROR_IF(masters.count(get_key(*rp_dof)) || slaves.count(get_key(*rp_dof))) << "The node " << rp_dof->Id() << " of a junction already depends on other nodes by a constraint." << std::endl;
        }
        for (const auto& rp_dof : r_constraint.GetMasterDofsVector()) {
            KRATOS_ERROR_IF(slaves.count(get_key(*rp_dof))) << "The node " << rp_dof->Id() << " follows a junction, and other nodes depend on it by a constraint." << std::endl;
        }
    }

    const Matrix relation = CalculateRelation();
    DofsVectorType master_dofs = rMasters, slave_dofs = rSlaves;
    const Vector constant = ZeroVector(rSlaves.size());
    auto p_constraint = Kratos::make_shared<LinearMasterSlaveConstraint>(id + 1, master_dofs, slave_dofs, relation, constant);
    mrModelPart.AddMasterSlaveConstraint(p_constraint);
    mJunctions.push_back({p_constraint, rMasters, rSlaves, CalculateRelation});

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

array_1d<double, 4> JunctionUtility::JoinBeam(
    Node& rBeamNode,
    const ModelPart& rSectionModelPart,
    ModelPart& rHostModelPart)
{
    KRATOS_TRY

    const auto ids = GetNodeIds(rSectionModelPart);
    auto entities = FindEntities(rHostModelPart, ids, false);
    if (entities.empty()) entities = FindEntities(rHostModelPart, ids, true);
    KRATOS_ERROR_IF(entities.empty()) << "No element of " << rHostModelPart.FullName() << " has a face or an edge in " << rSectionModelPart.FullName() << "." << std::endl;
    const bool has_rotations = entities[0].pShell != nullptr;

    std::map<IndexType, IndexType> positions;
    DofsVectorType masters, slaves;
    for (const auto& r_entity : entities) {
        KRATOS_ERROR_IF((r_entity.pShell != nullptr) != has_rotations) << "The section " << rSectionModelPart.FullName() << " has faces of solids and edges of shells." << std::endl;
        for (auto& r_node : *r_entity.pGeometry) {
            if (!positions.try_emplace(r_node.Id(), positions.size()).second) continue;
            for (const auto* p_variable : displacements) masters.push_back(r_node.pGetDof(*p_variable));
            for (const auto* p_variable : rotations) {
                if (has_rotations) masters.push_back(r_node.pGetDof(*p_variable));
            }
        }
    }
    KRATOS_ERROR_IF_NOT(rBeamNode.HasDofFor(ROTATION_X)) << "The node " << rBeamNode.Id() << " of the beam does not have rotations." << std::endl;
    for (const auto* p_variable : displacements) slaves.push_back(rBeamNode.pGetDof(*p_variable));
    for (const auto* p_variable : rotations) slaves.push_back(rBeamNode.pGetDof(*p_variable));

    AddJunction(masters, slaves, [entities, positions, has_rotations, &rBeamNode]() {
        return CalculateMeanMotion(entities, positions, has_rotations, GetPosition(rBeamNode));
    });
    return CalculateCentroid(entities);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void JunctionUtility::JoinShellToSolid(
    const ModelPart& rEdgeModelPart,
    ModelPart& rShellModelPart,
    ModelPart& rSolidModelPart,
    const IndexType NumberOfDivisions,
    const double Tolerance)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(NumberOfDivisions == 0) << "The number of divisions must be positive." << std::endl;
    const auto entities = FindEntities(rShellModelPart, GetNodeIds(rEdgeModelPart), true);
    KRATOS_ERROR_IF(entities.empty()) << "No shell of " << rShellModelPart.FullName() << " has an edge in " << rEdgeModelPart.FullName() << "." << std::endl;

    // Points, with two of Gauss in each part. The dual functions are the combination D M^-1 N, with M_ij = int N_i N_j and D_ii = int N_i
    std::vector<SectionPoint> points;
    std::vector<array_1d<double, 3>> coordinates;
    const std::array<double, 2> gauss_points = {-1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0)};
    std::array<double, 3> values, derivatives;
    for (IndexType e = 0; e < entities.size(); ++e) {
        const auto& r_geometry = *entities[e].pGeometry;
        KRATOS_ERROR_IF(r_geometry.LocalSpaceDimension() != 1) << "The elements of " << rShellModelPart.FullName() << " are not shells." << std::endl;
        const IndexType number_of_nodes = r_geometry.size();
        KRATOS_ERROR_IF(number_of_nodes > 3) << "Only edges with two or three nodes can be joined to a solid." << std::endl;
        const Array3 normal = CalculateNormal(*entities[e].pShell);
        const double thickness = entities[e].Thickness;

        struct LinePoint { std::array<double, 3> Values; Array3 Position; double Length; };
        std::vector<LinePoint> line_points;
        Matrix mass = ZeroMatrix(number_of_nodes, number_of_nodes);
        Vector integrals = ZeroVector(number_of_nodes);
        for (IndexType d = 0; d < NumberOfDivisions; ++d) {
            for (const double gauss_point : gauss_points) {
                const double xi = -1.0 + (2.0 * d + 1.0 + gauss_point) / NumberOfDivisions;
                CalculateLineFunctions(number_of_nodes, xi, values, derivatives);
                Array3 position = ZeroVector(3), tangent = ZeroVector(3);
                for (IndexType i = 0; i < number_of_nodes; ++i) {
                    const Array3 node_position = GetPosition(r_geometry[i]);
                    noalias(position) += values[i] * node_position;
                    noalias(tangent) += derivatives[i] * node_position;
                }
                const double length = norm_2(tangent) / NumberOfDivisions;
                line_points.push_back({values, position, length});
                for (IndexType i = 0; i < number_of_nodes; ++i) {
                    integrals[i] += length * values[i];
                    for (IndexType j = 0; j < number_of_nodes; ++j) mass(i, j) += length * values[i] * values[j];
                }
            }
        }
        Matrix inverse(number_of_nodes, number_of_nodes);
        double determinant;
        MathUtils<double>::InvertMatrix(mass, inverse, determinant);

        for (const auto& r_line_point : line_points) {
            std::array<double, 3> dual_values = {0.0, 0.0, 0.0};
            for (IndexType i = 0; i < number_of_nodes; ++i) {
                for (IndexType j = 0; j < number_of_nodes; ++j) dual_values[i] += integrals[i] * inverse(i, j) * r_line_point.Values[j];
            }
            for (IndexType d = 0; d < NumberOfDivisions; ++d) {
                for (const double gauss_point : gauss_points) {
                    const double z = 0.5 * thickness * (-1.0 + (2.0 * d + 1.0 + gauss_point) / NumberOfDivisions);
                    points.push_back({e, r_line_point.Values, dual_values, z, r_line_point.Length * 0.5 * thickness / NumberOfDivisions, {}});
                    // The search is in the initial configuration
                    coordinates.push_back(r_line_point.Position + z * normal);
                }
            }
        }
    }
    for (const auto& r_node : rEdgeModelPart.Nodes()) {
        KRATOS_ERROR_IF(norm_2(r_node.FastGetSolutionStepValue(DISPLACEMENT)) > 0.0) << "The shell must be joined to the solid before they move." << std::endl;
    }
    const auto hosts = EmbeddedEntityUtility::FindHosts(coordinates, rSolidModelPart, Tolerance);
    for (IndexType i = 0; i < points.size(); ++i) {
        points[i].Host = hosts[i];
        KRATOS_ERROR_IF(hosts[i].pElement->GetGeometry().LocalSpaceDimension() != 3) << "The element " << hosts[i].pElement->Id() << " of " << rSolidModelPart.FullName() << " is not a solid." << std::endl;
    }

    // The equations of each node
    struct NodePart { IndexType Point; double Factor; };
    std::map<IndexType, std::vector<NodePart>> node_parts;
    std::map<IndexType, Node::Pointer> nodes;
    std::map<IndexType, std::set<IndexType>> node_entities;
    for (IndexType p = 0; p < points.size(); ++p) {
        const auto& r_geometry = *entities[points[p].Entity].pGeometry;
        for (IndexType i = 0; i < r_geometry.size(); ++i) {
            const IndexType id = r_geometry[i].Id();
            nodes[id] = r_geometry(i);
            node_entities[id].insert(points[p].Entity);
            node_parts[id].push_back({p, points[p].DualValues[i] * points[p].Area});
        }
    }
    const auto calculate_normal = [entities](const std::set<IndexType>& rEntities) {
        Array3 normal = ZeroVector(3);
        for (const IndexType e : rEntities) {
            const Array3 entity_normal = CalculateNormal(*entities[e].pShell);
            // The shells can have opposite orientations
            noalias(normal) += (inner_prod(entity_normal, normal) < 0.0 ? -1.0 : 1.0) * entity_normal;
        }
        return Array3(normal / norm_2(normal));
    };

    for (const auto& r_pair : node_parts) {
        const IndexType id = r_pair.first;
        auto& r_node = *nodes[id];
        const auto& r_entities = node_entities[id];
        const Array3 normal = calculate_normal(r_entities);
        for (const IndexType e : r_entities) {
            KRATOS_ERROR_IF(std::abs(inner_prod(CalculateNormal(*entities[e].pShell), normal)) < 0.9) << "The shells of the edge have different planes in the node " << id << ". Join only one of them to the solid." << std::endl;
        }
        KRATOS_ERROR_IF_NOT(r_node.HasDofFor(ROTATION_X)) << "The node " << id << " of the shell does not have rotations." << std::endl;

        // The rotation around the normal is free, so the component with the largest part of it is a master
        IndexType free = 0;
        for (IndexType k = 1; k < 3; ++k) {
            if (std::abs(normal[k]) > std::abs(normal[free])) free = k;
        }
        std::map<IndexType, IndexType> positions;
        DofsVectorType masters, slaves;
        std::map<IndexType, std::pair<double, std::vector<double>>> columns; // By node, the mean value and one moment for each entity, because their normals can be different
        double area = 0.0, inertia = 0.0;
        std::map<IndexType, IndexType> entity_positions;
        for (const IndexType e : r_entities) entity_positions.emplace(e, entity_positions.size());
        for (const auto& r_part : r_pair.second) {
            const auto& r_point = points[r_part.Point];
            auto& r_host = r_point.Host.pElement->GetGeometry();
            area += r_part.Factor;
            inertia += r_part.Factor * r_point.Z * r_point.Z;
            for (IndexType i = 0; i < r_host.size(); ++i) {
                if (std::abs(r_point.Host.ShapeFunctions[i]) < 1.0e-12) continue;
                auto& r_column = columns.try_emplace(r_host[i].Id(), 0.0, std::vector<double>(r_entities.size(), 0.0)).first->second;
                if (positions.try_emplace(r_host[i].Id(), positions.size()).second) {
                    for (const auto* p_variable : displacements) masters.push_back(r_host[i].pGetDof(*p_variable));
                }
                r_column.first += r_part.Factor * r_point.Host.ShapeFunctions[i];
                r_column.second[entity_positions[r_point.Entity]] += r_part.Factor * r_point.Z * r_point.Host.ShapeFunctions[i];
            }
        }
        for (const auto* p_variable : displacements) slaves.push_back(r_node.pGetDof(*p_variable));
        for (IndexType k = 0; k < 3; ++k) {
            if (k != free) slaves.push_back(r_node.pGetDof(*rotations[k]));
        }
        masters.push_back(r_node.pGetDof(*rotations[free]));

        AddJunction(masters, slaves, [entities, r_entities, positions, columns, area, inertia, free, calculate_normal]() {
            Matrix relation = ZeroMatrix(5, 3 * positions.size() + 1);
            const Array3 normal = calculate_normal(r_entities);
            // The part of the rotation that is tangent to the shell is n (cross) w, with w = int l_2 z u / int l_2 z^2
            Matrix tangent = ZeroMatrix(3, 3 * positions.size());
            IndexType index = 0;
            for (const IndexType e : r_entities) {
                const Matrix3 cross_product = GetCrossProductMatrix(CalculateNormal(*entities[e].pShell));
                for (const auto& r_column : columns) {
                    const IndexType column = 3 * positions.at(r_column.first);
                    for (IndexType k = 0; k < 3; ++k) {
                        for (IndexType l = 0; l < 3; ++l) tangent(k, column + l) += cross_product(k, l) * r_column.second.second[index] / inertia;
                    }
                }
                ++index;
            }
            for (const auto& r_column : columns) {
                for (IndexType k = 0; k < 3; ++k) relation(k, 3 * positions.at(r_column.first) + k) = r_column.second.first / area;
            }
            IndexType row = 3;
            for (IndexType k = 0; k < 3; ++k) {
                if (k == free) continue;
                const double ratio = normal[k] / normal[free];
                for (IndexType j = 0; j < tangent.size2(); ++j) relation(row, j) = tangent(k, j) - ratio * tangent(free, j);
                relation(row, tangent.size2()) = ratio;
                ++row;
            }
            return relation;
        });
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void JunctionUtility::Update()
{
    KRATOS_TRY

    const auto& r_process_info = mrModelPart.GetProcessInfo();
    for (auto& r_junction : mJunctions) {
        const Matrix relation = r_junction.CalculateRelation();
        Vector constant(r_junction.Slaves.size());
        for (IndexType i = 0; i < constant.size(); ++i) {
            constant[i] = r_junction.Slaves[i]->GetSolutionStepValue();
            for (IndexType j = 0; j < relation.size2(); ++j) constant[i] -= relation(i, j) * r_junction.Masters[j]->GetSolutionStepValue();
        }
        r_junction.pConstraint->SetLocalSystem(relation, constant, r_process_info);
    }

    KRATOS_CATCH("")
}

} // namespace Kratos
