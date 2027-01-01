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
#include <cmath>
#include <functional>
#include <limits>
#include <tuple>
#include <typeindex>

// Project includes
#include "includes/kratos_components.h"
#include "utilities/compare_elements_and_conditions_utility.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "custom_utilities/crack_insertion_utility.h"

namespace Kratos
{

namespace
{

using CrackArray3 = array_1d<double, 3>;

CrackArray3 CalculateCrackUnit(const CrackArray3& rVector)
{
    const double norm = norm_2(rVector);
    return norm > 0.0 ? CrackArray3(rVector / norm) : rVector;
}

/// Coordinates of the nearest point of a segment
std::array<double, 3> ProjectOnSegment(const CrackArray3& rPoint, const CrackArray3& rA, const CrackArray3& rB)
{
    const CrackArray3 edge = rB - rA;
    const double length = inner_prod(edge, edge);
    const double t = length > 0.0 ? std::clamp(inner_prod(rPoint - rA, edge) / length, 0.0, 1.0) : 0.0;
    return {1.0 - t, t, 0.0};
}

/// Coordinates of the nearest point of a triangle
std::array<double, 3> ProjectOnTriangle(const CrackArray3& rPoint, const CrackArray3& rA, const CrackArray3& rB, const CrackArray3& rC)
{
    const CrackArray3 u = rB - rA, v = rC - rA, w = rPoint - rA;
    const double uu = inner_prod(u, u), uv = inner_prod(u, v), vv = inner_prod(v, v), wu = inner_prod(w, u), wv = inner_prod(w, v);
    const double determinant = uu * vv - uv * uv;
    const double b = (vv * wu - uv * wv) / determinant, c = (uu * wv - uv * wu) / determinant;
    if (b >= 0.0 && c >= 0.0 && b + c <= 1.0) return {1.0 - b - c, b, c};
    const auto ab = ProjectOnSegment(rPoint, rA, rB), bc = ProjectOnSegment(rPoint, rB, rC), ca = ProjectOnSegment(rPoint, rC, rA);
    const std::array<std::array<double, 3>, 3> candidates = {{{ab[0], ab[1], 0.0}, {0.0, bc[0], bc[1]}, {ca[1], 0.0, ca[0]}}};
    double minimum = std::numeric_limits<double>::max();
    std::array<double, 3> result = candidates[0];
    for (const auto& r_candidate : candidates) {
        const CrackArray3 difference = rPoint - r_candidate[0] * rA - r_candidate[1] * rB - r_candidate[2] * rC;
        const double distance = inner_prod(difference, difference);
        if (distance < minimum) {
            minimum = distance;
            result = r_candidate;
        }
    }
    return result;
}

std::vector<std::vector<int>> GetFaces(const std::vector<int>& rNodes)
{
    if (rNodes.size() == 3) return {{rNodes[0], rNodes[1]}, {rNodes[1], rNodes[2]}, {rNodes[2], rNodes[0]}};
    return {{rNodes[0], rNodes[2], rNodes[1]}, {rNodes[0], rNodes[1], rNodes[3]}, {rNodes[1], rNodes[2], rNodes[3]}, {rNodes[0], rNodes[3], rNodes[2]}};
}

std::vector<int> GetSorted(std::vector<int> Nodes)
{
    std::sort(Nodes.begin(), Nodes.end());
    return Nodes;
}

bool Contains(const std::vector<int>& rNodes, const int NodeIndex)
{
    return std::find(rNodes.begin(), rNodes.end(), NodeIndex) != rNodes.end();
}

std::string GetQuadraticName(const std::string& rName, const int LocalDimension)
{
    if (LocalDimension == 0) return rName;
    const std::string linear = LocalDimension == 3 ? "3D4N" : (LocalDimension == 2 ? "D3N" : "D2N");
    const std::string quadratic = LocalDimension == 3 ? "3D10N" : (LocalDimension == 2 ? "D6N" : "D3N");
    const std::size_t position = rName.rfind(linear);
    KRATOS_ERROR_IF(position == std::string::npos) << "The quadratic version of " << rName << " is not known." << std::endl;
    return rName.substr(0, position) + quadratic + rName.substr(position + linear.size());
}

} // namespace

CrackInsertionUtility::CrackInsertionUtility(
    ModelPart& rModelPart,
    const Matrix& rPoints,
    const ConnectivitiesType& rCells,
    const ConnectivitiesType& rFronts,
    Parameters ThisParameters)
    : mrModelPart(rModelPart),
      mCells(rCells),
      mFronts(rFronts)
{
    KRATOS_TRY

    ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters());
    mFrontSize = ThisParameters["front_size"].GetDouble();
    mRefinementRadius = ThisParameters["refinement_radius"].GetDouble();
    mGrowth = ThisParameters["growth"].GetDouble();
    mSnappingRatio = ThisParameters["snapping_ratio"].GetDouble();
    mIsQuadratic = ThisParameters["quadratic"].GetBool();
    mFrontPart = ThisParameters["front_part"].GetString();
    mLipsPart = ThisParameters["lips_part"].GetString();
    mLipsCondition = ThisParameters["lips_condition"].GetString();
    KRATOS_ERROR_IF(rModelPart.IsSubModelPart()) << "The crack must be inserted in a root model part." << std::endl;
    KRATOS_ERROR_IF(mGrowth <= 0.0) << "\"growth\" must be positive." << std::endl;
    KRATOS_ERROR_IF(mSnappingRatio < 0.0 || mSnappingRatio > 0.5) << "\"snapping_ratio\" must be between 0 and 0.5." << std::endl;
    KRATOS_ERROR_IF(mCells.empty() || mFronts.empty()) << "The crack must have cells and fronts." << std::endl;

    mDimension = mCells[0].size();
    KRATOS_ERROR_IF(rPoints.size2() != 3) << "The points of the crack must have three coordinates." << std::endl;
    mPoints.resize(rPoints.size1());
    for (IndexType i = 0; i < mPoints.size(); ++i) for (IndexType j = 0; j < 3; ++j) mPoints[i][j] = rPoints(i, j);

    // Normals, which are weighted with the angles in the points of a surface, as they give the right sign of the distance
    mPointNormals.assign(mPoints.size(), ZeroVector(3));
    mPointDirections.assign(mPoints.size(), ZeroVector(3));
    mPointFronts.assign(mPoints.size(), -1);
    mIsBorder.assign(mPoints.size(), false);
    std::vector<int> number_of_cells(mPoints.size(), 0);
    for (const auto& r_cell : mCells) {
        KRATOS_ERROR_IF(static_cast<int>(r_cell.size()) != mDimension) << "All the cells of the crack must be segments, or all triangles." << std::endl;
        for (const IndexType i : r_cell) KRATOS_ERROR_IF(i >= mPoints.size()) << "The cells of the crack have the point " << i << ", which does not exist." << std::endl;
        Array3 normal = ZeroVector(3), center = ZeroVector(3);
        for (const IndexType i : r_cell) center += mPoints[i] / mDimension;
        const Array3 first = mPoints[r_cell[1]] - mPoints[r_cell[0]];
        if (mDimension == 2) {
            normal[0] = -first[1];
            normal[1] = first[0];
        } else {
            normal = MathUtils<double>::CrossProduct(first, Array3(mPoints[r_cell[2]] - mPoints[r_cell[0]]));
        }
        KRATOS_ERROR_IF(norm_2(normal) <= 0.0) << "The crack has a cell without area." << std::endl;
        normal = CalculateCrackUnit(normal);
        double radius = 0.0;
        for (int k = 0; k < mDimension; ++k) {
            const IndexType i = r_cell[k];
            radius = std::max(radius, norm_2(mPoints[i] - center));
            ++number_of_cells[i];
            if (mDimension == 2) {
                mPointNormals[i] += normal;
            } else {
                const Array3 a = CalculateCrackUnit(mPoints[r_cell[(k + 1) % 3]] - mPoints[i]), b = CalculateCrackUnit(mPoints[r_cell[(k + 2) % 3]] - mPoints[i]);
                mPointNormals[i] += std::acos(std::clamp(inner_prod(a, b), -1.0, 1.0)) * normal;
                auto& r_edge = mCellEdges.try_emplace(std::minmax(i, r_cell[(k + 1) % 3]), Array3(ZeroVector(3)), 0).first->second;
                r_edge.first += normal;
                ++r_edge.second;
                KRATOS_ERROR_IF(r_edge.second > 2) << "The crack has an edge with more than two triangles." << std::endl;
            }
        }
        mCellNormals.push_back(normal);
        mCellCenters.push_back(center);
        mCellRadii.push_back(radius);
    }
    for (auto& r_normal : mPointNormals) r_normal = CalculateCrackUnit(r_normal);
    for (auto& r_edge : mCellEdges) {
        r_edge.second.first = CalculateCrackUnit(r_edge.second.first);
        if (r_edge.second.second == 1) mIsBorder[r_edge.first.first] = mIsBorder[r_edge.first.second] = true;
    }
    if (mDimension == 2) for (IndexType i = 0; i < mPoints.size(); ++i) mIsBorder[i] = number_of_cells[i] == 1;

    // Directions of the fronts
    for (IndexType f = 0; f < mFronts.size(); ++f) {
        const auto& r_front = mFronts[f];
        for (const IndexType i : r_front) {
            KRATOS_ERROR_IF(i >= mPoints.size() || !mIsBorder[i]) << "The point " << i << " of the front is not in a border of the crack." << std::endl;
            mPointFronts[i] = f;
        }
        if (mDimension == 2) {
            KRATOS_ERROR_IF(r_front.size() != 1) << "In 2D a front must have one point." << std::endl;
            continue;
        }
        KRATOS_ERROR_IF(r_front.size() < 2) << "In 3D a front must have two points at least." << std::endl;
        for (IndexType k = 0; k + 1 < r_front.size(); ++k) {
            const auto it_edge = mCellEdges.find(std::minmax(r_front[k], r_front[k + 1]));
            KRATOS_ERROR_IF(it_edge == mCellEdges.end() || it_edge->second.second == 2) << "The points " << r_front[k] << " and " << r_front[k + 1] << " of the front are not joined by a border of the crack." << std::endl;
            it_edge->second.second = -1 - static_cast<int>(f);
        }
    }
    for (IndexType c = 0; c < mCells.size(); ++c) {
        const auto& r_cell = mCells[c];
        for (int k = 0; k < mDimension; ++k) {
            const IndexType i = r_cell[k], j = r_cell[(k + 1) % mDimension];
            if (mDimension == 2) {
                if (mPointFronts[i] >= 0) mPointDirections[i] = CalculateCrackUnit(mPoints[i] - mPoints[j]);
            } else if (mCellEdges[std::minmax(i, j)].second < 0) {
                Array3 direction = MathUtils<double>::CrossProduct(Array3(mPoints[j] - mPoints[i]), mCellNormals[c]);
                mPointDirections[i] += direction;
                mPointDirections[j] += direction;
            }
        }
    }
    for (IndexType i = 0; i < mPoints.size(); ++i) mPointDirections[i] = CalculateCrackUnit(mPointDirections[i] - inner_prod(mPointDirections[i], mPointNormals[i]) * mPointNormals[i]);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Parameters CrackInsertionUtility::GetDefaultParameters()
{
    return Parameters(R"({
        "front_size"        : 0.0,
        "refinement_radius" : 0.0,
        "growth"            : 0.5,
        "snapping_ratio"    : 0.25,
        "quadratic"         : false,
        "front_part"        : "CrackFront",
        "lips_part"         : "CrackLips",
        "lips_condition"    : ""
    })");
}

/***********************************************************************************/
/***********************************************************************************/

double CrackInsertionUtility::CalculateFrontDistance(const Array3& rPoint) const
{
    double distance = std::numeric_limits<double>::max();
    for (const auto& r_front : mFronts) {
        if (r_front.size() == 1) distance = std::min(distance, norm_2(rPoint - mPoints[r_front[0]]));
        for (IndexType k = 0; k + 1 < r_front.size(); ++k) {
            const Array3 &r_a = mPoints[r_front[k]], &r_b = mPoints[r_front[k + 1]];
            const auto weights = ProjectOnSegment(rPoint, r_a, r_b);
            distance = std::min(distance, norm_2(rPoint - weights[0] * r_a - weights[1] * r_b));
        }
    }
    return distance;
}

/***********************************************************************************/
/***********************************************************************************/

CrackInsertionUtility::Location CrackInsertionUtility::Locate(const Array3& rPoint) const
{
    // The nearest cell
    double minimum = std::numeric_limits<double>::max();
    std::array<double, 3> weights{};
    IndexType cell = 0;
    for (IndexType c = 0; c < mCells.size(); ++c) {
        const double bound = norm_2(rPoint - mCellCenters[c]) - mCellRadii[c];
        if (bound > minimum) continue;
        const auto& r_cell = mCells[c];
        const auto candidate = mDimension == 2 ? ProjectOnSegment(rPoint, mPoints[r_cell[0]], mPoints[r_cell[1]]) : ProjectOnTriangle(rPoint, mPoints[r_cell[0]], mPoints[r_cell[1]], mPoints[r_cell[2]]);
        Array3 difference = rPoint;
        for (int k = 0; k < mDimension; ++k) difference -= candidate[k] * mPoints[r_cell[k]];
        const double distance = norm_2(difference);
        if (distance < minimum) {
            minimum = distance;
            weights = candidate;
            cell = c;
        }
    }

    // The point, edge or interior of the cell that it has
    Array3 projection = ZeroVector(3);
    std::vector<std::pair<IndexType, double>> points;
    for (int k = 0; k < mDimension; ++k) {
        projection += weights[k] * mPoints[mCells[cell][k]];
        if (weights[k] > 1.0e-10) points.emplace_back(mCells[cell][k], weights[k]);
    }
    const Array3 difference = rPoint - projection;
    Location location;
    Array3 normal = mCellNormals[cell];
    int front = -1;
    bool is_border = false;
    if (points.size() == 1) {
        normal = mPointNormals[points[0].first];
        front = mPointFronts[points[0].first];
        is_border = mIsBorder[points[0].first];
    } else if (points.size() == 2 && mDimension == 3) {
        const auto& r_edge = mCellEdges.find(std::minmax(points[0].first, points[1].first))->second;
        normal = r_edge.first;
        is_border = r_edge.second < 2;
        if (r_edge.second < 0) {
            front = -1 - r_edge.second;
            normal = CalculateCrackUnit(points[0].second * mPointNormals[points[0].first] + points[1].second * mPointNormals[points[1].first]);
        }
    }

    const double product = inner_prod(difference, normal);
    location.Phi = is_border ? product : std::copysign(minimum, product);
    if (front >= 0) {
        Array3 direction = ZeroVector(3);
        for (const auto& [i, weight] : points) direction += weight * mPointDirections[i];
        location.Psi = inner_prod(difference, CalculateCrackUnit(direction));
        location.Front = front;
    } else {
        // Out of the other borders there is no crack
        const double outside = is_border ? norm_2(difference - product * normal) : 0.0;
        location.Psi = outside > 1.0e-9 * mCellRadii[cell] ? outside : -CalculateFrontDistance(projection);
    }
    if (mFronts.size() > 1 && front < 0) {
        double distance = std::numeric_limits<double>::max();
        for (IndexType f = 0; f < mFronts.size(); ++f) {
            for (const IndexType i : mFronts[f]) {
                const double candidate = norm_2(projection - mPoints[i]);
                if (candidate < distance) {
                    distance = candidate;
                    location.Front = f;
                }
            }
        }
    }
    return location;
}

/***********************************************************************************/
/***********************************************************************************/

void CrackInsertionUtility::ReadMesh()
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
        KRATOS_ERROR_IF(rGeometry.size() != rGeometry.LocalSpaceDimension() + 1) << "The crack can only be inserted in meshes of linear triangles or tetrahedra, but there is an entity with the geometry:\n" << rGeometry << std::endl;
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
    KRATOS_ERROR_IF(mOldElements.empty()) << "The model part " << mrModelPart.FullName() << " does not have elements of dimension " << mDimension << ", as the crack." << std::endl;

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
        mSkinNormals.push_back(CalculateCrackUnit(normal));
    }
}

/***********************************************************************************/
/***********************************************************************************/

double CrackInsertionUtility::CalculateQuality(const Entity& rEntity) const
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

double CrackInsertionUtility::GetMinimumQuality() const
{
    return mMinimumQuality;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<int> CrackInsertionUtility::GetEntities(const EntityType Type, const int First, const int Second) const
{
    std::vector<int> result;
    for (const int e : mNodeEntities[Type][First]) if (Contains(mEntities[Type][e].Nodes, Second)) result.push_back(e);
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<CrackInsertionUtility::EdgeType> CrackInsertionUtility::GetEdges(const std::vector<int>& rNodes) const
{
    std::vector<EdgeType> edges;
    for (IndexType i = 0; i < rNodes.size(); ++i) for (IndexType j = i + 1; j < rNodes.size(); ++j) edges.push_back(std::minmax(rNodes[i], rNodes[j]));
    return edges;
}

/***********************************************************************************/
/***********************************************************************************/

bool CrackInsertionUtility::HasPart(const int NodeIndex, const int Part) const
{
    if (Contains(mFreeParts[NodeIndex], Part)) return true;
    for (const auto type : {CONDITION, LOWER, BODY}) {
        for (const int e : mNodeEntities[type][NodeIndex]) if (Contains(mEntityParts[type][mEntities[type][e].Origin], Part)) return true;
    }
    return false;
}

/***********************************************************************************/
/***********************************************************************************/

int CrackInsertionUtility::AddNode(const int First, const int Second, const double Ratio)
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

int CrackInsertionUtility::Bisect(const int First, const int Second, const double Ratio)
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

bool CrackInsertionUtility::Move(const int Moved, const int Other, const double Ratio)
{
    const Array3 displacement = Ratio * (mNodes[Other] - mNodes[Moved]);
    const double length = norm_2(displacement);
    for (const int s : mNodeEntities[SKIN][Moved]) {
        if (std::abs(inner_prod(mSkinNormals[mEntities[SKIN][s].Origin], displacement)) > 1.0e-6 * length) return false;
    }
    for (const auto type : {CONDITION, LOWER}) {
        // The points and lines with loads or bars do not move, except if they are divided by the surface
        for (const int e : mNodeEntities[type][Moved]) if (mEntities[type][e].Nodes.size() < static_cast<IndexType>(mDimension) && !Contains(mEntities[type][e].Nodes, Other)) return false;
    }
    std::vector<double> qualities;
    for (const int e : mNodeEntities[BODY][Moved]) qualities.push_back(CalculateQuality(mEntities[BODY][e]));
    const Array3 old_coordinates = mNodes[Moved];
    mNodes[Moved] += displacement;
    for (IndexType k = 0; k < qualities.size(); ++k) {
        if (CalculateQuality(mEntities[BODY][mNodeEntities[BODY][Moved][k]]) < std::min(0.15, 0.5 * qualities[k])) {
            mNodes[Moved] = old_coordinates;
            return false;
        }
    }
    return true;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TFunction>
bool CrackInsertionUtility::FindRoot(TFunction&& rFunction, const double FirstValue, const double SecondValue, const double Tolerance, double& rRatio)
{
    double a = 0.0, b = 1.0, fa = FirstValue, fb = SecondValue;
    for (int i = 0; i < 60; ++i) {
        rRatio = a + (b - a) * fa / (fa - fb);
        if (i % 3 == 2) rRatio = 0.5 * (a + b);
        const double f = rFunction(rRatio);
        if (std::abs(f) < Tolerance) return true;
        if (f * fa > 0.0) {
            a = rRatio;
            fa = f;
        } else {
            b = rRatio;
            fb = f;
        }
    }
    return false;
}

/***********************************************************************************/
/***********************************************************************************/

void CrackInsertionUtility::Refine()
{
    if (mFrontSize <= 0.0) return;

    const auto get_longest_edge = [&](const int ElementIndex) {
        std::pair<double, EdgeType> longest(-1.0, EdgeType());
        for (const auto& r_edge : GetEdges(mEntities[BODY][ElementIndex].Nodes)) longest = std::max(longest, std::make_pair(CalculateLength(r_edge.first, r_edge.second), r_edge));
        return longest;
    };
    const auto is_large = [&](const int ElementIndex) {
        Array3 center = ZeroVector(3);
        const auto& r_nodes = mEntities[BODY][ElementIndex].Nodes;
        for (const int i : r_nodes) center += mNodes[i] / r_nodes.size();
        const double length = get_longest_edge(ElementIndex).first;
        // The distance is at least the one of the center minus the length
        const double distance = std::max(0.0, CalculateFrontDistance(center) - 0.5 * length);
        return length > 1.4 * (mFrontSize + mGrowth * std::max(0.0, distance - mRefinementRadius));
    };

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
        KRATOS_ERROR_IF(mEntities[BODY].size() > 20000000) << "The refinement near the front needs too many elements. The size of the front is " << mFrontSize << std::endl;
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

std::vector<int> CrackInsertionUtility::ApplyCrossings(std::vector<std::pair<EdgeType, double>>& rCrossings)
{
    // The nearest nodes are moved first
    std::vector<std::tuple<double, int, int>> moves;
    for (const auto& [r_edge, ratio] : rCrossings) {
        if (ratio < mSnappingRatio) moves.emplace_back(ratio, r_edge.first, r_edge.second);
        if (1.0 - ratio < mSnappingRatio) moves.emplace_back(1.0 - ratio, r_edge.second, r_edge.first);
    }
    std::sort(moves.begin(), moves.end());
    std::unordered_set<int> moved_nodes;
    std::vector<int> nodes;
    for (const auto& [ratio, moved, other] : moves) {
        if (moved_nodes.count(moved) > 0 || moved_nodes.count(other) > 0 || !Move(moved, other, ratio)) continue;
        moved_nodes.insert(moved);
        nodes.push_back(moved);
    }
    // The longest edges are divided first. The result would be right with any order, but it must not depend on the one of the containers
    std::sort(rCrossings.begin(), rCrossings.end());
    for (const auto& [r_edge, ratio] : rCrossings) {
        if (moved_nodes.count(r_edge.first) > 0 || moved_nodes.count(r_edge.second) > 0) continue;
        nodes.push_back(Bisect(r_edge.first, r_edge.second, ratio));
    }
    return nodes;
}

/***********************************************************************************/
/***********************************************************************************/

void CrackInsertionUtility::Cut()
{
    const IndexType number_of_nodes = mNodes.size();
    mPhi.resize(number_of_nodes);
    mPsi.resize(number_of_nodes);
    IndexPartition<IndexType>(number_of_nodes).for_each([&](const IndexType i) {
        const auto location = Locate(mNodes[i]);
        double length = std::numeric_limits<double>::max();
        for (const int e : mNodeEntities[BODY][i]) for (const int j : mEntities[BODY][e].Nodes) if (j != static_cast<int>(i)) length = std::min(length, CalculateLength(i, j));
        mPhi[i] = std::abs(location.Phi) < 1.0e-6 * length ? 0.0 : location.Phi;
        mPsi[i] = std::abs(location.Psi) < 1.0e-6 * length ? 0.0 : location.Psi;
    });

    std::vector<EdgeType> edges;
    for (const auto& r_entity : mEntities[BODY]) {
        for (const auto& r_edge : GetEdges(r_entity.Nodes)) if (mPhi[r_edge.first] * mPhi[r_edge.second] < 0.0) edges.push_back(r_edge);
    }
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());

    // Only until some elements ahead of the front
    std::vector<double> ratios(edges.size(), -1.0);
    IndexPartition<IndexType>(edges.size()).for_each([&](const IndexType k) {
        const auto [i, j] = edges[k];
        const double length = norm_2(mNodes[i] - mNodes[j]);
        double ratio = 0.0;
        Location location;
        const Array3 first = mNodes[i], second = mNodes[j];
        const bool is_found = FindRoot([&](const double Ratio) {
            location = Locate((1.0 - Ratio) * first + Ratio * second);
            return location.Phi;
        }, mPhi[i], mPhi[j], 1.0e-9 * length, ratio);
        if (is_found && location.Psi < 2.0 * length) ratios[k] = ratio;
    });
    std::vector<std::pair<EdgeType, double>> crossings;
    for (IndexType k = 0; k < edges.size(); ++k) if (ratios[k] >= 0.0) crossings.emplace_back(edges[k], ratios[k]);

    const auto nodes = ApplyCrossings(crossings);
    mPhi.resize(mNodes.size(), 0.0);
    mPsi.resize(mNodes.size(), 0.0);
    for (const int i : nodes) {
        mPhi[i] = 0.0;
        mPsi[i] = Locate(mNodes[i]).Psi;
    }
}

/***********************************************************************************/
/***********************************************************************************/

void CrackInsertionUtility::CutFront()
{
    std::vector<std::pair<EdgeType, double>> crossings;
    std::map<EdgeType, bool> edges;
    for (const auto& r_entity : mEntities[BODY]) {
        for (const auto& r_edge : GetEdges(r_entity.Nodes)) {
            if (mPhi[r_edge.first] == 0.0 && mPhi[r_edge.second] == 0.0 && mPsi[r_edge.first] * mPsi[r_edge.second] < 0.0) edges[r_edge] = true;
        }
    }
    for (const auto& r_item : edges) {
        const auto [i, j] = r_item.first;
        const double length = CalculateLength(i, j);
        const Array3 first = mNodes[i], second = mNodes[j];
        double ratio = 0.0;
        // The edge can be between two parts of the crack
        if (std::max(std::abs(mPsi[i]), std::abs(mPsi[j])) > 2.0 * length) continue;
        if (!FindRoot([&](const double Ratio) { return Locate((1.0 - Ratio) * first + Ratio * second).Psi; }, mPsi[i], mPsi[j], 1.0e-9 * length, ratio)) continue;
        crossings.emplace_back(r_item.first, ratio);
    }
    const auto nodes = ApplyCrossings(crossings);
    mPhi.resize(mNodes.size(), 0.0);
    mPsi.resize(mNodes.size(), 0.0);
    for (const int i : nodes) mPhi[i] = mPsi[i] = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<CrackInsertionUtility::IndexType> CrackInsertionUtility::Insert()
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(mNodes.empty()) << "The crack has already been inserted." << std::endl;
    ReadMesh();
    Refine();
    Cut();
    CutFront();
    return Separate();

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<CrackInsertionUtility::IndexType> CrackInsertionUtility::Separate()
{
    struct Face
    {
        std::vector<int> Nodes;
        std::vector<int> Elements;
    };
    std::map<std::vector<int>, Face> faces;
    const auto find_faces = [&]() {
        faces.clear();
        for (IndexType e = 0; e < mEntities[BODY].size(); ++e) {
            for (const auto& r_face : GetFaces(mEntities[BODY][e].Nodes)) {
                if (std::any_of(r_face.begin(), r_face.end(), [&](const int i) { return mPhi[i] != 0.0 || mPsi[i] > 0.0; })) continue;
                auto& r_data = faces[GetSorted(r_face)];
                if (r_data.Elements.empty()) r_data.Nodes = r_face;
                r_data.Elements.push_back(e);
            }
        }
        for (auto it_face = faces.begin(); it_face != faces.end();) {
            Array3 center = ZeroVector(3);
            for (const int i : it_face->first) center += mNodes[i] / mDimension;
            const double length = CalculateLength(it_face->first[0], it_face->first[1]);
            const auto location = Locate(center);
            const bool is_crack = it_face->second.Elements.size() == 2 && location.Psi < 0.0 && std::abs(location.Phi) < 0.5 * length;
            it_face = is_crack ? std::next(it_face) : faces.erase(it_face);
        }
    };

    // The borders of the crack in the mesh that are not in the boundary are its fronts
    std::map<std::vector<int>, int> borders;
    const auto find_borders = [&]() {
        borders.clear();
        for (const auto& r_face : faces) {
            for (const int i : r_face.first) {
                std::vector<int> border;
                for (const int j : r_face.first) if (j != i) border.push_back(j);
                ++borders[border];
            }
        }
        for (auto it_border = borders.begin(); it_border != borders.end();) {
            const auto& r_nodes = it_border->first;
            const bool is_in_boundary = mDimension == 2 ? !mNodeEntities[SKIN][r_nodes[0]].empty() : !GetEntities(SKIN, r_nodes[0], r_nodes[1]).empty();
            it_border = it_border->second == 1 && !is_in_boundary ? std::next(it_border) : borders.erase(it_border);
        }
    };
    find_faces();
    find_borders();
    if (mDimension == 3) {
        // An edge in the crack with its two ends in the front is divided, because there both sides would be joined in quadratic elements
        std::unordered_set<int> front_nodes;
        for (const auto& r_border : borders) front_nodes.insert(r_border.first.begin(), r_border.first.end());
        std::unordered_set<int> divided;
        std::vector<EdgeType> edges;
        for (const auto& r_face : faces) {
            for (const auto& r_edge : GetEdges(r_face.first)) {
                if (front_nodes.count(r_edge.first) > 0 && front_nodes.count(r_edge.second) > 0 && borders.count({r_edge.first, r_edge.second}) == 0) edges.push_back(r_edge);
            }
        }
        std::sort(edges.begin(), edges.end());
        edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
        for (const auto& [i, j] : edges) {
            const int node = Bisect(i, j, 0.5);
            mPhi.push_back(0.0);
            mPsi.push_back(std::min(Locate(mNodes[node]).Psi, -1.0e-12));
        }
        if (!edges.empty()) {
            find_faces();
            find_borders();
        }
    }
    KRATOS_ERROR_IF(faces.empty()) << "The crack does not cut the mesh." << std::endl;

    // Continuous fronts
    std::vector<std::vector<int>> fronts;
    if (mDimension == 2) {
        for (const auto& r_border : borders) fronts.push_back(r_border.first);
    } else {
        std::map<int, std::vector<int>> neighbours;
        for (const auto& r_border : borders) {
            neighbours[r_border.first[0]].push_back(r_border.first[1]);
            neighbours[r_border.first[1]].push_back(r_border.first[0]);
        }
        std::unordered_set<int> visited;
        const auto add_front = [&](const int First) {
            std::vector<int> front{First};
            visited.insert(First);
            for (bool is_finished = false; !is_finished;) {
                is_finished = true;
                for (const int next : neighbours[front.back()]) {
                    if (visited.count(next) > 0) continue;
                    visited.insert(next);
                    front.push_back(next);
                    is_finished = false;
                    break;
                }
            }
            fronts.push_back(std::move(front));
        };
        for (const auto& [node, r_list] : neighbours) {
            KRATOS_ERROR_IF(r_list.size() > 2) << "The front of the crack has a branch in " << mNodes[node] << ". The elements may be too large near the front." << std::endl;
            if (r_list.size() == 1) KRATOS_ERROR_IF(mNodeEntities[SKIN][node].empty()) << "The front of the crack ends inside of the body, in " << mNodes[node] << std::endl;
            if (r_list.size() == 1 && visited.count(node) == 0) add_front(node);
        }
        for (const auto& r_item : neighbours) {
            if (visited.count(r_item.first) > 0) continue;
            add_front(r_item.first);
            fronts.back().push_back(r_item.first);
        }
    }
    std::vector<IndexType> front_indices;
    for (const auto& r_front : fronts) {
        for (const int i : r_front) {
            const auto location = Locate(mNodes[i]);
            double length = 0.0;
            for (const int e : mNodeEntities[BODY][i]) for (const int j : mEntities[BODY][e].Nodes) length = std::max(length, CalculateLength(i, j));
            KRATOS_ERROR_IF(std::abs(location.Psi) > 0.5 * length) << "A border of the crack that is not a front is inside of the body, in " << mNodes[i] << std::endl;
        }
        front_indices.push_back(Locate(mNodes[r_front[r_front.size() / 2]]).Front);
    }

    // The elements around each node of the crack are divided in the groups that it separates
    std::unordered_set<int> crack_nodes;
    std::unordered_map<int, std::unordered_set<int>> upper_elements;
    for (const auto& r_face : faces) {
        Array3 normal, center = ZeroVector(3);
        for (const int i : r_face.first) center += mNodes[i] / mDimension;
        const auto get_direction = [&](const int ElementIndex) {
            for (const int i : mEntities[BODY][ElementIndex].Nodes) if (!Contains(r_face.first, i)) return mPhi[i];
            return 0.0;
        };
        const auto& r_elements = r_face.second.Elements;
        const int upper = get_direction(r_elements[0]) > get_direction(r_elements[1]) ? r_elements[0] : r_elements[1];
        for (const int i : r_face.first) {
            crack_nodes.insert(i);
            upper_elements[i].insert(upper);
        }
    }
    std::vector<std::map<int, int>> replacements(mEntities[BODY].size());
    std::unordered_set<int> lips;
    std::vector<int> sorted_crack_nodes(crack_nodes.begin(), crack_nodes.end());
    std::sort(sorted_crack_nodes.begin(), sorted_crack_nodes.end());
    for (const int node : sorted_crack_nodes) {
        lips.insert(node);
        const auto elements = mNodeEntities[BODY][node];
        std::map<int, int> parents;
        for (const int e : elements) parents[e] = e;
        const std::function<int(int)> find = [&](const int ElementIndex) { return parents[ElementIndex] == ElementIndex ? ElementIndex : parents[ElementIndex] = find(parents[ElementIndex]); };
        std::map<std::vector<int>, int> joined;
        for (const int e : elements) {
            for (const auto& r_face : GetFaces(mEntities[BODY][e].Nodes)) {
                if (!Contains(r_face, node)) continue;
                const auto key = GetSorted(r_face);
                if (faces.count(key) > 0) continue;
                const auto [it_face, is_new] = joined.try_emplace(key, e);
                if (!is_new) parents[find(e)] = find(it_face->second);
            }
        }
        std::map<int, std::vector<int>> groups;
        for (const int e : elements) groups[find(e)].push_back(e);
        if (groups.size() == 1) continue;
        // One group keeps the node. If it is possible, it is one of the lower side
        const auto is_lower = [&](const auto& rGroup) { return std::none_of(rGroup.second.begin(), rGroup.second.end(), [&](const int e) { return upper_elements[node].count(e) > 0; }); };
        auto it_old = std::find_if(groups.begin(), groups.end(), is_lower);
        if (it_old == groups.end()) it_old = groups.begin();
        for (auto it_group = groups.begin(); it_group != groups.end(); ++it_group) {
            if (it_group == it_old) continue;
            const int new_node = mNodes.size();
            const Array3 coordinates = mNodes[node];
            mNodes.push_back(coordinates);
            mOldNodes.push_back(nullptr);
            auto weights = mNodeWeights[node];
            mNodeWeights.push_back(std::move(weights));
            auto parts = mFreeParts[node];
            mFreeParts.push_back(std::move(parts));
            for (auto& r_lists : mNodeEntities) r_lists.emplace_back();
            lips.insert(new_node);
            for (const int e : it_group->second) replacements[e][node] = new_node;
        }
    }

    // The conditions follow an element that has them
    for (const auto type : {CONDITION, LOWER, SKIN}) {
        for (auto& r_entity : mEntities[type]) {
            if (std::none_of(r_entity.Nodes.begin(), r_entity.Nodes.end(), [&](const int i) { return crack_nodes.count(i) > 0; })) continue;
            for (const int e : mNodeEntities[BODY][r_entity.Nodes[0]]) {
                const auto& r_nodes = mEntities[BODY][e].Nodes;
                if (!std::all_of(r_entity.Nodes.begin(), r_entity.Nodes.end(), [&](const int i) { return Contains(r_nodes, i); })) continue;
                // The points stay in the old node
                if (r_entity.Nodes.size() == 1 && !replacements[e].empty()) continue;
                for (int& r_i : r_entity.Nodes) {
                    const auto it_node = replacements[e].find(r_i);
                    if (it_node == replacements[e].end()) continue;
                    r_i = it_node->second;
                    r_entity.IsModified = true;
                }
                break;
            }
        }
    }
    std::vector<int> lip_elements;
    for (const auto& r_face : faces) {
        for (const int e : r_face.second.Elements) {
            for (auto nodes : GetFaces(mEntities[BODY][e].Nodes)) {
                if (GetSorted(nodes) != r_face.first) continue;
                for (int& r_i : nodes) {
                    const auto it_node = replacements[e].find(r_i);
                    if (it_node != replacements[e].end()) r_i = it_node->second;
                }
                mLipFaces.push_back(nodes);
                lip_elements.push_back(mEntities[BODY][e].Origin);
            }
        }
    }
    for (IndexType e = 0; e < replacements.size(); ++e) {
        if (replacements[e].empty()) continue;
        auto& r_entity = mEntities[BODY][e];
        r_entity.IsModified = true;
        for (int& r_i : r_entity.Nodes) {
            const auto it_node = replacements[e].find(r_i);
            if (it_node != replacements[e].end()) r_i = it_node->second;
        }
    }

    // Conditions of the lips, with the properties of the element
    const int lips_part = mParts.size();
    ModelPart& r_lips = mrModelPart.HasSubModelPart(mLipsPart) ? mrModelPart.GetSubModelPart(mLipsPart) : mrModelPart.CreateSubModelPart(mLipsPart);
    mParts.push_back(&r_lips);
    if (!mLipsCondition.empty()) {
        for (IndexType k = 0; k < mLipFaces.size(); ++k) {
            mEntities[CONDITION].push_back({mLipFaces[k], static_cast<int>(mOldConditions.size()), true});
            mEntityParts[CONDITION].push_back({lips_part});
            mOldConditions.push_back(nullptr);
            mLipProperties.push_back(mOldElements[lip_elements[k]]->pGetProperties());
        }
    }

    // The lists of entities of the nodes, which have changed
    for (int type = 0; type < NUMBER_OF_TYPES; ++type) {
        for (auto& r_list : mNodeEntities[type]) r_list.clear();
        for (IndexType e = 0; e < mEntities[type].size(); ++e) for (const int i : mEntities[type][e].Nodes) mNodeEntities[type][i].push_back(e);
    }
    mMinimumQuality = 1.0;
    for (const auto& r_entity : mEntities[BODY]) mMinimumQuality = std::min(mMinimumQuality, CalculateQuality(r_entity));

    if (mIsQuadratic) MakeQuadratic(fronts, lips);
    WriteMesh(fronts, lips, sorted_crack_nodes);
    return front_indices;
}

/***********************************************************************************/
/***********************************************************************************/

void CrackInsertionUtility::MakeQuadratic(
    std::vector<std::vector<int>>& rFronts,
    std::unordered_set<int>& rLips)
{
    std::map<EdgeType, int> middle_nodes;
    const auto get_node = [&](const int First, const int Second) {
        const EdgeType edge = std::minmax(First, Second);
        const auto it_node = middle_nodes.find(edge);
        if (it_node != middle_nodes.end()) return it_node->second;
        return middle_nodes[edge] = AddNode(edge.first, edge.second, 0.5);
    };
    for (auto& r_front : rFronts) {
        std::vector<int> nodes;
        for (IndexType k = 0; k + 1 < r_front.size(); ++k) {
            nodes.push_back(r_front[k]);
            nodes.push_back(get_node(r_front[k], r_front[k + 1]));
            rLips.insert(nodes.back());
        }
        nodes.push_back(r_front.back());
        r_front = std::move(nodes);
    }
    static const std::vector<std::pair<int, int>> order = {{0, 1}, {1, 2}, {2, 0}, {0, 3}, {1, 3}, {2, 3}};
    for (const auto type : {BODY, CONDITION, LOWER}) {
        for (auto& r_entity : mEntities[type]) {
            const IndexType size = r_entity.Nodes.size();
            if (size == 1) continue;
            const IndexType number = size == 2 ? 1 : (size == 3 ? 3 : 6);
            std::vector<int> nodes = r_entity.Nodes;
            for (IndexType k = 0; k < number; ++k) nodes.push_back(get_node(r_entity.Nodes[order[k].first], r_entity.Nodes[order[k].second]));
            r_entity.Nodes = std::move(nodes);
            r_entity.IsModified = true;
        }
    }
    // The nodes in the faces of the lips
    for (const auto& r_face : mLipFaces) for (const auto& r_edge : GetEdges(r_face)) rLips.insert(get_node(r_edge.first, r_edge.second));
}

/***********************************************************************************/
/***********************************************************************************/

void CrackInsertionUtility::WriteMesh(
    const std::vector<std::vector<int>>& rFronts,
    const std::unordered_set<int>& rLips,
    const std::vector<int>& rOldCrackNodes)
{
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
            nodes[i]->GetInitialPosition().Coordinates() = mNodes[i];
            nodes[i]->Coordinates() = mNodes[i];
            continue;
        }
        nodes[i] = mrModelPart.CreateNewNode(++node_id, mNodes[i][0], mNodes[i][1], mNodes[i][2]);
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
            removed_elements.push_back(&r_old);
            for (const int p : mEntityParts[type][r_entity.Origin]) {
                part_elements[p].push_back(element_id);
                for (const int i : r_entity.Nodes) if (mOldNodes[i] == nullptr) part_nodes[p].push_back(nodes[i]->Id());
            }
        }
    }
    const IndexType first_lip = mOldConditions.size() - mLipProperties.size();
    for (const auto& r_entity : mEntities[CONDITION]) {
        if (!r_entity.IsModified) continue;
        const IndexType origin = r_entity.Origin;
        if (origin >= first_lip) {
            const std::string name = mIsQuadratic ? GetQuadraticName(mLipsCondition, mDimension - 1) : mLipsCondition;
            new_conditions.push_back(KratosComponents<Condition>::Get(name).Create(++condition_id, get_nodes(r_entity), mLipProperties[origin - first_lip]));
        } else {
            Condition& r_old = *mOldConditions[origin];
            const Condition* p_component = &r_old;
            if (mIsQuadratic) p_component = &KratosComponents<Condition>::Get(get_quadratic_name(r_old));
            new_conditions.push_back(create(r_old, r_entity, ++condition_id, *p_component));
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
    for (const int i : rLips) part_nodes.back().push_back(nodes[i]->Id());
    for (IndexType p = 0; p < mParts.size(); ++p) {
        for (auto* p_ids : {&part_nodes[p], &part_elements[p], &part_conditions[p]}) {
            std::sort(p_ids->begin(), p_ids->end());
            p_ids->erase(std::unique(p_ids->begin(), p_ids->end()), p_ids->end());
        }
        mParts[p]->AddNodes(part_nodes[p]);
        mParts[p]->AddElements(part_elements[p]);
        mParts[p]->AddConditions(part_conditions[p]);
    }

    // The old nodes of the crack can be in the other lip of a sub model part
    for (IndexType p = 0; p + 1 < mParts.size(); ++p) {
        for (const int i : rOldCrackNodes) {
            if (i >= static_cast<int>(mOldNodes.size()) || !mParts[p]->HasNode(nodes[i]->Id())) continue;
            if (!HasPart(i, p)) mParts[p]->RemoveNode(nodes[i]->Id());
        }
    }

    // Fronts
    for (IndexType f = 0; f < rFronts.size(); ++f) {
        ModelPart& r_front = mrModelPart.CreateSubModelPart(mFrontPart + "_" + std::to_string(f + 1));
        std::vector<IndexType> ids;
        for (const int i : rFronts[f]) ids.push_back(nodes[i]->Id());
        std::sort(ids.begin(), ids.end());
        ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
        r_front.AddNodes(ids);
    }
}

} // namespace Kratos
