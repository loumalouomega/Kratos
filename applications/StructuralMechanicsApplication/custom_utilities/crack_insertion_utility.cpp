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

// Project includes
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

} // namespace

CrackInsertionUtility::CrackInsertionUtility(
    ModelPart& rModelPart,
    const Matrix& rPoints,
    const ConnectivitiesType& rCells,
    const ConnectivitiesType& rFronts,
    Parameters ThisParameters)
    : SimplexMeshEditor(rModelPart),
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
    mNewConditionName = ThisParameters["lips_condition"].GetString();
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

void CrackInsertionUtility::RefineFront()
{
    if (mFrontSize <= 0.0) return;
    Refine([&](const int ElementIndex, const double Length) {
        Array3 center = ZeroVector(3);
        const auto& r_nodes = mEntities[BODY][ElementIndex].Nodes;
        for (const int i : r_nodes) center += mNodes[i] / r_nodes.size();
        // The distance is at least the one of the center minus the length
        const double distance = std::max(0.0, CalculateFrontDistance(center) - 0.5 * Length);
        return Length > 1.4 * (mFrontSize + mGrowth * std::max(0.0, distance - mRefinementRadius));
    });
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
    RefineFront();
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
    if (!mNewConditionName.empty()) {
        for (IndexType k = 0; k < mLipFaces.size(); ++k) {
            mEntities[CONDITION].push_back({mLipFaces[k], static_cast<int>(mOldConditions.size()), true});
            mEntityParts[CONDITION].push_back({lips_part});
            mOldConditions.push_back(nullptr);
            mNewConditionProperties.push_back(mOldElements[lip_elements[k]]->pGetProperties());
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
    const auto nodes = WriteMesh();
    std::vector<IndexType> lip_ids;
    for (const int i : lips) lip_ids.push_back(nodes[i]->Id());
    std::sort(lip_ids.begin(), lip_ids.end());
    mParts.back()->AddNodes(lip_ids);

    // The old nodes of the crack can be in the other lip of a sub model part
    for (IndexType p = 0; p + 1 < mParts.size(); ++p) {
        for (const int i : sorted_crack_nodes) {
            if (i >= static_cast<int>(mOldNodes.size()) || !mParts[p]->HasNode(nodes[i]->Id())) continue;
            if (!HasPart(i, p)) mParts[p]->RemoveNode(nodes[i]->Id());
        }
    }

    // Fronts
    for (IndexType f = 0; f < fronts.size(); ++f) {
        ModelPart& r_front = mrModelPart.CreateSubModelPart(mFrontPart + "_" + std::to_string(f + 1));
        std::vector<IndexType> ids;
        for (const int i : fronts[f]) ids.push_back(nodes[i]->Id());
        std::sort(ids.begin(), ids.end());
        ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
        r_front.AddNodes(ids);
    }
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

} // namespace Kratos
