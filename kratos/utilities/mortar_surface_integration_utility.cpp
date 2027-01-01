//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes
#include <algorithm>
#include <cmath>
#include <limits>

// External includes

// Project includes
#include "integration/triangle_gauss_legendre_integration_points.h"
#include "utilities/mortar_surface_integration_utility.h"

namespace Kratos
{
namespace
{

using Vector2 = array_1d<double, 2>;
using Vector3 = array_1d<double, 3>;

/// Smallest considered area of a cell, relative to the area of the slave subsegment
constexpr double AreaTolerance = 1.0e-14;

/// Tolerance for the vertices located on an edge, relative to the size of the edge. Two edges that almost coincide are not
/// intersected, because the derivatives of the intersection are proportional to the inverse of their distance. The part between
/// them belongs to only one of the surfaces that share the edge, so nothing is lost or integrated twice
constexpr double EdgeTolerance = 1.0e-6;

/// Local coordinates of the nodes of the quad9, the first nodes are the ones of the quad4 and the quad8
constexpr std::array<std::array<double, 2>, 9> QuadrilateralNodes = {{
    {-1.0, -1.0}, {1.0, -1.0}, {1.0, 1.0}, {-1.0, 1.0}, {0.0, -1.0}, {1.0, 0.0}, {0.0, 1.0}, {-1.0, 0.0}, {0.0, 0.0}}};

/// Shape functions of the surfaces and derivatives, with the node order of the geometries of the core
/// The columns of DDN are the derivatives (xi, xi), (eta, eta) and (xi, eta)
template<std::size_t TSize>
struct SurfaceShapeFunctions
{
    array_1d<double, TSize> N;
    BoundedMatrix<double, TSize, 2> DN;
    BoundedMatrix<double, TSize, 3> DDN;

    explicit SurfaceShapeFunctions(const Vector2& rXi)
    {
        const double xi = rXi[0];
        const double eta = rXi[1];
        if constexpr (TSize == 3) {
            Set(0, 1.0 - xi - eta, -1.0, -1.0, 0.0, 0.0, 0.0);
            Set(1, xi, 1.0, 0.0, 0.0, 0.0, 0.0);
            Set(2, eta, 0.0, 1.0, 0.0, 0.0, 0.0);
        } else if constexpr (TSize == 6) {
            const double zeta = 1.0 - xi - eta;
            Set(0, zeta * (2.0 * zeta - 1.0), 1.0 - 4.0 * zeta, 1.0 - 4.0 * zeta, 4.0, 4.0, 4.0);
            Set(1, xi * (2.0 * xi - 1.0), 4.0 * xi - 1.0, 0.0, 4.0, 0.0, 0.0);
            Set(2, eta * (2.0 * eta - 1.0), 0.0, 4.0 * eta - 1.0, 0.0, 4.0, 0.0);
            Set(3, 4.0 * zeta * xi, 4.0 * (zeta - xi), -4.0 * xi, -8.0, 0.0, -4.0);
            Set(4, 4.0 * xi * eta, 4.0 * eta, 4.0 * xi, 0.0, 0.0, 4.0);
            Set(5, 4.0 * eta * zeta, -4.0 * eta, 4.0 * (zeta - eta), 0.0, -8.0, -4.0);
        } else if constexpr (TSize == 4) {
            for (std::size_t i = 0; i < 4; ++i) {
                const double a = QuadrilateralNodes[i][0], b = QuadrilateralNodes[i][1];
                Set(i, 0.25 * (1.0 + a * xi) * (1.0 + b * eta), 0.25 * a * (1.0 + b * eta), 0.25 * b * (1.0 + a * xi), 0.0, 0.0, 0.25 * a * b);
            }
        } else if constexpr (TSize == 8) {
            for (std::size_t i = 0; i < 8; ++i) {
                const double a = QuadrilateralNodes[i][0], b = QuadrilateralNodes[i][1];
                if (i < 4) {
                    Set(i, 0.25 * (1.0 + a * xi) * (1.0 + b * eta) * (a * xi + b * eta - 1.0),
                        0.25 * a * (1.0 + b * eta) * (2.0 * a * xi + b * eta),
                        0.25 * b * (1.0 + a * xi) * (a * xi + 2.0 * b * eta),
                        0.5 * (1.0 + b * eta), 0.5 * (1.0 + a * xi), 0.25 * a * b * (2.0 * a * xi + 2.0 * b * eta + 1.0));
                } else if (a == 0.0) {
                    Set(i, 0.5 * (1.0 - xi * xi) * (1.0 + b * eta), -xi * (1.0 + b * eta), 0.5 * b * (1.0 - xi * xi), -(1.0 + b * eta), 0.0, -b * xi);
                } else {
                    Set(i, 0.5 * (1.0 - eta * eta) * (1.0 + a * xi), 0.5 * a * (1.0 - eta * eta), -eta * (1.0 + a * xi), 0.0, -(1.0 + a * xi), -a * eta);
                }
            }
        } else {
            static_assert(TSize == 9, "Number of nodes not supported");
            // Value, first and second derivative of the quadratic polynomial of the line
            const auto line = [](const double Node, const double X) -> std::array<double, 3> {
                if (Node == 0.0) return {1.0 - X * X, -2.0 * X, -2.0};
                return {0.5 * X * (X + Node), X + 0.5 * Node, 1.0};
            };
            for (std::size_t i = 0; i < 9; ++i) {
                const auto a = line(QuadrilateralNodes[i][0], xi);
                const auto b = line(QuadrilateralNodes[i][1], eta);
                Set(i, a[0] * b[0], a[1] * b[0], a[0] * b[1], a[2] * b[0], a[0] * b[2], a[1] * b[1]);
            }
        }
    }

private:
    void Set(
        const std::size_t Index, const double Value,
        const double DXi, const double DEta,
        const double DXiXi, const double DEtaEta, const double DXiEta
        )
    {
        N[Index] = Value;
        DN(Index, 0) = DXi;
        DN(Index, 1) = DEta;
        DDN(Index, 0) = DXiXi;
        DDN(Index, 1) = DEtaEta;
        DDN(Index, 2) = DXiEta;
    }
};

/// Part of the parent space with linear interpolation: xi = Origin + Axis * s, with s the local coordinates of the tri3 or the quad4
template<std::size_t TNumVertices>
struct SubSegment
{
    Vector2 Origin;
    BoundedMatrix<double, 2, 2> Axis;

    Vector2 ParentCoordinates(const Vector2& rLocal) const
    {
        return Origin + prod(Axis, rLocal);
    }

    double Determinant() const
    {
        return Axis(0, 0) * Axis(1, 1) - Axis(0, 1) * Axis(1, 0);
    }
};

/// Vertices of the subsegments, tri3 for the triangles and quad4 for the quadrilaterals
template<std::size_t TSize>
constexpr std::size_t NumVertices = (TSize == 3 || TSize == 6) ? 3 : 4;

template<std::size_t TSize>
constexpr std::size_t NumSubSegments = (TSize == 3 || TSize == 4) ? 1 : 4;

/// Subdivision of the surfaces, see fig. 3.7 for the quad9
template<std::size_t TSize>
std::array<SubSegment<NumVertices<TSize>>, NumSubSegments<TSize>> CreateSubSegments()
{
    std::array<SubSegment<NumVertices<TSize>>, NumSubSegments<TSize>> segments;
    const auto set = [&segments](const std::size_t Index, const double OriginXi, const double OriginEta, const double Factor) {
        segments[Index].Origin[0] = OriginXi;
        segments[Index].Origin[1] = OriginEta;
        segments[Index].Axis = Factor * IdentityMatrix(2);
    };
    if constexpr (NumSubSegments<TSize> == 1) {
        set(0, 0.0, 0.0, 1.0);
    } else if constexpr (TSize == 6) {
        set(0, 0.0, 0.0, 0.5);
        set(1, 0.5, 0.0, 0.5);
        set(2, 0.0, 0.5, 0.5);
        set(3, 0.5, 0.5, -0.5); // The central triangle is rotated 180 degrees
    } else {
        for (std::size_t i = 0; i < 4; ++i) {
            set(i, 0.5 * QuadrilateralNodes[i][0], 0.5 * QuadrilateralNodes[i][1], 0.5);
        }
    }
    return segments;
}

template<std::size_t TNumVertices>
Vector2 VertexLocalCoordinates(const std::size_t Index)
{
    Vector2 local;
    if constexpr (TNumVertices == 3) {
        local[0] = Index == 1 ? 1.0 : 0.0;
        local[1] = Index == 2 ? 1.0 : 0.0;
    } else {
        local[0] = QuadrilateralNodes[Index][0];
        local[1] = QuadrilateralNodes[Index][1];
    }
    return local;
}

/// A vector and its derivatives, one column per DoF
template<std::size_t TNumDofs>
struct DifferentiableVector
{
    Vector3 Value;
    BoundedMatrix<double, 3, TNumDofs> Delta;
};

/// A polygon on the auxiliary plane
template<std::size_t TNumDofs>
using Polygon = std::vector<DifferentiableVector<TNumDofs>>;

inline Vector3 CrossProduct3(const Vector3& rA, const Vector3& rB)
{
    Vector3 result;
    result[0] = rA[1] * rB[2] - rA[2] * rB[1];
    result[1] = rA[2] * rB[0] - rA[0] * rB[2];
    result[2] = rA[0] * rB[1] - rA[1] * rB[0];
    return result;
}

/// Adds to rResult the derivative of the scalar rFactor * rVector, with a constant factor
template<std::size_t TNumDofs>
inline void AddScaledDerivative(
    array_1d<double, TNumDofs>& rResult,
    const Vector3& rFactor,
    const BoundedMatrix<double, 3, TNumDofs>& rDelta
    )
{
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t i_dof = 0; i_dof < TNumDofs; ++i_dof) {
            rResult[i_dof] += rFactor[i] * rDelta(i, i_dof);
        }
    }
}

/// Interpolates the rows of a nodal matrix
template<std::size_t TSize, class TVector>
inline Vector3 Interpolate(const TVector& rN, const BoundedMatrix<double, TSize, 3>& rNodalValues)
{
    Vector3 value = ZeroVector(3);
    for (std::size_t i = 0; i < TSize; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            value[j] += rN[i] * rNodalValues(i, j);
        }
    }
    return value;
}

/// The auxiliary plane, defined by a point and the unit normal
template<std::size_t TNumDofs>
struct AuxiliaryPlane
{
    DifferentiableVector<TNumDofs> Center;
    DifferentiableVector<TNumDofs> Normal;

    /// Defines the plane with the vertices of the slave subsegment. It returns false if the subsegment has no area
    template<std::size_t TNumVertices>
    bool Initialize(const std::array<DifferentiableVector<TNumDofs>, TNumVertices>& rVertices, const bool ComputeDerivatives)
    {
        // The quad4 uses the diagonals
        constexpr std::size_t last = TNumVertices - 1;
        const auto& r_a0 = rVertices[0];
        const auto& r_a1 = rVertices[TNumVertices == 3 ? 1 : 2];
        const auto& r_b0 = rVertices[TNumVertices == 3 ? 0 : 1];
        const auto& r_b1 = rVertices[last];
        const Vector3 a = r_a1.Value - r_a0.Value;
        const Vector3 b = r_b1.Value - r_b0.Value;
        const Vector3 normal = CrossProduct3(a, b);
        const double norm = norm_2(normal);
        if (!(norm > 0.0)) {
            return false;
        }
        noalias(Normal.Value) = normal / norm;
        Center.Value = ZeroVector(3);
        for (const auto& r_vertex : rVertices) {
            noalias(Center.Value) += r_vertex.Value / static_cast<double>(TNumVertices);
        }

        if (ComputeDerivatives) {
            Center.Delta = ZeroMatrix(3, TNumDofs);
            for (const auto& r_vertex : rVertices) {
                noalias(Center.Delta) += r_vertex.Delta / static_cast<double>(TNumVertices);
            }
            for (std::size_t i_dof = 0; i_dof < TNumDofs; ++i_dof) {
                const Vector3 delta_a = column(r_a1.Delta, i_dof) - column(r_a0.Delta, i_dof);
                const Vector3 delta_b = column(r_b1.Delta, i_dof) - column(r_b0.Delta, i_dof);
                const Vector3 delta_normal = CrossProduct3(delta_a, b) + CrossProduct3(a, delta_b);
                noalias(column(Normal.Delta, i_dof)) = (delta_normal - inner_prod(delta_normal, Normal.Value) * Normal.Value) / norm;
            }
        }
        return true;
    }

    /// Projects a point to the plane along the normal, with the derivative (A.31)
    void Project(DifferentiableVector<TNumDofs>& rPoint, const bool ComputeDerivatives) const
    {
        const Vector3 relative = rPoint.Value - Center.Value;
        const double distance = inner_prod(relative, Normal.Value);
        noalias(rPoint.Value) -= distance * Normal.Value;
        if (ComputeDerivatives) {
            array_1d<double, TNumDofs> delta_distance = ZeroVector(TNumDofs);
            AddScaledDerivative<TNumDofs>(delta_distance, Normal.Value, rPoint.Delta);
            AddScaledDerivative<TNumDofs>(delta_distance, -Normal.Value, Center.Delta);
            AddScaledDerivative<TNumDofs>(delta_distance, relative, Normal.Delta);
            noalias(rPoint.Delta) -= outer_prod(Normal.Value, delta_distance) + distance * Normal.Delta;
        }
    }
};

/// Computes the vertices of a subsegment and their derivatives
template<std::size_t TSize, std::size_t TNumDofs>
std::array<DifferentiableVector<TNumDofs>, NumVertices<TSize>> CalculateVertices(
    const SubSegment<NumVertices<TSize>>& rSubSegment,
    const BoundedMatrix<double, TSize, 3>& rCoordinates,
    const std::size_t FirstDof,
    const bool ComputeDerivatives
    )
{
    std::array<DifferentiableVector<TNumDofs>, NumVertices<TSize>> vertices;
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        const SurfaceShapeFunctions<TSize> shape(rSubSegment.ParentCoordinates(VertexLocalCoordinates<NumVertices<TSize>>(i)));
        vertices[i].Value = Interpolate<TSize>(shape.N, rCoordinates);
        if (ComputeDerivatives) {
            vertices[i].Delta = ZeroMatrix(3, TNumDofs);
            for (std::size_t i_node = 0; i_node < TSize; ++i_node) {
                for (std::size_t j = 0; j < 3; ++j) {
                    vertices[i].Delta(j, FirstDof + 3 * i_node + j) = shape.N[i_node];
                }
            }
        }
    }
    return vertices;
}

/**
 * Clips the slave polygon with the edges of the master polygon, both convex and on the auxiliary plane.
 * The derivative of the new vertices is the one of the intersection of two lines, (A.33). As the vertices keep their derivatives, the
 * result is consistent also for the vertices originated from other intersections.
 */
template<std::size_t TNumDofs, std::size_t TNumVertices>
void ClipPolygon(
    const std::array<DifferentiableVector<TNumDofs>, TNumVertices>& rMaster,
    const Vector3& rNormal,
    const bool ComputeDerivatives,
    Polygon<TNumDofs>& rPolygon
    )
{
    // The master can have any orientation
    const Vector3 diagonal_1 = rMaster[TNumVertices - 2].Value - rMaster[0].Value;
    const Vector3 diagonal_2 = rMaster[TNumVertices - 1].Value - rMaster[TNumVertices - 3].Value;
    const double sign = inner_prod(CrossProduct3(diagonal_1, diagonal_2), rNormal) < 0.0 ? -1.0 : 1.0;

    Polygon<TNumDofs> clipped;
    std::vector<double> distances;
    for (std::size_t i_edge = 0; i_edge < TNumVertices && !rPolygon.empty(); ++i_edge) {
        const auto& r_start = rMaster[i_edge];
        const auto& r_end = rMaster[(i_edge + 1) % TNumVertices];
        const Vector3 edge = sign * (r_end.Value - r_start.Value);
        const double tolerance = EdgeTolerance * inner_prod(edge, edge);

        // Distances to the edge, multiplied by its length. They are positive inside
        distances.resize(rPolygon.size());
        for (std::size_t i = 0; i < rPolygon.size(); ++i) {
            distances[i] = inner_prod(rNormal, CrossProduct3(edge, rPolygon[i].Value - r_start.Value));
        }

        // The derivative of the normal does not appear, as the cross product is parallel to it
        const auto distance_derivative = [&](const DifferentiableVector<TNumDofs>& rPoint) {
            const Vector3 factor_edge = sign * CrossProduct3(rPoint.Value - r_start.Value, rNormal);
            const Vector3 factor_point = CrossProduct3(rNormal, edge);
            array_1d<double, TNumDofs> derivative = ZeroVector(TNumDofs);
            AddScaledDerivative<TNumDofs>(derivative, factor_edge, r_end.Delta);
            AddScaledDerivative<TNumDofs>(derivative, -factor_edge - factor_point, r_start.Delta);
            AddScaledDerivative<TNumDofs>(derivative, factor_point, rPoint.Delta);
            return derivative;
        };

        clipped.clear();
        for (std::size_t i = 0; i < rPolygon.size(); ++i) {
            const std::size_t j = (i + 1) % rPolygon.size();
            if (distances[i] >= -tolerance) { // Inside or on the edge
                clipped.push_back(rPolygon[i]);
            }
            if (std::min(distances[i], distances[j]) < -tolerance && std::max(distances[i], distances[j]) > tolerance) {
                const double difference = distances[i] - distances[j];
                const double factor = distances[i] / difference;
                const Vector3 side = rPolygon[j].Value - rPolygon[i].Value;
                DifferentiableVector<TNumDofs> vertex;
                noalias(vertex.Value) = rPolygon[i].Value + factor * side;
                if (ComputeDerivatives) {
                    const array_1d<double, TNumDofs> delta_factor =
                        (distances[i] * distance_derivative(rPolygon[j]) - distances[j] * distance_derivative(rPolygon[i])) / (difference * difference);
                    noalias(vertex.Delta) = (1.0 - factor) * rPolygon[i].Delta + factor * rPolygon[j].Delta + outer_prod(side, delta_factor);
                }
                clipped.push_back(vertex);
            }
        }
        rPolygon.swap(clipped);
    }
    if (rPolygon.size() < 3) {
        rPolygon.clear();
    }
}

/// Area vector of the interpolated surface, the cross product of the tangents
template<std::size_t TSize>
struct SurfaceTangents
{
    std::array<Vector3, 2> Tangents;

    SurfaceTangents(const SurfaceShapeFunctions<TSize>& rShape, const BoundedMatrix<double, TSize, 3>& rCoordinates)
    {
        for (std::size_t i = 0; i < 2; ++i) {
            Tangents[i] = Interpolate<TSize>(column(rShape.DN, i), rCoordinates);
        }
    }
};

/// Solves the system with the columns (rA, rB, rC). The rows of the inverse are given
inline bool InvertColumns(const Vector3& rA, const Vector3& rB, const Vector3& rC, std::array<Vector3, 3>& rInverse)
{
    rInverse[0] = CrossProduct3(rB, rC);
    rInverse[1] = CrossProduct3(rC, rA);
    rInverse[2] = CrossProduct3(rA, rB);
    const double determinant = inner_prod(rA, rInverse[0]);
    if (std::abs(determinant) <= 1.0e-12 * norm_2(rA) * norm_2(rB) * norm_2(rC)) {
        return false;
    }
    for (auto& r_row : rInverse) r_row /= determinant;
    return true;
}

/// Stopping criterion of the iterations. The round-off errors of the coordinates limit the accuracy on small surfaces far from the origin
bool IsConverged(
    const double Increment,
    const double PreviousIncrement
    )
{
    return Increment < 1.0e-13 || (Increment < 1.0e-8 && Increment >= PreviousIncrement);
}

/// Newton-Raphson to project a point to a surface along a direction, (A.26). The inverse of the matrix (A.28) is also given
template<std::size_t TSize>
bool ProjectToSurface(
    const BoundedMatrix<double, TSize, 3>& rSurface,
    const Vector3& rPoint,
    const Vector3& rDirection,
    Vector2& rXi,
    double& rDistance,
    std::array<Vector3, 3>& rInverse
    )
{
    constexpr std::size_t max_iterations = 30;
    constexpr double divergence_limit = 10.0;

    rDistance = 0.0;
    double previous_increment = std::numeric_limits<double>::max();
    for (std::size_t i = 0; i < max_iterations; ++i) {
        const SurfaceShapeFunctions<TSize> shape(rXi);
        const SurfaceTangents<TSize> surface(shape, rSurface);
        if (!InvertColumns(surface.Tangents[0], surface.Tangents[1], -rDirection, rInverse)) {
            return false;
        }
        const Vector3 residual = rPoint + rDistance * rDirection - Interpolate<TSize>(shape.N, rSurface);
        const double increment_xi = inner_prod(rInverse[0], residual);
        const double increment_eta = inner_prod(rInverse[1], residual);
        rXi[0] += increment_xi;
        rXi[1] += increment_eta;
        rDistance += inner_prod(rInverse[2], residual);
        if (!(std::abs(rXi[0]) < divergence_limit && std::abs(rXi[1]) < divergence_limit)) {
            return false;
        }
        const double increment = std::max(std::abs(increment_xi), std::abs(increment_eta));
        if (IsConverged(increment, previous_increment)) {
            return true;
        }
        previous_increment = increment;
    }
    return false;
}

/// The rules of the integration cells
std::vector<std::array<double, 3>> CellIntegrationPoints(const std::size_t Order)
{
    std::vector<std::array<double, 3>> points;
    const auto fill = [&points](const auto& rPoints) {
        for (const auto& r_point : rPoints) {
            points.push_back({r_point.X(), r_point.Y(), r_point.Weight()});
        }
    };
    switch (Order) {
        case 1: fill(TriangleGaussLegendreIntegrationPoints1::IntegrationPoints()); break;
        case 2: fill(TriangleGaussLegendreIntegrationPoints2::IntegrationPoints()); break;
        case 3: fill(TriangleGaussLegendreIntegrationPoints3::IntegrationPoints()); break;
        case 4: fill(TriangleGaussLegendreIntegrationPoints4::IntegrationPoints()); break;
        case 5: fill(TriangleGaussLegendreIntegrationPoints5::IntegrationPoints()); break;
        default: KRATOS_ERROR << "The integration order must be between 1 and 5, and it is " << Order << std::endl;
    }
    return points;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
MortarSurfaceIntegrationUtility<TNumNodes, TNumNodesMaster>::DualData::DualData()
{
    const SlaveMatrixType zero = ZeroMatrix(TNumNodes, TNumNodes);
    DeltaDe.fill(zero);
    DeltaMe.fill(zero);
    DeltaAe.fill(zero);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
MortarSurfaceIntegrationUtility<TNumNodes, TNumNodesMaster>::OperatorData::OperatorData()
{
    const SlaveMatrixType zero_slave = ZeroMatrix(TNumNodes, TNumNodes);
    const MasterMatrixType zero_master = ZeroMatrix(TNumNodes, TNumNodesMaster);
    DeltaD.fill(zero_slave);
    DeltaGapD.fill(zero_slave);
    DeltaM.fill(zero_master);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
bool MortarSurfaceIntegrationUtility<TNumNodes, TNumNodesMaster>::CalculateIntegrationPoints(
    const SlaveNodalType& rSlaveCoordinates,
    const MasterNodalType& rMasterCoordinates,
    const Settings& rSettings,
    std::vector<PointData>& rPoints
    )
{
    constexpr std::size_t num_slave_vertices = NumVertices<TNumNodes>;
    using SlaveVerticesType = std::array<DifferentiableVector<NumDofs>, num_slave_vertices>;

    rPoints.clear();

    const bool derivatives = rSettings.ComputeDerivatives;
    const auto cell_points = CellIntegrationPoints(rSettings.IntegrationOrder);
    const auto slave_segments = CreateSubSegments<TNumNodes>();
    const auto master_segments = CreateSubSegments<TNumNodesMaster>();
    Vector2 master_center;
    master_center[0] = NumVertices<TNumNodesMaster> == 3 ? 1.0 / 3.0 : 0.0;
    master_center[1] = master_center[0];

    Polygon<NumDofs> polygon;
    for (const auto& r_slave_segment : slave_segments) {
        SlaveVerticesType slave_vertices = CalculateVertices<TNumNodes, NumDofs>(r_slave_segment, rSlaveCoordinates, 0, derivatives);
        AuxiliaryPlane<NumDofs> plane;
        if (!plane.Initialize(slave_vertices, derivatives)) {
            return false;
        }
        const Vector3& r_normal = plane.Normal.Value;
        for (auto& r_vertex : slave_vertices) {
            plane.Project(r_vertex, derivatives);
        }
        const double slave_area = inner_prod(r_normal, CrossProduct3(slave_vertices[1].Value - slave_vertices[0].Value, slave_vertices[num_slave_vertices - 1].Value - slave_vertices[0].Value));

        for (const auto& r_master_segment : master_segments) {
            // Most of the combinations do not overlap, the derivatives are computed only if they do
            bool overlap = true;
            for (const bool compute_derivatives : {false, true}) {
                if (compute_derivatives && (!overlap || !derivatives)) {
                    break;
                }
                auto master_vertices = CalculateVertices<TNumNodesMaster, NumDofs>(r_master_segment, rMasterCoordinates, NumSlaveDofs, compute_derivatives);
                for (auto& r_vertex : master_vertices) {
                    plane.Project(r_vertex, compute_derivatives);
                }
                polygon.assign(slave_vertices.begin(), slave_vertices.end());
                ClipPolygon<NumDofs>(master_vertices, r_normal, compute_derivatives, polygon);
                overlap = !polygon.empty();
            }

            for (IndexType i_cell = 0; i_cell + 2 < polygon.size(); ++i_cell) {
                const std::array<const DifferentiableVector<NumDofs>*, 3> cell = {&polygon[0], &polygon[i_cell + 1], &polygon[i_cell + 2]};
                const Vector3 cell_side_1 = cell[1]->Value - cell[0]->Value;
                const Vector3 cell_side_2 = cell[2]->Value - cell[0]->Value;
                const double cell_jacobian = inner_prod(r_normal, CrossProduct3(cell_side_1, cell_side_2));
                if (cell_jacobian <= AreaTolerance * slave_area) {
                    continue;
                }

                // Derivative of the jacobian of the cell, (A.24)
                DerivativeType delta_cell_jacobian = ZeroVector(NumDofs);
                if (derivatives) {
                    const Vector3 factor_1 = CrossProduct3(cell_side_2, r_normal);
                    const Vector3 factor_2 = CrossProduct3(r_normal, cell_side_1);
                    AddScaledDerivative<NumDofs>(delta_cell_jacobian, factor_1, cell[1]->Delta);
                    AddScaledDerivative<NumDofs>(delta_cell_jacobian, factor_2, cell[2]->Delta);
                    AddScaledDerivative<NumDofs>(delta_cell_jacobian, -factor_1 - factor_2, cell[0]->Delta);
                }

                for (const auto& r_cell_point : cell_points) {
                    const std::array<double, 3> cell_N = {1.0 - r_cell_point[0] - r_cell_point[1], r_cell_point[0], r_cell_point[1]};
                    Vector3 plane_point = ZeroVector(3);
                    for (IndexType i = 0; i < 3; ++i) {
                        noalias(plane_point) += cell_N[i] * cell[i]->Value;
                    }

                    // Local coordinates in the subsegment, projected to the plane. The problem is linear for the tri3
                    Vector2 local = VertexLocalCoordinates<num_slave_vertices>(0);
                    if constexpr (num_slave_vertices == 4) local = ZeroVector(2);
                    std::array<Vector3, 2> tangents;
                    std::array<Vector3, 3> inverse;
                    bool converged = false;
                    double previous_increment = std::numeric_limits<double>::max();
                    for (IndexType iteration = 0; iteration < 30 && !converged; ++iteration) {
                        const SurfaceShapeFunctions<num_slave_vertices> shape(local);
                        Vector3 residual = plane_point;
                        tangents = {ZeroVector(3), ZeroVector(3)};
                        for (IndexType i = 0; i < num_slave_vertices; ++i) {
                            noalias(residual) -= shape.N[i] * slave_vertices[i].Value;
                            noalias(tangents[0]) += shape.DN(i, 0) * slave_vertices[i].Value;
                            noalias(tangents[1]) += shape.DN(i, 1) * slave_vertices[i].Value;
                        }
                        if (!InvertColumns(tangents[0], tangents[1], r_normal, inverse)) {
                            return false;
                        }
                        const double increment_1 = inner_prod(inverse[0], residual);
                        const double increment_2 = inner_prod(inverse[1], residual);
                        local[0] += increment_1;
                        local[1] += increment_2;
                        const double increment = std::max(std::abs(increment_1), std::abs(increment_2));
                        converged = IsConverged(increment, previous_increment);
                        previous_increment = increment;
                    }
                    if (!converged) {
                        return false;
                    }
                    const double plane_jacobian = inner_prod(r_normal, CrossProduct3(tangents[0], tangents[1]));

                    // Slave surface, eq. (3.38)
                    rPoints.emplace_back();
                    PointData& r_point = rPoints.back();
                    r_point.XiSlave = r_slave_segment.ParentCoordinates(local);
                    const SurfaceShapeFunctions<TNumNodes> shape_slave(r_point.XiSlave);
                    const SurfaceTangents<TNumNodes> slave(shape_slave, rSlaveCoordinates);
                    const Vector3 area_vector = CrossProduct3(slave.Tangents[0], slave.Tangents[1]);
                    const double slave_jacobian = norm_2(area_vector);
                    r_point.Weight = r_cell_point[2] * cell_jacobian * r_slave_segment.Determinant() * slave_jacobian / plane_jacobian;

                    // Master surface, (A.26)
                    const Vector3 slave_position = Interpolate<TNumNodes>(shape_slave.N, rSlaveCoordinates);
                    r_point.XiMaster = master_center;
                    double distance;
                    std::array<Vector3, 3> inverse_master;
                    if (!ProjectToSurface<TNumNodesMaster>(rMasterCoordinates, slave_position, r_normal, r_point.XiMaster, distance, inverse_master)) {
                        rPoints.clear();
                        return false;
                    }

                    if (!derivatives) {
                        continue;
                    }

                    // Derivative of the local coordinates of the subsegment, from the derivative of the position on the plane (A.30)
                    const SurfaceShapeFunctions<num_slave_vertices> shape_segment(local);
                    std::array<DerivativeType, 2> delta_local = {ZeroVector(NumDofs), ZeroVector(NumDofs)};
                    for (IndexType j = 0; j < 2; ++j) {
                        for (IndexType i = 0; i < 3; ++i) {
                            AddScaledDerivative<NumDofs>(delta_local[j], cell_N[i] * inverse[j], cell[i]->Delta);
                        }
                        for (IndexType i = 0; i < num_slave_vertices; ++i) {
                            AddScaledDerivative<NumDofs>(delta_local[j], -shape_segment.N[i] * inverse[j], slave_vertices[i].Delta);
                        }
                        r_point.DeltaXiSlave[j] = r_slave_segment.Axis(j, j) * delta_local[j]; // The axis are always parallel
                    }

                    // Derivative of the jacobian between the subsegment and the plane
                    DerivativeType delta_plane_jacobian = ZeroVector(NumDofs);
                    const Vector3 plane_factor_1 = CrossProduct3(tangents[1], r_normal);
                    const Vector3 plane_factor_2 = CrossProduct3(r_normal, tangents[0]);
                    Vector3 mixed_derivative = ZeroVector(3);
                    for (IndexType i = 0; i < num_slave_vertices; ++i) {
                        const Vector3 factor = shape_segment.DN(i, 0) * plane_factor_1 + shape_segment.DN(i, 1) * plane_factor_2;
                        AddScaledDerivative<NumDofs>(delta_plane_jacobian, factor, slave_vertices[i].Delta);
                        noalias(mixed_derivative) += shape_segment.DDN(i, 2) * slave_vertices[i].Value;
                    }
                    noalias(delta_plane_jacobian) += inner_prod(plane_factor_1, mixed_derivative) * delta_local[1]
                                                   + inner_prod(plane_factor_2, mixed_derivative) * delta_local[0];

                    // Derivative of the jacobian of the slave surface
                    DerivativeType delta_slave_jacobian = ZeroVector(NumDofs);
                    const Vector3 unit_area_vector = area_vector / slave_jacobian;
                    const Vector3 slave_factor_1 = CrossProduct3(slave.Tangents[1], unit_area_vector);
                    const Vector3 slave_factor_2 = CrossProduct3(unit_area_vector, slave.Tangents[0]);
                    std::array<Vector3, 3> second_derivatives;
                    for (IndexType i = 0; i < 3; ++i) {
                        second_derivatives[i] = Interpolate<TNumNodes>(column(shape_slave.DDN, i), rSlaveCoordinates);
                    }
                    for (IndexType i = 0; i < TNumNodes; ++i) {
                        for (IndexType j = 0; j < 3; ++j) {
                            delta_slave_jacobian[3 * i + j] = shape_slave.DN(i, 0) * slave_factor_1[j] + shape_slave.DN(i, 1) * slave_factor_2[j];
                        }
                    }
                    noalias(delta_slave_jacobian) +=
                        (inner_prod(slave_factor_1, second_derivatives[0]) + inner_prod(slave_factor_2, second_derivatives[2])) * r_point.DeltaXiSlave[0]
                      + (inner_prod(slave_factor_1, second_derivatives[2]) + inner_prod(slave_factor_2, second_derivatives[1])) * r_point.DeltaXiSlave[1];

                    noalias(r_point.DeltaWeight) = r_point.Weight * (delta_cell_jacobian / cell_jacobian + delta_slave_jacobian / slave_jacobian - delta_plane_jacobian / plane_jacobian);

                    // Derivative of the local coordinates of the master, (A.27)
                    const SurfaceShapeFunctions<TNumNodesMaster> shape_master(r_point.XiMaster);
                    for (IndexType j = 0; j < 2; ++j) {
                        const Vector3& r_row = inverse_master[j];
                        DerivativeType& r_delta = r_point.DeltaXiMaster[j];
                        noalias(r_delta) = inner_prod(r_row, slave.Tangents[0]) * r_point.DeltaXiSlave[0]
                                         + inner_prod(r_row, slave.Tangents[1]) * r_point.DeltaXiSlave[1];
                        AddScaledDerivative<NumDofs>(r_delta, distance * r_row, plane.Normal.Delta);
                        for (IndexType k = 0; k < 3; ++k) {
                            for (IndexType i = 0; i < TNumNodes; ++i) {
                                r_delta[3 * i + k] += shape_slave.N[i] * r_row[k];
                            }
                            for (IndexType i = 0; i < TNumNodesMaster; ++i) {
                                r_delta[NumSlaveDofs + 3 * i + k] -= shape_master.N[i] * r_row[k];
                            }
                        }
                    }
                }
            }
        }
    }
    return !rPoints.empty();
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
void MortarSurfaceIntegrationUtility<TNumNodes, TNumNodesMaster>::AddDualContribution(
    const PointData& rPoint,
    const bool ComputeDerivatives,
    DualData& rDualData
    )
{
    const SurfaceShapeFunctions<TNumNodes> shape(rPoint.XiSlave);
    const SlaveMatrixType mass = outer_prod(shape.N, shape.N);

    noalias(rDualData.Me) += rPoint.Weight * mass;
    for (IndexType i = 0; i < TNumNodes; ++i) {
        rDualData.De(i, i) += rPoint.Weight * shape.N[i];
    }

    if (ComputeDerivatives) {
        std::array<SlaveMatrixType, 2> mass_gradient;
        for (IndexType j = 0; j < 2; ++j) {
            const array_1d<double, TNumNodes> gradient = column(shape.DN, j);
            noalias(mass_gradient[j]) = outer_prod(gradient, shape.N) + outer_prod(shape.N, gradient);
        }
        for (IndexType i_dof = 0; i_dof < NumDofs; ++i_dof) {
            const double delta_weight = rPoint.DeltaWeight[i_dof];
            const double weight_delta_xi = rPoint.Weight * rPoint.DeltaXiSlave[0][i_dof];
            const double weight_delta_eta = rPoint.Weight * rPoint.DeltaXiSlave[1][i_dof];
            noalias(rDualData.DeltaMe[i_dof]) += delta_weight * mass + weight_delta_xi * mass_gradient[0] + weight_delta_eta * mass_gradient[1];
            for (IndexType i = 0; i < TNumNodes; ++i) {
                rDualData.DeltaDe[i_dof](i, i) += delta_weight * shape.N[i] + weight_delta_xi * shape.DN(i, 0) + weight_delta_eta * shape.DN(i, 1);
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
bool MortarSurfaceIntegrationUtility<TNumNodes, TNumNodesMaster>::CalculateAe(
    const Settings& rSettings,
    DualData& rDualData
    )
{
    using DualBasisUtility = MortarDualBasisUtility<TNumNodes>;

    // The integrals of the shape functions are on the diagonal of De
    const auto transform = [&rSettings](SlaveMatrixType& rMatrix) {
        array_1d<double, TNumNodes> integrals;
        for (IndexType i = 0; i < TNumNodes; ++i) {
            integrals[i] = rMatrix(i, i);
        }
        DualBasisUtility::CalculateDe(integrals, rSettings.Alpha, rMatrix);
    };

    transform(rDualData.De);
    if (rSettings.ComputeDerivatives) {
        for (auto& r_delta_De : rDualData.DeltaDe) transform(r_delta_De);
    }
    SlaveMatrixType inverse_mass;
    if (!DualBasisUtility::CalculateAe(rDualData.De, rDualData.Me, rDualData.Ae, inverse_mass, rSettings.ConditionNumberLimit)) {
        return false;
    }
    if (rSettings.ComputeDerivatives) {
        for (IndexType i_dof = 0; i_dof < NumDofs; ++i_dof) {
            DualBasisUtility::CalculateDeltaAe(rDualData.DeltaDe[i_dof], rDualData.DeltaMe[i_dof], rDualData.Ae, inverse_mass, rDualData.DeltaAe[i_dof]);
        }
    }
    return true;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
void MortarSurfaceIntegrationUtility<TNumNodes, TNumNodesMaster>::AddOperatorContribution(
    const PointData& rPoint,
    const DualData& rDualData,
    const bool ComputeDerivatives,
    OperatorData& rOperatorData
    )
{
    const SurfaceShapeFunctions<TNumNodes> shape(rPoint.XiSlave);
    const SurfaceShapeFunctions<TNumNodesMaster> shape_master(rPoint.XiMaster);
    const array_1d<double, TNumNodes> phi = prod(rDualData.Ae, shape.N);

    noalias(rOperatorData.D) += rPoint.Weight * outer_prod(phi, shape.N);
    noalias(rOperatorData.M) += rPoint.Weight * outer_prod(phi, shape_master.N);

    if (ComputeDerivatives) {
        const BoundedMatrix<double, TNumNodes, 2> phi_gradient = prod(rDualData.Ae, shape.DN);
        for (IndexType i_dof = 0; i_dof < NumDofs; ++i_dof) {
            // Derivative of the weight times the dual shape functions, eqs. (A.17) and (A.20)
            array_1d<double, TNumNodes> delta_weighted_phi = prod(rDualData.DeltaAe[i_dof], shape.N);
            array_1d<double, TNumNodes> delta_N = ZeroVector(TNumNodes);
            array_1d<double, TNumNodesMaster> delta_N_master = ZeroVector(TNumNodesMaster);
            for (IndexType j = 0; j < 2; ++j) {
                noalias(delta_weighted_phi) += rPoint.DeltaXiSlave[j][i_dof] * column(phi_gradient, j);
                noalias(delta_N) += rPoint.DeltaXiSlave[j][i_dof] * column(shape.DN, j);
                noalias(delta_N_master) += rPoint.DeltaXiMaster[j][i_dof] * column(shape_master.DN, j);
            }
            delta_weighted_phi *= rPoint.Weight;
            noalias(delta_weighted_phi) += rPoint.DeltaWeight[i_dof] * phi;

            noalias(rOperatorData.DeltaD[i_dof]) += outer_prod(delta_weighted_phi, shape.N) + rPoint.Weight * outer_prod(phi, delta_N);
            noalias(rOperatorData.DeltaM[i_dof]) += outer_prod(delta_weighted_phi, shape_master.N) + rPoint.Weight * outer_prod(phi, delta_N_master);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
bool MortarSurfaceIntegrationUtility<TNumNodes, TNumNodesMaster>::CalculatePairOperators(
    const SlaveNodalType& rSlaveCoordinates,
    const MasterNodalType& rMasterCoordinates,
    const Settings& rSettings,
    DualData& rDualData,
    OperatorData& rOperatorData
    )
{
    rDualData = DualData();
    rOperatorData = OperatorData();

    std::vector<PointData> points;
    if (!CalculateIntegrationPoints(rSlaveCoordinates, rMasterCoordinates, rSettings, points)) {
        return false;
    }
    for (const auto& r_point : points) {
        AddDualContribution(r_point, rSettings.ComputeDerivatives, rDualData);
    }
    const bool is_dual = CalculateAe(rSettings, rDualData);
    if (!is_dual) MortarDualBasisUtility<TNumNodes>::CalculateSliverAe(rSettings.Alpha, rDualData.Ae);
    for (const auto& r_point : points) {
        AddOperatorContribution(r_point, rDualData, rSettings.ComputeDerivatives, rOperatorData);
    }
    rOperatorData.GapD = rOperatorData.D;
    rOperatorData.DeltaGapD = rOperatorData.DeltaD;
    if (!is_dual) {
        rOperatorData.D = rDualData.De;
        rOperatorData.DeltaD = rDualData.DeltaDe;
    }
    return true;
}

/***********************************************************************************/
/***********************************************************************************/

template class MortarSurfaceIntegrationUtility<3, 3>;
template class MortarSurfaceIntegrationUtility<4, 4>;
template class MortarSurfaceIntegrationUtility<3, 4>;
template class MortarSurfaceIntegrationUtility<4, 3>;
template class MortarSurfaceIntegrationUtility<6, 3>;
template class MortarSurfaceIntegrationUtility<6, 6>;
template class MortarSurfaceIntegrationUtility<8, 4>;
template class MortarSurfaceIntegrationUtility<8, 8>;
template class MortarSurfaceIntegrationUtility<9, 4>;
template class MortarSurfaceIntegrationUtility<9, 9>;

} // namespace Kratos
