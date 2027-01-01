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
#include <cmath>
#include <limits>

// External includes

// Project includes
#include "integration/line_gauss_legendre_integration_points.h"
#include "utilities/mortar_dual_basis_utility.h"
#include "utilities/mortar_line_integration_utility.h"

namespace Kratos
{
namespace
{

/// Tolerance in local coordinates, for the inside check and for the length of the segments
constexpr double LocalTolerance = 1.0e-10;

using Vector2 = array_1d<double, 2>;

/// Shape functions of the line and derivatives, with the node order of Line2D2 and Line2D3
template<std::size_t TSize>
struct LineShapeFunctions
{
    array_1d<double, TSize> N, DN, DDN;

    explicit LineShapeFunctions(const double Xi)
    {
        if constexpr (TSize == 2) {
            N[0] = 0.5 * (1.0 - Xi);
            N[1] = 0.5 * (1.0 + Xi);
            DN[0] = -0.5;
            DN[1] = 0.5;
            DDN[0] = 0.0;
            DDN[1] = 0.0;
        } else {
            N[0] = 0.5 * Xi * (Xi - 1.0);
            N[1] = 0.5 * Xi * (Xi + 1.0);
            N[2] = 1.0 - Xi * Xi;
            DN[0] = Xi - 0.5;
            DN[1] = Xi + 0.5;
            DN[2] = -2.0 * Xi;
            DDN[0] = 1.0;
            DDN[1] = 1.0;
            DDN[2] = -2.0;
        }
    }
};

inline double Cross(const Vector2& rA, const Vector2& rB)
{
    return rA[0] * rB[1] - rA[1] * rB[0];
}

/// Interpolates the rows of a nodal matrix
template<std::size_t TSize>
inline Vector2 Interpolate(const array_1d<double, TSize>& rN, const BoundedMatrix<double, TSize, 2>& rNodalValues)
{
    Vector2 value = ZeroVector(2);
    for (std::size_t i = 0; i < TSize; ++i) {
        value[0] += rN[i] * rNodalValues(i, 0);
        value[1] += rN[i] * rNodalValues(i, 1);
    }
    return value;
}

/// Newton-Raphson for f(xi) = 0. The function returns f and df/dxi. Diverging iterations are stopped
template<class TFunction>
bool SolveLocalCoordinate(TFunction&& rFunction, double& rXi)
{
    constexpr std::size_t max_iterations = 30;
    constexpr double divergence_limit = 10.0;

    rXi = 0.0;
    double previous_increment = std::numeric_limits<double>::max();
    for (std::size_t i = 0; i < max_iterations; ++i) {
        const auto [f, df] = rFunction(rXi);
        const double increment = -f / df;
        if (!std::isfinite(increment)) {
            return false;
        }
        rXi += increment;
        if (std::abs(rXi) > divergence_limit) {
            return false;
        }
        // The round-off errors of the coordinates limit the accuracy on small lines far from the origin
        if (std::abs(increment) < 1.0e-13 || (std::abs(increment) < 1.0e-8 && std::abs(increment) >= previous_increment)) {
            return true;
        }
        previous_increment = std::abs(increment);
    }
    return false;
}

/// Projects a point to a line along a given direction, eqs. (3.27) and (3.30)
template<std::size_t TSize>
bool ProjectAlongDirection(
    const BoundedMatrix<double, TSize, 2>& rLine,
    const Vector2& rPoint,
    const Vector2& rDirection,
    double& rXi
    )
{
    return SolveLocalCoordinate([&](const double Xi) {
        const LineShapeFunctions<TSize> shape(Xi);
        const Vector2 distance = Interpolate<TSize>(shape.N, rLine) - rPoint;
        return std::make_pair(Cross(distance, rDirection), Cross(Interpolate<TSize>(shape.DN, rLine), rDirection));
    }, rXi);
}

/// Projects a point to a line along the normal field of the line, eq. (3.28)
template<std::size_t TSize>
bool ProjectAlongNormalField(
    const BoundedMatrix<double, TSize, 2>& rLine,
    const BoundedMatrix<double, TSize, 2>& rNormals,
    const Vector2& rPoint,
    double& rXi
    )
{
    return SolveLocalCoordinate([&](const double Xi) {
        const LineShapeFunctions<TSize> shape(Xi);
        const Vector2 distance = Interpolate<TSize>(shape.N, rLine) - rPoint;
        const Vector2 normal = Interpolate<TSize>(shape.N, rNormals);
        return std::make_pair(
            Cross(distance, normal),
            Cross(Interpolate<TSize>(shape.DN, rLine), normal) + Cross(distance, Interpolate<TSize>(shape.DN, rNormals)));
    }, rXi);
}

inline bool IsInside(const double Xi)
{
    return std::abs(Xi) <= 1.0 + LocalTolerance;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
MortarLineIntegrationUtility<TNumNodes, TNumNodesMaster>::DualData::DualData()
{
    const SlaveMatrixType zero = ZeroMatrix(TNumNodes, TNumNodes);
    DeltaDe.fill(zero);
    DeltaMe.fill(zero);
    DeltaAe.fill(zero);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
MortarLineIntegrationUtility<TNumNodes, TNumNodesMaster>::OperatorData::OperatorData()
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
void MortarLineIntegrationUtility<TNumNodes, TNumNodesMaster>::CalculateElementNormals(
    const SlaveNodalType& rSlaveCoordinates,
    NormalData& rNormalData
    )
{
    const SlaveNodalType zero = ZeroMatrix(TNumNodes, 2);
    rNormalData.DeltaNormals.fill(zero);

    constexpr std::array<double, 3> xi_nodes = {-1.0, 1.0, 0.0};
    for (IndexType i_node = 0; i_node < TNumNodes; ++i_node) {
        const LineShapeFunctions<TNumNodes> shape(xi_nodes[i_node]);
        const Vector2 tangent = Interpolate<TNumNodes>(shape.DN, rSlaveCoordinates);
        const double norm = norm_2(tangent);

        // Same orientation as Geometry::Normal
        Vector2 normal;
        normal[0] = tangent[1] / norm;
        normal[1] = -tangent[0] / norm;
        rNormalData.Normals(i_node, 0) = normal[0];
        rNormalData.Normals(i_node, 1) = normal[1];

        for (IndexType i_dof = 0; i_dof < NumSlaveDofs; ++i_dof) {
            const double dn = shape.DN[i_dof / 2];
            Vector2 delta_normal; // Not normalized
            delta_normal[0] = i_dof % 2 == 1 ? dn : 0.0;
            delta_normal[1] = i_dof % 2 == 0 ? -dn : 0.0;
            const double projection = inner_prod(normal, delta_normal);
            rNormalData.DeltaNormals[i_dof](i_node, 0) = (delta_normal[0] - projection * normal[0]) / norm;
            rNormalData.DeltaNormals[i_dof](i_node, 1) = (delta_normal[1] - projection * normal[1]) / norm;
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
bool MortarLineIntegrationUtility<TNumNodes, TNumNodesMaster>::CalculateSegment(
    const SlaveNodalType& rSlaveCoordinates,
    const NormalData& rNormalData,
    const MasterNodalType& rMasterCoordinates,
    SegmentData& rSegment
    )
{
    // The candidates are the slave end nodes and the projections of the master end nodes. The slave nodes are considered first
    std::array<double, 4> candidates;
    std::array<int, 4> master_node; // -1 for the slave nodes
    std::size_t number_of_candidates = 0;

    for (IndexType i_node = 0; i_node < 2; ++i_node) {
        const Vector2 point = row(rSlaveCoordinates, i_node);
        const Vector2 normal = row(rNormalData.Normals, i_node);
        double xi_master;
        if (ProjectAlongDirection<TNumNodesMaster>(rMasterCoordinates, point, normal, xi_master) && IsInside(xi_master)) {
            candidates[number_of_candidates] = i_node == 0 ? -1.0 : 1.0;
            master_node[number_of_candidates++] = -1;
        }
    }
    for (IndexType i_node = 0; i_node < 2; ++i_node) {
        const Vector2 point = row(rMasterCoordinates, i_node);
        double xi_slave;
        if (ProjectAlongNormalField<TNumNodes>(rSlaveCoordinates, rNormalData.Normals, point, xi_slave) && IsInside(xi_slave)) {
            candidates[number_of_candidates] = xi_slave;
            master_node[number_of_candidates++] = static_cast<int>(i_node);
        }
    }

    if (number_of_candidates < 2) {
        return false;
    }

    std::array<IndexType, 2> ends = {0, 0};
    for (IndexType i = 1; i < number_of_candidates; ++i) {
        if (candidates[i] < candidates[ends[0]] - LocalTolerance) ends[0] = i;
        if (candidates[i] > candidates[ends[1]] + LocalTolerance) ends[1] = i;
    }
    if (ends[0] == ends[1]) {
        return false;
    }

    for (IndexType i_end = 0; i_end < 2; ++i_end) {
        const double xi = candidates[ends[i_end]];
        rSegment.Xi[i_end] = xi;
        noalias(rSegment.DeltaXi[i_end]) = ZeroVector(NumDofs);

        const int i_master = master_node[ends[i_end]];
        if (i_master < 0) {
            continue; // Slave node, eq. (A.7)
        }

        // Projection of a master node, eqs. (A.10)-(A.12)
        const LineShapeFunctions<TNumNodes> shape(xi);
        const Vector2 point = row(rMasterCoordinates, i_master);
        const Vector2 distance = Interpolate<TNumNodes>(shape.N, rSlaveCoordinates) - point;
        const Vector2 normal = Interpolate<TNumNodes>(shape.N, rNormalData.Normals);
        const double denominator = Cross(Interpolate<TNumNodes>(shape.DN, rSlaveCoordinates), normal)
                                 + Cross(distance, Interpolate<TNumNodes>(shape.DN, rNormalData.Normals));
        for (IndexType i_dof = 0; i_dof < NumDofs; ++i_dof) {
            Vector2 delta_distance = ZeroVector(2);
            if (i_dof < NumSlaveDofs) {
                delta_distance[i_dof % 2] = shape.N[i_dof / 2];
            } else if ((i_dof - NumSlaveDofs) / 2 == static_cast<IndexType>(i_master)) {
                delta_distance[i_dof % 2] = -1.0;
            }
            const Vector2 delta_normal = Interpolate<TNumNodes>(shape.N, rNormalData.DeltaNormals[i_dof]);
            rSegment.DeltaXi[i_end][i_dof] = -(Cross(delta_distance, normal) + Cross(distance, delta_normal)) / denominator;
        }
    }

    return true;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
bool MortarLineIntegrationUtility<TNumNodes, TNumNodesMaster>::CalculatePoint(
    const SlaveNodalType& rSlaveCoordinates,
    const NormalData& rNormalData,
    const MasterNodalType& rMasterCoordinates,
    const SegmentData& rSegment,
    const double Eta,
    const double IntegrationWeight,
    PointData& rPoint
    )
{
    // Slave side, eqs. (3.29), (3.33) and (A.13)
    const double weight_0 = 0.5 * (1.0 - Eta);
    const double weight_1 = 0.5 * (1.0 + Eta);
    rPoint.XiSlave = weight_0 * rSegment.Xi[0] + weight_1 * rSegment.Xi[1];
    noalias(rPoint.DeltaXiSlave) = weight_0 * rSegment.DeltaXi[0] + weight_1 * rSegment.DeltaXi[1];

    const LineShapeFunctions<TNumNodes> shape(rPoint.XiSlave);
    const Vector2 point = Interpolate<TNumNodes>(shape.N, rSlaveCoordinates);
    const Vector2 tangent = Interpolate<TNumNodes>(shape.DN, rSlaveCoordinates);
    const Vector2 delta_xi_tangent = Interpolate<TNumNodes>(shape.DDN, rSlaveCoordinates);
    const Vector2 normal = Interpolate<TNumNodes>(shape.N, rNormalData.Normals);
    const Vector2 delta_xi_normal = Interpolate<TNumNodes>(shape.DN, rNormalData.Normals);
    const double jacobian = norm_2(tangent);
    const double half_length = 0.5 * (rSegment.Xi[1] - rSegment.Xi[0]);
    rPoint.Weight = IntegrationWeight * jacobian * half_length;

    // Master side, eq. (3.30)
    if (!ProjectAlongDirection<TNumNodesMaster>(rMasterCoordinates, point, normal, rPoint.XiMaster)) {
        return false;
    }
    const LineShapeFunctions<TNumNodesMaster> shape_master(rPoint.XiMaster);
    const Vector2 distance = Interpolate<TNumNodesMaster>(shape_master.N, rMasterCoordinates) - point;
    const double denominator = Cross(Interpolate<TNumNodesMaster>(shape_master.DN, rMasterCoordinates), normal);

    for (IndexType i_dof = 0; i_dof < NumDofs; ++i_dof) {
        const double delta_xi = rPoint.DeltaXiSlave[i_dof];

        // Jacobian, eq. (A.6), and length of the segment
        Vector2 delta_tangent = delta_xi * delta_xi_tangent;
        if (i_dof < NumSlaveDofs) {
            delta_tangent[i_dof % 2] += shape.DN[i_dof / 2];
        }
        const double delta_jacobian = inner_prod(tangent, delta_tangent) / jacobian;
        const double delta_half_length = 0.5 * (rSegment.DeltaXi[1][i_dof] - rSegment.DeltaXi[0][i_dof]);
        rPoint.DeltaWeight[i_dof] = IntegrationWeight * (delta_jacobian * half_length + jacobian * delta_half_length);

        // Master local coordinate, eq. (A.14)
        Vector2 delta_distance = -delta_xi * tangent;
        if (i_dof < NumSlaveDofs) {
            delta_distance[i_dof % 2] -= shape.N[i_dof / 2];
        } else {
            delta_distance[i_dof % 2] += shape_master.N[(i_dof - NumSlaveDofs) / 2];
        }
        const Vector2 delta_normal = delta_xi * delta_xi_normal + Interpolate<TNumNodes>(shape.N, rNormalData.DeltaNormals[i_dof]);
        rPoint.DeltaXiMaster[i_dof] = -(Cross(delta_distance, normal) + Cross(distance, delta_normal)) / denominator;
    }

    return true;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
void MortarLineIntegrationUtility<TNumNodes, TNumNodesMaster>::AddDualContribution(
    const PointData& rPoint,
    DualData& rDualData
    )
{
    const LineShapeFunctions<TNumNodes> shape(rPoint.XiSlave);
    const SlaveMatrixType mass = outer_prod(shape.N, shape.N);
    const SlaveMatrixType delta_xi_mass = outer_prod(shape.DN, shape.N) + outer_prod(shape.N, shape.DN);

    noalias(rDualData.Me) += rPoint.Weight * mass;
    for (IndexType i = 0; i < TNumNodes; ++i) {
        rDualData.De(i, i) += rPoint.Weight * shape.N[i];
    }

    for (IndexType i_dof = 0; i_dof < NumDofs; ++i_dof) {
        const double delta_weight = rPoint.DeltaWeight[i_dof];
        const double weight_delta_xi = rPoint.Weight * rPoint.DeltaXiSlave[i_dof];
        noalias(rDualData.DeltaMe[i_dof]) += delta_weight * mass + weight_delta_xi * delta_xi_mass;
        for (IndexType i = 0; i < TNumNodes; ++i) {
            rDualData.DeltaDe[i_dof](i, i) += delta_weight * shape.N[i] + weight_delta_xi * shape.DN[i];
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
bool MortarLineIntegrationUtility<TNumNodes, TNumNodesMaster>::CalculateAe(
    DualData& rDualData,
    const double ConditionNumberLimit,
    const double Alpha
    )
{
    using DualBasisUtility = MortarDualBasisUtility<TNumNodes>;

    // The integrals of the shape functions are on the diagonal of De
    const auto transform = [Alpha](SlaveMatrixType& rMatrix) {
        array_1d<double, TNumNodes> integrals;
        for (IndexType i = 0; i < TNumNodes; ++i) {
            integrals[i] = rMatrix(i, i);
        }
        DualBasisUtility::CalculateDe(integrals, Alpha, rMatrix);
    };

    transform(rDualData.De);
    for (auto& r_delta_De : rDualData.DeltaDe) transform(r_delta_De);
    SlaveMatrixType inverse_mass;
    if (!DualBasisUtility::CalculateAe(rDualData.De, rDualData.Me, rDualData.Ae, inverse_mass, ConditionNumberLimit)) {
        return false;
    }
    for (IndexType i_dof = 0; i_dof < NumDofs; ++i_dof) {
        DualBasisUtility::CalculateDeltaAe(rDualData.DeltaDe[i_dof], rDualData.DeltaMe[i_dof], rDualData.Ae, inverse_mass, rDualData.DeltaAe[i_dof]);
    }
    return true;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
void MortarLineIntegrationUtility<TNumNodes, TNumNodesMaster>::AddOperatorContribution(
    const PointData& rPoint,
    const DualData& rDualData,
    OperatorData& rOperatorData
    )
{
    const LineShapeFunctions<TNumNodes> shape(rPoint.XiSlave);
    const LineShapeFunctions<TNumNodesMaster> shape_master(rPoint.XiMaster);
    const array_1d<double, TNumNodes> phi = prod(rDualData.Ae, shape.N);
    const array_1d<double, TNumNodes> delta_xi_phi = prod(rDualData.Ae, shape.DN);

    noalias(rOperatorData.D) += rPoint.Weight * outer_prod(phi, shape.N);
    noalias(rOperatorData.M) += rPoint.Weight * outer_prod(phi, shape_master.N);

    for (IndexType i_dof = 0; i_dof < NumDofs; ++i_dof) {
        const double delta_xi = rPoint.DeltaXiSlave[i_dof];

        // Derivative of the weight times the dual shape functions, eqs. (A.17) and (A.20)
        array_1d<double, TNumNodes> delta_weighted_phi = prod(rDualData.DeltaAe[i_dof], shape.N);
        noalias(delta_weighted_phi) += delta_xi * delta_xi_phi;
        delta_weighted_phi *= rPoint.Weight;
        noalias(delta_weighted_phi) += rPoint.DeltaWeight[i_dof] * phi;

        noalias(rOperatorData.DeltaD[i_dof]) += outer_prod(delta_weighted_phi, shape.N)
                                              + rPoint.Weight * delta_xi * outer_prod(phi, shape.DN);
        noalias(rOperatorData.DeltaM[i_dof]) += outer_prod(delta_weighted_phi, shape_master.N)
                                              + rPoint.Weight * rPoint.DeltaXiMaster[i_dof] * outer_prod(phi, shape_master.DN);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
bool MortarLineIntegrationUtility<TNumNodes, TNumNodesMaster>::CalculatePairOperators(
    const SlaveNodalType& rSlaveCoordinates,
    const NormalData& rNormalData,
    const MasterNodalType& rMasterCoordinates,
    DualData& rDualData,
    OperatorData& rOperatorData,
    const double ConditionNumberLimit,
    const double Alpha
    )
{
    rDualData = DualData();
    rOperatorData = OperatorData();

    SegmentData segment;
    if (!CalculateSegment(rSlaveCoordinates, rNormalData, rMasterCoordinates, segment)) {
        return false;
    }

    const auto& r_integration_points = LineGaussLegendreIntegrationPoints5::IntegrationPoints();
    std::array<PointData, 5> points;
    for (IndexType i = 0; i < points.size(); ++i) {
        if (!CalculatePoint(rSlaveCoordinates, rNormalData, rMasterCoordinates, segment, r_integration_points[i].X(), r_integration_points[i].Weight(), points[i])) {
            return false;
        }
        AddDualContribution(points[i], rDualData);
    }
    const bool is_dual = CalculateAe(rDualData, ConditionNumberLimit, Alpha);
    if (!is_dual) MortarDualBasisUtility<TNumNodes>::CalculateSliverAe(Alpha, rDualData.Ae);
    for (const auto& r_point : points) {
        AddOperatorContribution(r_point, rDualData, rOperatorData);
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

template class MortarLineIntegrationUtility<2, 2>;
template class MortarLineIntegrationUtility<3, 2>;
template class MortarLineIntegrationUtility<3, 3>;

} // namespace Kratos
