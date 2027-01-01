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

#pragma once

// System includes
#include <array>
#include <cstddef>

// External includes

// Project includes
#include "containers/array_1d.h"
#include "includes/define.h"
#include "includes/ublas_interface.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class MortarLineIntegrationUtility
 * @ingroup KratosCore
 * @brief Segment-based 2D mortar integration on (curved) line elements, with consistent linearization
 * @details The integration is done on the true slave line, following:
 * A. Popp, "Mortar Methods for Computational Contact Mechanics and General Interface Problems", PhD thesis, TU Muenchen, 2012.
 * The equation numbers given in this class refer to that document.
 *  - Segment end points: only the exterior nodes are projected, along the interpolated slave nodal normals, eqs. (3.27) and (3.28)
 *  - Integration points: projected from the slave to the master line, eq. (3.30)
 *  - Dual shape functions: eqs. (4.57) and (4.60)
 *  - Linearization: appendix A.1
 * The derivatives are taken with respect to the nodal displacements of the pair, ordered as slave (x,y) and then master (x,y).
 * The nodes follow the Line2D3 order: first both end nodes, then the middle node.
 * @tparam TNumNodes The number of nodes of the slave line
 * @tparam TNumNodesMaster The number of nodes of the master line
 */
template<std::size_t TNumNodes, std::size_t TNumNodesMaster = TNumNodes>
class KRATOS_API(KRATOS_CORE) MortarLineIntegrationUtility
{
public:
    ///@name Type Definitions
    ///@{

    /// The index type
    using IndexType = std::size_t;

    /// The number of DoF of the slave line
    static constexpr std::size_t NumSlaveDofs = 2 * TNumNodes;

    /// The number of DoF of the pair
    static constexpr std::size_t NumDofs = 2 * (TNumNodes + TNumNodesMaster);

    /// A derivative of a scalar with respect to the DoF of the pair
    using DerivativeType = array_1d<double, NumDofs>;

    /// Vector quantities on the nodes (one row per node)
    using SlaveNodalType = BoundedMatrix<double, TNumNodes, 2>;
    using MasterNodalType = BoundedMatrix<double, TNumNodesMaster, 2>;

    /// Mortar matrices
    using SlaveMatrixType = BoundedMatrix<double, TNumNodes, TNumNodes>;
    using MasterMatrixType = BoundedMatrix<double, TNumNodes, TNumNodesMaster>;

    /// The nodal unit normals of the slave line and their derivatives
    struct NormalData
    {
        SlaveNodalType Normals = ZeroMatrix(TNumNodes, 2);
        std::array<SlaveNodalType, NumDofs> DeltaNormals;
    };

    /// The mortar segment, as local coordinates of the slave line
    struct SegmentData
    {
        std::array<double, 2> Xi = {0.0, 0.0};
        std::array<DerivativeType, 2> DeltaXi;
    };

    /// The kinematics on an integration point
    struct PointData
    {
        double Weight = 0.0;         /// Integration weight times J_seg, eq. (3.33)
        DerivativeType DeltaWeight;
        double XiSlave = 0.0;
        DerivativeType DeltaXiSlave;
        double XiMaster = 0.0;
        DerivativeType DeltaXiMaster;
    };

    /// The matrices defining the dual shape functions
    struct DualData
    {
        SlaveMatrixType De = ZeroMatrix(TNumNodes, TNumNodes);
        SlaveMatrixType Me = ZeroMatrix(TNumNodes, TNumNodes);
        SlaveMatrixType Ae = ZeroMatrix(TNumNodes, TNumNodes);
        std::array<SlaveMatrixType, NumDofs> DeltaDe;
        std::array<SlaveMatrixType, NumDofs> DeltaMe;
        std::array<SlaveMatrixType, NumDofs> DeltaAe;

        DualData();
    };

    /// The mortar operators. GapD is the operator D of the weighted gap, GapD x1 - M x2. It is only different from D if the overlap is too
    /// small for the dual shape functions, where D is lumped. See MortarDualBasisUtility::CalculateSliverAe
    struct OperatorData
    {
        SlaveMatrixType D = ZeroMatrix(TNumNodes, TNumNodes);
        SlaveMatrixType GapD = ZeroMatrix(TNumNodes, TNumNodes);
        MasterMatrixType M = ZeroMatrix(TNumNodes, TNumNodesMaster);
        std::array<SlaveMatrixType, NumDofs> DeltaD;
        std::array<SlaveMatrixType, NumDofs> DeltaGapD;
        std::array<MasterMatrixType, NumDofs> DeltaM;

        OperatorData();
    };

    /// Default limit for the (Frobenius) condition number of Me, scaled to have a unit diagonal.
    /// On a straight line3 it is reached when the segment covers about 0.02% of the element
    static constexpr double DefaultConditionNumberLimit = 1.0e10;

    ///@}
    ///@name Life Cycle
    ///@{

    MortarLineIntegrationUtility() = delete;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Computes the unit normals of one isolated line on its own nodes, eqs. (A.1)-(A.3)
     * @details On nodes shared by several lines the averaged normal (3.25) must be provided by the caller instead
     * @param rSlaveCoordinates The coordinates of the slave nodes
     * @param rNormalData The nodal normals and derivatives
     */
    static void CalculateElementNormals(
        const SlaveNodalType& rSlaveCoordinates,
        NormalData& rNormalData
        );

    /**
     * @brief Computes the overlap of the pair, eqs. (3.27) and (3.28), and its derivatives, eqs. (A.10)-(A.12)
     * @param rSlaveCoordinates The coordinates of the slave nodes
     * @param rNormalData The nodal normals and derivatives
     * @param rMasterCoordinates The coordinates of the master nodes
     * @param rSegment The resulting segment
     * @return True if there is overlap
     */
    static bool CalculateSegment(
        const SlaveNodalType& rSlaveCoordinates,
        const NormalData& rNormalData,
        const MasterNodalType& rMasterCoordinates,
        SegmentData& rSegment
        );

    /**
     * @brief Computes the kinematics of an integration point of the segment, eqs. (3.29), (3.30), (3.33), (A.6), (A.13) and (A.14)
     * @param Eta The coordinate of the integration point in the segment, in [-1, 1]
     * @param IntegrationWeight The weight of the integration point
     * @param rPoint The resulting kinematics
     * @return False if the projection to the master does not converge
     */
    static bool CalculatePoint(
        const SlaveNodalType& rSlaveCoordinates,
        const NormalData& rNormalData,
        const MasterNodalType& rMasterCoordinates,
        const SegmentData& rSegment,
        const double Eta,
        const double IntegrationWeight,
        PointData& rPoint
        );

    /**
     * @brief Adds the contribution of a point to De and Me, eq. (4.60), and its derivatives
     */
    static void AddDualContribution(
        const PointData& rPoint,
        DualData& rDualData
        );

    /**
     * @brief Computes Ae = De Me^-1, eq. (4.60), and its derivative, eq. (4.58)
     * @param rDualData The dual data, with De and Me already integrated. De and its derivative include the transformation afterwards
     * @param ConditionNumberLimit The limit for the condition number of Me
     * @param Alpha The parameter of the basis transformation of the line3, see MortarDualBasisUtility
     * @return False if Me is too badly conditioned. Ae is then not modified. See MortarDualBasisUtility::CalculateSliverAe
     */
    static bool CalculateAe(
        DualData& rDualData,
        const double ConditionNumberLimit = DefaultConditionNumberLimit,
        const double Alpha = 0.0
        );

    /**
     * @brief Adds the contribution of a point to D and M, eqs. (3.31) and (3.32), and its derivatives
     */
    static void AddOperatorContribution(
        const PointData& rPoint,
        const DualData& rDualData,
        OperatorData& rOperatorData
        );

    /**
     * @brief Computes D, M and derivatives of a pair, with Ae defined on the pair and five integration points
     * @details If the overlap is too small for the dual shape functions it uses MortarDualBasisUtility::CalculateSliverAe
     * @param rOperatorData The resulting operators
     * @param rDualData The resulting dual data
     * @param ConditionNumberLimit The limit for the condition number of Me
     * @param Alpha The parameter of the basis transformation of the line3, see MortarDualBasisUtility
     * @return True if the pair contributes
     */
    static bool CalculatePairOperators(
        const SlaveNodalType& rSlaveCoordinates,
        const NormalData& rNormalData,
        const MasterNodalType& rMasterCoordinates,
        DualData& rDualData,
        OperatorData& rOperatorData,
        const double ConditionNumberLimit = DefaultConditionNumberLimit,
        const double Alpha = 0.0
        );

    ///@}
}; // Class MortarLineIntegrationUtility

///@}

} // namespace Kratos
