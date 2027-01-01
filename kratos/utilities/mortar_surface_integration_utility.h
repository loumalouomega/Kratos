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
#include <vector>

// External includes

// Project includes
#include "containers/array_1d.h"
#include "includes/define.h"
#include "includes/ublas_interface.h"
#include "utilities/mortar_dual_basis_utility.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class MortarSurfaceIntegrationUtility
 * @ingroup KratosCore
 * @brief Segment based integration of the mortar operators in 3D, for surfaces of linear and quadratic interpolation, with derivatives
 * @details Follows A. Popp, "Mortar Methods for Computational Contact Mechanics and General Interface Problems", PhD thesis,
 * TU Muenchen, 2012, Algorithm 1 (p. 58), section 3.2.3 for the subdivision of the quadratic surfaces, and appendix A.2 for the
 * derivatives. The differences are:
 * - The integrals are computed on the interpolated slave surface, not on the flat cells. The flat cells define the integration points,
 *   and the change of variables is included in the weight. The area of curved surfaces is not reduced, and D and M are consistent
 * - The normal of the auxiliary plane is the normal of the subsegment instead of (A.29), it only depends on the DoF of the slave surface
 * - The quad8 is divided in four quad4, like the quad9 (fig. 3.7), with an additional vertex on the interpolated center. Then the
 *   overlap is exact on flat elements with straight edges, also distorted. The thesis does not detail the division of the quad8
 * The DoF are the displacements of the slave nodes, followed by the ones of the master nodes: (x_1, y_1, z_1, x_2, ...).
 * The caller decides which pairs are close enough and correctly oriented. Slave and master can have any orientation here
 * @tparam TNumNodes The number of nodes of the slave surface
 * @tparam TNumNodesMaster The number of nodes of the master surface
 */
template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
class KRATOS_API(KRATOS_CORE) MortarSurfaceIntegrationUtility
{
public:
    ///@name Type Definitions
    ///@{

    /// The index type
    using IndexType = std::size_t;

    /// The number of DoF of the slave surface
    static constexpr std::size_t NumSlaveDofs = 3 * TNumNodes;

    /// The number of DoF of the pair
    static constexpr std::size_t NumDofs = 3 * (TNumNodes + TNumNodesMaster);

    /// A derivative of a scalar with respect to the DoF of the pair
    using DerivativeType = array_1d<double, NumDofs>;

    /// Vector quantities on the nodes (one row per node)
    using SlaveNodalType = BoundedMatrix<double, TNumNodes, 3>;
    using MasterNodalType = BoundedMatrix<double, TNumNodesMaster, 3>;

    /// Mortar matrices
    using SlaveMatrixType = BoundedMatrix<double, TNumNodes, TNumNodes>;
    using MasterMatrixType = BoundedMatrix<double, TNumNodes, TNumNodesMaster>;

    /// The kinematics on an integration point. The derivatives are not initialized if they are not computed
    struct PointData
    {
        double Weight = 0.0;                  /// Integration weight, including the area of the slave surface
        array_1d<double, 2> XiSlave;          /// Local coordinates on the slave surface
        array_1d<double, 2> XiMaster;         /// Local coordinates on the master surface
        DerivativeType DeltaWeight;
        std::array<DerivativeType, 2> DeltaXiSlave;
        std::array<DerivativeType, 2> DeltaXiMaster;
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

    /// Options of the integration
    struct Settings
    {
        std::size_t IntegrationOrder = 5;     /// Triangle rule on the cells, from 1 to 5. The highest has 12 points, exact up to degree 6
        bool ComputeDerivatives = true;
        double ConditionNumberLimit = MortarDualBasisUtility<TNumNodes>::DefaultConditionNumberLimit;
        double Alpha = 0.0;                   /// Parameter of the basis transformation, see MortarDualBasisUtility
    };

    ///@}
    ///@name Life Cycle
    ///@{

    MortarSurfaceIntegrationUtility() = delete;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Computes the integration points on the overlap of the pair, Algorithm 1 and appendix A.2
     * @param rSlaveCoordinates The coordinates of the slave nodes
     * @param rMasterCoordinates The coordinates of the master nodes
     * @param rSettings The options
     * @param rPoints The resulting integration points
     * @return True if there is overlap, and all the points can be projected to the master surface
     */
    static bool CalculateIntegrationPoints(
        const SlaveNodalType& rSlaveCoordinates,
        const MasterNodalType& rMasterCoordinates,
        const Settings& rSettings,
        std::vector<PointData>& rPoints
        );

    /**
     * @brief Adds the contribution of a point to De and Me, eq. (4.60), and its derivatives
     */
    static void AddDualContribution(
        const PointData& rPoint,
        const bool ComputeDerivatives,
        DualData& rDualData
        );

    /**
     * @brief Computes Ae = De Me^-1, eq. (4.60), and its derivative, eq. (4.58)
     * @param rSettings The options
     * @param rDualData The dual data, with De and Me already integrated. De and its derivative include the transformation afterwards
     * @return False if Me is too badly conditioned. Ae is then not modified. See MortarDualBasisUtility::CalculateSliverAe
     */
    static bool CalculateAe(
        const Settings& rSettings,
        DualData& rDualData
        );

    /**
     * @brief Adds the contribution of a point to D and M, eqs. (3.36) and (3.37), and its derivatives
     */
    static void AddOperatorContribution(
        const PointData& rPoint,
        const DualData& rDualData,
        const bool ComputeDerivatives,
        OperatorData& rOperatorData
        );

    /**
     * @brief Computes D, M and derivatives of a pair, with Ae defined on the pair
     * @details If the overlap is too small for the dual shape functions it uses MortarDualBasisUtility::CalculateSliverAe
     * @param rDualData The resulting dual data
     * @param rOperatorData The resulting operators
     * @return True if the pair contributes
     */
    static bool CalculatePairOperators(
        const SlaveNodalType& rSlaveCoordinates,
        const MasterNodalType& rMasterCoordinates,
        const Settings& rSettings,
        DualData& rDualData,
        OperatorData& rOperatorData
        );

    ///@}
}; // Class MortarSurfaceIntegrationUtility

///@}

} // namespace Kratos
