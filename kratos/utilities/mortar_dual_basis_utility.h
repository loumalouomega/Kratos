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
 * @class MortarDualBasisUtility
 * @ingroup KratosCore
 * @brief Dual Lagrange multiplier basis of quadratic slave geometries, with the basis transformation of the shape functions
 * @details The integrals of some shape functions of the tri6 and quad8 are zero or negative, so dual shape functions cannot be
 * derived from them. Following A. Popp, "Mortar Methods for Computational Contact Mechanics and General Interface Problems",
 * PhD thesis, TU Muenchen, 2012, eqs. (3.70)-(3.76), they are derived from the transformed shape functions instead:
 *   N~_c = N_c + Alpha * sum(N_e), with e the adjacent edge nodes, on the corner nodes
 *   N~_e = (1 - 2 Alpha) N_e on the edge nodes
 * The quad9 is transformed as the product of two line3, so the shape function of the centre is added to the rest too:
 *   N~_c = N_c + Alpha * sum(N_e) + Alpha^2 N_centre, N~_e = (1 - 2 Alpha) (N_e + Alpha N_centre), N~_centre = (1 - 2 Alpha)^2 N_centre
 * UNVERIFIED: no reference was found for the transformation of the quad9. Popp (2012), p. 74, does not transform it, see ContactAlpha
 * The dual shape functions, written with the original shape functions, are Phi = Ae * N, with Ae = De * Me^-1.
 * De is the integral of the products of Phi and N, eq. (3.76). It is only diagonal without transformation (Alpha = 0).
 * For mesh tying the multipliers of the tri6 and the quad8 are only on the corners, see CalculateMeshTyingAe. With a multiplier on each
 * node no dual basis of these elements reproduces a linear traction, and the order of convergence is reduced.
 * @tparam TNumNodes The number of nodes of the slave geometry: 2 (line2), 3 (line3 or tri3), 4 (quad4), 6 (tri6), 8 (quad8) or 9 (quad9)
 */
template<std::size_t TNumNodes>
class KRATOS_API(KRATOS_CORE) MortarDualBasisUtility
{
public:
    ///@name Type Definitions
    ///@{

    /// The index type
    using IndexType = std::size_t;

    /// Nodal scalars
    using VectorType = array_1d<double, TNumNodes>;

    /// Nodal matrices
    using MatrixType = BoundedMatrix<double, TNumNodes, TNumNodes>;

    /// The nodes of the transformation are the ones of the line3, the tri6, the quad8 and the quad9
    static constexpr bool HasTransformation = TNumNodes == 3 || TNumNodes == 6 || TNumNodes == 8 || TNumNodes == 9;

    /// Parameter for mesh tying, eqs. (3.10) and (3.12) of B.P. Lamichhane, R.P. Stevenson and B.I. Wohlmuth, "Higher order mortar
    /// finite element methods in 3D with dual Lagrange multiplier bases", Numer. Math. 102, 93-121, 2005. With these values the dual
    /// shape functions reproduce a linear traction on triangles with straight sides and on parallelograms.
    /// The line3 and the quad9 do not need the transformation, Popp (2012), eq. (3.69) and p. 74
    static constexpr double MeshTyingAlpha = TNumNodes == 6 ? 1.0 / 12.0 : (TNumNodes == 8 ? 1.0 / 5.0 : 0.0);

    /// The number of multipliers for mesh tying, on the first nodes of the geometry. The tri6 and the quad8 only have them on the corners
    static constexpr std::size_t NumMeshTyingMultipliers = (TNumNodes == 6 || TNumNodes == 8) ? TNumNodes / 2 : TNumNodes;

    /// Parameter for contact, where the elements can be partially integrated: N~ >= 0 in any point. These are the smallest values
    /// for the line3, the quad8 and the quad9. The tri6 only needs 1/4, but meshes with both tri6 and quad8 require a common value.
    /// With 1/4 the transformed shape functions of the line3 and the quad9 are the Bernstein polynomials.
    /// With 3 nodes it is the value of the line3. The tri3 does not have transformation, as the other linear geometries
    static constexpr double ContactAlpha = (TNumNodes == 3 || TNumNodes == 9) ? 1.0 / 4.0 : ((TNumNodes == 6 || TNumNodes == 8) ? 3.0 / 8.0 : 0.0);

    /// Default limit for the (Frobenius) condition number of Me, scaled to have a unit diagonal. On straight elements it is reached
    /// when the integrated part is on a corner with side 0.04% (tri6), 0.2% (quad8) or 5% (quad9) of the element side, or a strip
    /// along an edge with width 0.02% (tri6), 0.05% (quad8) or 0.04% (quad9)
    static constexpr double DefaultConditionNumberLimit = 1.0e10;

    /// Limit for contact. The dual shape functions change of sign, so the weighted gap of a node is an extrapolation of the gap of the
    /// integrated part. If it is narrow any irregularity of the gap is amplified, and open nodes have negative weighted gaps.
    /// UNVERIFIED: chosen with numerical tests. On straight elements it is reached when the integrated part is a strip along an edge
    /// with width 5% (line3 and tri6), 12% (quad8) or 9% (quad9) of the element side
    static constexpr double ContactConditionNumberLimit = 1.0e5;

    ///@}
    ///@name Life Cycle
    ///@{

    MortarDualBasisUtility() = delete;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Computes De, the integral of the products of dual and original shape functions, eq. (3.76)
     * @details De is linear in the integrals, so the same method gives the derivative of De from the derivatives of the integrals
     * @param rShapeFunctionIntegrals The integrals of the original shape functions
     * @param Alpha The parameter of the transformation, smaller than 1/2. It must be zero for the linear geometries
     * @param rDe The resulting matrix
     */
    static void CalculateDe(
        const VectorType& rShapeFunctionIntegrals,
        const double Alpha,
        MatrixType& rDe
        );

    /**
     * @brief Computes Ae = De Me^-1
     * @param rDe The matrix De
     * @param rMe The integral of the products of the original shape functions
     * @param rAe The coefficients of the dual shape functions
     * @param rInverseMe The inverse of Me, needed for the derivatives
     * @param ConditionNumberLimit The limit for the condition number of Me, scaled to have a unit diagonal
     * @return False if Me is too badly conditioned. See CalculateSliverAe
     */
    static bool CalculateAe(
        const MatrixType& rDe,
        const MatrixType& rMe,
        MatrixType& rAe,
        MatrixType& rInverseMe,
        const double ConditionNumberLimit = DefaultConditionNumberLimit
        );

    /**
     * @brief Computes the coefficients of the dual shape functions for mesh tying, Phi = Ae * N
     * @details On the tri6 and the quad8, Lamichhane et al. (2005), section 3.2, the multipliers are only on the corners, and their shape
     * functions are spanned by the linear (or bilinear) ones, NL. They are biorthogonal to the transformed shape functions of the corners,
     * N~_c = N_c + MeshTyingAlpha * sum(N_e), but not to the ones of the edge nodes, which are coupled with the multipliers:
     *   Phi = D~ G^-1 NL, with G = int(NL N~^T) and D~ the diagonal matrix of the integrals of N~
     * NL has a partition of unity, so Phi has it too. The coefficients of the paper are the ones of undistorted elements. Here they are
     * computed in each element, so the biorthogonality is exact with any shape or overlap. The other geometries use De without transformation
     * @param rMe The integral of the products of the original shape functions
     * @param rAe The coefficients of the dual shape functions. The rows of the nodes without multiplier are zero
     * @param ConditionNumberLimit The limit for the condition number of G, scaled with the norms of the shape functions, or of Me
     * @return False if the matrix to be inverted is too badly conditioned
     */
    static bool CalculateMeshTyingAe(
        const MatrixType& rMe,
        MatrixType& rAe,
        const double ConditionNumberLimit = DefaultConditionNumberLimit
        );

    /**
     * @brief Coefficients for the parts of the element which are too small for the dual shape functions: Phi = N~, eqs. (3.70)-(3.76)
     * @details The forces use D = De, which has the same structure as with the dual shape functions. The sum of the rows of D and M is
     * the same, and the forces of a constant multiplier are exact in both sides, as with the dual shape functions. Only the products of
     * the shape functions are lumped, which is multiplied by the area of the part. The coefficients are constant, so DeltaAe is zero.
     * The gap uses D without lumping. As N~ >= 0 with ContactAlpha an open gap always has positive weighted gaps. Popp (2012), eq.
     * (4.55), also proposes dual shape functions for the forces and not negative ones for the gap, for linear elements and without
     * this distinction by size. Done in the whole element it is less accurate on coarse meshes
     * @param Alpha The parameter of the transformation
     * @param rAe The coefficients
     */
    static void CalculateSliverAe(
        const double Alpha,
        MatrixType& rAe
        );

    /**
     * @brief Computes the derivative of Ae, eq. (4.58)
     */
    static void CalculateDeltaAe(
        const MatrixType& rDeltaDe,
        const MatrixType& rDeltaMe,
        const MatrixType& rAe,
        const MatrixType& rInverseMe,
        MatrixType& rDeltaAe
        );

    ///@}
}; // Class MortarDualBasisUtility

///@}

} // namespace Kratos
