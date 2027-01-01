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

// External includes

// Project includes
#include "utilities/mortar_dual_basis_utility.h"

namespace Kratos
{

template<std::size_t TNumNodes>
void MortarDualBasisUtility<TNumNodes>::CalculateDe(
    const VectorType& rShapeFunctionIntegrals,
    const double Alpha,
    MatrixType& rDe
    )
{
    KRATOS_DEBUG_ERROR_IF(Alpha < 0.0 || Alpha >= 0.5) << "The parameter of the basis transformation must be in [0, 1/2): " << Alpha << std::endl;
    KRATOS_DEBUG_ERROR_IF(!HasTransformation && Alpha > 0.0) << "There is no basis transformation for " << TNumNodes << " nodes" << std::endl;

    noalias(rDe) = ZeroMatrix(TNumNodes, TNumNodes);
    for (IndexType i = 0; i < TNumNodes; ++i) {
        rDe(i, i) = rShapeFunctionIntegrals[i];
    }

    // De = D~ T^-1, with D~ the diagonal matrix of the integrals of N~. The product is done analytically
    if constexpr (TNumNodes == 9) {
        const double contribution = Alpha * rShapeFunctionIntegrals[8];
        for (IndexType i_corner = 0; i_corner < 4; ++i_corner) {
            const IndexType i_edge = i_corner + 4;
            rDe(i_corner, i_corner) -= Alpha * contribution; // It is added twice below, once with each edge
            rDe(i_edge, i_edge) += contribution;
            rDe(8, i_edge) = -contribution;
            rDe(8, i_corner) = Alpha * contribution;
        }
    }
    if constexpr (HasTransformation) {
        constexpr IndexType num_corners = TNumNodes == 3 ? 2 : TNumNodes / 2;
        constexpr IndexType num_edges = TNumNodes == 3 ? 1 : num_corners;
        for (IndexType i_edge = num_corners; i_edge < num_corners + num_edges; ++i_edge) {
            const double contribution = Alpha * rDe(i_edge, i_edge);
            for (const IndexType i_corner : {i_edge - num_corners, (i_edge - num_corners + 1) % num_corners}) {
                rDe(i_corner, i_corner) += contribution;
                rDe(i_edge, i_corner) = -contribution;
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes>
bool MortarDualBasisUtility<TNumNodes>::CalculateAe(
    const MatrixType& rDe,
    const MatrixType& rMe,
    MatrixType& rAe,
    MatrixType& rInverseMe,
    const double ConditionNumberLimit
    )
{
    // The matrix is scaled to have a unit diagonal. Otherwise the condition number of a partially integrated element measures the
    // different size of the shape functions there, which does not affect the accuracy, instead of their linear dependency
    VectorType scale;
    for (IndexType i = 0; i < TNumNodes; ++i) {
        if (!(rMe(i, i) > 0.0)) return false;
        scale[i] = 1.0 / std::sqrt(rMe(i, i));
    }
    const auto apply_scale = [&scale](MatrixType& rMatrix) {
        for (IndexType i = 0; i < TNumNodes; ++i) {
            for (IndexType j = 0; j < TNumNodes; ++j) rMatrix(i, j) *= scale[i] * scale[j];
        }
    };

    MatrixType normalized_mass = rMe;
    apply_scale(normalized_mass);
    const double norm = norm_frobenius(normalized_mass);
    permutation_matrix<std::size_t> permutation(TNumNodes);
    if (lu_factorize(normalized_mass, permutation) != 0) {
        return false;
    }
    noalias(rInverseMe) = IdentityMatrix(TNumNodes);
    lu_substitute(normalized_mass, permutation, rInverseMe);

    const double condition_number = norm * norm_frobenius(rInverseMe);
    if (!(condition_number < ConditionNumberLimit)) {
        return false;
    }
    apply_scale(rInverseMe);

    noalias(rAe) = prod(rDe, rInverseMe);
    return true;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes>
void MortarDualBasisUtility<TNumNodes>::CalculateSliverAe(
    const double Alpha,
    MatrixType& rAe
    )
{
    noalias(rAe) = IdentityMatrix(TNumNodes);
    if constexpr (TNumNodes == 9) {
        for (IndexType i_corner = 0; i_corner < 4; ++i_corner) {
            rAe(i_corner, 8) = Alpha * Alpha;
            rAe(i_corner + 4, 8) = Alpha * (1.0 - 2.0 * Alpha);
        }
        rAe(8, 8) = (1.0 - 2.0 * Alpha) * (1.0 - 2.0 * Alpha);
    }
    if constexpr (HasTransformation) {
        constexpr IndexType num_corners = TNumNodes == 3 ? 2 : TNumNodes / 2;
        constexpr IndexType num_edges = TNumNodes == 3 ? 1 : num_corners;
        for (IndexType i_edge = num_corners; i_edge < num_corners + num_edges; ++i_edge) {
            rAe(i_edge, i_edge) = 1.0 - 2.0 * Alpha;
            for (const IndexType i_corner : {i_edge - num_corners, (i_edge - num_corners + 1) % num_corners}) {
                rAe(i_corner, i_edge) += Alpha;
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes>
void MortarDualBasisUtility<TNumNodes>::CalculateDeltaAe(
    const MatrixType& rDeltaDe,
    const MatrixType& rDeltaMe,
    const MatrixType& rAe,
    const MatrixType& rInverseMe,
    MatrixType& rDeltaAe
    )
{
    const MatrixType aux = rDeltaDe - prod(rAe, rDeltaMe);
    noalias(rDeltaAe) = prod(aux, rInverseMe);
}

/***********************************************************************************/
/***********************************************************************************/

template class MortarDualBasisUtility<2>;
template class MortarDualBasisUtility<3>;
template class MortarDualBasisUtility<4>;
template class MortarDualBasisUtility<6>;
template class MortarDualBasisUtility<8>;
template class MortarDualBasisUtility<9>;

} // namespace Kratos
