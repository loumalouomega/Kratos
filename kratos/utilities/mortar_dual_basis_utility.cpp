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
    if constexpr (HasTransformation) {
        constexpr IndexType num_corners = TNumNodes == 3 ? 2 : TNumNodes / 2;
        for (IndexType i_edge = num_corners; i_edge < TNumNodes; ++i_edge) {
            const double contribution = Alpha * rShapeFunctionIntegrals[i_edge];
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
    const double norm = norm_frobenius(rMe);
    if (!(norm > 0.0)) {
        return false;
    }

    MatrixType normalized_mass = rMe / norm;
    permutation_matrix<std::size_t> permutation(TNumNodes);
    if (lu_factorize(normalized_mass, permutation) != 0) {
        return false;
    }
    noalias(rInverseMe) = IdentityMatrix(TNumNodes);
    lu_substitute(normalized_mass, permutation, rInverseMe);

    const double condition_number = norm_frobenius(rInverseMe); // The norm of the normalized matrix is one
    if (!(condition_number < ConditionNumberLimit)) {
        return false;
    }
    rInverseMe /= norm;

    noalias(rAe) = prod(rDe, rInverseMe);
    return true;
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
