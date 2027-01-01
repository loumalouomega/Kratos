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
bool MortarDualBasisUtility<TNumNodes>::CalculateMeshTyingAe(
    const MatrixType& rMe,
    MatrixType& rAe,
    const double ConditionNumberLimit
    )
{
    // The shape functions are a partition of unity, so their integrals are the sums of the rows
    if constexpr (NumMeshTyingMultipliers == TNumNodes) {
        VectorType integrals;
        for (IndexType i = 0; i < TNumNodes; ++i) integrals[i] = sum(row(rMe, i));
        MatrixType De, inverse_Me;
        CalculateDe(integrals, MeshTyingAlpha, De);
        return CalculateAe(De, rMe, rAe, inverse_Me, ConditionNumberLimit);
    } else {
        constexpr IndexType num_corners = NumMeshTyingMultipliers;
        using CornerMatrixType = BoundedMatrix<double, num_corners, num_corners>;
        using CoefficientsType = BoundedMatrix<double, num_corners, TNumNodes>;

        // The linear shape functions and the transformed ones of the corners, written with the original shape functions
        CoefficientsType linear = ZeroMatrix(num_corners, TNumNodes);
        CoefficientsType transformed = ZeroMatrix(num_corners, TNumNodes);
        for (IndexType i = 0; i < num_corners; ++i) {
            linear(i, i) = 1.0;
            transformed(i, i) = 1.0;
            for (const IndexType i_edge : {num_corners + i, num_corners + (i + num_corners - 1) % num_corners}) {
                linear(i, i_edge) = 0.5;
                transformed(i, i_edge) = MeshTyingAlpha;
            }
        }

        // G, with rows and columns scaled with the norms of the shape functions
        const CoefficientsType linear_mass = prod(linear, rMe);
        const CoefficientsType transformed_mass = prod(transformed, rMe);
        CornerMatrixType G = prod(linear_mass, trans(transformed));
        array_1d<double, num_corners> linear_scale, transformed_scale, integrals;
        for (IndexType i = 0; i < num_corners; ++i) {
            const double linear_norm = inner_prod(row(linear_mass, i), row(linear, i));
            const double transformed_norm = inner_prod(row(transformed_mass, i), row(transformed, i));
            if (!(linear_norm > 0.0 && transformed_norm > 0.0)) return false;
            linear_scale[i] = 1.0 / std::sqrt(linear_norm);
            transformed_scale[i] = 1.0 / std::sqrt(transformed_norm);
            integrals[i] = sum(row(transformed_mass, i));
        }
        for (IndexType i = 0; i < num_corners; ++i) {
            for (IndexType j = 0; j < num_corners; ++j) G(i, j) *= linear_scale[i] * transformed_scale[j];
        }

        const double norm = norm_frobenius(G);
        permutation_matrix<std::size_t> permutation(num_corners);
        if (lu_factorize(G, permutation) != 0) return false;
        CornerMatrixType coefficients = IdentityMatrix(num_corners);
        lu_substitute(G, permutation, coefficients);
        if (!(norm * norm_frobenius(coefficients) < ConditionNumberLimit)) return false;

        // D~ G^-1, without the scale
        for (IndexType i = 0; i < num_corners; ++i) {
            for (IndexType j = 0; j < num_corners; ++j) coefficients(i, j) *= integrals[i] * transformed_scale[i] * linear_scale[j];
        }
        noalias(rAe) = ZeroMatrix(TNumNodes, TNumNodes);
        const CoefficientsType corner_Ae = prod(coefficients, linear);
        for (IndexType i = 0; i < num_corners; ++i) {
            for (IndexType j = 0; j < TNumNodes; ++j) rAe(i, j) = corner_Ae(i, j);
        }
        return true;
    }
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
