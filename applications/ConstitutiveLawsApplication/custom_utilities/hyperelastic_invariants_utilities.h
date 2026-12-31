// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: structural_mechanics_application/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

// System includes
#include <array>
#include <cmath>

// External includes

// Project includes
#include "includes/constitutive_law.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class HyperElasticInvariantsUtilities
 * @ingroup ConstitutiveLawsApplication
 * @brief Tensor algebra shared by all the hyperelastic laws whose strain energy depends on the invariants of C = F^T F
 * @details Given the derivatives of the strain energy W(I1, I2, J [, I4, I6]) with respect to the invariants
 *      S  = 2 sum_a dW/dI_a G_a                                              with G_a = dI_a/dC
 *      CC = 4 sum_ab d2W/dI_a dI_b (G_a x G_b) + 4 sum_a dW/dI_a d2I_a/dC2
 * where G_1 = I, G_2 = I1 I - C, G_J = J/2 C^-1, G_4 = a0 x a0 and G_6 = g0 x g0.
 *
 * Everything is done in 3D with fixed size containers, so there are no memory allocations. The components follow the
 * Kratos Voigt order (11, 22, 33, 12, 23, 13) with engineering shear strains, thus the constitutive matrix is
 * D(ij, kl) = CC_ijkl without additional factors.
 * @author Vicente Mataix Ferrandiz
 */
class HyperElasticInvariantsUtilities
{
public:
    ///@name Type Definitions
    ///@{

    using IndexType = std::size_t;

    /// Second order tensor
    using TensorType = BoundedMatrix<double, 3, 3>;

    /// Symmetric second order tensor in Voigt notation
    using VoigtVectorType = array_1d<double, 6>;

    /// Fourth order tensor with minor symmetries in Voigt notation
    using VoigtMatrixType = BoundedMatrix<double, 6, 6>;

    /// The invariants (shifted: I1 - 3, I2 - 3, J - 1 [, I4 - 1, I6 - 1]) and the gradient of the strain energy
    template<std::size_t TNumberOfInvariants>
    using InvariantsType = array_1d<double, TNumberOfInvariants>;

    /// The Hessian of the strain energy
    template<std::size_t TNumberOfInvariants>
    using HessianType = BoundedMatrix<double, TNumberOfInvariants, TNumberOfInvariants>;

    /// The structural tensors a0 x a0 of the fibre families
    template<std::size_t TNumberOfInvariants>
    using StructuralTensorsType = std::array<VoigtVectorType, TNumberOfInvariants - 3>;

    /// The indexes of each Voigt component
    static constexpr IndexType VoigtIndexes[6][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}};

    /// The deformation of the material point
    struct KinematicVariables
    {
        TensorType F;                /// Deformation gradient. Not required to compute the PK2 response
        VoigtVectorType Strain;      /// Green-Lagrange strain E, with engineering shear strains
        VoigtVectorType C;           /// Right Cauchy-Green tensor C = I + 2E
        VoigtVectorType InverseC;    /// Inverse of the right Cauchy-Green tensor
        double J = 1.0;              /// Determinant of the deformation gradient
        double JMinusOne = 0.0;      /// J - 1, computed without cancellation errors
    };

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Computes the strain related variables from the deformation gradient stored in rKinematics
     */
    static void CalculateKinematicsFromDeformationGradient(KinematicVariables& rKinematics)
    {
        // The displacement gradient H is used to avoid cancellation errors with small strains: E = 0.5 (H + H^T + H^T H)
        TensorType h = rKinematics.F;
        for (IndexType i = 0; i < 3; ++i) {
            h(i, i) -= 1.0;
        }
        for (IndexType k = 0; k < 6; ++k) {
            const IndexType i = VoigtIndexes[k][0];
            const IndexType j = VoigtIndexes[k][1];
            const double twice_strain = h(i, j) + h(j, i) + h(0, i) * h(0, j) + h(1, i) * h(1, j) + h(2, i) * h(2, j);
            rKinematics.Strain[k] = i == j ? 0.5 * twice_strain : twice_strain;
        }
        CalculateRightCauchyGreen(rKinematics);

        // det(I + H) - 1
        const double second_invariant = h(0, 0) * h(1, 1) - h(0, 1) * h(1, 0)
                                      + h(1, 1) * h(2, 2) - h(1, 2) * h(2, 1)
                                      + h(0, 0) * h(2, 2) - h(0, 2) * h(2, 0);
        const double third_invariant = h(0, 0) * (h(1, 1) * h(2, 2) - h(1, 2) * h(2, 1))
                                     - h(0, 1) * (h(1, 0) * h(2, 2) - h(1, 2) * h(2, 0))
                                     + h(0, 2) * (h(1, 0) * h(2, 1) - h(1, 1) * h(2, 0));
        SetJacobian(rKinematics, h(0, 0) + h(1, 1) + h(2, 2) + second_invariant + third_invariant);
    }

    /**
     * @brief Computes the strain related variables from the Green-Lagrange strain stored in rKinematics
     */
    static void CalculateKinematicsFromStrain(KinematicVariables& rKinematics)
    {
        CalculateRightCauchyGreen(rKinematics);

        // J^2 - 1 = det(I + 2E) - 1
        const auto& r_e = rKinematics.Strain;
        const double second_invariant = 4.0 * (r_e[0] * r_e[1] + r_e[1] * r_e[2] + r_e[0] * r_e[2])
                                      - r_e[3] * r_e[3] - r_e[4] * r_e[4] - r_e[5] * r_e[5];
        const double third_invariant = 8.0 * r_e[0] * r_e[1] * r_e[2] + 2.0 * r_e[3] * r_e[4] * r_e[5]
                                     - 2.0 * (r_e[0] * r_e[4] * r_e[4] + r_e[1] * r_e[5] * r_e[5] + r_e[2] * r_e[3] * r_e[3]);
        const double j_square_minus_one = 2.0 * (r_e[0] + r_e[1] + r_e[2]) + second_invariant + third_invariant;
        KRATOS_ERROR_IF_NOT(j_square_minus_one > -1.0) << "The determinant of the right Cauchy-Green tensor is not positive: " << 1.0 + j_square_minus_one << std::endl;
        SetJacobian(rKinematics, j_square_minus_one / (std::sqrt(1.0 + j_square_minus_one) + 1.0));
    }

    /**
     * @brief Computes the shifted invariants
     */
    template<std::size_t TNumberOfInvariants>
    static void CalculateInvariants(
        const KinematicVariables& rKinematics,
        const StructuralTensorsType<TNumberOfInvariants>& rStructuralTensors,
        InvariantsType<TNumberOfInvariants>& rInvariants
        )
    {
        const auto& r_e = rKinematics.Strain;
        const double trace = r_e[0] + r_e[1] + r_e[2];
        rInvariants[0] = 2.0 * trace;
        rInvariants[1] = 4.0 * trace + 4.0 * (r_e[0] * r_e[1] + r_e[1] * r_e[2] + r_e[0] * r_e[2])
                       - r_e[3] * r_e[3] - r_e[4] * r_e[4] - r_e[5] * r_e[5];
        rInvariants[2] = rKinematics.JMinusOne;
        for (IndexType fibre = 3; fibre < TNumberOfInvariants; ++fibre) {
            rInvariants[fibre] = 2.0 * inner_prod(rStructuralTensors[fibre - 3], r_e); // 2 a0 E a0, a0 is unitary
        }
    }

    /**
     * @brief Computes the PK2 stress
     */
    template<std::size_t TNumberOfInvariants>
    static void CalculatePK2Stress(
        const KinematicVariables& rKinematics,
        const StructuralTensorsType<TNumberOfInvariants>& rStructuralTensors,
        const InvariantsType<TNumberOfInvariants>& rdW,
        VoigtVectorType& rStress
        )
    {
        const double trace = rKinematics.C[0] + rKinematics.C[1] + rKinematics.C[2];
        for (IndexType k = 0; k < 6; ++k) {
            const double identity = k < 3 ? 1.0 : 0.0;
            rStress[k] = 2.0 * (rdW[0] * identity + rdW[1] * (trace * identity - rKinematics.C[k])) + rdW[2] * rKinematics.J * rKinematics.InverseC[k];
            for (IndexType fibre = 3; fibre < TNumberOfInvariants; ++fibre) {
                rStress[k] += 2.0 * rdW[fibre] * rStructuralTensors[fibre - 3][k];
            }
        }
    }

    /**
     * @brief Computes the constitutive matrix dS/dE
     */
    template<std::size_t TNumberOfInvariants>
    static void CalculatePK2ConstitutiveMatrix(
        const KinematicVariables& rKinematics,
        const StructuralTensorsType<TNumberOfInvariants>& rStructuralTensors,
        const InvariantsType<TNumberOfInvariants>& rdW,
        const HessianType<TNumberOfInvariants>& rd2W,
        VoigtMatrixType& rConstitutiveMatrix
        )
    {
        // The derivatives of the invariants, G_a
        std::array<VoigtVectorType, TNumberOfInvariants> gradients;
        const double trace = rKinematics.C[0] + rKinematics.C[1] + rKinematics.C[2];
        for (IndexType k = 0; k < 6; ++k) {
            const double identity = k < 3 ? 1.0 : 0.0;
            gradients[0][k] = identity;
            gradients[1][k] = trace * identity - rKinematics.C[k];
            gradients[2][k] = 0.5 * rKinematics.J * rKinematics.InverseC[k];
        }
        for (IndexType fibre = 3; fibre < TNumberOfInvariants; ++fibre) {
            gradients[fibre] = rStructuralTensors[fibre - 3];
        }

        // Products d2W G
        std::array<VoigtVectorType, TNumberOfInvariants> hessian_gradients;
        for (IndexType a = 0; a < TNumberOfInvariants; ++a) {
            for (IndexType k = 0; k < 6; ++k) {
                hessian_gradients[a][k] = 0.0;
                for (IndexType b = 0; b < TNumberOfInvariants; ++b) {
                    hessian_gradients[a][k] += rd2W(a, b) * gradients[b][k];
                }
            }
        }

        const double volumetric = rdW[2] * rKinematics.J;
        const auto& r_inv_c = rKinematics.InverseC;
        for (IndexType k = 0; k < 6; ++k) {
            for (IndexType l = k; l < 6; ++l) {
                double value = 0.0;
                for (IndexType a = 0; a < TNumberOfInvariants; ++a) {
                    value += gradients[a][k] * hessian_gradients[a][l];
                }

                // d2I2 = I x I - II_sym, with II_sym = diag(1, 1, 1, 1/2, 1/2, 1/2)
                const double identity_product = k < 3 && l < 3 ? 1.0 : 0.0;
                const double symmetric_identity = k == l ? (k < 3 ? 1.0 : 0.5) : 0.0;
                value += rdW[1] * (identity_product - symmetric_identity);

                // d2J = J (1/4 C^-1 x C^-1 - 1/2 C^-1 o C^-1)
                value += volumetric * (0.25 * r_inv_c[k] * r_inv_c[l] - 0.5 * SymmetricProduct(r_inv_c, k, l));

                rConstitutiveMatrix(k, l) = 4.0 * value;
                rConstitutiveMatrix(l, k) = 4.0 * value;
            }
        }
    }

    /**
     * @brief Push-forward of the PK2 stress and the material tangent: tau = F S F^T, c_ijkl = F_iA F_jB F_kC F_lD CC_ABCD
     * @details Both are linear in the operator T_(ij)(AB) = 1/2 (F_iA F_jB + F_iB F_jA): tau = T S and c = T CC T^T
     */
    static void PushForward(
        const TensorType& rF,
        const bool ComputeStress,
        const bool ComputeConstitutiveMatrix,
        VoigtVectorType& rStress,
        VoigtMatrixType& rConstitutiveMatrix
        )
    {
        VoigtMatrixType transformation;
        for (IndexType k = 0; k < 6; ++k) {
            const IndexType i = VoigtIndexes[k][0];
            const IndexType j = VoigtIndexes[k][1];
            for (IndexType l = 0; l < 6; ++l) {
                const IndexType a = VoigtIndexes[l][0];
                const IndexType b = VoigtIndexes[l][1];
                transformation(k, l) = l < 3 ? rF(i, a) * rF(j, a) : rF(i, a) * rF(j, b) + rF(i, b) * rF(j, a);
            }
        }

        if (ComputeStress) {
            const VoigtVectorType pk2_stress = rStress;
            noalias(rStress) = prod(transformation, pk2_stress);
        }

        if (ComputeConstitutiveMatrix) {
            VoigtMatrixType auxiliary;
            noalias(auxiliary) = prod(rConstitutiveMatrix, trans(transformation));
            noalias(rConstitutiveMatrix) = prod(transformation, auxiliary);
        }
    }

    /**
     * @brief Computes the Almansi strain e = F^-T E F^-1, with engineering shear strains
     */
    static void CalculateAlmansiStrain(
        const KinematicVariables& rKinematics,
        VoigtVectorType& rAlmansiStrain
        )
    {
        // F^-1 = C^-1 F^T
        TensorType inverse_f, strain, auxiliary;
        for (IndexType i = 0; i < 3; ++i) {
            for (IndexType j = 0; j < 3; ++j) {
                inverse_f(i, j) = 0.0;
                for (IndexType k = 0; k < 3; ++k) {
                    inverse_f(i, j) += rKinematics.InverseC[VoigtComponent(i, k)] * rKinematics.F(j, k);
                }
                const double component = rKinematics.Strain[VoigtComponent(i, j)];
                strain(i, j) = i == j ? component : 0.5 * component;
            }
        }
        noalias(auxiliary) = prod(strain, inverse_f);
        for (IndexType k = 0; k < 6; ++k) {
            const IndexType i = VoigtIndexes[k][0];
            const IndexType j = VoigtIndexes[k][1];
            const double value = inverse_f(0, i) * auxiliary(0, j) + inverse_f(1, i) * auxiliary(1, j) + inverse_f(2, i) * auxiliary(2, j);
            rAlmansiStrain[k] = i == j ? value : 2.0 * value;
        }
    }

    /**
     * @brief The position in Voigt notation of the component (i, j)
     */
    static constexpr IndexType VoigtComponent(const IndexType i, const IndexType j)
    {
        // i + j is 1, 3 and 2 for the components 12, 23 and 13
        return i == j ? i : (i + j == 1 ? 3 : (i + j == 3 ? 4 : 5));
    }

    /**
     * @brief The component (k, l) of (A o A)_ABCD = 1/2 (A_AC A_BD + A_AD A_BC)
     */
    static double SymmetricProduct(const VoigtVectorType& rA, const IndexType k, const IndexType l)
    {
        const IndexType a = VoigtIndexes[k][0];
        const IndexType b = VoigtIndexes[k][1];
        const IndexType c = VoigtIndexes[l][0];
        const IndexType d = VoigtIndexes[l][1];
        return 0.5 * (rA[VoigtComponent(a, c)] * rA[VoigtComponent(b, d)] + rA[VoigtComponent(a, d)] * rA[VoigtComponent(b, c)]);
    }

    ///@}

private:
    ///@name Private Operations
    ///@{

    /**
     * @brief Computes C = I + 2E and its inverse
     */
    static void CalculateRightCauchyGreen(KinematicVariables& rKinematics)
    {
        auto& r_c = rKinematics.C;
        for (IndexType k = 0; k < 6; ++k) {
            r_c[k] = k < 3 ? 1.0 + 2.0 * rKinematics.Strain[k] : rKinematics.Strain[k];
        }

        auto& r_inv_c = rKinematics.InverseC;
        r_inv_c[0] = r_c[1] * r_c[2] - r_c[4] * r_c[4];
        r_inv_c[1] = r_c[0] * r_c[2] - r_c[5] * r_c[5];
        r_inv_c[2] = r_c[0] * r_c[1] - r_c[3] * r_c[3];
        r_inv_c[3] = r_c[4] * r_c[5] - r_c[2] * r_c[3];
        r_inv_c[4] = r_c[3] * r_c[5] - r_c[0] * r_c[4];
        r_inv_c[5] = r_c[3] * r_c[4] - r_c[1] * r_c[5];
        const double det_c = r_c[0] * r_inv_c[0] + r_c[3] * r_inv_c[3] + r_c[5] * r_inv_c[5];
        r_inv_c /= det_c;
    }

    /**
     * @brief Stores the determinant of the deformation gradient and checks that it is admissible
     */
    static void SetJacobian(
        KinematicVariables& rKinematics,
        const double JMinusOne
        )
    {
        rKinematics.JMinusOne = JMinusOne;
        rKinematics.J = 1.0 + JMinusOne;
        KRATOS_ERROR_IF_NOT(rKinematics.J > 0.0) << "The determinant of the deformation gradient is not positive: " << rKinematics.J << std::endl;
    }

    ///@}

}; // Class HyperElasticInvariantsUtilities

///@}
} // namespace Kratos
