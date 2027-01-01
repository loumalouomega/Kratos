// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: ConstitutiveLawsApplication/license.txt
//

#pragma once
#pragma once

// System includes
#include <array>

// Project includes
#include "includes/constitutive_law.h"

namespace Kratos
{

/**
 * @class LogarithmicStrainUtilities
 * @ingroup ConstitutiveLawsApplication
 * @brief Logarithmic strain E = 1/2 ln(F^T F) and its derivatives with respect to the Green-Lagrange strain
 * @details If T is the stress conjugate to E and D_T = dT/dE, the second Piola-Kirchhoff stress and its tangent are
 *
 *     S = P^T T,    dS/dE_GL = P^T D_T P + T : d2E/dE_GL2,    P = dE/dE_GL
 *
 * The derivatives are computed in the principal axes of F^T F with the divided differences of f(x) = 1/2 ln(x), which are
 * also exact when there are equal principal stretches:
 *
 *     dE_ij = f[a_i, a_j] dC_ij,    d2E_ij = sum_k f[a_i, a_k, a_j] (H_ik K_kj + K_ik H_kj)
 *
 * The result is the one of C. Miehe, N. Apel, M. Lambrecht, Anisotropic additive plasticity in the logarithmic strain space,
 * Comput. Methods Appl. Mech. Engrg. 191, 2002. For the derivatives of the functions of tensors, see
 * R. Bhatia, Matrix Analysis, Springer, 1997, chapter V.
 * All the vectors have 6 components (xx, yy, zz, xy, yz, xz), and the strains have engineering shear components.
 */
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) LogarithmicStrainUtilities
{
public:
    using Tensor = BoundedMatrix<double, 3, 3>;
    using VoigtVector = array_1d<double, 6>;
    using VoigtMatrix = BoundedMatrix<double, 6, 6>;

    struct Kinematics
    {
        std::array<double, 3> Eigenvalues;      /// Of F^T F
        Tensor Eigenvectors;                    /// In columns
        VoigtVector Strain;                     /// Logarithmic strain
        VoigtMatrix Projection;                 /// P = dE/dE_GL
    };

    static Kinematics CalculateKinematics(const Tensor& rDeformationGradient);

    /// T : d2E/dE_GL2
    static VoigtMatrix CalculateGeometricTangent(
        const Kinematics& rKinematics,
        const VoigtVector& rStress);

    /// Matrix A of the push-forward of stresses, tau = A S. For the tangents, D_tau = A D_S A^T
    static VoigtMatrix CalculatePushForwardMatrix(const Tensor& rDeformationGradient);

    /// First divided difference of 1/2 ln(x)
    static double FirstDividedDifference(const double A, const double B);

    /// Second divided difference of 1/2 ln(x)
    static double SecondDividedDifference(double A, double B, double C);

    /// Eigenvalues and eigenvectors of a symmetric matrix, with the method of Jacobi
    static void CalculateEigenSystem(
        const Tensor& rMatrix,
        std::array<double, 3>& rEigenvalues,
        Tensor& rEigenvectors);
};

} // namespace Kratos
