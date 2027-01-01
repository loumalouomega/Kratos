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
// System includes
#include <algorithm>
#include <cmath>

// Application includes
#include "custom_utilities/logarithmic_strain_utilities.h"

namespace Kratos
{

namespace
{
    constexpr std::array<std::array<std::size_t, 2>, 6> voigt_indices = {{{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};

    /// Tensor of the unit strain of each component (with 1/2 in the shear ones), in the axes of the eigenvectors
    std::array<LogarithmicStrainUtilities::Tensor, 6> CalculateRotatedUnitStrains(const LogarithmicStrainUtilities::Tensor& rEigenvectors)
    {
        std::array<LogarithmicStrainUtilities::Tensor, 6> strains;
        for (std::size_t m = 0; m < 6; ++m) {
            const std::size_t k = voigt_indices[m][0], l = voigt_indices[m][1];
            for (std::size_t i = 0; i < 3; ++i) {
                for (std::size_t j = 0; j < 3; ++j) {
                    strains[m](i, j) = 0.5 * (rEigenvectors(k, i) * rEigenvectors(l, j) + rEigenvectors(l, i) * rEigenvectors(k, j));
                }
            }
        }
        return strains;
    }
}

/***********************************************************************************/
/***********************************************************************************/

void LogarithmicStrainUtilities::CalculateEigenSystem(
    const Tensor& rMatrix,
    std::array<double, 3>& rEigenvalues,
    Tensor& rEigenvectors)
{
    Tensor a = rMatrix;
    rEigenvectors = IdentityMatrix(3);
    const double tolerance = 1.0e-32 * std::pow(norm_frobenius(rMatrix), 2);
    for (std::size_t sweep = 0; sweep < 50; ++sweep) {
        if (a(0, 1) * a(0, 1) + a(0, 2) * a(0, 2) + a(1, 2) * a(1, 2) <= tolerance) break;
        for (std::size_t p = 0; p < 2; ++p) {
            for (std::size_t q = p + 1; q < 3; ++q) {
                if (a(p, q) == 0.0) continue;
                const double theta = 0.5 * (a(q, q) - a(p, p)) / a(p, q);
                const double t = (theta >= 0.0 ? 1.0 : -1.0) / (std::abs(theta) + std::hypot(theta, 1.0));
                const double c = 1.0 / std::hypot(t, 1.0);
                const double s = t * c;
                const double a_pq = a(p, q);
                const std::size_t r = 3 - p - q;
                const double a_rp = a(r, p), a_rq = a(r, q);
                a(p, p) -= t * a_pq;
                a(q, q) += t * a_pq;
                a(p, q) = a(q, p) = 0.0;
                a(r, p) = a(p, r) = c * a_rp - s * a_rq;
                a(r, q) = a(q, r) = s * a_rp + c * a_rq;
                for (std::size_t i = 0; i < 3; ++i) {
                    const double v_p = rEigenvectors(i, p), v_q = rEigenvectors(i, q);
                    rEigenvectors(i, p) = c * v_p - s * v_q;
                    rEigenvectors(i, q) = s * v_p + c * v_q;
                }
            }
        }
    }
    for (std::size_t i = 0; i < 3; ++i) rEigenvalues[i] = a(i, i);
}

/***********************************************************************************/
/***********************************************************************************/

double LogarithmicStrainUtilities::FirstDividedDifference(const double A, const double B)
{
    // log1p avoids the cancellation when the values are close
    const double ratio = (A - B) / B;
    return ratio == 0.0 ? 0.5 / B : 0.5 * std::log1p(ratio) / (A - B);
}

/***********************************************************************************/
/***********************************************************************************/

double LogarithmicStrainUtilities::SecondDividedDifference(double A, double B, double C)
{
    // The values are sorted to divide by the largest difference
    if (A > B) std::swap(A, B);
    if (B > C) std::swap(B, C);
    if (A > B) std::swap(A, B);

    const double mean = (A + B + C) / 3.0;
    if (C - A > 0.02 * mean) {
        return (FirstDividedDifference(C, B) - FirstDividedDifference(B, A)) / (C - A);
    }

    // Taylor series around the mean. The coefficient of degree n + 2 of 1/2 ln(x) multiplies the complete homogeneous
    // symmetric polynomial of degree n of the relative differences
    const double a = A / mean - 1.0, b = B / mean - 1.0, c = C / mean - 1.0;
    const double e2 = a * b + a * c + b * c;
    const double e3 = a * b * c;
    double h_previous_2 = 0.0, h_previous_1 = 0.0, h = 1.0; // h_(n-2), h_(n-1), h_n. The sum of a, b and c is zero
    double result = 0.0;
    for (int n = 0; n < 9; ++n) {
        result += (n % 2 == 0 ? -0.5 : 0.5) / (n + 2) * h;
        const double h_next = -e2 * h_previous_1 + e3 * h_previous_2;
        h_previous_2 = h_previous_1;
        h_previous_1 = h;
        h = h_next;
    }
    return result / (mean * mean);
}

/***********************************************************************************/
/***********************************************************************************/

LogarithmicStrainUtilities::Kinematics LogarithmicStrainUtilities::CalculateKinematics(const Tensor& rDeformationGradient)
{
    Kinematics kinematics;
    const Tensor right_cauchy_green = prod(trans(rDeformationGradient), rDeformationGradient);
    CalculateEigenSystem(right_cauchy_green, kinematics.Eigenvalues, kinematics.Eigenvectors);
    const auto& r_values = kinematics.Eigenvalues;
    const auto& r_vectors = kinematics.Eigenvectors;
    KRATOS_ERROR_IF_NOT(*std::min_element(r_values.begin(), r_values.end()) > 0.0) << "The deformation gradient is singular: " << rDeformationGradient << std::endl;

    const auto unit_strains = CalculateRotatedUnitStrains(r_vectors);
    for (std::size_t m = 0; m < 6; ++m) {
        const std::size_t k = voigt_indices[m][0], l = voigt_indices[m][1];
        const double factor = k == l ? 1.0 : 2.0;

        kinematics.Strain[m] = 0.0;
        for (std::size_t i = 0; i < 3; ++i) kinematics.Strain[m] += factor * 0.5 * std::log(r_values[i]) * r_vectors(k, i) * r_vectors(l, i);

        for (std::size_t n = 0; n < 6; ++n) {
            double value = 0.0;
            for (std::size_t i = 0; i < 3; ++i) {
                for (std::size_t j = 0; j < 3; ++j) {
                    value += unit_strains[m](i, j) * 2.0 * FirstDividedDifference(r_values[i], r_values[j]) * unit_strains[n](i, j);
                }
            }
            kinematics.Projection(m, n) = factor * value;
        }
    }
    return kinematics;
}

/***********************************************************************************/
/***********************************************************************************/

LogarithmicStrainUtilities::VoigtMatrix LogarithmicStrainUtilities::CalculateGeometricTangent(
    const Kinematics& rKinematics,
    const VoigtVector& rStress)
{
    const auto& r_values = rKinematics.Eigenvalues;
    const auto unit_strains = CalculateRotatedUnitStrains(rKinematics.Eigenvectors);

    // The stress in the principal axes. The unit strains of the shear components have the factor of both terms
    Tensor stress = ZeroMatrix(3, 3);
    for (std::size_t m = 0; m < 6; ++m) noalias(stress) += (m < 3 ? 1.0 : 2.0) * rStress[m] * unit_strains[m];

    double differences[3][3][3];
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = i; j < 3; ++j) {
            for (std::size_t k = 0; k < 3; ++k) {
                differences[i][j][k] = differences[j][i][k] = SecondDividedDifference(r_values[i], r_values[j], r_values[k]);
            }
        }
    }

    VoigtMatrix tangent;
    for (std::size_t m = 0; m < 6; ++m) {
        for (std::size_t n = m; n < 6; ++n) {
            double value = 0.0;
            for (std::size_t i = 0; i < 3; ++i) {
                for (std::size_t j = 0; j < 3; ++j) {
                    double sum = 0.0;
                    for (std::size_t k = 0; k < 3; ++k) {
                        sum += differences[i][j][k] * (unit_strains[m](i, k) * unit_strains[n](k, j) + unit_strains[n](i, k) * unit_strains[m](k, j));
                    }
                    value += stress(i, j) * sum;
                }
            }
            tangent(m, n) = tangent(n, m) = 4.0 * value; // dC = 2 dE_GL
        }
    }
    return tangent;
}

/***********************************************************************************/
/***********************************************************************************/

LogarithmicStrainUtilities::VoigtMatrix LogarithmicStrainUtilities::CalculatePushForwardMatrix(const Tensor& rDeformationGradient)
{
    const auto& r_F = rDeformationGradient;
    VoigtMatrix push_forward;
    for (std::size_t m = 0; m < 6; ++m) {
        const std::size_t i = voigt_indices[m][0], j = voigt_indices[m][1];
        for (std::size_t n = 0; n < 6; ++n) {
            const std::size_t k = voigt_indices[n][0], l = voigt_indices[n][1];
            push_forward(m, n) = k == l ? r_F(i, k) * r_F(j, l) : r_F(i, k) * r_F(j, l) + r_F(i, l) * r_F(j, k);
        }
    }
    return push_forward;
}

} // namespace Kratos
