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
#include <cmath>
#include <cstddef>

// Application includes
#include "custom_utilities/dual_number.h"

namespace Kratos
{

/**
 * @namespace VoigtOperations
 * @ingroup ConstitutiveLawsApplication
 * @brief Operations with symmetric tensors in Voigt notation (xx, yy, zz, xy, yz, xz) that work with double and DualNumber
 * @details "Strain" vectors have engineering shear components, which are twice the ones of the tensor, and "stress" vectors
 * have the ones of the tensor
 */
namespace VoigtOperations
{

template<class T>
using VoigtVector = std::array<T, 6>;

/// The trace is the same for stresses and strains
template<class T>
T Trace(const VoigtVector<T>& rVector)
{
    return rVector[0] + rVector[1] + rVector[2];
}

/// The deviator is the same for stresses and strains
template<class T>
VoigtVector<T> Deviator(const VoigtVector<T>& rVector)
{
    const T mean = Trace(rVector) / 3.0;
    VoigtVector<T> deviator = rVector;
    for (std::size_t i = 0; i < 3; ++i) deviator[i] -= mean;
    return deviator;
}

template<class T>
VoigtVector<T> StressToStrainComponents(const VoigtVector<T>& rStress)
{
    VoigtVector<T> strain = rStress;
    for (std::size_t i = 3; i < 6; ++i) strain[i] *= 2.0;
    return strain;
}

template<class T>
VoigtVector<T> StrainToStressComponents(const VoigtVector<T>& rStrain)
{
    VoigtVector<T> stress = rStrain;
    for (std::size_t i = 3; i < 6; ++i) stress[i] *= 0.5;
    return stress;
}

/// Double contraction of two stresses
template<class TA, class TB>
auto StressContraction(const VoigtVector<TA>& rA, const VoigtVector<TB>& rB)
{
    return rA[0] * rB[0] + rA[1] * rB[1] + rA[2] * rB[2] + 2.0 * (rA[3] * rB[3] + rA[4] * rB[4] + rA[5] * rB[5]);
}

/// Von Mises equivalent stress of a deviator
template<class T>
T VonMisesNormOfDeviator(const VoigtVector<T>& rDeviator)
{
    using std::sqrt;
    return sqrt(1.5 * StressContraction(rDeviator, rDeviator));
}

/// Determinant of a stress. The one of the deviator is the third invariant J3
template<class T>
T Determinant(const VoigtVector<T>& rStress)
{
    return rStress[0] * (rStress[1] * rStress[2] - rStress[4] * rStress[4])
         - rStress[3] * (rStress[3] * rStress[2] - rStress[4] * rStress[5])
         + rStress[5] * (rStress[3] * rStress[4] - rStress[1] * rStress[5]);
}

/// Isotropic elasticity
template<class T>
VoigtVector<T> ElasticStress(const VoigtVector<T>& rElasticStrain, const double BulkModulus, const double ShearModulus)
{
    const T volumetric = (BulkModulus - 2.0 * ShearModulus / 3.0) * Trace(rElasticStrain);
    VoigtVector<T> stress;
    for (std::size_t i = 0; i < 3; ++i) stress[i] = 2.0 * ShearModulus * rElasticStrain[i] + volumetric;
    for (std::size_t i = 3; i < 6; ++i) stress[i] = ShearModulus * rElasticStrain[i];
    return stress;
}

/// Principal directions of a stress or a strain, in the columns of rDirections and in any order, with the iterations of Jacobi
template<class T>
void PrincipalDirections(const VoigtVector<T>& rVector, const bool IsStrain, std::array<std::array<double, 3>, 3>& rDirections)
{
    using std::abs;
    const double shear_factor = IsStrain ? 0.5 : 1.0;
    std::array<std::array<double, 3>, 3> matrix;
    rDirections = {{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
    for (std::size_t i = 0; i < 3; ++i) matrix[i][i] = GetScalarValue(rVector[i]);
    matrix[0][1] = matrix[1][0] = shear_factor * GetScalarValue(rVector[3]);
    matrix[1][2] = matrix[2][1] = shear_factor * GetScalarValue(rVector[4]);
    matrix[0][2] = matrix[2][0] = shear_factor * GetScalarValue(rVector[5]);

    for (std::size_t sweep = 0; sweep < 30; ++sweep) {
        const double off_diagonal = abs(matrix[0][1]) + abs(matrix[1][2]) + abs(matrix[0][2]);
        if (off_diagonal <= 1.0e-17 * (abs(matrix[0][0]) + abs(matrix[1][1]) + abs(matrix[2][2]) + off_diagonal)) break;
        for (std::size_t p = 0; p < 2; ++p) {
            for (std::size_t q = p + 1; q < 3; ++q) {
                if (matrix[p][q] == 0.0) continue;
                const double tau = 0.5 * (matrix[q][q] - matrix[p][p]) / matrix[p][q];
                const double tangent = (tau >= 0.0 ? 1.0 : -1.0) / (abs(tau) + std::sqrt(1.0 + tau * tau));
                const double cosine = 1.0 / std::sqrt(1.0 + tangent * tangent), sine = tangent * cosine;
                for (std::size_t k = 0; k < 3; ++k) {
                    const double a = matrix[k][p], b = matrix[k][q];
                    matrix[k][p] = cosine * a - sine * b;
                    matrix[k][q] = sine * a + cosine * b;
                }
                for (std::size_t k = 0; k < 3; ++k) {
                    const double a = matrix[p][k], b = matrix[q][k];
                    matrix[p][k] = cosine * a - sine * b;
                    matrix[q][k] = sine * a + cosine * b;
                    const double c = rDirections[k][p], d = rDirections[k][q];
                    rDirections[k][p] = cosine * c - sine * d;
                    rDirections[k][q] = sine * c + cosine * d;
                }
            }
        }
    }
}

/**
 * @brief Principal values of a stress or a strain, in any order, with the iterations of Jacobi
 * @details With dual numbers the derivatives are n_i n_i, with n the principal directions. With repeated values they depend on the
 * directions found, but not the derivatives of a symmetric function of the three values
 */
template<class T>
std::array<T, 3> PrincipalValues(const VoigtVector<T>& rVector, const bool IsStrain)
{
    const double shear_factor = IsStrain ? 0.5 : 1.0;
    std::array<std::array<double, 3>, 3> directions;
    PrincipalDirections(rVector, IsStrain, directions);

    std::array<T, 3> values;
    for (std::size_t i = 0; i < 3; ++i) {
        const double x = directions[0][i], y = directions[1][i], z = directions[2][i];
        values[i] = x * x * rVector[0] + y * y * rVector[1] + z * z * rVector[2]
            + 2.0 * shear_factor * (x * y * rVector[3] + y * z * rVector[4] + x * z * rVector[5]);
    }
    return values;
}

} // namespace VoigtOperations

} // namespace Kratos
