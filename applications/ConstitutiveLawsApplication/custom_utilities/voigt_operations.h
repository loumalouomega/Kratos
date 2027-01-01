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
#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>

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

/// Symmetric part of the product of two principal directions, with the components of a stress. It is also the derivative of a principal value with respect to the strain, if both are the same
inline VoigtVector<double> DirectionsProduct(const std::array<std::array<double, 3>, 3>& rDirections, const std::size_t I, const std::size_t J)
{
    const std::array<double, 3> a{rDirections[0][I], rDirections[1][I], rDirections[2][I]}, b{rDirections[0][J], rDirections[1][J], rDirections[2][J]};
    return {a[0] * b[0], a[1] * b[1], a[2] * b[2], 0.5 * (a[0] * b[1] + a[1] * b[0]), 0.5 * (a[1] * b[2] + a[2] * b[1]), 0.5 * (a[0] * b[2] + a[2] * b[0])};
}

/**
 * @brief Stress that has the principal directions of the strain, sum s_i(e_1, e_2, e_3) n_i n_i
 * @details With dual numbers the derivatives include the rotation of the directions, also with repeated principal strains
 * @param rFunction Gives the three principal stresses for the three principal strains, std::array<DualNumber<3>, 3>. It must be symmetric with respect to their order
 */
template<class T, class TFunction>
VoigtVector<T> IsotropicStress(const VoigtVector<T>& rStrain, const TFunction& rFunction)
{
    using DualType = DualNumber<3>;
    std::array<std::array<double, 3>, 3> directions;
    PrincipalDirections(rStrain, true, directions);
    std::array<VoigtVector<double>, 3> projections;
    std::array<DualType, 3> values;
    for (std::size_t i = 0; i < 3; ++i) {
        projections[i] = DirectionsProduct(directions, i, i);
        double value = 0.0;
        for (std::size_t k = 0; k < 6; ++k) value += projections[i][k] * GetScalarValue(rStrain[k]);
        values[i] = DualType::Variable(value, i);
    }
    const std::array<DualType, 3> stresses = rFunction(values);

    VoigtVector<T> result;
    for (std::size_t k = 0; k < 6; ++k) result[k] = T(stresses[0].Value * projections[0][k] + stresses[1].Value * projections[1][k] + stresses[2].Value * projections[2][k]);
    if constexpr (!std::is_same_v<T, double>) {
        std::array<VoigtVector<double>, 6> tangent{};
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                for (std::size_t k = 0; k < 6; ++k) for (std::size_t l = 0; l < 6; ++l) tangent[k][l] += stresses[i].Derivatives[j] * projections[i][k] * projections[j][l];
            }
        }
        const double size = std::max({std::abs(values[0].Value), std::abs(values[1].Value), std::abs(values[2].Value)});
        for (std::size_t i = 0; i < 2; ++i) {
            for (std::size_t j = i + 1; j < 3; ++j) {
                const double difference = values[i].Value - values[j].Value;
                const double ratio = std::abs(difference) > 1.0e-8 * size ? (stresses[i].Value - stresses[j].Value) / difference
                    : 0.5 * (stresses[i].Derivatives[i] - stresses[i].Derivatives[j] + stresses[j].Derivatives[j] - stresses[j].Derivatives[i]);
                const auto projection = DirectionsProduct(directions, i, j);
                for (std::size_t k = 0; k < 6; ++k) for (std::size_t l = 0; l < 6; ++l) tangent[k][l] += 2.0 * ratio * projection[k] * projection[l];
            }
        }
        for (std::size_t k = 0; k < 6; ++k) {
            for (std::size_t l = 0; l < 6; ++l) {
                for (std::size_t m = 0; m < result[k].Derivatives.size(); ++m) result[k].Derivatives[m] += tangent[k][l] * rStrain[l].Derivatives[m];
            }
        }
    }
    return result;
}

} // namespace VoigtOperations

} // namespace Kratos
