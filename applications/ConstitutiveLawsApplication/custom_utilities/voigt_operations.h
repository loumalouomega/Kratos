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

} // namespace VoigtOperations

} // namespace Kratos
