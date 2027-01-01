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
#include <array>

// Application includes
#include "custom_utilities/logarithmic_strain_utilities.h"

namespace Kratos
{

/**
 * @class FiniteStrainResponseUtilities
 * @ingroup ConstitutiveLawsApplication
 * @brief Translation between a law that gives the second Piola-Kirchhoff stress in 3D and the stress measure of the element
 * @details The vectors have six components (xx, yy, zz, xy, yz, xz), with engineering shear strains.
 */
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) FiniteStrainResponseUtilities
{
public:
    using Tensor = LogarithmicStrainUtilities::Tensor;
    using VoigtVector = std::array<double, 6>;
    using VoigtMatrix = std::array<VoigtVector, 6>;

    /// Deformation gradient of the element, with a unit stretch in the directions that it does not have
    static Tensor GetDeformationGradient(ConstitutiveLaw::Parameters& rValues);

    /// Green-Lagrange strain, or Almansi strain if it is spatial
    static VoigtVector CalculateStrain(
        const Tensor& rDeformationGradient,
        const bool IsSpatial);

    /// Kirchhoff stress and its tangent, multiplied by a factor, from the second Piola-Kirchhoff ones
    static void PushForward(
        const Tensor& rDeformationGradient,
        const double Factor,
        VoigtVector& rStress,
        VoigtMatrix& rTangent);

    /// Symmetric tensor of a vector without engineering components
    static Tensor StressToTensor(const VoigtVector& rStress);

    static VoigtVector TensorToStress(const Tensor& rTensor);
};

} // namespace Kratos
