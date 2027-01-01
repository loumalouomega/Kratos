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

// Project includes
#include "utilities/math_utils.h"

// Application includes
#include "custom_utilities/finite_strain_response_utilities.h"

namespace Kratos
{

FiniteStrainResponseUtilities::Tensor FiniteStrainResponseUtilities::GetDeformationGradient(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_ERROR_IF_NOT(rValues.IsSetDeformationGradientF()) << "The finite strain laws need the deformation gradient." << std::endl;
    const Matrix& r_F = rValues.GetDeformationGradientF();
    Tensor result = IdentityMatrix(3);
    for (std::size_t i = 0; i < r_F.size1(); ++i) {
        for (std::size_t j = 0; j < r_F.size2(); ++j) result(i, j) = r_F(i, j);
    }
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

FiniteStrainResponseUtilities::VoigtVector FiniteStrainResponseUtilities::CalculateStrain(
    const Tensor& rDeformationGradient,
    const bool IsSpatial)
{
    Tensor strain; // Two times the strain, as in the shear components
    if (IsSpatial) {
        Tensor inverse;
        double determinant;
        MathUtils<double>::InvertMatrix3(rDeformationGradient, inverse, determinant);
        noalias(strain) = IdentityMatrix(3) - prod(trans(inverse), inverse);
    } else {
        noalias(strain) = prod(trans(rDeformationGradient), rDeformationGradient) - IdentityMatrix(3);
    }
    VoigtVector strain_vector = TensorToStress(strain);
    for (std::size_t i = 0; i < 3; ++i) strain_vector[i] *= 0.5;
    return strain_vector;
}

/***********************************************************************************/
/***********************************************************************************/

void FiniteStrainResponseUtilities::PushForward(
    const Tensor& rDeformationGradient,
    const double Factor,
    VoigtVector& rStress,
    VoigtMatrix& rTangent)
{
    const auto push_forward = LogarithmicStrainUtilities::CalculatePushForwardMatrix(rDeformationGradient);
    array_1d<double, 6> stress;
    BoundedMatrix<double, 6, 6> tangent;
    for (std::size_t i = 0; i < 6; ++i) {
        stress[i] = rStress[i];
        for (std::size_t j = 0; j < 6; ++j) tangent(i, j) = rTangent[i][j];
    }
    const array_1d<double, 6> spatial_stress = Factor * prod(push_forward, stress);
    const BoundedMatrix<double, 6, 6> auxiliary = Factor * prod(push_forward, tangent);
    const BoundedMatrix<double, 6, 6> spatial_tangent = prod(auxiliary, trans(push_forward));
    for (std::size_t i = 0; i < 6; ++i) {
        rStress[i] = spatial_stress[i];
        for (std::size_t j = 0; j < 6; ++j) rTangent[i][j] = spatial_tangent(i, j);
    }
}

/***********************************************************************************/
/***********************************************************************************/

FiniteStrainResponseUtilities::Tensor FiniteStrainResponseUtilities::StressToTensor(const VoigtVector& rStress)
{
    Tensor tensor;
    for (std::size_t i = 0; i < 3; ++i) tensor(i, i) = rStress[i];
    tensor(0, 1) = tensor(1, 0) = rStress[3];
    tensor(1, 2) = tensor(2, 1) = rStress[4];
    tensor(0, 2) = tensor(2, 0) = rStress[5];
    return tensor;
}

FiniteStrainResponseUtilities::VoigtVector FiniteStrainResponseUtilities::TensorToStress(const Tensor& rTensor)
{
    return {rTensor(0, 0), rTensor(1, 1), rTensor(2, 2), rTensor(0, 1), rTensor(1, 2), rTensor(0, 2)};
}

} // namespace Kratos
