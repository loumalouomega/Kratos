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

// Application includes
#include "custom_constitutive/small_strains/small_strain_model_law.h"

namespace Kratos
{

template<std::size_t TVoigtSize>
void SmallStrainModelLaw<TVoigtSize>::GetLawFeatures(Features& rFeatures)
{
    if constexpr (TVoigtSize == 6) {
        rFeatures.mOptions.Set(THREE_DIMENSIONAL_LAW);
    } else if constexpr (TVoigtSize == 4) {
        rFeatures.mOptions.Set(AXISYMMETRIC_LAW);
    } else {
        rFeatures.mOptions.Set(PLANE_STRAIN_LAW);
    }
    rFeatures.mOptions.Set(INFINITESIMAL_STRAINS);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Infinitesimal);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Deformation_Gradient);
    rFeatures.mStrainSize = TVoigtSize;
    rFeatures.mSpaceDimension = WorkingSpaceDimension();
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
typename SmallStrainModelLaw<TVoigtSize>::ModelStrainType SmallStrainModelLaw<TVoigtSize>::CalculateElementStrain(ConstitutiveLaw::Parameters& rValues)
{
    Vector& r_strain_vector = rValues.GetStrainVector();
    if (rValues.GetOptions().IsNot(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN)) {
        KRATOS_ERROR_IF(TVoigtSize == 4) << "The axisymmetric law needs the strain from the element." << std::endl;
        if (r_strain_vector.size() != TVoigtSize) r_strain_vector.resize(TVoigtSize, false);
        const Matrix& r_F = rValues.GetDeformationGradientF();
        const std::size_t dimension = WorkingSpaceDimension();
        BoundedMatrix<double, 3, 3> green_lagrange = ZeroMatrix(3, 3);
        for (std::size_t i = 0; i < dimension; ++i) {
            for (std::size_t j = 0; j < dimension; ++j) {
                for (std::size_t k = 0; k < dimension; ++k) green_lagrange(i, j) += 0.5 * r_F(k, i) * r_F(k, j);
            }
            green_lagrange(i, i) -= 0.5;
        }
        constexpr std::array<std::array<std::size_t, 2>, 6> tensor_indices = {{{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};
        for (std::size_t i = 0; i < TVoigtSize; ++i) {
            const auto& r_indices = tensor_indices[GetModelIndex(i)];
            r_strain_vector[i] = (r_indices[0] == r_indices[1] ? 1.0 : 2.0) * green_lagrange(r_indices[0], r_indices[1]);
        }
    }

    ModelStrainType strain{};
    for (std::size_t i = 0; i < TVoigtSize; ++i) strain[GetModelIndex(i)] = r_strain_vector[i];
    if (HasInitialState()) {
        const Vector& r_initial_strain = GetInitialState().GetInitialStrainVector();
        for (std::size_t i = 0; i < std::min(TVoigtSize, r_initial_strain.size()); ++i) strain[GetModelIndex(i)] -= r_initial_strain[i];
    }
    return strain;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
bool SmallStrainModelLaw<TVoigtSize>::GetInitialStress(ModelStrainType& rInitialStress)
{
    rInitialStress.fill(0.0);
    if (!HasInitialState()) return false;
    const Vector& r_initial_stress = GetInitialState().GetInitialStressVector();
    if (r_initial_stress.size() != TVoigtSize || norm_inf(r_initial_stress) == 0.0) return false;
    for (std::size_t i = 0; i < TVoigtSize; ++i) rInitialStress[GetModelIndex(i)] = r_initial_stress[i];
    return true;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void SmallStrainModelLaw<TVoigtSize>::SetStress(const ModelStrainType& rStress, Vector& rStressVector)
{
    if (rStressVector.size() != TVoigtSize) rStressVector.resize(TVoigtSize, false);
    for (std::size_t i = 0; i < TVoigtSize; ++i) rStressVector[i] = rStress[GetModelIndex(i)];
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void SmallStrainModelLaw<TVoigtSize>::SetTangent(const std::array<ModelStrainType, 6>& rTangent, Matrix& rConstitutiveMatrix)
{
    if (rConstitutiveMatrix.size1() != TVoigtSize || rConstitutiveMatrix.size2() != TVoigtSize) rConstitutiveMatrix.resize(TVoigtSize, TVoigtSize, false);
    for (std::size_t i = 0; i < TVoigtSize; ++i) {
        for (std::size_t j = 0; j < TVoigtSize; ++j) rConstitutiveMatrix(i, j) = rTangent[GetModelIndex(i)][GetModelIndex(j)];
    }
}

/***********************************************************************************/
/***********************************************************************************/

template class SmallStrainModelLaw<3>;
template class SmallStrainModelLaw<4>;
template class SmallStrainModelLaw<6>;

} // namespace Kratos
