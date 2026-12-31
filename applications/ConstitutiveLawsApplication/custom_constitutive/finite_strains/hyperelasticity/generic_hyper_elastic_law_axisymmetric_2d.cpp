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

// System includes

// External includes

// Project includes

// Application includes
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_law_axisymmetric_2d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_potentials.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_spectral_law_3d.h"
#include "custom_constitutive/thermal/finite_strains/hyperelasticity/generic_thermal_hyper_elastic_law_3d.h"

namespace Kratos
{

template<class TPotential, class TBaseLaw>
ConstitutiveLaw::Pointer GenericHyperElasticLawAxisymmetric2D<TPotential, TBaseLaw>::Clone() const
{
    return Kratos::make_shared<GenericHyperElasticLawAxisymmetric2D<TPotential, TBaseLaw>>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential, class TBaseLaw>
void GenericHyperElasticLawAxisymmetric2D<TPotential, TBaseLaw>::GetLawFeatures(ConstitutiveLaw::Features& rFeatures)
{
    BaseType::GetLawFeatures(rFeatures);
    rFeatures.mOptions.Set(ConstitutiveLaw::THREE_DIMENSIONAL_LAW, false);
    rFeatures.mOptions.Set(ConstitutiveLaw::AXISYMMETRIC_LAW);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential, class TBaseLaw>
void GenericHyperElasticLawAxisymmetric2D<TPotential, TBaseLaw>::CalculateKinematics(
    ConstitutiveLaw::Parameters& rValues,
    const bool UseProvidedStrain,
    const bool RequiresDeformationGradient,
    KinematicVariables& rKinematics
    ) const
{
    if (!UseProvidedStrain || RequiresDeformationGradient) {
        KRATOS_ERROR_IF_NOT(rValues.GetDeformationGradientF().size1() == 3) << "The axisymmetric law requires a 3x3 deformation gradient" << std::endl;
    }
    BaseType::CalculateKinematics(rValues, UseProvidedStrain, RequiresDeformationGradient, rKinematics);
}

/***********************************************************************************/
/***********************************************************************************/

#define KRATOS_INSTANTIATE_LAW(TPotentialName, TBaseLaw) \
    template class GenericHyperElasticLawAxisymmetric2D<TPotentialName##Potential, TBaseLaw<TPotentialName##Potential>>; \
    template class GenericHyperElasticLawAxisymmetric2D<TPotentialName##Potential, GenericThermalHyperElasticLaw3D<TBaseLaw<TPotentialName##Potential>>>;
KRATOS_FOR_EACH_GENERIC_HYPERELASTIC_POTENTIAL(KRATOS_INSTANTIATE_LAW)
#undef KRATOS_INSTANTIATE_LAW

} // namespace Kratos
