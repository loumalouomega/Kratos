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
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_law_plane_strain_2d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_potentials.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_spectral_law_3d.h"
#include "custom_constitutive/thermal/finite_strains/hyperelasticity/generic_thermal_hyper_elastic_law_3d.h"

namespace Kratos
{

template<class TPotential, class TBaseLaw>
ConstitutiveLaw::Pointer GenericHyperElasticLawPlaneStrain2D<TPotential, TBaseLaw>::Clone() const
{
    return Kratos::make_shared<GenericHyperElasticLawPlaneStrain2D<TPotential, TBaseLaw>>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential, class TBaseLaw>
void GenericHyperElasticLawPlaneStrain2D<TPotential, TBaseLaw>::GetLawFeatures(ConstitutiveLaw::Features& rFeatures)
{
    BaseType::GetLawFeatures(rFeatures);
    rFeatures.mOptions.Set(ConstitutiveLaw::THREE_DIMENSIONAL_LAW, false);
    rFeatures.mOptions.Set(ConstitutiveLaw::PLANE_STRAIN_LAW);
}

/***********************************************************************************/
/***********************************************************************************/

#define KRATOS_INSTANTIATE_LAW(TPotentialName, TBaseLaw) \
    template class GenericHyperElasticLawPlaneStrain2D<TPotentialName##Potential, TBaseLaw<TPotentialName##Potential>>; \
    template class GenericHyperElasticLawPlaneStrain2D<TPotentialName##Potential, GenericThermalHyperElasticLaw3D<TBaseLaw<TPotentialName##Potential>>>;
KRATOS_FOR_EACH_GENERIC_HYPERELASTIC_POTENTIAL(KRATOS_INSTANTIATE_LAW)
#undef KRATOS_INSTANTIATE_LAW

} // namespace Kratos
