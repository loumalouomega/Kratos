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
#include "includes/kratos_components.h"

// Application includes
#include "custom_constitutive/finite_strains/hyperelasticity/hyper_elastic_factory.h"

namespace Kratos
{

ConstitutiveLaw::Pointer HyperElasticFactory::Create(Kratos::Parameters NewParameters) const
{
    const std::string law_type = NewParameters.Has("law_type") ? NewParameters["law_type"].GetString() : "3D";
    const std::string potential = NewParameters["potential"].GetString();
    const bool is_thermal = NewParameters.Has("thermal") && NewParameters["thermal"].GetBool();

    const std::string name = (is_thermal ? "GenericThermalHyperElastic" : "GenericHyperElastic") + potential + law_type + "Law";
    return KratosComponents<ConstitutiveLaw>::Get(name).Clone();
}

} // namespace Kratos
