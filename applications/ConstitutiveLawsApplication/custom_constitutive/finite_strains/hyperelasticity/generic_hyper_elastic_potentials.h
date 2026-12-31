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

#pragma once

// Application includes
#include "custom_constitutive/finite_strains/hyperelasticity/generated/generated_hyper_elastic_potentials.h"

/**
 * @brief The strain energy potentials for which the generic hyperelastic laws are instantiated, registered and exposed
 * to Python, as GenericHyperElastic<Potential><Dimension>Law and, with temperature, GenericThermalHyperElastic<Potential><Dimension>Law.
 * A new potential needs one line here.
 * @details The arguments are the name X of the potential, which requires a struct XPotential generated with
 * python_scripts/symbolic_generation/hyperelastic_potentials/generate_hyperelastic_potentials.py, and the 3D law: the
 * generic one if the strain energy is a function of the invariants or the spectral one if it is a function of the stretches
 */
#define KRATOS_FOR_EACH_GENERIC_HYPERELASTIC_POTENTIAL(MACRO) \
    MACRO(SaintVenantKirchhoff, GenericHyperElasticLaw3D)     \
    MACRO(NeoHookean, GenericHyperElasticLaw3D)               \
    MACRO(NeoHookeanDecoupled, GenericHyperElasticLaw3D)      \
    MACRO(MooneyRivlin, GenericHyperElasticLaw3D)             \
    MACRO(Yeoh, GenericHyperElasticLaw3D)                     \
    MACRO(Gent, GenericHyperElasticLaw3D)                     \
    MACRO(ArrudaBoyce, GenericHyperElasticLaw3D)              \
    MACRO(HGO, GenericHyperElasticLaw3D)                      \
    MACRO(Ogden, GenericHyperElasticSpectralLaw3D)
