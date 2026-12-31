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
 * to Python, as GenericHyperElastic<Potential><Dimension>Law. A new potential needs one line here.
 * @details Each name X requires a struct XPotential, generated with
 * python_scripts/symbolic_generation/hyperelastic_potentials/generate_hyperelastic_potentials.py
 */
#define KRATOS_FOR_EACH_GENERIC_HYPERELASTIC_POTENTIAL(MACRO) \
    MACRO(SaintVenantKirchhoff)                               \
    MACRO(NeoHookean)                                         \
    MACRO(NeoHookeanDecoupled)                                \
    MACRO(MooneyRivlin)                                       \
    MACRO(Yeoh)                                               \
    MACRO(Gent)                                               \
    MACRO(ArrudaBoyce)                                        \
    MACRO(HGO)
