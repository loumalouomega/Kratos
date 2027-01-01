//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once

// System includes
#include <cmath>

// Project includes
#include "includes/constitutive_law.h"
#include "includes/properties.h"
#include "includes/variables.h"

// Application includes
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

/**
 * @class ElasticWaveMedium
 * @ingroup StructuralMechanicsApplication
 * @brief Density, moduli and wave velocities of the isotropic material of some properties, for the boundaries that absorb waves
 * @details In plane stress the first Lame parameter is the one of the plate. In saturated soils DENSITY is the one of the mixture, and ABSORBING_BOUNDARY_FLUID_MODULUS, b^2 Q (with the coefficient b and the modulus
 * Q of Biot), is added to the first Lame parameter. So the velocity of the compression waves is the undrained one, and the stresses are the total ones.
 */
struct ElasticWaveMedium
{
    double Density, Lambda, Mu, PressureVelocity, ShearVelocity;

    explicit ElasticWaveMedium(const Properties& rProperties)
    {
        KRATOS_ERROR_IF_NOT(rProperties.Has(DENSITY) && rProperties.Has(YOUNG_MODULUS) && rProperties.Has(POISSON_RATIO)) << "DENSITY, YOUNG_MODULUS and POISSON_RATIO are necessary in the properties " << rProperties.Id()
            << " for the velocities of the waves." << std::endl;
        Density = rProperties[DENSITY];
        const double young = rProperties[YOUNG_MODULUS], poisson = rProperties[POISSON_RATIO];
        KRATOS_ERROR_IF_NOT(Density > 0.0 && young > 0.0 && poisson > -1.0 && poisson < 0.5) << "The density and the elastic parameters of the properties " << rProperties.Id() << " do not have velocities of waves." << std::endl;
        Mu = 0.5 * young / (1.0 + poisson);
        bool is_plane_stress = false;
        if (rProperties.Has(CONSTITUTIVE_LAW) && rProperties[CONSTITUTIVE_LAW] != nullptr) {
            ConstitutiveLaw::Features features;
            rProperties[CONSTITUTIVE_LAW]->GetLawFeatures(features);
            is_plane_stress = features.mOptions.Is(ConstitutiveLaw::PLANE_STRESS_LAW);
        }
        Lambda = is_plane_stress ? young * poisson / (1.0 - poisson * poisson) : young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
        if (rProperties.Has(ABSORBING_BOUNDARY_FLUID_MODULUS)) Lambda += rProperties[ABSORBING_BOUNDARY_FLUID_MODULUS];
        PressureVelocity = std::sqrt((Lambda + 2.0 * Mu) / Density);
        ShearVelocity = std::sqrt(Mu / Density);
    }
};

} // namespace Kratos
