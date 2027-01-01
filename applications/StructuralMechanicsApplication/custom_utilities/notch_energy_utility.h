// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once

// Project includes
#include "includes/kratos_parameters.h"
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @namespace NotchEnergyUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Energy criterion for cleavage from a notch
 * @details The crack is a notch with a round end of radius R. If the notch advances D, it crosses the strip between its round end and the same end moved D.
 * The elastic energy in tension of that strip, per unit of new surface, is
 *
 *     G_p(D) = 1 / (D b) int_strip W dV,    W = lambda / 2 <tr(e)>^2 + mu sum_i <e_i>^2
 *
 * where b is the length of the front, e the elastic strain, given by the stress, and <x> the positive part. The result of the criterion is the largest value
 * of all the D. With all the elastic energy ("only_tension" : false) and D going to zero, G_p is the J integral of the notch. With the energy in tension it is
 * smaller, also in a tensile test, because of the lateral contraction. An integration point belongs to the strip or not with
 * all its volume, so the mesh should have lines of elements parallel to the round end.
 */
namespace NotchEnergyUtility
{
    /**
     * @brief Value of G_p for several lengths of the strip
     * @param rModelPart The elements around the notch. They must be solid and have YOUNG_MODULUS and POISSON_RATIO
     * @param ThisParameters Settings. "center" is the one of the round end, "direction" the one of the advance and "normal" the one of the height of the notch.
     * "symmetry_factor" is 2 if only one half of the notch is in the model. "front_length" is the
     * thickness in two dimensions, and the length of the circle in axisymmetric models
     */
    Vector KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CalculateNotchEnergy(
        ModelPart& rModelPart,
        Parameters ThisParameters);

} // namespace NotchEnergyUtility

} // namespace Kratos
