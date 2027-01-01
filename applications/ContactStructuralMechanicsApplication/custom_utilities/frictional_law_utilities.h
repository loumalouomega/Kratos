// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

// System includes

// External includes

// Project includes
#include "includes/model_part.h"
#include "custom_frictional_laws/frictional_law.h"

namespace Kratos
{

/**
 * @namespace FrictionalLawUtilities
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Connection between the friction laws and the contact formulations
 * @details The frictional conditions are generated for the Coulomb cone, with one friction coefficient per node. Any other
 * threshold g(p, v, T, w) enters as an effective coefficient mu = g / p, computed with the converged-iteration pressure and
 * stored in the nodal FRICTION_COEFFICIENT. Nodes without FRICTIONAL_LAW keep the coefficient of the properties. The
 * residual is then the one of the law, and FrictionalTangentUtilities adds the derivatives of mu to the tangent.
 * @author Vicente Mataix Ferrandiz
 */
namespace FrictionalLawUtilities
{
    /**
     * @brief Resets the nodal contributions that the conditions add to the nodes with a frictional law, and to all of them in
     * the penalty formulation
     * @param rModelPart A model part containing the "Contact" sub model part, or one of its sub model parts
     */
    void KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) ResetContributions(ModelPart& rModelPart);

    /**
     * @brief Evaluates the law of a node and stores the effective friction coefficient
     * @param rNode The node. Nothing is done if it does not have a frictional law
     * @param Pressure The contact pressure, positive in compression. Nothing is done if it is not positive
     * @param PressureIsLinearised If the derivative with respect to the pressure is going to be used in the tangent
     * @param rCurrentProcessInfo The current instance of the process info
     */
    void KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) UpdateFrictionCoefficient(
        Node& rNode,
        const double Pressure,
        const bool PressureIsLinearised,
        const ProcessInfo& rCurrentProcessInfo
        );

    /**
     * @brief Evaluates the laws of all the nodes of a penalty formulation
     * @param rModelPart The model part containing the "Contact" sub model part
     */
    void KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) UpdatePenaltyFrictionCoefficients(ModelPart& rModelPart);

    /**
     * @brief Evaluates the laws of all the nodes of an augmented Lagrangian formulation
     * @param rModelPart The model part containing the "Contact" sub model part
     */
    void KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) UpdateALMFrictionCoefficients(ModelPart& rModelPart);

    /**
     * @brief Updates the history of the contact at the end of the step
     * @details This is the integral of the pressure along the sliding distance, and the tangential traction of the penalty
     * formulation, where the stick traction of each step continues from the one of the previous step
     * @param rModelPart The model part containing the "Contact" sub model part
     */
    void KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) FinalizeSolutionStep(ModelPart& rModelPart);

} // namespace FrictionalLawUtilities
} // namespace Kratos
