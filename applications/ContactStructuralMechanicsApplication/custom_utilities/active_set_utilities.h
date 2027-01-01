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
#include <unordered_set>

// External includes

// Project includes
#include "includes/model_part.h"

namespace Kratos
{
///@name Kratos Globals
///@{

///@}
///@name Type Definitions
///@{

///@}
///@name  Enum's
///@{

///@}
///@name  Functions
///@{

/**
 * @namespace ActiveSetUtilities
 * @ingroup ContactStructuralMechanicsApplication
 * @brief This namespace includes some utilities used for contact active set computations
 * @author Vicente Mataix Ferrandiz
 */
namespace ActiveSetUtilities
{
    ///@name Type Definitions
    ///@{

    // Some geometrical definitions
    using CoordinatesArrayType = Point::CoordinatesArrayType;

    /// Definition of geometries
    using GeometryType = Geometry<Node>;

    /// Index type definition
    using IndexType = std::size_t;

    /// Size type definition
    using SizeType = std::size_t;

    ///@}
    ///@name  Functions
    ///@{

    /**
     * @brief This function computes the active set for penalty frictionless cases
     * @param rThisModelPart The modelpart to compute
     */
    std::size_t KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) ComputePenaltyFrictionlessActiveSet(ModelPart& rModelPart);

    /**
     * @brief This function initializes the friction of the penalty frictional cases at the beginning of the step
     * @details The nodes start in stick with the tangent traction of the previous step, which is the one in the historical database. Nothing is done if AUGMENTED_TANGENT_CONTACT_PRESSURE is not a solution step variable, or with the Uzawa outer loop, which has its own multiplier
     * @param rModelPart The modelpart to compute
     */
    void KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) InitializePenaltyFrictionalTraction(ModelPart& rModelPart);

    /**
     * @brief This function computes the active set for penalty frictional cases
     * @param rThisModelPart The modelpart to compute
     * @param PureSlip If we are considering pure slip case
     * @param EchoLevel The echo level considered
     */
    array_1d<std::size_t, 2> KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) ComputePenaltyFrictionalActiveSet(
        ModelPart& rModelPart,
        const bool PureSlip = false,
        const SizeType EchoLevel = 0
        );

    /**
     * @brief This function counts the nodes in contact with a small tension (penalty frictional cases)
     * @details ComputePenaltyFrictionalActiveSet keeps in contact, without friction, the nodes that open and close repeatedly in the same step if their tension is smaller than 1% of the maximum pressure
     * @param rModelPart The modelpart to compute
     * @return The number of nodes
     */
    std::size_t KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) NumberOfPenaltyFrictionalNodesInTension(ModelPart& rModelPart);

    /**
     * @brief This function computes the active set for penalty frictionless cases
     * @param rThisModelPart The modelpart to compute
     */
    std::size_t KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) ComputeALMFrictionlessActiveSet(ModelPart& rModelPart);

    /**
     * @brief This function computes the active set for penalty frictionless cases
     * @param rThisModelPart The modelpart to compute
     */
    std::size_t KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) ComputeALMFrictionlessComponentsActiveSet(ModelPart& rModelPart);

    /**
     * @brief This function computes the active set for penalty frictional cases
     * @param rThisModelPart The modelpart to compute
     * @param PureSlip If we are considering pure slip case
     * @param EchoLevel The echo level considered
     */
    array_1d<std::size_t, 2> KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) ComputeALMFrictionalActiveSet(
        ModelPart& rModelPart,
        const bool PureSlip = false,
        const SizeType EchoLevel = 0
        );

    /**
     * @brief This function checks that the friction of the nodes that slip is opposed to the slip (ALM frictional cases)
     * @details The direction of the friction is taken from the tangent component of the LM, so a wrong direction is also a converged solution. The nodes with negligible slip, or without friction, are not considered
     * @param rModelPart The modelpart to compute
     * @param pCorrectedNodes The Ids of the nodes already corrected. If defined, the tangent component of the LM is reversed in the nodes with the wrong direction which are not in the set, and they are added to it
     * @return The number of nodes corrected, and the number of nodes with the wrong direction which are not corrected
     */
    array_1d<std::size_t, 2> KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) CheckFrictionDirection(
        ModelPart& rModelPart,
        std::unordered_set<IndexType>* pCorrectedNodes = nullptr
        );

};// namespace ActiveSetUtilities

} // namespace Kratos