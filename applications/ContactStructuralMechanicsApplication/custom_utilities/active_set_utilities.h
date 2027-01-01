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
     * @brief The stiffness which multiplies the weighted slip of a node to compute the direction of the friction
     * @details The direction is the one of the multiplier plus the slip multiplied by this stiffness, so both are parallel when it
     * converges. It does not change the solution, only the rate of convergence. UNVERIFIED: chosen with numerical tests. The default
     * penalty is ten times the stiffness of the bodies
     * @param rNode The node
     * @param Penalty The penalty of the node
     */
    double KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) ComputeSlipStiffness(
        const Node& rNode,
        const double Penalty
        );

    /**
     * @brief If any of the pairs considers the direction of the friction in its linearization, see PairedCondition::LinearizesFrictionDirection
     * @param rComputingContactModelPart The model part with the pairs
     */
    bool KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) HasLinearizedFrictionDirection(const ModelPart& rComputingContactModelPart);

    /**
     * @brief Saves in NUMBER_CONTACT_PAIRS the number of pairs of each slave node, only if HasLinearizedFrictionDirection
     * @param rContactModelPart The model part with the nodes
     * @param rComputingContactModelPart The model part with the pairs
     */
    void KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) ComputeNumberOfPairs(
        ModelPart& rContactModelPart,
        ModelPart& rComputingContactModelPart
        );

};// namespace ActiveSetUtilities

} // namespace Kratos