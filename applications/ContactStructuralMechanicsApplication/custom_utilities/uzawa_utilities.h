// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//

#pragma once

// System includes

// External includes

// Project includes
#include "includes/model_part.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @namespace UzawaUtilities
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Utilities of the Uzawa augmented Lagrangian outer loop built on top of the penalty mortar conditions
 * @details Kratos sign convention: WEIGHTED_GAP is negative if there is penetration and the pressures, UZAWA_NORMAL_MULTIPLIER included, are negative in compression
 */
namespace UzawaUtilities
{
    /**
     * @brief The measures computed during the update of the multiplier
     */
    struct UpdateMeasures
    {
        double MultiplierChange = 0.0;         /// Norm of the increment of the multiplier (the dual residual)
        double MultiplierNorm = 0.0;           /// Norm of the updated multiplier
        double MultiplierRelativeChange = 0.0; /// Norm of the increment of the multiplier over the norm of the updated multiplier
        double MaximumPenetration = 0.0;       /// Maximum nodal penetration (weighted gap over nodal area, therefore a length)
        double MeanPenetration = 0.0;          /// Mean penetration of the nodes in contact
        double MaximumPressure = 0.0;          /// Maximum contact pressure (positive)
        std::size_t NumberOfActiveNodes = 0;   /// Number of nodes with a non zero updated multiplier
    };

    /**
     * @brief The measures computed during the update of the tangent multiplier
     */
    struct TangentUpdateMeasures
    {
        double MultiplierChange = 0.0;       /// Norm of the increment of the multiplier
        double MaximumStickSlip = 0.0;       /// Maximum slip of the nodes that should stick (weighted slip over nodal area, therefore a length)
        std::size_t NumberOfSlipNodes = 0;   /// Number of nodes in contact that slip
    };

    /**
     * @brief Computes the gap that generates the normal force of each slave node: the mean of the gaps of its pairs without the offsets, weighted with their areas
     * @details It is saved in NODAL_PAUX, and the area of the node in NODAL_AREA (zero if the node doesn't have any pair). If the weighted gaps of the pairs are the same, it is WEIGHTED_GAP
     * @param rModelPart The model part, which must contain the Contact and ComputingContact submodelparts
     */
    void KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) CalculateNodalGap(ModelPart& rModelPart);

    /**
     * @brief Updates the stored multiplier of the slave nodes, and the gap offset of the pairs
     * @details The penalty conditions apply in each pair p the pressure given by the gap of that pair only, multiplier + penalty * (gap_p - offset_p). The updated multiplier is the mean of them, weighted with the area D_p contributed by each pair:
     *     multiplier = min(0, multiplier + penalty * sum(D_p * (gap_p - offset_p))/sum(D_p))
     * Then the offset is the part of the gap of the pair that is compensated by the other pairs of the node:
     *     offset_p = gap_p - D_p/sum(D_p) * weighted gap
     * The solution is a zero weighted gap (the sum of gap_p) with an uniform pressure in all the pairs of the node, whatever the penalty is. Without the offset the gap of each pair is penalized independently, and the solution depends on the penalty for non-matching meshes
     * WEIGHTED_GAP must correspond to the current configuration. NODAL_AREA is recomputed here, as during the solution of the penalty formulation it is accumulated in each evaluation of the gap. The nodes that are not slave, or that are not integrated by any pair, are set to zero
     * @param rModelPart The model part, which must contain the Contact and ComputingContact submodelparts
     * @return The measures needed to check the convergence of the outer loop
     */
    UpdateMeasures KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) UpdateNormalMultiplier(ModelPart& rModelPart);

    /**
     * @brief Updates the stored tangent multiplier of the slave nodes, and the slip offset of the pairs
     * @details Analogous to UpdateNormalMultiplier. The traction of each pair is the projection of multiplier + tangent penalty * (slip_p - offset_p) on the Coulomb circle, whose radius depends on the normal pressure of the pair. The updated multiplier is their mean, weighted with the area of each pair, projected on the circle of the mean pressure
     * It must be called before UpdateNormalMultiplier, as the normal multiplier and the gap offset used in the last solution are needed. It also assigns the SLIP flag of the nodes
     * @param rModelPart The model part, which must contain the Contact and ComputingContact submodelparts
     * @return The measures needed to check the convergence of the outer loop
     */
    TangentUpdateMeasures KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) UpdateTangentMultiplier(ModelPart& rModelPart);

    /**
     * @brief Extrapolates the multiplier (Nesterov), multiplier = min(0, multiplier + momentum * (multiplier - previous multiplier))
     * @details To be called after UpdateNormalMultiplier. The previous multiplier is the one received by the last call to this method (not extrapolated), saved as the non-historical value of UZAWA_NORMAL_MULTIPLIER. With a zero momentum the multiplier is only saved, and with a negative one only a part of the last increment is considered (relaxation)
     * @param rModelPart The model part, which must contain the Contact submodelpart
     * @note If UZAWA_TANGENT_MULTIPLIER is in the nodal database it is extrapolated too. It does not need to be projected, as the conditions do it
     * @param Momentum The coefficient of the extrapolation
     */
    void KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) ExtrapolateNormalMultiplier(
        ModelPart& rModelPart,
        const double Momentum
        );

    /**
     * @class PenaltyScaler
     * @brief Modifies temporarily the penalty (INITIAL_PENALTY), both the one of the process info and the nodal ones
     * @details The original values are recovered exactly when the object is destroyed
     */
    class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) PenaltyScaler
    {
    public:
        explicit PenaltyScaler(ModelPart& rModelPart);

        PenaltyScaler(const PenaltyScaler& rOther) = delete;

        PenaltyScaler& operator=(const PenaltyScaler& rOther) = delete;

        ~PenaltyScaler();

        /**
         * @brief Sets the penalty to the original one multiplied by a factor
         * @param Factor The factor, relative to the original values (the calls are not accumulated)
         */
        void Scale(const double Factor);

    private:
        ModelPart& mrModelPart;             /// The model part, which must contain the Contact submodelpart
        double mOriginalPenalty;            /// The original penalty of the process info
        Vector mOriginalNodalPenalty;       /// The original penalty of the nodes of Contact (zero if it is not defined)
        bool mIsScaled = false;             /// If there is something to recover
    };

    /**
     * @brief Computes the mean size of the slave conditions
     * @param rModelPart The model part, which must contain the Contact submodelpart
     * @return The mean length of the slave conditions (zero if there are not any)
     */
    double KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) CalculateMeanSlaveSize(ModelPart& rModelPart);

} // namespace UzawaUtilities

///@}

} // namespace Kratos
