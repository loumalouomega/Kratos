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
#include <array>
#include <unordered_map>

// External includes

// Project includes
#include "includes/model_part.h"

// Application includes

namespace Kratos
{

/**
 * @class ContactInterfaceUtility
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Values of the interface between two surfaces, from the results of any formulation of contact: wear, heat of the friction, and conditions of thermal contact
 * @details The surfaces are the conditions of two model parts, or the ones with the flags SLAVE and MASTER if it is the same one ("Contact", the one of the contact processes). The pressure is CONTACT_PRESSURE of the
 * slave nodes, see UpdatePressure, the tangential traction is AUGMENTED_TANGENT_CONTACT_PRESSURE, and the slip is the relative tangential displacement of the step. The integrals are in the common area of the faces.
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) ContactInterfaceUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION( ContactInterfaceUtility );

    using IndexType = std::size_t;
    using GeometryType = Geometry<Node>;

    /// @param SearchDistance Largest distance between the faces of a pair, in addition to their sizes and offsets
    ContactInterfaceUtility(ModelPart& rSlaveModelPart, ModelPart& rMasterModelPart, const double SearchDistance = 0.0);

    /// Search the pairs of near faces in the current configuration
    void UpdatePairs();

    IndexType GetNumberOfPairs() const { return mPairs.size(); }

    /**
     * @brief Pressure of the last mechanical solution, in CONTACT_PRESSURE of the slave nodes, positive in compression
     * @details With Lagrange multipliers it is AUGMENTED_NORMAL_CONTACT_PRESSURE. In the penalty formulation that value has the sum of several faces, and the pressure is the average of the one of each pair, so the force is the
     * one of the conditions. With the method of Nitsche it is the one of UpdateNitscheResults. Not available for the contact with constraints (MPC)
     */
    void UpdatePressure() const;

    /**
     * @brief Replace the conditions of a model part with one ThermalContactCondition for each pair
     * @param rModelPart The part of the thermal problem for them, without other conditions. The thermal problem must have the same nodes
     * @param pProperties The thermal properties of the contact
     */
    void CreateThermalConditions(ModelPart& rModelPart, Properties::Pointer pProperties) const;

    /**
     * @brief Replace the conditions of a model part with one NitscheContactCondition for each pair with common area
     * @details The slave faces can be quadratic. The integration is in the common area of the polygons of their corners, in the current configuration
     * @param rModelPart The part for them, in the model part of the slave surface and without other conditions
     * @param pProperties Parameters of the contact
     */
    void CreateNitscheConditions(ModelPart& rModelPart, Properties::Pointer pProperties);

    /**
     * @brief CONTACT_PRESSURE and AUGMENTED_TANGENT_CONTACT_PRESSURE of the slave nodes, and their flag ACTIVE, from the conditions of Nitsche
     * @return The total force of the contact in the slave surface
     */
    array_1d<double, 3> UpdateNitscheResults(const ModelPart& rModelPart) const;

    /**
     * @brief Wear of the last step by the law of Archard, in CONTACT_WEAR of the nodes of both surfaces
     * @details The depth of each surface is its coefficient multiplied by the pressure and the slip, averaged with the shape function of the node in the complete surface
     * @param SlaveCoefficient, MasterCoefficient Volume lost by unit of force and length
     * @param rFactors Factors of the coefficients for the wear of the node, as pairs of depth and factor, linear between them. Empty for constant coefficients
     * @param Cycles Times that the step is repeated
     * @param MaximumIncrement Largest increment of the depth. The number of cycles is reduced for it. Zero without limit
     * @return Cycles, and lost volume of the slave and master surfaces
     */
    std::array<double, 3> AddWear(const double SlaveCoefficient, const double MasterCoefficient, const std::vector<std::pair<double, double>>& rFactors, const double Cycles = 1.0, const double MaximumIncrement = 0.0);

    /**
     * @brief Move the nodes of the surfaces by their wear, and set it to zero
     * @details The initial positions change too, so the lost material is not deformed
     */
    void MoveNodesByWear();

    /**
     * @brief Heat of the friction in the last step, in FRICTION_HEAT_FLUX of the slave nodes
     * @return The heat by unit of time of all the surface
     */
    double CalculateFrictionHeat();

    std::string Info() const { return "ContactInterfaceUtility"; }

private:
    ModelPart& mrSlaveModelPart;
    ModelPart& mrMasterModelPart;
    double mSearchDistance;
    std::vector<Condition::Pointer> mSlaveConditions, mMasterConditions;
    std::vector<Element::Pointer> mParents; /// Elements of the slave conditions, only for the method of Nitsche
    std::vector<std::pair<IndexType, IndexType>> mPairs; /// Positions of the slave and of the master conditions

    /// Call a function with both faces of a pair, in the class that integrates in them
    template<class TFunction>
    void CallIntegration(const std::pair<IndexType, IndexType>& rPair, TFunction&& rFunction) const;

    /// Call a function with the faces and the point for each integration point of all the pairs, in parallel
    template<class TFunction>
    void ForEachPoint(TFunction&& rFunction) const;

    /// Relative tangential displacement of the slave side in the step
    template<class TPointData>
    static array_1d<double, 3> CalculateSlip(const GeometryType& rSlave, const GeometryType& rMaster, const TPointData& rPoint);

    /// Integral of the shape functions of each node in the complete surfaces
    static std::unordered_map<IndexType, double> CalculateNodalAreas(const std::vector<Condition::Pointer>& rConditions);
};

} // namespace Kratos
