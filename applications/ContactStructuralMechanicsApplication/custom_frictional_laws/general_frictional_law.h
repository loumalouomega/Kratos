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
#include <limits>
#include <utility>
#include <vector>

// External includes

// Project includes
#include "includes/kratos_parameters.h"
#include "custom_frictional_laws/frictional_law.h"

namespace Kratos
{

/**
 * @class GeneralFrictionalLaw
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Friction law with cohesion, a limit traction, and a coefficient that depends on velocity, temperature and wear
 * @details The maximum tangential traction is
 *
 *     g = min( cohesion + mu(v) f_T(T) f_w(w) p, limit ),   mu(v) = mu_k + (mu_s - mu_k) exp(-v / v_c)
 *
 * where p is the contact pressure, v the slip velocity, T the temperature and w the integral of p over the sliding
 * distance. f_T and f_w are piecewise linear factors, constant outside their tables. The usual laws are particular cases,
 * selected with the setting "name":
 *  - "Coulomb":       "friction_coefficient"
 *  - "Tresca":        "friction_threshold" (a constant limit, whatever the pressure)
 *  - "CappedCoulomb": "friction_coefficient", "friction_threshold" (the limit), as used in metal forming, where the
 *                     tangential traction can not exceed the shear strength of the material
 *  - "RateDependentCoulomb": "static_friction_coefficient", "kinetic_friction_coefficient", "critical_velocity".
 *                     The exponential decay is the one of Bengisu and Akay, J. Sound Vib. 171 (1994)
 *  - "General":       all the previous ones, plus "cohesion"
 * "temperature_factors" and "wear_factors" are lists of pairs [value, factor] available in all but "Tresca".
 * @author Vicente Mataix Ferrandiz
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) GeneralFrictionalLaw
    : public FrictionalLaw
{
public:
    ///@name Type Definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION( GeneralFrictionalLaw );

    /// Piecewise linear function given by its points
    using TableType = std::vector<std::pair<double, double>>;

    ///@}
    ///@name Life Cycle
    ///@{

    /// Default constructor (needed by the serializer). Frictionless
    GeneralFrictionalLaw() = default;

    /**
     * @brief Constructor with settings
     * @param ThisParameters The settings of the law
     */
    explicit GeneralFrictionalLaw(Parameters ThisParameters);

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Maximum tangential traction of a node
     * @param rState The pressure, slip velocity, temperature and wear of the node
     * @param rNode The node
     * @param rCurrentProcessInfo The current instance of the process info
     * @return The threshold and its derivatives
     */
    FrictionalThreshold CalculateThreshold(
        const FrictionalState& rState,
        const Node& rNode,
        const ProcessInfo& rCurrentProcessInfo
        ) const override;

    /// Friction coefficient given to the nodes before the first evaluation of the law
    double InitialFrictionCoefficient() const override;

    ///@}
    ///@name Input and output
    ///@{

    std::string Info() const override
    {
        return "GeneralFrictionalLaw";
    }

    ///@}
private:
    ///@name Member Variables
    ///@{

    double mStaticCoefficient = 0.0;                          /// Coefficient for zero slip velocity
    double mKineticCoefficient = 0.0;                         /// Coefficient for high slip velocity
    double mCriticalVelocity = 0.0;                           /// Decay velocity. Not used if both coefficients are equal
    double mCohesion = 0.0;                                   /// Threshold for zero pressure
    double mLimit = std::numeric_limits<double>::max();       /// Maximum value of the threshold
    TableType mTemperatureFactors;                            /// Factor of the coefficient as function of the temperature
    TableType mWearFactors;                                   /// Factor of the coefficient as function of the wear

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

    ///@}
}; // Class GeneralFrictionalLaw

}  // namespace Kratos
