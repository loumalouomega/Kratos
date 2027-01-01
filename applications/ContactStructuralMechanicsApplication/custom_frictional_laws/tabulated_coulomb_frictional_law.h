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
#include "includes/kratos_parameters.h"
#include "custom_frictional_laws/frictional_law.h"

namespace Kratos
{

///@name Kratos Classes
///@{

/**
 * @class TabulatedCoulombFrictionalLaw
 * @ingroup ContactStructuralMechanicsApplication
 * @brief This class defines the Coulomb frictional law with a friction coefficient given by a table of the pressure and the slip velocity
 * @details The friction coefficient is mu = FRICTION_COEFFICIENT * table(pressure, velocity), with the table bilinear between its points and constant out of its range. The pressure is positive in compression
 * The table is a member of the law, as it is the same one for all the nodes. So this law can only be defined between materials, see AssignTribologicalPropertiesProcess
 * @author Vicente Mataix Ferrandiz
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) TabulatedCoulombFrictionalLaw
    : public FrictionalLaw
{
public:

    ///@name Type Definitions
    ///@{

    /// Base class definition
    using BaseType = FrictionalLaw;

    /// Counted pointer of TabulatedCoulombFrictionalLaw
    KRATOS_CLASS_POINTER_DEFINITION( TabulatedCoulombFrictionalLaw );

    ///@}
    ///@name Life Cycle
    ///@{

    /// Default constructor. There is no table, so the law is not valid
    TabulatedCoulombFrictionalLaw() = default;

    /**
     * @brief Constructor
     * @param TableSettings The table: "pressures", "velocities" and the "values" with one row for each pressure. The pressures or the velocities can be omitted if it does not depend on them
     */
    explicit TabulatedCoulombFrictionalLaw(Parameters TableSettings);

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief This method creates a copy of the law
     * @return A pointer to the new law
     */
    FrictionalLaw::Pointer Clone() const override;

    /**
     * @brief This method computes the threshold and its derivatives
     * @param rValues The data of the node, both input and output
     */
    void CalculateThreshold(Values& rValues) const override;

    /**
     * @brief This method tells if the node cannot transfer any tangential traction
     * @param rNode The node to check
     * @param pProperties The properties of the paired condition, it can be null
     * @param rCurrentProcessInfo The current instance of the process info
     * @return True if FRICTION_COEFFICIENT is zero
     */
    bool IsFrictionless(
        const Node& rNode,
        const Properties* pProperties,
        const ProcessInfo& rCurrentProcessInfo
        ) const override;

    /**
     * @brief This method returns the parameters of the law
     * @return The variables, which the contact processes transfer to the properties and the nodes
     */
    std::vector<const Variable<double>*> GetParameterVariables() const override;

    /**
     * @brief This method checks the parameters of the law
     * @param rMaterialProperties The properties to check
     * @param rCurrentProcessInfo The current instance of the process info
     * @return 0 if everything is correct
     */
    int Check(
        const Properties& rMaterialProperties,
        const ProcessInfo& rCurrentProcessInfo
        ) const override;

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const override
    {
        return "TabulatedCoulombFrictionalLaw";
    }

    ///@}
private:
    ///@name Member Variables
    ///@{

    Vector mPressures;  /// The pressures of the table (rows)
    Vector mVelocities; /// The slip velocities of the table (columns)
    Matrix mValues;     /// The friction coefficients

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType );
        rSerializer.save("Pressures", mPressures);
        rSerializer.save("Velocities", mVelocities);
        rSerializer.save("Values", mValues);
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType );
        rSerializer.load("Pressures", mPressures);
        rSerializer.load("Velocities", mVelocities);
        rSerializer.load("Values", mValues);
    }

    ///@}
}; // Class TabulatedCoulombFrictionalLaw

///@}

}  // namespace Kratos.
