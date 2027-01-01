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
#include <string>
#include <vector>

// External includes

// Project includes
#include "includes/define.h"
#include "includes/kratos_parameters.h"
#include "includes/node.h"
#include "includes/table.h"
#include "utilities/function_parser_utility.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class TribologicalValue
 * @ingroup ContactStructuralMechanicsApplication
 * @brief The value of one parameter of a frictional law between two materials
 * @details It is the product of several factors. Each one can be:
 * - A number
 * - A function (string) of the time (t), the current coordinates (x, y, z) and the initial ones (X, Y, Z)
 * - A nodal variable, or a table with it as argument. The table is constant out of its range
 * The functions and the variables are evaluated in the slave node, unless "attached_to" is the name of the material, or the surface state, of one of the two surfaces
 * The functions have an internal state, so each thread needs its own copy
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) TribologicalValue
{
public:
    ///@name Type Definitions
    ///@{

    /// A material with a given state of its surface. The state can be empty
    struct Surface
    {
        std::string Material;
        std::string State;
    };

    /// A point of a surface, as the combination of its nodes
    struct Location
    {
        const Surface* pSurface = nullptr;
        std::vector<std::pair<const Node*, double>> NodesWeights;
    };

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Constructor
     * @param rSettings The definition of the value: a number, a string, or {"value" : ..., "factors" : [...]}, {"function" : ...} or {"variable" : ..., "data" : [[...]]}
     */
    explicit TribologicalValue(const Parameters& rSettings);

    /// Copy constructor. The functions are not shared
    TribologicalValue(const TribologicalValue& rOther);

    /// Assignment operator.
    TribologicalValue& operator=(const TribologicalValue& rOther) = delete;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief This method tells if the value is the same one in every node and time
     */
    bool IsConstant() const;

    /**
     * @brief This method tells if any factor is attached to one of the surfaces, so the master point can be needed
     */
    bool IsAttached() const;

    /**
     * @brief This method evaluates the value
     * @param rSlave The slave node
     * @param rMaster The point of the master surface in contact with it, its nodes are only needed if there are attached factors. Without surface the node is not paired yet, and the factors which are not known are ignored
     * @param Time The current time
     */
    double Evaluate(
        const Location& rSlave,
        const Location& rMaster,
        const double Time
        ) const;

    ///@}

private:
    ///@name Type Definitions
    ///@{

    /// One of the factors
    struct Factor
    {
        BasicGenericFunctionUtility::Pointer pFunction = nullptr; /// The function, null if it is not one
        const Variable<double>* pVariable = nullptr;              /// The nodal variable, null if it is not one
        Table<double> Data;                                       /// The table of the variable, it can be empty
        std::string AttachedTo;                                   /// The name of the material or the state, the slave node if empty
    };

    ///@}
    ///@name Member Variables
    ///@{

    double mConstant = 1.0;        /// The product of all the numbers
    std::vector<Factor> mFactors;  /// The other factors

    ///@}
    ///@name Private Operations
    ///@{

    /**
     * @brief This method adds a factor, or several ones
     * @param rSettings The definition
     */
    void AddFactor(const Parameters& rSettings);

    ///@}
}; // Class TribologicalValue

///@}

}  // namespace Kratos.
