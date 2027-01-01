//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ \.
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//

#pragma once

// System includes
#include <string>
#include <vector>

// Project includes
#include "includes/model_part.h"
#include "includes/kratos_parameters.h"

namespace Kratos
{

/**
 * @class ProportionalLoadsUtility
 * @ingroup KratosCore
 * @brief Loads and prescribed movements that are a factor times their reference values. For the strategies in which the load factor is an unknown
 * @details Each load is a variable (double, a component or an array) and a model part. It is applied to the nodes that have it in the historical database, and to the conditions that have it in their data.
 * The double variables that are fixed degrees of freedom are prescribed movements.
 */
class KRATOS_API(KRATOS_CORE) ProportionalLoadsUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(ProportionalLoadsUtility);

    /**
     * @param rModelPart The model part with the sub model parts of the loads
     * @param rModelPartNames Name of the sub model part of each load. The name of the model part itself, or an empty one, is the whole model part
     * @param rVariableNames Name of the variable of each load
     */
    ProportionalLoadsUtility(
        ModelPart& rModelPart,
        const std::vector<std::string>& rModelPartNames,
        const std::vector<std::string>& rVariableNames);

    /// The present values are the reference ones
    void SaveReferenceValues();

    /// The loads are LoadFactor times the reference ones
    void ApplyLoads(const double LoadFactor) const;

    /// The prescribed movements are LoadFactor times the reference ones
    void ApplyMovements(const double LoadFactor) const;

    bool HasMovements() const;

    /// Adds the reference value of the prescribed movements to a vector with the equation identifiers as indices
    void AddMovements(Vector& rValues) const;

    bool Empty() const { return mLoads.empty(); }

private:
    struct Load
    {
        ModelPart* pModelPart = nullptr;
        const Variable<double>* pScalarVariable = nullptr;
        const Variable<array_1d<double, 3>>* pVectorVariable = nullptr;
        bool IsMovement = false;
        std::vector<double> NodalScalars;
        std::vector<double> ConditionScalars;
        std::vector<array_1d<double, 3>> NodalVectors;
        std::vector<array_1d<double, 3>> ConditionVectors;
    };

    std::vector<Load> mLoads;

    void Apply(const Load& rLoad, const double LoadFactor) const;

}; // Class ProportionalLoadsUtility

} // namespace Kratos
