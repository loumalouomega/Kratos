// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#pragma once

#include "includes/define.h"
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @brief Auxiliary model parts to add the temperature to a model with U-Pw elements
 * @details They are root model parts, and share the nodes, properties, conditions, time and data with the model of the U-Pw elements. The elements that cannot be coupled, as structures and interfaces, do not conduct heat.
 */
class KRATOS_API(GEO_MECHANICS_APPLICATION) ThermalCouplingUtilities
{
public:
    /// For the staggered solution: a thermal element for each U-Pw element, in the nodes with water pressure, and the thermal conditions
    static void CreateThermalModelPart(ModelPart& rModelPart, ModelPart& rThermalModelPart);

    /// For the staggered solution: everything that is not thermal
    static void CreateMechanicalModelPart(ModelPart& rModelPart, ModelPart& rMechanicalModelPart);

    /// For the monolithic solution: everything, and a ThermalCouplingElement for each U-Pw element
    static void CreateCoupledModelPart(ModelPart& rModelPart, ModelPart& rCoupledModelPart);

    /// The created elements are active if their U-Pw elements are, for the excavations and constructions
    static void SynchroniseActivity(ModelPart& rModelPart, ModelPart& rAuxiliaryModelPart);
};

} // namespace Kratos
