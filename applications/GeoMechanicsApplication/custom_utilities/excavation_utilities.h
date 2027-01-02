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
#include "includes/ublas_interface.h"

#include <vector>

namespace Kratos
{

/**
 * @brief Forces that some elements apply to the rest of a model, to remove them in parts
 * @details With the forces as loads the rest of the model is in equilibrium without the elements. They contain the stresses, the water pressure and the weight of the elements. See progressive_excavation_process.py.
 */
class KRATOS_API(GEO_MECHANICS_APPLICATION) ExcavationUtilities
{
public:
    struct WallForces {
        std::vector<std::size_t> NodeIds; /// The nodes that the excavated elements share with other active elements
        Matrix                   Forces;  /// On each node
        Matrix                   Normals; /// Integral of the shape function of each node and the normal of the wall, out of the excavation
        double                   Area = 0.0;
    };

    /// @param rExcavatedModelPart The elements that will be removed. They have to be still active
    static WallForces CalculateWallForces(ModelPart& rExcavatedModelPart);
};

} // namespace Kratos
