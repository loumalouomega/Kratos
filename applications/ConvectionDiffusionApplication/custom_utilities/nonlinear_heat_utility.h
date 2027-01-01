// KRATOS ___ ___  _  ___   __   ___ ___ ___ ___
//       / __/ _ \| \| \ \ / /__|   \_ _| __| __|
//      | (_| (_) | .` |\ V /___| |) | || _|| _|
//       \___\___/|_|\_| \_/    |___/___|_| |_|  APPLICATION
//
//  License: BSD License
//                   Kratos default license: kratos/license.txt
//

#pragma once

// Project includes
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @class NonlinearHeatUtility
 * @ingroup ConvectionDiffusionApplication
 * @brief Global results of the models with NonlinearHeatElement
 */
class KRATOS_API(CONVECTION_DIFFUSION_APPLICATION) NonlinearHeatUtility
{
public:
    /// Heat or water in the elements of the model part
    static double CalculateStoredAmount(ModelPart& rModelPart);

    /// Heat or water that goes out through the conditions of the model part by unit of time
    static double CalculateOutwardFlux(ModelPart& rModelPart);

    /// RELATIVE_HUMIDITY of the nodes, with the sorption curve of the properties of their elements (the mean in the nodes with several materials), for the laws of creep and shrinkage of concrete
    static void CalculateNodalHumidity(ModelPart& rModelPart);
};

} // namespace Kratos
