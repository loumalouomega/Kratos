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

// System includes

// External includes

// Project includes
#include "custom_utilities/tribological_value.h"

namespace Kratos
{
TribologicalValue::TribologicalValue(const Parameters& rSettings)
{
    KRATOS_ERROR_IF_NOT(rSettings.IsNumber()) << "The value of a tribological parameter must be a number. Given: " << rSettings.PrettyPrintJsonString() << std::endl;
    mConstant = rSettings.GetDouble();
}

/***********************************************************************************/
/***********************************************************************************/

bool TribologicalValue::IsConstant() const
{
    return true;
}

/***********************************************************************************/
/***********************************************************************************/

double TribologicalValue::Evaluate() const
{
    return mConstant;
}

}  // namespace Kratos.
