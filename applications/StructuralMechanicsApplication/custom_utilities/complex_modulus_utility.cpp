//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//



// System includes
#include <algorithm>
#include <map>

// Project includes
#include "includes/checks.h"
#include "includes/variables.h"

// Application includes
#include "custom_utilities/complex_modulus_utility.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

namespace
{
double CalculateBoundedTableValue(
    const Properties& rProperties,
    const Variable<double>& rVariable,
    const double Frequency)
{
    const auto& r_table = rProperties.GetTable(FREQUENCY, rVariable);
    const auto& r_data = r_table.Data();
    KRATOS_ERROR_IF(r_data.empty()) << "The table of " << rVariable.Name() << " with the frequency is empty in the properties " << rProperties.Id() << "." << std::endl;
    return r_table.GetValue(std::clamp(Frequency, r_data.front().first, r_data.back().first));
}
}

ComplexModulusUtility::ComplexModulusUtility(ModelPart& rModelPart)
{
    KRATOS_TRY

    std::map<const Properties*, ModelPart*> parts;
    for (auto it = rModelPart.Elements().ptr_begin(); it != rModelPart.Elements().ptr_end(); ++it) {
        const auto p_properties = (*it)->pGetProperties();
        if (!p_properties || !HasComplexModulus(*p_properties)) continue;
        auto& rp_part = parts[&*p_properties];
        if (!rp_part) {
            rp_part = &mModel.CreateModelPart("part_" + std::to_string(mParts.size()));
            rp_part->SetProcessInfo(rModelPart.pGetProcessInfo());
            mParts.push_back(rp_part);
            mProperties.push_back(p_properties);
        }
        rp_part->Elements().push_back(*it);
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

bool ComplexModulusUtility::HasComplexModulus(const Properties& rProperties)
{
    return rProperties.Has(LOSS_FACTOR) || rProperties.HasTable(FREQUENCY, LOSS_FACTOR) || rProperties.HasTable(FREQUENCY, YOUNG_MODULUS);
}

/***********************************************************************************/
/***********************************************************************************/

std::complex<double> ComplexModulusUtility::CalculateFactor(
    const Properties& rProperties,
    const double AngularFrequency)
{
    KRATOS_TRY

    const double frequency = std::abs(AngularFrequency) / (2.0 * Globals::Pi);
    double storage = 1.0, loss_factor = 0.0;
    if (rProperties.HasTable(FREQUENCY, YOUNG_MODULUS)) {
        KRATOS_ERROR_IF_NOT(rProperties.Has(YOUNG_MODULUS) && rProperties[YOUNG_MODULUS] > 0.0) << "The properties " << rProperties.Id() << " have a storage modulus, and they also need YOUNG_MODULUS, the one of the stiffness of the elements." << std::endl;
        storage = CalculateBoundedTableValue(rProperties, YOUNG_MODULUS, frequency) / rProperties[YOUNG_MODULUS];
    }
    if (rProperties.HasTable(FREQUENCY, LOSS_FACTOR)) loss_factor = CalculateBoundedTableValue(rProperties, LOSS_FACTOR, frequency);
    else if (rProperties.Has(LOSS_FACTOR)) loss_factor = rProperties[LOSS_FACTOR];
    KRATOS_ERROR_IF(!(storage > 0.0) || loss_factor < 0.0) << "The properties " << rProperties.Id() << " have a storage modulus that is not positive, or a negative loss factor, at " << frequency << " Hz." << std::endl;
    // The response to a negative frequency is the conjugated one
    return std::complex<double>(storage, AngularFrequency < 0.0 ? -storage * loss_factor : storage * loss_factor);

    KRATOS_CATCH("")
}

} // namespace Kratos
