// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Aron Noordam
//

#include "set_absorbing_boundary_parameters_process.h"
#include "custom_utilities/constitutive_law_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "includes/cfd_variables.h"
#include "includes/kratos_flags.h"
#include "includes/model_part.h"
#include "utilities/reduction_utilities.h"

#include <algorithm>
#include <limits>

namespace Kratos
{
using namespace std::string_literals;

SetAbsorbingBoundaryParametersProcess::SetAbsorbingBoundaryParametersProcess(ModelPart& model_part, Parameters rParameters)
    : Process(Flags()), mrModelPart(model_part)
{
    KRATOS_TRY

    // only include validation with c++11 since raw_literals do not exist in c++03
    Parameters default_parameters(R"(
            {
                "model_part_name":"PLEASE_CHOOSE_MODEL_PART_NAME",
                "absorbing_factors": [1.0,1.0],
                "virtual_thickness": 1e10,
                "undrained_wave_velocity": true,
                "main_frequency": 0.0
            }  )");

    // Some values need to be mandatory prescribed since no meaningful default value exist. For
    // this reason try accessing to them So that an error is thrown if they don't exist
    rParameters["model_part_name"];

    // Now validate against defaults -- this also ensures no type mismatch
    rParameters.ValidateAndAssignDefaults(default_parameters);

    // get absorbing factors
    mAbsorbingFactors.resize(2, false);
    mAbsorbingFactors(0) = rParameters["absorbing_factors"][0].GetDouble();
    mAbsorbingFactors(1) = rParameters["absorbing_factors"][1].GetDouble();

    // get virtual thickness
    mVirtualThickness = rParameters["virtual_thickness"].GetDouble();

    // the water of saturated soils increases the velocity of the p waves, because it does not have time to flow
    mIsUndrained = rParameters["undrained_wave_velocity"].GetBool();

    // main frequency of the load in Hz. It is only used to check the previous assumption, and zero means that it is unknown
    mMainFrequency = rParameters["main_frequency"].GetDouble();

    KRATOS_CATCH("")
}

void SetAbsorbingBoundaryParametersProcess::ExecuteInitialize()
{
    KRATOS_TRY

    block_for_each(mrModelPart.Conditions(), [this](Condition& rCondition) {
        rCondition.SetValue(ABSORBING_FACTORS, mAbsorbingFactors);
        rCondition.SetValue(VIRTUAL_THICKNESS, mVirtualThickness);
        rCondition.SetValue(UNDRAINED_ABSORBING_BOUNDARY, mIsUndrained);
    });

    KRATOS_CATCH("")
}

void SetAbsorbingBoundaryParametersProcess::ExecuteBeforeSolutionLoop()
{
    KRATOS_TRY

    if (!mIsUndrained || mMainFrequency <= 0.0) return;

    // The water flows during a period of the wave when the frequency is near b^2 / (2 pi rho k / mu). The stiffness of the
    // skeleton is neglected here, because it is small compared with the one of the water
    const double minimum_frequency = block_for_each<MinReduction<double>>(mrModelPart.Conditions(), [](Condition& rCondition) {
        constexpr double no_limit = std::numeric_limits<double>::max();
        if (!rCondition.Has(NEIGHBOUR_ELEMENTS) || rCondition.GetValue(NEIGHBOUR_ELEMENTS).size() == 0) return no_limit;

        const Properties& r_properties = rCondition.GetValue(NEIGHBOUR_ELEMENTS)[0].GetProperties();
        if (!GeoMechanicsConstitutiveLawUtilities::IsFullyCoupled(r_properties)) return no_limit;
        const double permeability =
            std::max({r_properties[PERMEABILITY_XX], r_properties[PERMEABILITY_YY], r_properties[PERMEABILITY_ZZ]});
        if (permeability <= 0.0) return no_limit;

        const double biot_coefficient =
            r_properties.Has(BIOT_COEFFICIENT) ? r_properties[BIOT_COEFFICIENT] : 1.0;
        const double density = r_properties[POROSITY] * r_properties[DENSITY_WATER] +
                               (1.0 - r_properties[POROSITY]) * r_properties[DENSITY_SOLID];
        return biot_coefficient * biot_coefficient * r_properties[DYNAMIC_VISCOSITY] /
               (2.0 * Globals::Pi * density * permeability);
    });

    KRATOS_WARNING_IF("SetAbsorbingBoundaryParametersProcess", mMainFrequency > 0.1 * minimum_frequency)
        << "The main frequency of the load, " << mMainFrequency << ", is above a tenth of " << minimum_frequency
        << ", the frequency where the water has time to flow during a period. The undrained wave velocity of the boundary \""
        << mrModelPart.FullName() << "\" may be too large. See \"undrained_wave_velocity\"." << std::endl;

    KRATOS_CATCH("")
}

std::string SetAbsorbingBoundaryParametersProcess::Info() const
{
    return "SetAbsorbingBoundaryParametersProcess"s;
}

} // namespace Kratos