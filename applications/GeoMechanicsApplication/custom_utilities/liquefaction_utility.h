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

#include <string>
#include <vector>

namespace Kratos
{

/**
 * @brief Ratio r_u between the excess of pore pressure and the effective stress before the earthquake. With 1 the soil does not have effective stress: it is liquefied
 * @details "vertical_stress": r_u = (u - u_ref) / s'_v,ref. "mean_stress": r_u = 1 - p' / p'_ref, which also works if the total stress changes.
 * The values are the means of the points of each element, in PORE_PRESSURE_RATIO and MAXIMUM_PORE_PRESSURE_RATIO (the largest one in time), which are not historical.
 */
class KRATOS_API(GEO_MECHANICS_APPLICATION) LiquefactionUtility
{
public:
    struct Summary {
        double      Maximum       = 0.0;
        std::size_t ElementId     = 0;   /// Of the maximum
        double      LiquefiedSize = 0.0; /// Area or volume with a ratio above the limit, divided by the total one
    };

    /// @param VerticalAxis 0, 1 or 2
    /// @param MinimumStress Without an effective stress larger than this one the ratio of the element is zero
    LiquefactionUtility(ModelPart& rModelPart, const std::string& rMethod, std::size_t VerticalAxis, double MinimumStress);

    /// Takes the current state as the reference one, and restarts the maximum values
    void SetReference();

    Summary Update(double Limit);

private:
    struct State {
        double Pressure = 0.0; /// Positive in compression
        double Stress   = 0.0; /// Vertical or mean effective one, positive in compression
    };

    ModelPart&         mrModelPart;
    bool               mUsesMeanStress;
    std::size_t        mVerticalAxis;
    double             mMinimumStress;
    std::vector<State> mReference;

    State CalculateState(Element& rElement) const;
};

} // namespace Kratos
