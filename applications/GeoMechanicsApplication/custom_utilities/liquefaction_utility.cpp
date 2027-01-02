// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
#include "custom_utilities/liquefaction_utility.h"
#include "geo_mechanics_application_variables.h"
#include "includes/variables.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

namespace Kratos
{

LiquefactionUtility::LiquefactionUtility(ModelPart& rModelPart, const std::string& rMethod, std::size_t VerticalAxis, double MinimumStress)
    : mrModelPart(rModelPart),
      mUsesMeanStress(rMethod == "mean_stress"),
      mVerticalAxis(VerticalAxis),
      mMinimumStress(MinimumStress)
{
    KRATOS_ERROR_IF(rMethod != "mean_stress" && rMethod != "vertical_stress")
        << "The method of the liquefaction ratio is \"vertical_stress\" or \"mean_stress\", not \"" << rMethod << "\"." << std::endl;
    KRATOS_ERROR_IF(VerticalAxis > 2) << "The vertical axis must be 0, 1 or 2." << std::endl;
    KRATOS_ERROR_IF(MinimumStress < 0.0) << "The minimum stress is negative." << std::endl;
}

LiquefactionUtility::State LiquefactionUtility::CalculateState(Element& rElement) const
{
    const auto&         r_geometry = rElement.GetGeometry();
    const auto          method     = rElement.GetIntegrationMethod();
    std::vector<Vector> stresses;
    rElement.CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, stresses, mrModelPart.GetProcessInfo());
    const Matrix& r_values = r_geometry.ShapeFunctionsValues(method);
    const auto&   r_points = r_geometry.IntegrationPoints(method);
    KRATOS_ERROR_IF(stresses.size() != r_points.size() || stresses[0].size() < 3)
        << "The element " << rElement.Id() << " does not have the effective stresses of a soil." << std::endl;
    Vector determinants;
    r_geometry.DeterminantOfJacobian(determinants, method);

    State  result;
    double size = 0.0;
    for (std::size_t g = 0; g < r_points.size(); ++g) {
        const double weight = r_points[g].Weight() * determinants[g];
        size += weight;
        for (std::size_t i = 0; i < r_geometry.size(); ++i)
            result.Pressure -= weight * r_values(g, i) * r_geometry[i].FastGetSolutionStepValue(WATER_PRESSURE);
        const auto& r_stress = stresses[g];
        result.Stress -= weight * (mUsesMeanStress ? (r_stress[0] + r_stress[1] + r_stress[2]) / 3.0 : r_stress[mVerticalAxis]);
    }
    result.Pressure /= size;
    result.Stress /= size;
    return result;
}

void LiquefactionUtility::SetReference()
{
    mReference.resize(mrModelPart.NumberOfElements());
    IndexPartition<std::size_t>(mReference.size()).for_each([this](std::size_t Index) {
        auto& r_element = *(mrModelPart.ElementsBegin() + Index);
        if (r_element.IsActive()) mReference[Index] = CalculateState(r_element);
        r_element.SetValue(PORE_PRESSURE_RATIO, 0.0);
        r_element.SetValue(MAXIMUM_PORE_PRESSURE_RATIO, 0.0);
    });
}

LiquefactionUtility::Summary LiquefactionUtility::Update(double Limit)
{
    KRATOS_ERROR_IF(mReference.size() != mrModelPart.NumberOfElements())
        << "The liquefaction ratio does not have a reference state, or the elements of " << mrModelPart.FullName() << " have changed." << std::endl;

    std::vector<double> ratios(mReference.size(), 0.0);
    double              total = 0.0;
    double              above = 0.0;
    std::tie(total, above) =
        IndexPartition<std::size_t>(mReference.size()).for_each<CombinedReduction<SumReduction<double>, SumReduction<double>>>([&](std::size_t Index) {
        auto&       r_element   = *(mrModelPart.ElementsBegin() + Index);
        const auto& r_reference = mReference[Index];
        if (!r_element.IsActive() || r_reference.Stress <= mMinimumStress) return std::make_tuple(0.0, 0.0);

        const auto   state = CalculateState(r_element);
        const double ratio = mUsesMeanStress ? 1.0 - state.Stress / r_reference.Stress
                                             : (state.Pressure - r_reference.Pressure) / r_reference.Stress;
        ratios[Index]      = ratio;
        r_element.SetValue(PORE_PRESSURE_RATIO, ratio);
        r_element.SetValue(MAXIMUM_PORE_PRESSURE_RATIO, std::max(ratio, r_element.GetValue(MAXIMUM_PORE_PRESSURE_RATIO)));
        const double size = r_element.GetGeometry().DomainSize();
        return std::make_tuple(size, ratio > Limit ? size : 0.0);
    });

    Summary result;
    for (std::size_t i = 0; i < ratios.size(); ++i) {
        if (result.ElementId == 0 || ratios[i] > result.Maximum) {
            result.Maximum   = ratios[i];
            result.ElementId = (mrModelPart.ElementsBegin() + i)->Id();
        }
    }
    result.LiquefiedSize = total > 0.0 ? above / total : 0.0;
    return result;
}

} // namespace Kratos
