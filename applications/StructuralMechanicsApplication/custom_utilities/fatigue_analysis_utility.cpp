// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

// System includes
#include <algorithm>
#include <cmath>

// Project includes
#include "includes/kratos_components.h"
#include "includes/variables.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

// Application includes
#include "custom_utilities/fatigue_analysis_utility.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

Parameters FatigueAnalysisUtility::GetDefaultParameters()
{
    return Parameters(R"({
        "location"        : "integration_points",
        "stress_measure"  : "signed_von_mises",
        "variable"        : "",
        "residue"         : "half_cycles",
        "minimum_range"   : 0.0,
        "damage_settings" : {}
    })");
}

/***********************************************************************************/
/***********************************************************************************/

FatigueAnalysisUtility::FatigueAnalysisUtility(
    ModelPart& rModelPart,
    Parameters ThisParameters)
    : mrModelPart(rModelPart),
      mDamageModel((ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters()), ThisParameters["damage_settings"]))
{
    KRATOS_TRY

    const std::string location = ThisParameters["location"].GetString();
    KRATOS_ERROR_IF(location != "integration_points" && location != "nodes") << "\"location\" is \"integration_points\" or \"nodes\", not \"" << location << "\"." << std::endl;
    mUseNodes = location == "nodes";
    const std::string residue = ThisParameters["residue"].GetString();
    KRATOS_ERROR_IF(residue != "half_cycles" && residue != "repeat") << "\"residue\" is \"half_cycles\" or \"repeat\", not \"" << residue << "\"." << std::endl;
    mResidue = residue == "repeat" ? RainflowCounter::Residue::Repeat : RainflowCounter::Residue::HalfCycles;

    const std::string variable = ThisParameters["variable"].GetString();
    if (variable != "") {
        mpVariable = &KratosComponents<Variable<double>>::Get(variable);
    } else {
        KRATOS_ERROR_IF(mUseNodes) << "The nodes need the name of a \"variable\"." << std::endl;
        const std::string measure = ThisParameters["stress_measure"].GetString();
        const std::vector<std::string> components = {"xx", "yy", "zz", "xy", "yz", "xz"};
        const auto it = std::find(components.begin(), components.end(), measure);
        if (measure == "signed_von_mises") mStressMeasure = StressMeasure::SignedVonMises;
        else if (measure == "signed_tresca") mStressMeasure = StressMeasure::SignedTresca;
        else if (measure == "maximum_principal") mStressMeasure = StressMeasure::MaximumPrincipal;
        else if (it != components.end()) {
            mStressMeasure = StressMeasure::Component;
            mComponent = it - components.begin();
        } else {
            KRATOS_ERROR << "\"" << measure << "\" is not an option of \"stress_measure\". The options are \"signed_von_mises\", \"signed_tresca\", \"maximum_principal\" and the components " << components << std::endl;
        }
    }

    std::size_t number_of_points = 0;
    if (mUseNodes) {
        KRATOS_ERROR_IF_NOT(mrModelPart.HasNodalSolutionStepVariable(*mpVariable)) << "The nodes do not have " << variable << "." << std::endl;
        number_of_points = mrModelPart.NumberOfNodes();
    } else {
        auto& r_elements = mrModelPart.GetCommunicator().LocalMesh().Elements();
        mOffsets.assign(1, 0);
        for (auto& r_element : r_elements) {
            number_of_points += r_element.GetGeometry().IntegrationPointsNumber(r_element.GetIntegrationMethod());
            mOffsets.push_back(number_of_points);
        }
    }
    mCounters.assign(number_of_points, RainflowCounter(ThisParameters["minimum_range"].GetDouble()));
    mStates.assign(number_of_points, 0.0);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<class TFunction>
void FatigueAnalysisUtility::ForEachPoint(const TFunction& rFunction)
{
    using TensorType = ElementResultsUtilities::SymmetricTensorType;
    if (mUseNodes) {
        KRATOS_ERROR_IF(mrModelPart.NumberOfNodes() != mCounters.size()) << "The nodes of the model part have changed." << std::endl;
        const auto it_begin = mrModelPart.NodesBegin();
        IndexPartition<std::size_t>(mCounters.size()).for_each([&](const std::size_t Index) {
            rFunction(Index, TensorType{(it_begin + Index)->FastGetSolutionStepValue(*mpVariable)});
        });
        return;
    }
    auto& r_elements = mrModelPart.GetCommunicator().LocalMesh().Elements();
    KRATOS_ERROR_IF(r_elements.size() + 1 != mOffsets.size()) << "The elements of the model part have changed." << std::endl;
    const auto it_begin = r_elements.begin();
    const ProcessInfo& r_process_info = mrModelPart.GetProcessInfo();
    struct LocalStorage
    {
        std::vector<TensorType> Stresses;
        std::vector<double> Values;
    };
    IndexPartition<std::size_t>(r_elements.size()).for_each(LocalStorage(), [&](const std::size_t Index, LocalStorage& rLocal) {
        Element& r_element = *(it_begin + Index);
        if (!r_element.IsActive()) return;
        const std::size_t begin = mOffsets[Index], size = mOffsets[Index + 1] - begin;
        if (mpVariable) {
            r_element.CalculateOnIntegrationPoints(*mpVariable, rLocal.Values, r_process_info);
            rLocal.Stresses.resize(rLocal.Values.size());
            for (std::size_t i = 0; i < rLocal.Values.size(); ++i) rLocal.Stresses[i] = TensorType{rLocal.Values[i]};
        } else {
            ElementResultsUtilities::CalculateStresses(r_element, rLocal.Stresses, r_process_info);
        }
        KRATOS_ERROR_IF(rLocal.Stresses.size() != size) << "The element " << r_element.Id() << " gives the result in " << rLocal.Stresses.size() << " points instead of " << size << "." << std::endl;
        for (std::size_t i = 0; i < size; ++i) rFunction(begin + i, rLocal.Stresses[i]);
    });
}

/***********************************************************************************/
/***********************************************************************************/

double FatigueAnalysisUtility::CalculateScalar(const ElementResultsUtilities::SymmetricTensorType& rTensor) const
{
    const auto& s = rTensor;
    if (mpVariable) return s[0];
    if (mStressMeasure == StressMeasure::Component) return s[mComponent];

    BoundedMatrix<double, 3, 3> stress, vectors, values;
    stress(0, 0) = s[0]; stress(1, 1) = s[1]; stress(2, 2) = s[2];
    stress(0, 1) = stress(1, 0) = s[3];
    stress(1, 2) = stress(2, 1) = s[4];
    stress(0, 2) = stress(2, 0) = s[5];
    MathUtils<double>::GaussSeidelEigenSystem(stress, vectors, values, 1.0e-16, 50);
    const double largest = std::max({values(0, 0), values(1, 1), values(2, 2)}), smallest = std::min({values(0, 0), values(1, 1), values(2, 2)});
    const double principal = largest >= -smallest ? largest : smallest;
    if (mStressMeasure == StressMeasure::MaximumPrincipal) return principal;
    const double absolute = mStressMeasure == StressMeasure::SignedTresca ? largest - smallest
        : std::sqrt(0.5 * (std::pow(s[0] - s[1], 2) + std::pow(s[1] - s[2], 2) + std::pow(s[2] - s[0], 2)) + 3.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5]));
    return principal >= 0.0 ? absolute : -absolute;
}

/***********************************************************************************/
/***********************************************************************************/

void FatigueAnalysisUtility::AddValue(const std::size_t Index, const double Value)
{
    mCounters[Index].AddValue(Value, [this, Index](const RainflowCounter::Cycle& rCycle) { mDamageModel.AddCycle(rCycle, mStates[Index]); });
}

void FatigueAnalysisUtility::Update()
{
    KRATOS_TRY

    ForEachPoint([this](const std::size_t Index, const ElementResultsUtilities::SymmetricTensorType& rTensor) { AddValue(Index, CalculateScalar(rTensor)); });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void FatigueAnalysisUtility::StoreUnitCase()
{
    KRATOS_TRY

    std::vector<ElementResultsUtilities::SymmetricTensorType> values(mCounters.size(), ElementResultsUtilities::SymmetricTensorType{});
    ForEachPoint([&values](const std::size_t Index, const ElementResultsUtilities::SymmetricTensorType& rTensor) { values[Index] = rTensor; });
    mUnitCases.push_back(std::move(values));

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void FatigueAnalysisUtility::AddCombinations(const Matrix& rFactors)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(rFactors.size2() != mUnitCases.size()) << "There are " << mUnitCases.size() << " unit cases and " << rFactors.size2() << " columns of factors." << std::endl;
    IndexPartition<std::size_t>(mCounters.size()).for_each([&](const std::size_t Index) {
        for (std::size_t i_time = 0; i_time < rFactors.size1(); ++i_time) {
            ElementResultsUtilities::SymmetricTensorType tensor{};
            for (std::size_t i = 0; i < mUnitCases.size(); ++i) {
                for (std::size_t j = 0; j < 6; ++j) tensor[j] += rFactors(i_time, i) * mUnitCases[i][Index][j];
            }
            AddValue(Index, CalculateScalar(tensor));
        }
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void FatigueAnalysisUtility::WriteResult(
    const std::vector<double>& rValues,
    const Variable<double>& rVariable,
    const bool UseMaximum)
{
    if (mUseNodes) {
        const auto it_begin = mrModelPart.NodesBegin();
        IndexPartition<std::size_t>(rValues.size()).for_each([&](const std::size_t Index) { (it_begin + Index)->SetValue(rVariable, rValues[Index]); });
        return;
    }
    const auto it_begin = mrModelPart.GetCommunicator().LocalMesh().ElementsBegin();
    IndexPartition<std::size_t>(mOffsets.size() - 1).for_each([&](const std::size_t Index) {
        const auto begin = rValues.begin() + mOffsets[Index], end = rValues.begin() + mOffsets[Index + 1];
        (it_begin + Index)->SetValue(rVariable, begin == end ? 0.0 : (UseMaximum ? *std::max_element(begin, end) : *std::min_element(begin, end)));
    });
}

/***********************************************************************************/
/***********************************************************************************/

double FatigueAnalysisUtility::CalculateDamage()
{
    KRATOS_TRY

    std::vector<double> damages(mCounters.size()), lives(mCounters.size());
    double maximum = 0.0;
    if (!mCounters.empty()) {
        maximum = IndexPartition<std::size_t>(mCounters.size()).for_each<MaxReduction<double>>([&](const std::size_t Index) {
            double state = mStates[Index];
            mCounters[Index].CountResidue(mResidue, [&](const RainflowCounter::Cycle& rCycle) { mDamageModel.AddCycle(rCycle, state); });
            damages[Index] = mDamageModel.CalculateDamage(state);
            // The output formats do not have infinite numbers
            lives[Index] = damages[Index] > 1.0e-30 ? 1.0 / damages[Index] : 1.0e30;
            return damages[Index];
        });
    }
    WriteResult(damages, FATIGUE_DAMAGE, true);
    WriteResult(lives, FATIGUE_LIFE, false);
    return mrModelPart.GetCommunicator().GetDataCommunicator().MaxAll(maximum);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

double FatigueAnalysisUtility::CalculateSafeVibrationAmplitude(
    const Vector& rModalRatios,
    const double FatigueLimit,
    const double UltimateStress,
    const std::string& rRule)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mUnitCases.size() < 2 || rModalRatios.size() + 1 != mUnitCases.size()) << "There are " << mUnitCases.size() << " unit cases, the static one and the modes, and "
        << rModalRatios.size() << " ratios." << std::endl;
    KRATOS_ERROR_IF(rRule != "goodman" && rRule != "gerber") << "The rule is \"goodman\" or \"gerber\", not \"" << rRule << "\"." << std::endl;
    KRATOS_ERROR_IF_NOT(FatigueLimit > 0.0 && UltimateStress > 0.0) << "The fatigue limit and the ultimate stress must be positive." << std::endl;
    std::vector<double> amplitudes(mCounters.size());
    double minimum = std::numeric_limits<double>::max();
    if (!mCounters.empty()) {
        minimum = IndexPartition<std::size_t>(mCounters.size()).for_each<MinReduction<double>>([&](const std::size_t Index) {
            // A static compression is not a benefit
            const double ratio = std::max(CalculateScalar(mUnitCases[0][Index]), 0.0) / UltimateStress;
            double vibration = 0.0;
            for (std::size_t i = 0; i < rModalRatios.size(); ++i) vibration += std::abs(rModalRatios[i] * CalculateScalar(mUnitCases[i + 1][Index]));
            const double margin = FatigueLimit * std::max(1.0 - (rRule == "goodman" ? ratio : ratio * ratio), 0.0);
            amplitudes[Index] = vibration > 1.0e-30 * margin ? margin / vibration : 1.0e30;
            return amplitudes[Index];
        });
    }
    WriteResult(amplitudes, VIBRATION_SAFE_AMPLITUDE, false);
    return mrModelPart.GetCommunicator().GetDataCommunicator().MinAll(minimum);

    KRATOS_CATCH("")
}

} // namespace Kratos
