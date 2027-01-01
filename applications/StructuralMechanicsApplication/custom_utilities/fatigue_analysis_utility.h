// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once

// System includes
#include <vector>

// Project includes
#include "includes/kratos_parameters.h"
#include "includes/model_part.h"

// Application includes
#include "custom_utilities/element_results_utilities.h"
#include "custom_utilities/fatigue_damage_model.h"
#include "custom_utilities/rainflow_counter.h"

namespace Kratos
{

/**
 * @class FatigueAnalysisUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Fatigue damage in the integration points, or in the nodes, of a model part
 * @details The history of each point is counted while it arrives, so the steps are not stored. There are two ways to give it:
 *
 * - Update, at the end of each step of an analysis.
 * - Unit load cases: StoreUnitCase after the solution of each one, and then AddCombinations with a matrix whose rows are the times and whose columns are the factors
 *   of the cases. The cases can also be modes with the histories of their coordinates.
 *
 * "stress_measure" is the scalar that is counted: "signed_von_mises" and "signed_tresca" have the sign of the principal stress with the largest absolute value,
 * "maximum_principal" is that principal stress, and "xx", "yy", "zz", "xy", "yz" and "xz" are components. With "variable" the scalar is another result of the elements, or a historical
 * nodal variable if "location" is "nodes".
 *
 * The results are the not historical values FATIGUE_DAMAGE and FATIGUE_LIFE (number of times that the history can be repeated, 1 / damage) in the elements, with the values of their
 * worst point, or in the nodes.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) FatigueAnalysisUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(FatigueAnalysisUtility);

    FatigueAnalysisUtility(
        ModelPart& rModelPart,
        Parameters ThisParameters);

    static Parameters GetDefaultParameters();

    void Update();

    void StoreUnitCase();

    void AddCombinations(const Matrix& rFactors);

    /// Writes the results and returns the largest damage. The history can go on afterwards
    double CalculateDamage();

    /**
     * @brief Largest safe amplitude of a vibration around a static state
     * @details The first unit case is the static one, with the scalar s0, and the rest are modes, with the scalars s_i. The amplitude that multiplies the sum of the modes, each one
     * with its ratio b_i, is
     *
     *     al = Sl (1 - s0 / Su) / sum_i b_i |s_i|          with "goodman"
     *     al = Sl (1 - (s0 / Su)^2) / sum_i b_i |s_i|      with "gerber"
     *
     * It is written in VIBRATION_SAFE_AMPLITUDE, and the smallest value is returned
     */
    double CalculateSafeVibrationAmplitude(
        const Vector& rModalRatios,
        const double FatigueLimit,
        const double UltimateStress,
        const std::string& rRule);

    /// Cycles of a point, for the output and the tests. The points of an element are together, and the elements are in the order of the model part
    std::size_t NumberOfPoints() const { return mCounters.size(); }

    const RainflowCounter& GetCounter(const std::size_t Index) const { return mCounters.at(Index); }

private:
    enum class StressMeasure {SignedVonMises, SignedTresca, MaximumPrincipal, Component};

    ModelPart& mrModelPart;
    FatigueDamageModel mDamageModel;
    RainflowCounter::Residue mResidue;
    StressMeasure mStressMeasure = StressMeasure::SignedVonMises;
    std::size_t mComponent = 0;
    const Variable<double>* mpVariable = nullptr;
    bool mUseNodes;
    std::vector<std::size_t> mOffsets;                                          /// First point of each element
    std::vector<RainflowCounter> mCounters;
    std::vector<double> mStates;
    std::vector<std::vector<ElementResultsUtilities::SymmetricTensorType>> mUnitCases;   /// With "variable" only the first component is used

    /// Values of all the points. The function has the number of the point and the tensor, whose first component is the scalar if there is a variable
    template<class TFunction>
    void ForEachPoint(const TFunction& rFunction);

    double CalculateScalar(const ElementResultsUtilities::SymmetricTensorType& rTensor) const;

    void AddValue(const std::size_t Index, const double Value);

    /// Writes a result of each point in its node, or the worst one in the element
    void WriteResult(
        const std::vector<double>& rValues,
        const Variable<double>& rVariable,
        const bool UseMaximum);

}; // Class FatigueAnalysisUtility

} // namespace Kratos
