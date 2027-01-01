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
#include "includes/table.h"

// Application includes
#include "custom_utilities/element_results_utilities.h"

namespace Kratos
{

/**
 * @class LocalApproachFractureUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Probability of cleavage and growth of voids from the results of an elastoplastic analysis
 * @details Update must be called at the end of each step, because all the models depend on the history. There are three models:
 *
 * - Weibull stress, F. M. Beremin, Metall. Trans. A 14 (1983) 2277-2287. s1 is the largest principal stress and e1 the plastic strain in its direction:
 *
 *     sw = [ sum_i max_t( s1 exp(-e1 / 2) )^m V_i / V0 ]^(1 / m),    P = 1 - exp(-(sw / su)^m)
 *
 *   The maximum only has the steps with plastic flow. If su depends on the temperature, the maximum is the one of s1 exp(-e1 / 2) / su(T), and sw is
 *   multiplied by the su of the reference temperature. There are two kinds of threshold sth: with "shift" the stress is s1 - sth, and with "volume" it is s1, but
 *   only in the points with s1 > sth.
 *
 * - Growth of a spherical void, J. R. Rice, D. M. Tracey, JMPS 17 (1969) 201-217: d ln(R) = 0.283 sign(sm) exp(1.5 |sm| / J) dp
 *
 * - S. R. Bordet et al., Eng. Fract. Mech. 72 (2005) 435-474, where the cracks that nucleate early do not count later:
 *
 *     sb^m = 1 / V0 int_V int_p y (s1^m - sth^m) exp(-y p / p0) dp dV,    y = sy(T, dp/dt) / sy0,    while s1 > sth
 *
 * The volumes are the ones without deformation. With a "block_size" the results are averaged in cubes of that size before they are used, which reduces
 * the dependence on the mesh near a crack. The cubes are cut by the partitions in MPI.
 *
 * In the elements it writes the values, not historical, WEIBULL_STRESS (largest value of the point) and VOID_GROWTH_RATIO.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) LocalApproachFractureUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(LocalApproachFractureUtility);

    using TensorType = ElementResultsUtilities::SymmetricTensorType;

    LocalApproachFractureUtility(
        ModelPart& rModelPart,
        Parameters ThisParameters);

    static Parameters GetDefaultParameters();

    /// Adds the step to the history
    void Update();

    double CalculateWeibullStress() const { return CalculateWeibullStress(mWeibullExponent); }

    /// With another exponent, for the fit of the parameters
    double CalculateWeibullStress(const double Exponent) const;

    double CalculateWeibullProbability() const;

    double CalculateBordetStress() const;

    double CalculateBordetProbability() const;

    /// Average in the volume of R / R0
    double CalculateMeanVoidGrowthRatio() const;

    double CalculateMaximumVoidGrowthRatio() const;

    /// Volume of the model part, with the symmetry factor
    double CalculateVolume() const;

private:
    /// Results of a point or average of a block
    struct PointData
    {
        TensorType Stress{};
        TensorType PlasticStrain{};
        double EquivalentPlasticStrain = 0.0;
        double Temperature = 0.0;
    };

    /// History of a point or of a block
    struct HistoryData
    {
        double PrincipalStress = 0.0;       /// At the end of the last step, as the next two
        double GrowthRate = 0.0;            /// d ln(R) / dp
        double EquivalentPlasticStrain = 0.0;
        double MaximumStress = 0.0;         /// Divided by su
        double LogarithmicGrowth = 0.0;
        double BordetIntegral = 0.0;
        bool HasGrowthRate = false;
    };

    /// A value or a table with the temperature
    class TemperatureFunction
    {
    public:
        explicit TemperatureFunction(Parameters Settings);
        double operator()(const double Temperature) const { return mIsTable ? mTable.GetValue(Temperature) : mValue; }
        bool IsTable() const { return mIsTable; }
    private:
        bool mIsTable = false;
        double mValue = 0.0;
        Table<double, double> mTable;
    };

    ModelPart& mrModelPart;
    const Variable<double>* mpPlasticStrainVariable = nullptr;
    const Variable<Vector>* mpPlasticStrainVectorVariable = nullptr;

    double mSymmetryFactor;
    double mWeibullExponent;
    double mReferenceVolume;
    TemperatureFunction mWeibullReferenceStress;
    double mReferenceTemperature;
    double mWeibullThreshold;
    bool mThresholdIsShift;
    bool mStrainCorrection;
    double mGrowthCoefficient;
    double mBordetExponent;
    double mBordetReferenceStress;
    double mBordetThreshold;
    double mBordetReferenceStrain;
    TemperatureFunction mYieldStress;
    double mReferenceYieldStress;
    double mRateSensitivity;
    double mReferenceStrainRate;

    std::vector<std::size_t> mElementOffsets;      /// First point of each element
    std::vector<double> mPointVolumes;
    std::vector<std::size_t> mPointGroups;         /// Group of each point
    std::vector<std::size_t> mGroupOffsets;        /// First position of each group in mGroupPoints
    std::vector<std::size_t> mGroupPoints;
    std::vector<double> mGroupVolumes;
    std::vector<HistoryData> mHistory;

    void CreateGroups(const double BlockSize);

    void UpdateGroup(
        const PointData& rData,
        HistoryData& rHistory,
        const double DeltaTime) const;

}; // Class LocalApproachFractureUtility

} // namespace Kratos
