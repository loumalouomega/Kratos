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
#include <limits>
#include <map>

// Project includes
#include "includes/kratos_components.h"
#include "includes/variables.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

// Application includes
#include "custom_utilities/local_approach_fracture_utility.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

LocalApproachFractureUtility::TemperatureFunction::TemperatureFunction(Parameters Settings)
{
    if (Settings.IsNumber()) {
        mValue = Settings.GetDouble();
    } else {
        KRATOS_ERROR_IF_NOT(Settings.IsMatrix()) << "It must be a number or a table [[temperature, value], ...], not " << Settings.PrettyPrintJsonString() << std::endl;
        const Matrix table = Settings.GetMatrix();
        KRATOS_ERROR_IF(table.size2() != 2 || table.size1() < 2) << "The table must have two columns and at least two rows." << std::endl;
        for (std::size_t i = 0; i < table.size1(); ++i) mTable.PushBack(table(i, 0), table(i, 1));
        mIsTable = true;
    }
}

/***********************************************************************************/
/***********************************************************************************/

Parameters LocalApproachFractureUtility::GetDefaultParameters()
{
    return Parameters(R"({
        "equivalent_plastic_strain_variable" : "EQUIVALENT_PLASTIC_STRAIN",
        "plastic_strain_vector_variable"     : "PLASTIC_STRAIN_VECTOR",
        "symmetry_factor"                    : 1.0,
        "block_size"                         : 0.0,
        "weibull" : {
            "exponent"              : 22.0,
            "reference_volume"      : 1.0,
            "reference_stress"      : 1.0,
            "reference_temperature" : 0.0,
            "threshold_stress"      : 0.0,
            "threshold_type"        : "shift",
            "strain_correction"     : true
        },
        "void_growth" : {
            "coefficient" : 0.283
        },
        "bordet" : {
            "exponent"                : 4.0,
            "reference_stress"        : 1.0,
            "threshold_stress"        : 0.0,
            "reference_strain"        : 1.0,
            "yield_stress"            : 1.0,
            "reference_yield_stress"  : 1.0,
            "strain_rate_sensitivity" : 0.0,
            "reference_strain_rate"   : 1.0
        }
    })");
}

namespace
{

Parameters AssignLocalApproachDefaults(Parameters Settings)
{
    const Parameters defaults = LocalApproachFractureUtility::GetDefaultParameters();
    // The values that can be a number or a table do not pass the validation of the type
    for (const auto& [r_block, r_name] : {std::pair<std::string, std::string>{"weibull", "reference_stress"}, std::pair<std::string, std::string>{"bordet", "yield_stress"}}) {
        if (!Settings.Has(r_block)) Settings.AddValue(r_block, Parameters("{}"));
        Parameters block = Settings[r_block];
        const Parameters value = block.Has(r_name) ? block[r_name].Clone() : defaults[r_block][r_name].Clone();
        block.RemoveValue(r_name);
        block.AddDouble(r_name, 1.0);
        block.ValidateAndAssignDefaults(defaults[r_block]);
        block.SetValue(r_name, value);
    }
    if (!Settings.Has("void_growth")) Settings.AddValue("void_growth", Parameters("{}"));
    Settings["void_growth"].ValidateAndAssignDefaults(defaults["void_growth"]);
    Settings.ValidateAndAssignDefaults(defaults);
    return Settings;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

LocalApproachFractureUtility::LocalApproachFractureUtility(
    ModelPart& rModelPart,
    Parameters ThisParameters)
    : mrModelPart(rModelPart),
      mWeibullReferenceStress(AssignLocalApproachDefaults(ThisParameters)["weibull"]["reference_stress"]),
      mYieldStress(ThisParameters["bordet"]["yield_stress"])
{
    KRATOS_TRY

    // Without the name of the variable, all the steps are taken as plastic
    const std::string plastic_strain_name = ThisParameters["equivalent_plastic_strain_variable"].GetString();
    if (plastic_strain_name != "") {
        KRATOS_ERROR_IF_NOT(KratosComponents<Variable<double>>::Has(plastic_strain_name)) << "The variable " << plastic_strain_name
            << " does not exist. Is the application of the constitutive law imported?" << std::endl;
        mpPlasticStrainVariable = &KratosComponents<Variable<double>>::Get(plastic_strain_name);
    }
    Parameters weibull = ThisParameters["weibull"];
    mStrainCorrection = weibull["strain_correction"].GetBool();
    if (mStrainCorrection) {
        const std::string name = ThisParameters["plastic_strain_vector_variable"].GetString();
        KRATOS_ERROR_IF_NOT(KratosComponents<Variable<Vector>>::Has(name)) << "The variable " << name
            << " does not exist. It is needed for the correction of the strain." << std::endl;
        mpPlasticStrainVectorVariable = &KratosComponents<Variable<Vector>>::Get(name);
    }
    mSymmetryFactor = ThisParameters["symmetry_factor"].GetDouble();
    mWeibullExponent = weibull["exponent"].GetDouble();
    mReferenceVolume = weibull["reference_volume"].GetDouble();
    mReferenceTemperature = weibull["reference_temperature"].GetDouble();
    mWeibullThreshold = weibull["threshold_stress"].GetDouble();
    const std::string threshold_type = weibull["threshold_type"].GetString();
    KRATOS_ERROR_IF(threshold_type != "shift" && threshold_type != "volume") << "\"threshold_type\" is \"shift\" or \"volume\", not \"" << threshold_type << "\"." << std::endl;
    mThresholdIsShift = threshold_type == "shift";
    mGrowthCoefficient = ThisParameters["void_growth"]["coefficient"].GetDouble();
    Parameters bordet = ThisParameters["bordet"];
    mBordetExponent = bordet["exponent"].GetDouble();
    mBordetReferenceStress = bordet["reference_stress"].GetDouble();
    mBordetThreshold = bordet["threshold_stress"].GetDouble();
    mBordetReferenceStrain = bordet["reference_strain"].GetDouble();
    mReferenceYieldStress = bordet["reference_yield_stress"].GetDouble();
    mRateSensitivity = bordet["strain_rate_sensitivity"].GetDouble();
    mReferenceStrainRate = bordet["reference_strain_rate"].GetDouble();
    for (const double value : {mSymmetryFactor, mWeibullExponent, mReferenceVolume, mWeibullReferenceStress(mReferenceTemperature), mBordetExponent, mBordetReferenceStress,
            mBordetReferenceStrain, mReferenceYieldStress, mReferenceStrainRate}) {
        KRATOS_ERROR_IF_NOT(value > 0.0) << "The exponents, the volume and the reference values must be positive: " << ThisParameters.PrettyPrintJsonString() << std::endl;
    }

    CreateGroups(ThisParameters["block_size"].GetDouble());

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void LocalApproachFractureUtility::CreateGroups(const double BlockSize)
{
    auto& r_elements = mrModelPart.GetCommunicator().LocalMesh().Elements();
    const ProcessInfo& r_process_info = mrModelPart.GetProcessInfo();
    const auto it_begin = r_elements.begin();
    std::map<std::array<long, 3>, std::size_t> blocks;
    mElementOffsets.assign(1, 0);
    std::vector<ConstitutiveLaw::Pointer> laws;
    for (std::size_t i_element = 0; i_element < r_elements.size(); ++i_element) {
        Element& r_element = *(it_begin + i_element);
        const auto volumes = ElementResultsUtilities::CalculateWeights(r_element, r_process_info);
        mPointVolumes.insert(mPointVolumes.end(), volumes.begin(), volumes.end());
        mElementOffsets.push_back(mPointVolumes.size());

        // A variable that the law does not have would be zero, without any message
        laws.clear();
        r_element.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, laws, r_process_info);
        KRATOS_ERROR_IF(laws.empty() || !laws[0]) << "The element " << r_element.Id() << " does not give its constitutive laws. Only solid elements." << std::endl;
        KRATOS_ERROR_IF(mpPlasticStrainVariable && !laws[0]->Has(*mpPlasticStrainVariable)) << "The law of the element " << r_element.Id() << " does not have "
            << mpPlasticStrainVariable->Name() << ". Change \"equivalent_plastic_strain_variable\", or leave it empty to take all the steps as plastic." << std::endl;
        KRATOS_ERROR_IF(mpPlasticStrainVectorVariable && !laws[0]->Has(*mpPlasticStrainVectorVariable)) << "The law of the element " << r_element.Id() << " does not have "
            << mpPlasticStrainVectorVariable->Name() << ". Change \"plastic_strain_vector_variable\" or set \"strain_correction\" to false." << std::endl;

        if (BlockSize > 0.0) {
            const auto& r_geometry = r_element.GetGeometry();
            const Matrix& r_N = r_geometry.ShapeFunctionsValues(r_element.GetIntegrationMethod());
            KRATOS_ERROR_IF(r_N.size1() != volumes.size()) << "The blocks can't be used with the element " << r_element.Id() << "." << std::endl;
            for (std::size_t i = 0; i < volumes.size(); ++i) {
                array_1d<double, 3> position = ZeroVector(3);
                for (std::size_t j = 0; j < r_geometry.size(); ++j) noalias(position) += r_N(i, j) * r_geometry[j].GetInitialPosition().Coordinates();
                std::array<long, 3> key;
                for (std::size_t k = 0; k < 3; ++k) key[k] = std::lround(std::floor(position[k] / BlockSize));
                mPointGroups.push_back(blocks.try_emplace(key, blocks.size()).first->second);
            }
        }
    }
    const std::size_t number_of_points = mPointVolumes.size();
    if (BlockSize <= 0.0) {
        mPointGroups.resize(number_of_points);
        for (std::size_t i = 0; i < number_of_points; ++i) mPointGroups[i] = i;
    }
    const std::size_t number_of_groups = BlockSize > 0.0 ? blocks.size() : number_of_points;
    mHistory.resize(number_of_groups);
    mGroupVolumes.assign(number_of_groups, 0.0);
    mGroupOffsets.assign(number_of_groups + 1, 0);
    for (std::size_t i = 0; i < number_of_points; ++i) {
        ++mGroupOffsets[mPointGroups[i] + 1];
        mGroupVolumes[mPointGroups[i]] += mPointVolumes[i];
    }
    for (std::size_t i = 0; i < number_of_groups; ++i) mGroupOffsets[i + 1] += mGroupOffsets[i];
    mGroupPoints.resize(number_of_points);
    auto positions = mGroupOffsets;
    for (std::size_t i = 0; i < number_of_points; ++i) mGroupPoints[positions[mPointGroups[i]]++] = i;
}

/***********************************************************************************/
/***********************************************************************************/

void LocalApproachFractureUtility::Update()
{
    KRATOS_TRY

    auto& r_elements = mrModelPart.GetCommunicator().LocalMesh().Elements();
    KRATOS_ERROR_IF(r_elements.size() + 1 != mElementOffsets.size()) << "The elements of the model part have changed." << std::endl;
    const ProcessInfo& r_process_info = mrModelPart.GetProcessInfo();
    const auto it_begin = r_elements.begin();
    const bool has_temperature = mrModelPart.HasNodalSolutionStepVariable(TEMPERATURE);
    KRATOS_ERROR_IF(!has_temperature && (mWeibullReferenceStress.IsTable() || mYieldStress.IsTable())) << "The parameters depend on the temperature, but the nodes do not have it." << std::endl;

    std::vector<PointData> points(mPointVolumes.size());
    std::vector<char> is_active(mPointVolumes.size(), 1);
    struct LocalStorage
    {
        std::vector<TensorType> Stresses;
        std::vector<double> PlasticStrains;
        std::vector<Vector> PlasticStrainVectors;
    };
    IndexPartition<std::size_t>(r_elements.size()).for_each(LocalStorage(), [&](const std::size_t Index, LocalStorage& rLocal) {
        Element& r_element = *(it_begin + Index);
        const std::size_t begin = mElementOffsets[Index], size = mElementOffsets[Index + 1] - begin;
        if (!r_element.IsActive()) {
            std::fill_n(is_active.begin() + begin, size, 0);
            return;
        }
        ElementResultsUtilities::CalculateStresses(r_element, rLocal.Stresses, r_process_info);
        KRATOS_ERROR_IF(rLocal.Stresses.size() != size) << "The element " << r_element.Id() << " gives the stress in " << rLocal.Stresses.size()
            << " points instead of " << size << "." << std::endl;
        if (mpPlasticStrainVariable) r_element.CalculateOnIntegrationPoints(*mpPlasticStrainVariable, rLocal.PlasticStrains, r_process_info);
        if (mpPlasticStrainVectorVariable) r_element.CalculateOnIntegrationPoints(*mpPlasticStrainVectorVariable, rLocal.PlasticStrainVectors, r_process_info);
        const auto& r_geometry = r_element.GetGeometry();
        for (std::size_t i = 0; i < size; ++i) {
            PointData& r_point = points[begin + i];
            r_point.Stress = rLocal.Stresses[i];
            if (mpPlasticStrainVariable) r_point.EquivalentPlasticStrain = rLocal.PlasticStrains[i];
            if (mpPlasticStrainVectorVariable) {
                const Vector& r_strain = rLocal.PlasticStrainVectors[i];
                if (r_strain.size() == 3) {
                    r_point.PlasticStrain[0] = r_strain[0];
                    r_point.PlasticStrain[1] = r_strain[1];
                    r_point.PlasticStrain[2] = -r_strain[0] - r_strain[1];
                    r_point.PlasticStrain[3] = r_strain[2];
                } else {
                    for (std::size_t j = 0; j < std::min<std::size_t>(r_strain.size(), 6); ++j) r_point.PlasticStrain[j] = r_strain[j];
                }
            }
            if (has_temperature) {
                const Matrix& r_N = r_geometry.ShapeFunctionsValues(r_element.GetIntegrationMethod());
                for (std::size_t j = 0; j < r_geometry.size(); ++j) r_point.Temperature += r_N(i, j) * r_geometry[j].FastGetSolutionStepValue(TEMPERATURE);
            }
        }
    });

    const double delta_time = r_process_info.Has(DELTA_TIME) ? r_process_info[DELTA_TIME] : 0.0;
    IndexPartition<std::size_t>(mHistory.size()).for_each([&](const std::size_t Index) {
        PointData average;
        double volume = 0.0;
        for (std::size_t i = mGroupOffsets[Index]; i < mGroupOffsets[Index + 1]; ++i) {
            const std::size_t i_point = mGroupPoints[i];
            if (!is_active[i_point]) continue;
            const PointData& r_point = points[i_point];
            const double point_volume = mPointVolumes[i_point];
            volume += point_volume;
            for (std::size_t j = 0; j < 6; ++j) {
                average.Stress[j] += point_volume * r_point.Stress[j];
                average.PlasticStrain[j] += point_volume * r_point.PlasticStrain[j];
            }
            average.EquivalentPlasticStrain += point_volume * r_point.EquivalentPlasticStrain;
            average.Temperature += point_volume * r_point.Temperature;
        }
        // The blocks without active elements keep their values
        if (volume <= 0.0) return;
        for (std::size_t j = 0; j < 6; ++j) {
            average.Stress[j] /= volume;
            average.PlasticStrain[j] /= volume;
        }
        average.EquivalentPlasticStrain /= volume;
        average.Temperature /= volume;
        UpdateGroup(average, mHistory[Index], delta_time);
    });

    const double reference_stress = mWeibullReferenceStress(mReferenceTemperature);
    IndexPartition<std::size_t>(r_elements.size()).for_each([&](const std::size_t Index) {
        double stress = 0.0, growth = -std::numeric_limits<double>::max();
        for (std::size_t i = mElementOffsets[Index]; i < mElementOffsets[Index + 1]; ++i) {
            const HistoryData& r_history = mHistory[mPointGroups[i]];
            stress = std::max(stress, r_history.MaximumStress);
            growth = std::max(growth, r_history.LogarithmicGrowth);
        }
        (it_begin + Index)->SetValue(WEIBULL_STRESS, stress * reference_stress);
        (it_begin + Index)->SetValue(VOID_GROWTH_RATIO, std::exp(growth));
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void LocalApproachFractureUtility::UpdateGroup(
    const PointData& rData,
    HistoryData& rHistory,
    const double DeltaTime) const
{
    const auto& s = rData.Stress;
    BoundedMatrix<double, 3, 3> stress, vectors, values;
    stress(0, 0) = s[0]; stress(1, 1) = s[1]; stress(2, 2) = s[2];
    stress(0, 1) = stress(1, 0) = s[3];
    stress(1, 2) = stress(2, 1) = s[4];
    stress(0, 2) = stress(2, 0) = s[5];
    MathUtils<double>::GaussSeidelEigenSystem(stress, vectors, values, 1.0e-16, 50);
    std::size_t i_max = 0;
    for (std::size_t i = 1; i < 3; ++i) if (values(i, i) > values(i_max, i_max)) i_max = i;
    const double principal_stress = values(i_max, i_max);

    const double mean_stress = (s[0] + s[1] + s[2]) / 3.0;
    const double equivalent_stress = std::sqrt(0.5 * (std::pow(s[0] - s[1], 2) + std::pow(s[1] - s[2], 2) + std::pow(s[2] - s[0], 2))
        + 3.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5]));

    // Without the variable of the plastic strain there is not void growth, and the Weibull stress has all the steps
    const double increment = rData.EquivalentPlasticStrain - rHistory.EquivalentPlasticStrain;
    const bool is_plastic = !mpPlasticStrainVariable || increment > 1.0e-14;
    const double growth_rate = equivalent_stress > 0.0 ? mGrowthCoefficient * (mean_stress > 0.0 ? 1.0 : (mean_stress < 0.0 ? -1.0 : 0.0))
        * std::exp(1.5 * std::abs(mean_stress) / equivalent_stress) : 0.0;

    if (is_plastic) {
        double corrected_stress = principal_stress;
        if (mStrainCorrection) {
            const auto& e = rData.PlasticStrain;
            const double n0 = vectors(0, i_max), n1 = vectors(1, i_max), n2 = vectors(2, i_max);
            corrected_stress *= std::exp(-0.5 * (e[0] * n0 * n0 + e[1] * n1 * n1 + e[2] * n2 * n2 + e[3] * n0 * n1 + e[4] * n1 * n2 + e[5] * n0 * n2));
        }
        if (corrected_stress > mWeibullThreshold) {
            const double value = (mThresholdIsShift ? corrected_stress - mWeibullThreshold : corrected_stress) / mWeibullReferenceStress(rData.Temperature);
            rHistory.MaximumStress = std::max(rHistory.MaximumStress, value);
        }
    }
    if (mpPlasticStrainVariable && increment > 1.0e-14) {
        // Trapezoidal rule. In the first step there is not a previous value
        const double rate = rHistory.HasGrowthRate ? 0.5 * (rHistory.GrowthRate + growth_rate) : growth_rate;
        rHistory.LogarithmicGrowth += rate * increment;

        double yield_ratio = mYieldStress(rData.Temperature) / mReferenceYieldStress;
        if (mRateSensitivity != 0.0 && DeltaTime > 0.0) {
            yield_ratio *= std::max(1.0 + mRateSensitivity * std::log(increment / (DeltaTime * mReferenceStrainRate)), 0.0);
        }
        // The factor with the plastic strain is integrated exactly and the one of the stress with the Simpson rule
        const auto stress_factor = [this](const double Stress) {
            return Stress > mBordetThreshold ? std::pow(Stress / mBordetReferenceStress, mBordetExponent) - std::pow(mBordetThreshold / mBordetReferenceStress, mBordetExponent) : 0.0;
        };
        const double average = (stress_factor(rHistory.PrincipalStress) + 4.0 * stress_factor(0.5 * (rHistory.PrincipalStress + principal_stress)) + stress_factor(principal_stress)) / 6.0;
        rHistory.BordetIntegral += average * mBordetReferenceStrain * (std::exp(-yield_ratio * rHistory.EquivalentPlasticStrain / mBordetReferenceStrain)
            - std::exp(-yield_ratio * rData.EquivalentPlasticStrain / mBordetReferenceStrain));
        rHistory.EquivalentPlasticStrain = rData.EquivalentPlasticStrain;
    }
    rHistory.PrincipalStress = principal_stress;
    rHistory.GrowthRate = growth_rate;
    rHistory.HasGrowthRate = equivalent_stress > 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

double LocalApproachFractureUtility::CalculateWeibullStress(const double Exponent) const
{
    const double sum = mrModelPart.GetCommunicator().GetDataCommunicator().SumAll(IndexPartition<std::size_t>(mHistory.size()).for_each<SumReduction<double>>([&](const std::size_t Index) {
        return std::pow(mHistory[Index].MaximumStress, Exponent) * mGroupVolumes[Index];
    }));
    return mWeibullReferenceStress(mReferenceTemperature) * std::pow(sum * mSymmetryFactor / mReferenceVolume, 1.0 / Exponent);
}

double LocalApproachFractureUtility::CalculateWeibullProbability() const
{
    return -std::expm1(-std::pow(CalculateWeibullStress() / mWeibullReferenceStress(mReferenceTemperature), mWeibullExponent));
}

double LocalApproachFractureUtility::CalculateBordetStress() const
{
    const double sum = mrModelPart.GetCommunicator().GetDataCommunicator().SumAll(IndexPartition<std::size_t>(mHistory.size()).for_each<SumReduction<double>>([&](const std::size_t Index) {
        return mHistory[Index].BordetIntegral * mGroupVolumes[Index];
    }));
    return mBordetReferenceStress * std::pow(sum * mSymmetryFactor / mReferenceVolume, 1.0 / mBordetExponent);
}

double LocalApproachFractureUtility::CalculateBordetProbability() const
{
    return -std::expm1(-std::pow(CalculateBordetStress() / mBordetReferenceStress, mBordetExponent));
}

double LocalApproachFractureUtility::CalculateMeanVoidGrowthRatio() const
{
    const auto& r_data_communicator = mrModelPart.GetCommunicator().GetDataCommunicator();
    const double sum = r_data_communicator.SumAll(IndexPartition<std::size_t>(mHistory.size()).for_each<SumReduction<double>>([&](const std::size_t Index) {
        return std::exp(mHistory[Index].LogarithmicGrowth) * mGroupVolumes[Index];
    }));
    return sum * mSymmetryFactor / CalculateVolume();
}

double LocalApproachFractureUtility::CalculateMaximumVoidGrowthRatio() const
{
    const double maximum = mHistory.empty() ? 0.0 : IndexPartition<std::size_t>(mHistory.size()).for_each<MaxReduction<double>>([&](const std::size_t Index) {
        return std::exp(mHistory[Index].LogarithmicGrowth);
    });
    return mrModelPart.GetCommunicator().GetDataCommunicator().MaxAll(maximum);
}

double LocalApproachFractureUtility::CalculateVolume() const
{
    double volume = 0.0;
    for (const double group_volume : mGroupVolumes) volume += group_volume;
    return mSymmetryFactor * mrModelPart.GetCommunicator().GetDataCommunicator().SumAll(volume);
}

} // namespace Kratos
