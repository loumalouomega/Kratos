// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: ConstitutiveLawsApplication/license.txt
//

// System includes
#include <algorithm>
#include <cmath>

// Project includes
#include "includes/checks.h"
#include "includes/kratos_components.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "custom_utilities/metallurgical_kinetics.h"

namespace Kratos
{

namespace
{

/// Share of 1 - exp(-b t^n) after a time more, from a share that could have other temperature
double AdvanceAvramiShare(const double Share, const double Coefficient, const double Exponent, const double DeltaTime)
{
    if (Share >= 1.0 || !(Coefficient > 0.0)) return Share;
    const double equivalent_time = Share > 0.0 ? std::pow(-std::log1p(-Share) / Coefficient, 1.0 / Exponent) : 0.0;
    return std::max(Share, -std::expm1(-Coefficient * std::pow(equivalent_time + DeltaTime, Exponent)));
}

}

/***********************************************************************************/
/***********************************************************************************/

Parameters MetallurgicalKinetics::GetDefaultParameters()
{
    return Parameters(R"({
        "austenite"                     : {
            "start_temperature"      : 0.0,
            "finish_temperature"     : 0.0,
            "time_constants"         : [1.0, 1.0],
            "grain_exponent"         : 4.0,
            "grain_coefficient"      : 0.0,
            "activation_temperature" : 0.0
        },
        "ferrite"                       : {"type" : "leblond", "table" : []},
        "pearlite"                      : {"type" : "leblond", "table" : []},
        "bainite"                       : {"type" : "leblond", "table" : []},
        "martensite"                    : {"start_temperature" : -1.0e30, "coefficient" : 0.011},
        "tempering"                     : {"bainite" : [], "martensite" : []},
        "latent_heat"                   : {"ferrite" : 0.0, "pearlite" : 0.0, "bainite" : 0.0, "martensite" : 0.0},
        "absolute_temperature_offset"   : 273.15,
        "maximum_temperature_increment" : 2.0
    })");
}

/***********************************************************************************/
/***********************************************************************************/

MetallurgicalKinetics::MetallurgicalKinetics(Parameters Settings)
{
    KRATOS_TRY

    Settings.RecursivelyValidateAndAssignDefaults(GetDefaultParameters());
    const Parameters austenite = Settings["austenite"];
    mAusteniteStart = austenite["start_temperature"].GetDouble();
    mAusteniteFinish = austenite["finish_temperature"].GetDouble();
    KRATOS_ERROR_IF_NOT(mAusteniteFinish > mAusteniteStart) << "The \"finish_temperature\" of the austenite must be larger than its \"start_temperature\"." << std::endl;
    const Vector times = austenite["time_constants"].GetVector();
    KRATOS_ERROR_IF_NOT(times.size() == 2 && times[0] > 0.0 && times[1] > 0.0) << "The \"time_constants\" of the austenite must be two positive values." << std::endl;
    mAusteniteTimes = {times[0], times[1]};
    mGrainExponent = austenite["grain_exponent"].GetDouble();
    mGrainCoefficient = austenite["grain_coefficient"].GetDouble();
    mGrainActivation = austenite["activation_temperature"].GetDouble();
    mTemperatureOffset = Settings["absolute_temperature_offset"].GetDouble();
    mMartensiteStart = Settings["martensite"]["start_temperature"].GetDouble();
    mMartensiteCoefficient = Settings["martensite"]["coefficient"].GetDouble();
    mMaximumIncrement = Settings["maximum_temperature_increment"].GetDouble();
    KRATOS_ERROR_IF_NOT(mGrainExponent > 0.0 && mMaximumIncrement > 0.0 && mMartensiteCoefficient >= 0.0) << "\"grain_exponent\" and \"maximum_temperature_increment\" must be positive, and the \"coefficient\" of the martensite not negative." << std::endl;
    KRATOS_ERROR_IF(mMartensiteStart > mAusteniteStart) << "The martensite cannot start over the \"start_temperature\" of the austenite." << std::endl;

    const std::array<std::string, 4> names{"ferrite", "pearlite", "bainite", "martensite"};
    for (std::size_t i = 0; i < 3; ++i) {
        mTransformations[i] = ReadTable(Settings[names[i]]["table"], names[i], false);
        const std::string type = Settings[names[i]]["type"].GetString();
        KRATOS_ERROR_IF_NOT(type == "leblond" || type == "avrami") << "Unknown type \"" << type << "\" of the transformation of " << names[i] << ". The options are \"leblond\" and \"avrami\"." << std::endl;
        mTransformations[i].IsAvrami = type == "avrami";
        for (const auto& r_row : mTransformations[i].Rows) {
            KRATOS_ERROR_IF(mTransformations[i].IsAvrami ? !(r_row[1] > 0.0 && r_row[2] > r_row[1]) : !(r_row[1] >= 0.0 && r_row[1] <= 1.0 && r_row[2] > 0.0))
                << "Wrong values in the table of " << names[i] << " at the temperature " << r_row[0] << "." << std::endl;
        }
    }
    for (std::size_t i = 0; i < 2; ++i) {
        mTempering[i] = ReadTable(Settings["tempering"][names[2 + i]], "tempering of " + names[2 + i], true);
        for (const auto& r_row : mTempering[i].Rows) KRATOS_ERROR_IF_NOT(r_row[1] > 0.0 && r_row[2] > 0.0) << "The parameters of the tempering of " << names[2 + i] << " must be positive." << std::endl;
    }
    for (std::size_t i = 0; i < 4; ++i) mLatentHeat[i] = Settings["latent_heat"][names[i]].GetDouble();

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

MetallurgicalKinetics::Table MetallurgicalKinetics::ReadTable(Parameters Settings, const std::string& rName, const bool IsTempering)
{
    Table table;
    for (std::size_t i = 0; i < Settings.size(); ++i) {
        const Vector row = Settings[i].GetVector();
        KRATOS_ERROR_IF(row.size() != 3) << "The rows of the table of " << rName << " must have 3 values: the temperature and " << (IsTempering ? "b and n." : "the two of the transformation.") << std::endl;
        KRATOS_ERROR_IF(i > 0 && !(row[0] > table.Rows.back()[0])) << "The temperatures of the table of " << rName << " must increase." << std::endl;
        table.Rows.push_back({row[0], row[1], row[2]});
    }
    return table;
}

/***********************************************************************************/
/***********************************************************************************/

bool MetallurgicalKinetics::Table::Interpolate(const double Temperature, double& rFirst, double& rSecond, const bool LogarithmOfFirst, const bool LogarithmOfSecond) const
{
    if (Rows.empty() || Temperature < Rows.front()[0] || Temperature > Rows.back()[0]) return false;
    std::size_t i = 0;
    while (i + 2 < Rows.size() && Temperature > Rows[i + 1][0]) ++i;
    const auto& r_low = Rows[i];
    const auto& r_high = Rows.size() == 1 ? Rows[0] : Rows[i + 1];
    const double weight = Rows.size() == 1 ? 0.0 : (Temperature - r_low[0]) / (r_high[0] - r_low[0]);
    const auto interpolate = [&](const std::size_t Column, const bool Logarithm) {
        return Logarithm ? r_low[Column] * std::pow(r_high[Column] / r_low[Column], weight) : r_low[Column] + weight * (r_high[Column] - r_low[Column]);
    };
    rFirst = interpolate(1, LogarithmOfFirst);
    rSecond = interpolate(2, LogarithmOfSecond);
    return true;
}

/***********************************************************************************/
/***********************************************************************************/

void MetallurgicalKinetics::Advance(StateType& rState, const double OldTemperature, const double NewTemperature, const double DeltaTime) const
{
    if (!(DeltaTime > 0.0)) return;
    // With the temperature of the middle of each part, and the martensite with the one of its end
    const double increment = NewTemperature - OldTemperature;
    const auto parts = static_cast<std::size_t>(std::clamp(std::ceil(std::abs(increment) / mMaximumIncrement), 1.0, 1.0e6));
    for (std::size_t i = 0; i < parts; ++i) {
        AdvanceWithConstantTemperature(rState, OldTemperature + increment * (i + 0.5) / parts, DeltaTime / parts);

        const double temperature = OldTemperature + increment * (i + 1.0) / parts, start = std::min(mMartensiteStart, rState[7]);
        if (temperature < start) {
            double austenite = 1.0;
            for (std::size_t k = 0; k < 4; ++k) austenite -= rState[k];
            const double formed = -std::expm1(-mMartensiteCoefficient * (start - temperature)) * std::max(0.0, austenite);
            if (formed > 0.0) {
                rState[5] *= rState[3] / (rState[3] + formed); // The new one is not tempered
                rState[3] += formed;
            }
        }
        rState[7] = std::min(rState[7], temperature);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void MetallurgicalKinetics::AdvanceWithConstantTemperature(StateType& rState, const double Temperature, const double DeltaTime) const
{
    double cold = 0.0;
    for (std::size_t k = 0; k < 4; ++k) cold += rState[k];
    const double austenite = std::max(0.0, 1.0 - cold);

    double new_austenite = austenite;
    if (Temperature > mAusteniteStart) {
        const double weight = std::min(1.0, (Temperature - mAusteniteStart) / (mAusteniteFinish - mAusteniteStart));
        if (weight > austenite) {
            const double time_constant = mAusteniteTimes[0] + weight * (mAusteniteTimes[1] - mAusteniteTimes[0]);
            new_austenite = weight + (austenite - weight) * std::exp(-DeltaTime / time_constant);
            for (std::size_t k = 0; k < 4; ++k) rState[k] *= (1.0 - new_austenite) / cold;
            rState[7] = std::max(rState[7], Temperature);
        }
    } else {
        for (std::size_t k = 0; k < 3; ++k) {
            const Table& r_table = mTransformations[k];
            double first, second;
            if (!r_table.Interpolate(Temperature, first, second, r_table.IsAvrami, true)) continue;
            const double available = new_austenite + rState[k];
            if (!(available > 0.0)) continue;
            double share;
            if (r_table.IsAvrami) {
                const double start = -std::log(0.99), finish = -std::log(0.01), exponent = std::log(finish / start) / std::log(second / first);
                share = available * AdvanceAvramiShare(rState[k] / available, start / std::pow(first, exponent), exponent, DeltaTime);
            } else {
                const double final_share = first * available;
                share = final_share > rState[k] ? final_share + (rState[k] - final_share) * std::exp(-DeltaTime / second) : rState[k];
            }
            const double formed = std::max(0.0, share - rState[k]);
            if (k == 2 && formed > 0.0) rState[4] *= rState[2] / (rState[2] + formed);
            rState[k] += formed;
            new_austenite = std::max(0.0, new_austenite - formed);
        }
        for (std::size_t k = 0; k < 2; ++k) {
            double coefficient, exponent;
            if (rState[2 + k] > 0.0 && mTempering[k].Interpolate(Temperature, coefficient, exponent, true, false)) rState[4 + k] = AdvanceAvramiShare(rState[4 + k], coefficient, exponent, DeltaTime);
        }
    }

    if (mGrainCoefficient > 0.0 && new_austenite > 0.0) {
        double size = std::pow(rState[6], mGrainExponent);
        if (new_austenite > austenite) size *= austenite / new_austenite;
        size += DeltaTime * mGrainCoefficient * std::exp(-mGrainActivation / (Temperature + mTemperatureOffset));
        rState[6] = std::pow(size, 1.0 / mGrainExponent);
    }
}

/***********************************************************************************/
/***********************************************************************************/

double MetallurgicalKinetics::CalculateLatentHeat(const StateType& rOldState, const StateType& rNewState) const
{
    double heat = 0.0;
    for (std::size_t k = 0; k < 4; ++k) heat += mLatentHeat[k] * (rNewState[k] - rOldState[k]);
    return heat;
}

/***********************************************************************************/
/***********************************************************************************/

MetallurgicalPhasesUtility::MetallurgicalPhasesUtility(ModelPart& rModelPart, Parameters Settings)
    : mrModelPart(rModelPart),
      mKinetics([&Settings]() {
          Settings.AddMissingParameters(Parameters(R"({"initial_phases" : {}, "heat_source_variable" : "", "kinetics" : {}})"));
          for (auto it = Settings.begin(); it != Settings.end(); ++it) {
              const std::string name = it.name();
              KRATOS_ERROR_IF_NOT(name == "initial_phases" || name == "heat_source_variable" || name == "kinetics") << "Unknown setting \"" << name << "\" of the metallurgical phases." << std::endl;
          }
          return MetallurgicalKinetics(Settings["kinetics"]);
      }())
{
    KRATOS_TRY

    Parameters initial_phases = Settings["initial_phases"];
    initial_phases.ValidateAndAssignDefaults(Parameters(R"({"ferrite" : 0.0, "pearlite" : 0.0, "bainite" : 0.0, "martensite" : 0.0, "tempered_bainite" : 0.0, "tempered_martensite" : 0.0, "grain_size" : 0.0})"));
    const std::array<std::string, 7> names{"ferrite", "pearlite", "bainite", "martensite", "tempered_bainite", "tempered_martensite", "grain_size"};
    for (std::size_t i = 0; i < 7; ++i) {
        mInitialState[i] = initial_phases[names[i]].GetDouble();
        KRATOS_ERROR_IF(mInitialState[i] < 0.0 || (i < 6 && mInitialState[i] > 1.0)) << "The initial value of \"" << names[i] << "\" is wrong: " << mInitialState[i] << std::endl;
    }
    KRATOS_ERROR_IF(mInitialState[0] + mInitialState[1] + mInitialState[2] + mInitialState[3] > 1.0 + 1.0e-12) << "The sum of the initial phases is larger than 1. The rest is austenite." << std::endl;

    const std::string heat_source = Settings["heat_source_variable"].GetString();
    if (!heat_source.empty()) mpHeatSource = &KratosComponents<Variable<double>>::Get(heat_source);

    for (const auto* p_variable : GetVariables()) KRATOS_ERROR_IF_NOT(mrModelPart.HasNodalSolutionStepVariable(*p_variable)) << p_variable->Name() << " is not a nodal variable of " << mrModelPart.FullName() << "." << std::endl;
    KRATOS_ERROR_IF_NOT(mrModelPart.HasNodalSolutionStepVariable(TEMPERATURE)) << "TEMPERATURE is not a nodal variable of " << mrModelPart.FullName() << "." << std::endl;
    KRATOS_ERROR_IF(mrModelPart.GetBufferSize() < 2) << "The metallurgical phases need a buffer of 2 steps." << std::endl;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

const std::array<const Variable<double>*, MetallurgicalKinetics::StateSize>& MetallurgicalPhasesUtility::GetVariables()
{
    static const std::array<const Variable<double>*, MetallurgicalKinetics::StateSize> variables{&FERRITE_FRACTION, &PEARLITE_FRACTION, &BAINITE_FRACTION, &MARTENSITE_FRACTION, &TEMPERED_BAINITE_SHARE, &TEMPERED_MARTENSITE_SHARE,
        &AUSTENITE_GRAIN_SIZE, &LOWEST_AUSTENITE_TEMPERATURE};
    return variables;
}

/***********************************************************************************/
/***********************************************************************************/

void MetallurgicalPhasesUtility::Initialize()
{
    const std::size_t buffer_size = mrModelPart.GetBufferSize();
    block_for_each(mrModelPart.Nodes(), [&](Node& rNode) {
        for (std::size_t step = 0; step < buffer_size; ++step) {
            for (std::size_t i = 0; i < 7; ++i) rNode.FastGetSolutionStepValue(*GetVariables()[i], step) = mInitialState[i];
            rNode.FastGetSolutionStepValue(LOWEST_AUSTENITE_TEMPERATURE, step) = rNode.FastGetSolutionStepValue(TEMPERATURE, step);
        }
    });
    mIsInitialized = true;
}

/***********************************************************************************/
/***********************************************************************************/

void MetallurgicalPhasesUtility::Calculate()
{
    KRATOS_TRY

    if (!mIsInitialized && !mrModelPart.GetProcessInfo()[IS_RESTARTED]) Initialize();
    const double delta_time = mrModelPart.GetProcessInfo()[DELTA_TIME];
    block_for_each(mrModelPart.Nodes(), [&](Node& rNode) {
        MetallurgicalKinetics::StateType old_state, state;
        for (std::size_t i = 0; i < state.size(); ++i) old_state[i] = rNode.FastGetSolutionStepValue(*GetVariables()[i], 1);
        state = old_state;
        mKinetics.Advance(state, rNode.FastGetSolutionStepValue(TEMPERATURE, 1), rNode.FastGetSolutionStepValue(TEMPERATURE), delta_time);
        for (std::size_t i = 0; i < state.size(); ++i) rNode.FastGetSolutionStepValue(*GetVariables()[i]) = state[i];
        if (mpHeatSource && delta_time > 0.0) rNode.FastGetSolutionStepValue(*mpHeatSource) = mKinetics.CalculateLatentHeat(old_state, state) / delta_time;
    });

    KRATOS_CATCH("")
}

} // namespace Kratos
