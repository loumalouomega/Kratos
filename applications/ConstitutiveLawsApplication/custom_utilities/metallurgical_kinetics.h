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

#pragma once

// System includes
#include <array>
#include <string>
#include <vector>

// Project includes
#include "includes/kratos_parameters.h"
#include "includes/model_part.h"

// Application includes
#include "constitutive_laws_application_variables.h"

namespace Kratos
{

/**
 * @class MetallurgicalKinetics
 * @ingroup ConstitutiveLawsApplication
 * @brief Transformations of the steel for a history of temperature
 * @details The cold phases are ferrite, pearlite, bainite and martensite, and the rest is austenite. Each transformation has an exact solution for a constant temperature, and the steps are divided according to the change of temperature.
 *
 * - Heating: dz/dt = (z_eq(T) - z) / tau(T) for the austenite, where z_eq goes from 0 to 1 between "start_temperature" and "finish_temperature", and tau between the two "time_constants". It only grows.
 * - The size of its grain, D^a, grows with C exp(-Q / (R T)) and decreases with the new austenite, as - D^a (dz/dt) / z.
 * - Cooling, with "type" : "leblond" and rows [T, z_eq, tau]: dz_k/dt = (z_eq z_available - z_k) / tau, where z_available is the sum of the austenite and the phase.
 *   With "type" : "avrami" and rows [T, t_start, t_finish], the times of an isothermal diagram for the 1 % and the 99 % of the transformation: z_k / z_available = 1 - exp(-b t^n). With a variable temperature, the time is the one that would have
 *   given the present share at the present temperature (rule of additivity).
 * - Martensite, without time: the austenite is multiplied by exp(-"coefficient" (Ms - T)). Only under the lowest temperature since the last austenitisation.
 * - Tempering of bainite and martensite, with rows [T, b, n]: Z = 1 - exp(-b t^n), with the same equivalent time.
 *
 * The values of the tables are interpolated, and there is no transformation outside them. b, tau and the times are interpolated with their logarithms. All the times are in the unit of the analysis.
 *
 * References: J.B. Leblond, J. Devaux, A new kinetic model for anisothermal metallurgical transformations in steels including effect of austenite grain size, Acta Metallurgica 32, 1984.
 * D.P. Koistinen, R.E. Marburger, A general equation prescribing the extent of the austenite-martensite transformation in pure iron-carbon alloys and plain carbon steels, Acta Metallurgica 7, 1959.
 */
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) MetallurgicalKinetics
{
public:
    static constexpr std::size_t NumberOfColdPhases = 4;
    static constexpr std::size_t StateSize = 8;

    /// Shares of ferrite, pearlite, bainite and martensite, tempered part of bainite and martensite, size of the grain of the austenite, and the lowest temperature since the last austenitisation
    using StateType = std::array<double, StateSize>;

    explicit MetallurgicalKinetics(Parameters Settings);

    static Parameters GetDefaultParameters();

    void Advance(StateType& rState, double OldTemperature, double NewTemperature, double DeltaTime) const;

    /// Heat given by the transformations of the step, by unit of volume
    double CalculateLatentHeat(const StateType& rOldState, const StateType& rNewState) const;

private:
    /// Rows with the temperature and two values
    struct Table
    {
        std::vector<std::array<double, 3>> Rows;
        bool IsAvrami = false;
        bool Interpolate(double Temperature, double& rFirst, double& rSecond, bool LogarithmOfFirst, bool LogarithmOfSecond) const;
    };

    double mAusteniteStart, mAusteniteFinish, mGrainExponent, mGrainCoefficient, mGrainActivation, mTemperatureOffset, mMartensiteStart, mMartensiteCoefficient, mMaximumIncrement;
    std::array<double, 2> mAusteniteTimes;
    std::array<Table, 3> mTransformations;  /// Ferrite, pearlite and bainite
    std::array<Table, 2> mTempering;        /// Bainite and martensite
    std::array<double, 4> mLatentHeat;

    static Table ReadTable(Parameters Settings, const std::string& rName, bool IsTempering);

    void AdvanceWithConstantTemperature(StateType& rState, double Temperature, double DeltaTime) const;
};

/**
 * @class MetallurgicalPhasesUtility
 * @ingroup ConstitutiveLawsApplication
 * @brief MetallurgicalKinetics in the nodes of a model part, with the history of TEMPERATURE
 * @details The results are nodal historical variables: FERRITE_FRACTION, PEARLITE_FRACTION, BAINITE_FRACTION, MARTENSITE_FRACTION, TEMPERED_BAINITE_SHARE, TEMPERED_MARTENSITE_SHARE, AUSTENITE_GRAIN_SIZE and LOWEST_AUSTENITE_TEMPERATURE. All the state
 * is in them, so a step can be calculated again. With "heat_source_variable", the latent heat of the step by unit of time and volume is written in it, and it is used by the thermal solver in the next step or iteration.
 */
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) MetallurgicalPhasesUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(MetallurgicalPhasesUtility);

    MetallurgicalPhasesUtility(ModelPart& rModelPart, Parameters Settings);

    static const std::array<const Variable<double>*, MetallurgicalKinetics::StateSize>& GetVariables();

    /// The same phases in all the nodes and in all the buffer
    void Initialize();

    /// From the phases of the last step. The first time it calls Initialize, if the analysis is not restarted
    void Calculate();

private:
    ModelPart& mrModelPart;
    MetallurgicalKinetics::StateType mInitialState;
    const Variable<double>* mpHeatSource = nullptr;
    MetallurgicalKinetics mKinetics;
    bool mIsInitialized = false;
};

} // namespace Kratos
