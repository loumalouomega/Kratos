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

// Application includes
#include "custom_constitutive/small_strains/explicit/models/concrete_basic_creep_models.h"
#include "custom_constitutive/small_strains/explicit/models/mu_damage_model.h"

namespace Kratos
{

/// For ConcreteCreepModel without damage
struct NoConcreteDamage
{
    static constexpr std::size_t StateSize = 0;
};

/**
 * @class ConcreteCreepModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Long-term strains of concrete for SmallStrainExplicitLaw: creep, drying creep, shrinkage and thermal strain, with or without damage
 * @details The strain is the sum of
 *
 *     eps = eps_e + eps_basic + eps_drying + (alpha (T - T_ref) - k_ds (C_0 - C) - b_en xi) I
 *     deps_drying = <h_min - h> sig / eta_dc
 *
 * where h_min is the lowest relative humidity of the history, so wetting and drying again does not add strain until h is below it. The basic creep is TBasicCreep.
 *
 * With damage these equations have the effective stress, and sig = (1 - D) sig_ef. The damage depends on eps_e + beta (eps_basic + eps_drying), so with a large stress the creep ends in failure.
 *
 * TEMPERATURE, RELATIVE_HUMIDITY (h, from 0 to 1), WATER_CONTENT (C) and HYDRATION_DEGREE (xi) are nodal historical variables. Without them there are not their effects.
 *
 * Parameters, in addition to the ones of TBasicCreep and TDamage: YOUNG_MODULUS, POISSON_RATIO, and the following ones, which are optional: THERMAL_EXPANSION_COEFFICIENT and REFERENCE_TEMPERATURE;
 * ACTIVATION_TEMPERATURE (Q / R, in kelvin. It needs absolute temperatures); DRYING_CREEP_VISCOSITY (eta_dc) and INITIAL_RELATIVE_HUMIDITY (1 by default); DRYING_SHRINKAGE_COEFFICIENT (k_ds) and INITIAL_WATER_CONTENT (C_0);
 * AUTOGENOUS_SHRINKAGE_COEFFICIENT (b_en); CREEP_DAMAGE_COUPLING (beta, 0 by default). YOUNG_MODULUS must not change with time, because the elastic strain is not integrated in rate form.
 *
 * References: the ones of TBasicCreep, and Z.P. Bazant, J.C. Chern, Concrete creep at variable humidity: constitutive law and mechanism, Mater. Struct. 18, 1985, for the drying creep.
 *
 * @tparam TBasicCreep KelvinChainCreep or BurgersCreep
 * @tparam TDamage A model derived from IsotropicDamageModel, or NoConcreteDamage
 */
template<class TBasicCreep, class TDamage = NoConcreteDamage>
class ConcreteCreepModel
{
public:
    static constexpr bool HasDamage = TDamage::StateSize > 0;

    /// State of the basic creep, strain of the drying creep (as a tensor), 1 - h_min and state of the damage
    static constexpr std::size_t StateSize = TBasicCreep::StateSize + 7 + TDamage::StateSize;

    using StateType = std::array<double, StateSize>;

    ConcreteCreepModel(ConstitutiveLaw::Parameters& rValues, const double CharacteristicLength)
        : mBasicCreep(rValues),
          mDamage(CreateDamage(rValues, CharacteristicLength))
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CalculateElasticModuli(rValues, mBulkModulus, mShearModulus);
        const Properties& r_properties = rValues.GetMaterialProperties();

        mInitialHumidityDrop = 1.0 - Utilities::GetParameter(INITIAL_RELATIVE_HUMIDITY, rValues, 1.0);
        mStep.Humidity = GetField(RELATIVE_HUMIDITY, rValues, 1.0 - mInitialHumidityDrop);
        KRATOS_ERROR_IF_NOT(mStep.Humidity >= 0.0 && mStep.Humidity <= 1.0 + 1.0e-6) << "RELATIVE_HUMIDITY is " << mStep.Humidity << ", and it must be between 0 and 1." << std::endl;
        mDryingFluidity = Utilities::HasParameter(DRYING_CREEP_VISCOSITY, r_properties) ? 1.0 / Utilities::GetParameter(DRYING_CREEP_VISCOSITY, rValues) : 0.0;
        mCoupling = Utilities::GetParameter(CREEP_DAMAGE_COUPLING, rValues, 0.0);

        const double reference_temperature = Utilities::GetParameter(REFERENCE_TEMPERATURE, rValues, 0.0);
        const double temperature = r_properties.Has(REFERENCE_TEMPERATURE) ? GetField(TEMPERATURE, rValues, reference_temperature) : reference_temperature;
        if (Utilities::HasParameter(ACTIVATION_TEMPERATURE, r_properties)) {
            KRATOS_ERROR_IF_NOT(temperature > 0.0) << "ACTIVATION_TEMPERATURE needs absolute temperatures." << std::endl;
            mStep.TemperatureFactor = std::exp(Utilities::GetParameter(ACTIVATION_TEMPERATURE, rValues) * (1.0 / temperature - 1.0 / reference_temperature));
        }

        mFreeStrain = Utilities::GetParameter(THERMAL_EXPANSION_COEFFICIENT, rValues, 0.0) * (temperature - reference_temperature);
        if (Utilities::HasParameter(DRYING_SHRINKAGE_COEFFICIENT, r_properties)) {
            const double initial_content = Utilities::GetParameter(INITIAL_WATER_CONTENT, rValues);
            mFreeStrain -= Utilities::GetParameter(DRYING_SHRINKAGE_COEFFICIENT, rValues) * (initial_content - GetField(WATER_CONTENT, rValues, initial_content));
        }
        mFreeStrain -= Utilities::GetParameter(AUTOGENOUS_SHRINKAGE_COEFFICIENT, rValues, 0.0) * GetField(HYDRATION_DEGREE, rValues, 0.0);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckElasticModuli(rMaterialProperties);
        TBasicCreep::Check(rMaterialProperties);
        if constexpr (HasDamage) TDamage::Check(rMaterialProperties);
        if (Utilities::HasParameter(DRYING_CREEP_VISCOSITY, rMaterialProperties)) Utilities::CheckPositive(DRYING_CREEP_VISCOSITY, rMaterialProperties);
        if (Utilities::HasParameter(DRYING_SHRINKAGE_COEFFICIENT, rMaterialProperties)) Utilities::CheckPositive(INITIAL_WATER_CONTENT, rMaterialProperties);
        for (const auto* p_variable : {&ACTIVATION_TEMPERATURE, &THERMAL_EXPANSION_COEFFICIENT}) {
            if (Utilities::HasParameter(*p_variable, rMaterialProperties)) Utilities::CheckDefined(REFERENCE_TEMPERATURE, rMaterialProperties);
        }
        if (rMaterialProperties.Has(INITIAL_RELATIVE_HUMIDITY)) {
            KRATOS_ERROR_IF_NOT(rMaterialProperties[INITIAL_RELATIVE_HUMIDITY] > 0.0 && rMaterialProperties[INITIAL_RELATIVE_HUMIDITY] <= 1.0) << "INITIAL_RELATIVE_HUMIDITY must be between 0 and 1." << std::endl;
        }
        if (rMaterialProperties.Has(CREEP_DAMAGE_COUPLING)) {
            KRATOS_ERROR_IF_NOT(rMaterialProperties[CREEP_DAMAGE_COUPLING] >= 0.0 && rMaterialProperties[CREEP_DAMAGE_COUPLING] <= 1.0) << "CREEP_DAMAGE_COUPLING must be between 0 and 1." << std::endl;
        }
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if constexpr (HasDamage) {
            std::array<double, TDamage::StateSize> damage_state;
            std::copy(rState.begin() + DamageBegin, rState.end(), damage_state.begin());
            return TDamage::GetInternalVariable(damage_state, rVariable, rValue);
        }
        return false;
    }

    template<class T>
    void CalculateStress(
        const std::array<T, 6>& rStrain,
        const StateType& rPreviousState,
        const double DeltaTime,
        std::array<T, 6>& rStress,
        std::array<T, StateSize>& rState) const
    {
        // Drying creep
        const double previous_drop = std::max(rPreviousState[DryingBegin + 6], mInitialHumidityDrop);
        const double drop = std::max(previous_drop, 1.0 - mStep.Humidity);
        const double drying = (drop - previous_drop) * mDryingFluidity;
        rState[DryingBegin + 6] = drop;

        std::array<T, 6> strain = VoigtOperations::StrainToStressComponents(rStrain);
        for (std::size_t i = 0; i < 6; ++i) strain[i] -= rPreviousState[DryingBegin + i] + (i < 3 ? mFreeStrain : 0.0);

        ConcreteCreepStep step = mStep;
        step.DeltaTime = DeltaTime;
        step.MeanCompliance = 1.0 / (3.0 * mBulkModulus) + drying;
        step.DeviatoricCompliance = 1.0 / (2.0 * mShearModulus) + drying;
        typename TBasicCreep::StateType previous_creep_state;
        std::copy(rPreviousState.begin(), rPreviousState.begin() + DryingBegin, previous_creep_state.begin());
        std::array<T, TBasicCreep::StateSize> creep_state;
        mBasicCreep.Solve(strain, step, previous_creep_state, rStress, creep_state);
        std::copy(creep_state.begin(), creep_state.end(), rState.begin());
        for (std::size_t i = 0; i < 6; ++i) rState[DryingBegin + i] = rPreviousState[DryingBegin + i] + drying * rStress[i];

        if constexpr (HasDamage) {
            const auto elastic_strain = CalculateElasticStrain(rStress);
            std::array<T, 6> damage_strain;
            for (std::size_t i = 0; i < 6; ++i) {
                const double factor = i < 3 ? 1.0 : 2.0;
                damage_strain[i] = factor * (elastic_strain[i] + mCoupling * (strain[i] + rPreviousState[DryingBegin + i] - elastic_strain[i]));
            }
            std::array<double, TDamage::StateSize> previous_damage_state;
            std::copy(rPreviousState.begin() + DamageBegin, rPreviousState.end(), previous_damage_state.begin());
            std::array<T, TDamage::StateSize> damage_state;
            std::array<T, 6> unused_stress;
            mDamage.CalculateStress(damage_strain, previous_damage_state, DeltaTime, unused_stress, damage_state);
            std::copy(damage_state.begin(), damage_state.end(), rState.begin() + DamageBegin);
            for (auto& r_component : rStress) r_component *= 1.0 - damage_state[0];
        }
    }

    /// Without the creep of the step
    void CalculateSecantMatrix(const std::array<double, 6>& rStrain, const StateType& rState, std::array<std::array<double, 6>, 6>& rMatrix) const
    {
        for (std::size_t j = 0; j < 6; ++j) {
            std::array<double, 6> strain{};
            strain[j] = 1.0;
            const auto stress = VoigtOperations::ElasticStress(strain, mBulkModulus, mShearModulus);
            for (std::size_t i = 0; i < 6; ++i) rMatrix[i][j] = (1.0 - GetDamage(rState)) * stress[i];
        }
    }

    /// The energy of the elastic strain
    double CalculateStrainEnergy(const std::array<double, 6>& rStress, const StateType& rState) const
    {
        const double damage = GetDamage(rState);
        return damage < 1.0 ? 0.5 * VoigtOperations::StressContraction(rStress, CalculateElasticStrain(rStress)) / (1.0 - damage) : 0.0;
    }

private:
    static constexpr std::size_t DryingBegin = TBasicCreep::StateSize;
    static constexpr std::size_t DamageBegin = DryingBegin + 7;

    TBasicCreep mBasicCreep;
    TDamage mDamage;
    ConcreteCreepStep mStep;
    double mBulkModulus, mShearModulus, mDryingFluidity, mInitialHumidityDrop, mCoupling, mFreeStrain;

    static TDamage CreateDamage(ConstitutiveLaw::Parameters& rValues, const double CharacteristicLength)
    {
        if constexpr (HasDamage) return TDamage(rValues, CharacteristicLength);
        else return TDamage();
    }

    static double GetDamage(const StateType& rState)
    {
        if constexpr (HasDamage) return rState[DamageBegin];
        return 0.0;
    }

    /// As a tensor
    template<class T>
    std::array<T, 6> CalculateElasticStrain(const std::array<T, 6>& rStress) const
    {
        const T mean = VoigtOperations::Trace(rStress) / 3.0;
        std::array<T, 6> strain;
        for (std::size_t i = 0; i < 6; ++i) strain[i] = (i < 3 ? T((rStress[i] - mean) / (2.0 * mShearModulus) + mean / (3.0 * mBulkModulus)) : T(rStress[i] / (2.0 * mShearModulus)));
        return strain;
    }

    /// Value of a nodal variable in the integration point
    static double GetField(const Variable<double>& rVariable, ConstitutiveLaw::Parameters& rValues, const double DefaultValue)
    {
        const auto& r_geometry = rValues.GetElementGeometry();
        if (!r_geometry[0].SolutionStepsDataHas(rVariable)) return DefaultValue;
        const Vector& r_N = rValues.GetShapeFunctionsValues();
        double value = 0.0;
        for (std::size_t i = 0; i < r_geometry.size(); ++i) value += r_N[i] * r_geometry[i].FastGetSolutionStepValue(rVariable);
        return value;
    }
};

} // namespace Kratos
