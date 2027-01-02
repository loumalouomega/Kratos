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

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_constitutive/wrappers/concrete_swelling_law.h"
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

namespace ConcreteSwellingInternals
{

/// The parameters of a reaction
struct Reaction
{
    const Variable<double>& rExpansion;
    const Variable<double>& rCharacteristicTime;
    const Variable<double>& rLatencyTime;
    const Variable<double>& rCharacteristicActivation;
    const Variable<double>& rLatencyActivation;
};

const Reaction AlkaliReaction{AAR_EXPANSION, AAR_CHARACTERISTIC_TIME, AAR_LATENCY_TIME, AAR_CHARACTERISTIC_ACTIVATION, AAR_LATENCY_ACTIVATION};
const Reaction EttringiteReaction{DEF_EXPANSION, DEF_CHARACTERISTIC_TIME, DEF_LATENCY_TIME, DEF_CHARACTERISTIC_ACTIVATION, DEF_LATENCY_ACTIVATION};

double GetOptional(const Variable<double>& rVariable, const Properties& rProperties, const double Default)
{
    return rProperties.Has(rVariable) ? rProperties[rVariable] : Default;
}

/// Value of a nodal variable in the integration point
double GetField(const Variable<double>& rVariable, ConstitutiveLaw::Parameters& rValues, const double Default)
{
    const auto& r_geometry = rValues.GetElementGeometry();
    if (!r_geometry[0].SolutionStepsDataHas(rVariable)) return Default;
    const Vector& r_N = rValues.GetShapeFunctionsValues();
    double value = 0.0;
    for (std::size_t i = 0; i < r_geometry.size(); ++i) value += r_N[i] * r_geometry[i].FastGetSolutionStepValue(rVariable);
    return value;
}

/// Degree at the end of the step. With y = (1 + a x) / (1 - x) the kinetics is dy/dt = y / tc
double AdvanceReaction(
    const Reaction& rReaction,
    const Properties& rProperties,
    const double Degree,
    const double DeltaTime,
    const double Temperature,
    const double LatencyFactor)
{
    double characteristic_time = rProperties[rReaction.rCharacteristicTime];
    double latency_time = GetOptional(rReaction.rLatencyTime, rProperties, 0.0) * LatencyFactor;
    if (rProperties.Has(rReaction.rCharacteristicActivation) || rProperties.Has(rReaction.rLatencyActivation)) {
        KRATOS_ERROR_IF_NOT(Temperature > 0.0) << "The swelling reactions need absolute temperatures. TEMPERATURE is " << Temperature << std::endl;
        const double difference = 1.0 / Temperature - 1.0 / rProperties[REFERENCE_TEMPERATURE];
        characteristic_time *= std::exp(GetOptional(rReaction.rCharacteristicActivation, rProperties, 0.0) * difference);
        latency_time *= std::exp(GetOptional(rReaction.rLatencyActivation, rProperties, 0.0) * difference);
    }
    const double a = std::exp(std::min(latency_time / characteristic_time, 600.0));
    const double decay = std::exp(-DeltaTime / characteristic_time);
    const double remaining = 1.0 - Degree;
    const double advanced = 1.0 + a * Degree;
    return std::clamp((advanced - decay * remaining) / (advanced + a * decay * remaining), Degree, 1.0);
}

bool HasGelPressure(const Properties& rProperties)
{
    return rProperties.Has(GEL_STIFFNESS);
}

bool HasAlkaliReaction(const Properties& rProperties)
{
    return rProperties.Has(AAR_EXPANSION) || HasGelPressure(rProperties);
}

} // namespace ConcreteSwellingInternals

/***********************************************************************************/
/***********************************************************************************/

ConstitutiveLaw::Pointer ConcreteSwellingLaw::Clone() const
{
    return Kratos::make_shared<ConcreteSwellingLaw>(*this);
}

ConstitutiveLaw::Pointer ConcreteSwellingLaw::Create(Kratos::Parameters NewParameters) const
{
    return this->Create(NewParameters, Properties());
}

ConstitutiveLaw::Pointer ConcreteSwellingLaw::Create(
    Kratos::Parameters NewParameters,
    const Properties& rProperties) const
{
    return Kratos::make_shared<ConcreteSwellingLaw>(this->CreateBaseLaw(NewParameters, rProperties));
}

/***********************************************************************************/
/***********************************************************************************/

void ConcreteSwellingLaw::GetLawFeatures(ConstitutiveLaw::Features& rFeatures)
{
    this->BaseLaw().GetLawFeatures(rFeatures);
    // The stress can change the directions of the expansion
    rFeatures.mOptions.Set(ConstitutiveLaw::ISOTROPIC, false);
    rFeatures.mOptions.Set(ConstitutiveLaw::ANISOTROPIC);
}

/***********************************************************************************/
/***********************************************************************************/

void ConcreteSwellingLaw::ResetMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    BaseType::ResetMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    mState = StateType();
    mStepTime.Reset();
}

/***********************************************************************************/
/***********************************************************************************/

ConcreteSwellingLaw::StateType ConcreteSwellingLaw::CalculateState(Parameters& rValues) const
{
    using namespace ConcreteSwellingInternals;

    StateType state = mState;
    const double delta_time = mStepTime.GetDeltaTime(rValues.GetProcessInfo());
    if (delta_time <= 0.0) return state;

    const Properties& r_properties = rValues.GetMaterialProperties();
    const double temperature = GetField(TEMPERATURE, rValues, GetOptional(REFERENCE_TEMPERATURE, r_properties, 0.0));
    const double compression = std::max(-VoigtOperations::Trace(mState.Stress) / 3.0, 0.0);
    const double relative_compression = r_properties.Has(SWELLING_COMPRESSIVE_STRENGTH) ? std::min(compression / r_properties[SWELLING_COMPRESSIVE_STRENGTH], 1.0) : 0.0;
    const double latency_factor = 1.0 + GetOptional(SWELLING_LATENCY_COMPRESSION, r_properties, 0.0) * relative_compression;

    double volume = 0.0;
    if (HasAlkaliReaction(r_properties)) {
        state.AlkaliDegree = AdvanceReaction(AlkaliReaction, r_properties, mState.AlkaliDegree, delta_time, temperature, latency_factor);
        if (!HasGelPressure(r_properties)) {
            const double exponent = GetOptional(AAR_HUMIDITY_EXPONENT, r_properties, 0.0);
            const double humidity_factor = exponent > 0.0 ? std::pow(std::clamp(GetField(RELATIVE_HUMIDITY, rValues, 1.0), 0.0, 1.0), exponent) : 1.0;
            volume += (state.AlkaliDegree - mState.AlkaliDegree) * r_properties[AAR_EXPANSION] * humidity_factor;
        }
    }
    if (r_properties.Has(DEF_EXPANSION)) {
        if (temperature > r_properties[DEF_THRESHOLD_TEMPERATURE]) {
            state.EttringitePotential = 1.0 - (1.0 - mState.EttringitePotential) * std::exp(-delta_time / r_properties[DEF_DISSOLUTION_TIME]);
        } else if (mState.EttringitePotential > 0.0) {
            state.EttringiteDegree = AdvanceReaction(EttringiteReaction, r_properties, mState.EttringiteDegree, delta_time, temperature, latency_factor);
            volume += (state.EttringiteDegree - mState.EttringiteDegree) * mState.EttringitePotential * r_properties[DEF_EXPANSION];
        }
    }
    if (volume == 0.0) return state;

    // Influence of the stress
    std::array<std::array<double, 3>, 3> directions;
    VoigtOperations::PrincipalDirections(mState.Stress, false, directions);
    std::array<ComponentsType, 3> projections;
    std::array<double, 3> stresses{}, weights;
    for (std::size_t i = 0; i < 3; ++i) {
        projections[i] = VoigtOperations::DirectionsProduct(directions, i, i);
        stresses[i] = VoigtOperations::StressContraction(mState.Stress, projections[i]);
    }
    if (relative_compression > 0.0) {
        const double power = std::exp(GetOptional(SWELLING_COMPRESSION_EXPONENT, r_properties, 0.0));
        volume *= 1.0 - power * relative_compression / (1.0 + (power - 1.0) * relative_compression);
    }
    if (r_properties.Has(SWELLING_TENSION_LIMIT)) {
        const double limit = r_properties[SWELLING_TENSION_LIMIT], residual = GetOptional(SWELLING_TENSION_RESIDUAL, r_properties, 0.5);
        volume *= residual + (1.0 - residual) * limit / std::max(*std::max_element(stresses.begin(), stresses.end()), limit);
    }
    // The small number makes the three weights equal if all the directions are blocked
    constexpr double minimum = 1.0e-6;
    double total = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        weights[i] = minimum + (r_properties.Has(SWELLING_BLOCKING_STRESS) ? std::max(1.0 - std::max(-stresses[i], 0.0) / r_properties[SWELLING_BLOCKING_STRESS], 0.0) : 1.0);
        total += weights[i];
    }
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 6; ++j) state.SwellingStrain[j] += volume * weights[i] / total * (j < 3 ? 1.0 : 2.0) * projections[i][j];
    }
    return state;
}

/***********************************************************************************/
/***********************************************************************************/

std::array<double, 2> ConcreteSwellingLaw::CalculateDeterioration(const Properties& rProperties, const StateType& rState)
{
    using ConcreteSwellingInternals::GetOptional;
    const double degree = std::max(rState.AlkaliDegree, rState.EttringitePotential * rState.EttringiteDegree);
    return {1.0 - (1.0 - GetOptional(SWELLING_STIFFNESS_RATIO, rProperties, 1.0)) * degree, 1.0 - (1.0 - GetOptional(SWELLING_STRENGTH_RATIO, rProperties, 1.0)) * degree};
}

/***********************************************************************************/
/***********************************************************************************/

ConcreteSwellingLaw::ComponentsType ConcreteSwellingLaw::CalculateStrain(Parameters& rValues)
{
    Vector& r_strain = rValues.GetStrainVector();
    if (rValues.GetOptions().IsNot(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN)) {
        const Matrix& r_F = rValues.GetDeformationGradientF();
        constexpr std::array<std::array<std::size_t, 2>, 6> indices = {{{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};
        if (r_strain.size() != 6) r_strain.resize(6, false);
        for (std::size_t i = 0; i < 6; ++i) {
            const auto [a, b] = indices[i];
            r_strain[i] = a == b ? r_F(a, a) - 1.0 : r_F(a, b) + r_F(b, a);
        }
    }
    ComponentsType strain;
    std::copy(r_strain.begin(), r_strain.end(), strain.begin());
    return strain;
}

/***********************************************************************************/
/***********************************************************************************/

ConstitutiveLaw::Parameters ConcreteSwellingLaw::CreateBaseParameters(
    Parameters& rValues,
    const StateType& rState,
    BaseData& rData) const
{
    const ComponentsType strain = CalculateStrain(rValues);
    const auto [stiffness_ratio, strength_ratio] = CalculateDeterioration(rValues.GetMaterialProperties(), rState);
    for (std::size_t i = 0; i < 6; ++i) rData.Strain[i] = (strain[i] - rState.SwellingStrain[i]) * stiffness_ratio / strength_ratio;

    Parameters values(rValues);
    values.SetStrainVector(rData.Strain);
    values.SetStressVector(rData.Stress);
    values.SetConstitutiveMatrix(rData.Tangent);
    values.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
    return values;
}

/***********************************************************************************/
/***********************************************************************************/

std::array<double, 2> ConcreteSwellingLaw::CalculateGelPressure(
    Parameters& rValues,
    const double Degree,
    const double VolumetricStrain)
{
    const Properties& r_properties = rValues.GetMaterialProperties();
    if (!ConcreteSwellingInternals::HasGelPressure(r_properties)) return {0.0, 0.0};
    const double stiffness = r_properties[GEL_STIFFNESS], volume = r_properties[GEL_VOLUME], biot_coefficient = r_properties[GEL_BIOT_COEFFICIENT];
    const double space = ConcreteSwellingInternals::GetOptional(GEL_FILLING_DEGREE, r_properties, 0.0) * volume + biot_coefficient * VolumetricStrain;
    const double excess = Degree * volume - std::max(space, 0.0);
    if (excess <= 0.0) return {0.0, 0.0};
    return {stiffness * excess, space > 0.0 ? -stiffness * biot_coefficient : 0.0};
}

/***********************************************************************************/
/***********************************************************************************/

void ConcreteSwellingLaw::InitializeMaterialResponseCauchy(Parameters& rValues)
{
    this->UpdateInitialState();
    if (!this->BaseLaw().RequiresInitializeMaterialResponse()) return;
    BaseData data;
    Parameters values = CreateBaseParameters(rValues, mState, data);
    this->BaseLaw().InitializeMaterialResponse(values, this->BaseLaw().GetStressMeasure());
}

/***********************************************************************************/
/***********************************************************************************/

void ConcreteSwellingLaw::CalculateMaterialResponseCauchy(Parameters& rValues)
{
    KRATOS_TRY

    this->UpdateInitialState();
    const Flags& r_options = rValues.GetOptions();
    const StateType state = CalculateState(rValues);
    BaseData data;
    Parameters values = CreateBaseParameters(rValues, state, data);
    this->BaseLaw().CalculateMaterialResponse(values, this->BaseLaw().GetStressMeasure());

    const auto [stiffness_ratio, strength_ratio] = CalculateDeterioration(rValues.GetMaterialProperties(), state);
    const ComponentsType strain = CalculateStrain(rValues);
    const auto [pressure, derivative] = CalculateGelPressure(rValues, state.AlkaliDegree, strain[0] + strain[1] + strain[2]);
    const double biot_coefficient = pressure > 0.0 ? rValues.GetMaterialProperties()[GEL_BIOT_COEFFICIENT] : 0.0;

    if (r_options.Is(ConstitutiveLaw::COMPUTE_STRESS)) {
        Vector& r_stress = rValues.GetStressVector();
        if (r_stress.size() != 6) r_stress.resize(6, false);
        for (std::size_t i = 0; i < 6; ++i) r_stress[i] = strength_ratio * data.Stress[i] - (i < 3 ? biot_coefficient * pressure : 0.0);
    }
    if (r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR)) {
        Matrix& r_matrix = rValues.GetConstitutiveMatrix();
        if (r_matrix.size1() != 6 || r_matrix.size2() != 6) r_matrix.resize(6, 6, false);
        noalias(r_matrix) = stiffness_ratio * data.Tangent;
        for (std::size_t i = 0; i < 3; ++i) for (std::size_t j = 0; j < 3; ++j) r_matrix(i, j) -= biot_coefficient * derivative;
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ConcreteSwellingLaw::FinalizeMaterialResponseCauchy(Parameters& rValues)
{
    KRATOS_TRY

    // The stress at the end of the step, before the base law changes its history
    Vector stress(6);
    Parameters values(rValues);
    values.SetStressVector(stress);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, false);
    CalculateMaterialResponseCauchy(values);

    StateType state = CalculateState(rValues);
    const ComponentsType strain = CalculateStrain(rValues);
    state.GelPressure = CalculateGelPressure(rValues, state.AlkaliDegree, strain[0] + strain[1] + strain[2])[0];
    std::copy(stress.begin(), stress.end(), state.Stress.begin());

    if (this->BaseLaw().RequiresFinalizeMaterialResponse()) {
        BaseData data;
        Parameters base_values = CreateBaseParameters(rValues, state, data);
        this->BaseLaw().FinalizeMaterialResponse(base_values, this->BaseLaw().GetStressMeasure());
    }
    mState = state;
    mStepTime.Finish(rValues.GetProcessInfo());

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

bool ConcreteSwellingLaw::Has(const Variable<double>& rVariable)
{
    return rVariable == AAR_REACTION_DEGREE || rVariable == DEF_REACTION_DEGREE || rVariable == DEF_POTENTIAL || rVariable == GEL_PRESSURE || BaseType::Has(rVariable);
}

bool ConcreteSwellingLaw::Has(const Variable<Vector>& rVariable)
{
    return rVariable == SWELLING_STRAIN || BaseType::Has(rVariable);
}

double& ConcreteSwellingLaw::GetValue(const Variable<double>& rVariable, double& rValue)
{
    if (rVariable == AAR_REACTION_DEGREE) rValue = mState.AlkaliDegree;
    else if (rVariable == DEF_REACTION_DEGREE) rValue = mState.EttringiteDegree;
    else if (rVariable == DEF_POTENTIAL) rValue = mState.EttringitePotential;
    else if (rVariable == GEL_PRESSURE) rValue = mState.GelPressure;
    else BaseType::GetValue(rVariable, rValue);
    return rValue;
}

Vector& ConcreteSwellingLaw::GetValue(const Variable<Vector>& rVariable, Vector& rValue)
{
    if (rVariable != SWELLING_STRAIN) return BaseType::GetValue(rVariable, rValue);
    if (rValue.size() != 6) rValue.resize(6, false);
    std::copy(mState.SwellingStrain.begin(), mState.SwellingStrain.end(), rValue.begin());
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

double& ConcreteSwellingLaw::CalculateValue(Parameters& rValues, const Variable<double>& rVariable, double& rValue)
{
    if (rVariable == AAR_REACTION_DEGREE || rVariable == DEF_REACTION_DEGREE || rVariable == DEF_POTENTIAL || rVariable == GEL_PRESSURE) return GetValue(rVariable, rValue);
    const StateType state = CalculateState(rValues);
    BaseData data;
    Parameters values = CreateBaseParameters(rValues, state, data);
    this->BaseLaw().CalculateValue(values, rVariable, rValue);
    if (rVariable == STRAIN_ENERGY) {
        const auto [stiffness_ratio, strength_ratio] = CalculateDeterioration(rValues.GetMaterialProperties(), state);
        rValue *= strength_ratio * strength_ratio / stiffness_ratio;
    }
    return rValue;
}

Vector& ConcreteSwellingLaw::CalculateValue(Parameters& rValues, const Variable<Vector>& rVariable, Vector& rValue)
{
    if (rVariable == SWELLING_STRAIN) return GetValue(rVariable, rValue);
    BaseData data;
    Parameters values = CreateBaseParameters(rValues, CalculateState(rValues), data);
    return this->BaseLaw().CalculateValue(values, rVariable, rValue);
}

Matrix& ConcreteSwellingLaw::CalculateValue(Parameters& rValues, const Variable<Matrix>& rVariable, Matrix& rValue)
{
    BaseData data;
    Parameters values = CreateBaseParameters(rValues, CalculateState(rValues), data);
    return this->BaseLaw().CalculateValue(values, rVariable, rValue);
}

/***********************************************************************************/
/***********************************************************************************/

int ConcreteSwellingLaw::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    using namespace ConcreteSwellingInternals;
    namespace Utilities = ImplicitModelUtilities;

    const int check = BaseType::Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
    const bool has_gel = HasGelPressure(rMaterialProperties), has_ettringite = rMaterialProperties.Has(DEF_EXPANSION);
    KRATOS_ERROR_IF(!HasAlkaliReaction(rMaterialProperties) && !has_ettringite) << "ConcreteSwelling3DLaw needs AAR_EXPANSION, GEL_STIFFNESS or DEF_EXPANSION." << std::endl;
    KRATOS_ERROR_IF(has_gel && rMaterialProperties.Has(AAR_EXPANSION)) << "AAR_EXPANSION and GEL_STIFFNESS are two options for the same reaction. Define only one." << std::endl;
    if (has_gel) {
        for (const auto* p_variable : {&GEL_STIFFNESS, &GEL_VOLUME, &GEL_BIOT_COEFFICIENT}) Utilities::CheckPositive(*p_variable, rMaterialProperties);
    }
    for (const auto* p_reaction : {&AlkaliReaction, &EttringiteReaction}) {
        if (p_reaction == &AlkaliReaction ? !HasAlkaliReaction(rMaterialProperties) : !has_ettringite) continue;
        if (rMaterialProperties.Has(p_reaction->rExpansion)) Utilities::CheckNotNegative(p_reaction->rExpansion, rMaterialProperties);
        Utilities::CheckPositive(p_reaction->rCharacteristicTime, rMaterialProperties);
        if (rMaterialProperties.Has(p_reaction->rLatencyTime)) Utilities::CheckNotNegative(p_reaction->rLatencyTime, rMaterialProperties);
        if (rMaterialProperties.Has(p_reaction->rCharacteristicActivation) || rMaterialProperties.Has(p_reaction->rLatencyActivation)) Utilities::CheckPositive(REFERENCE_TEMPERATURE, rMaterialProperties);
    }
    if (has_ettringite) {
        Utilities::CheckPositive(DEF_THRESHOLD_TEMPERATURE, rMaterialProperties);
        Utilities::CheckPositive(DEF_DISSOLUTION_TIME, rMaterialProperties);
        KRATOS_ERROR_IF_NOT(rElementGeometry[0].SolutionStepsDataHas(TEMPERATURE)) << "The delayed ettringite needs the nodal variable TEMPERATURE." << std::endl;
    }
    for (const auto* p_variable : {&SWELLING_BLOCKING_STRESS, &SWELLING_COMPRESSIVE_STRENGTH, &SWELLING_TENSION_LIMIT}) {
        if (rMaterialProperties.Has(*p_variable)) Utilities::CheckPositive(*p_variable, rMaterialProperties);
    }
    for (const auto* p_variable : {&SWELLING_STIFFNESS_RATIO, &SWELLING_STRENGTH_RATIO}) {
        KRATOS_ERROR_IF(rMaterialProperties.Has(*p_variable) && !(rMaterialProperties[*p_variable] > 0.0 && rMaterialProperties[*p_variable] <= 1.0)) << p_variable->Name() << " must be greater than 0, and 1 or less." << std::endl;
    }
    if (rMaterialProperties.Has(SWELLING_COMPRESSION_EXPONENT) || rMaterialProperties.Has(SWELLING_LATENCY_COMPRESSION)) Utilities::CheckDefined(SWELLING_COMPRESSIVE_STRENGTH, rMaterialProperties);
    return check;
}

/***********************************************************************************/
/***********************************************************************************/

void ConcreteSwellingLaw::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    Vector state(16);
    state[0] = mState.AlkaliDegree;
    state[1] = mState.EttringiteDegree;
    state[2] = mState.EttringitePotential;
    state[3] = mState.GelPressure;
    std::copy(mState.SwellingStrain.begin(), mState.SwellingStrain.end(), state.begin() + 4);
    std::copy(mState.Stress.begin(), mState.Stress.end(), state.begin() + 10);
    rSerializer.save("State", state);
    rSerializer.save("StepTime", mStepTime);
}

void ConcreteSwellingLaw::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    Vector state;
    rSerializer.load("State", state);
    mState.AlkaliDegree = state[0];
    mState.EttringiteDegree = state[1];
    mState.EttringitePotential = state[2];
    mState.GelPressure = state[3];
    std::copy(state.begin() + 4, state.begin() + 10, mState.SwellingStrain.begin());
    std::copy(state.begin() + 10, state.end(), mState.Stress.begin());
    rSerializer.load("StepTime", mStepTime);
}

} // namespace Kratos
