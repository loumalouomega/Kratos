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

#ifdef KRATOS_USE_MGIS

// System includes
#include <map>
#include <mutex>

// External includes
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MGIS/Behaviour/Integrate.hxx"

// Project includes
#include "includes/kratos_components.h"

// Application includes
#include "custom_constitutive/user_materials/mgis_constitutive_law.h"
#include "custom_utilities/compiled_library_utilities.h"

namespace Kratos
{

namespace MGISConstitutiveLawInternals
{

namespace mb = mgis::behaviour;

constexpr double sqrt_2 = 1.4142135623730950488;

/// Position in the vectors of Kratos of the components of the symmetric tensors of MFront. In 2D there are only the first four ones
constexpr std::array<std::size_t, 6> tensor_components = {0, 1, 2, 3, 5, 4};

/// Row and column of the components of the tensors of MFront. In 2D there are only the first five ones
constexpr std::array<std::array<std::size_t, 2>, 9> full_tensor_components = {{{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 0}, {0, 2}, {2, 0}, {1, 2}, {2, 1}}};

template<UserMaterialHypothesis THypothesis>
constexpr mb::Hypothesis GetHypothesis()
{
    if constexpr (THypothesis == UserMaterialHypothesis::ThreeDimensional) return mb::Hypothesis::TRIDIMENSIONAL;
    else if constexpr (THypothesis == UserMaterialHypothesis::PlaneStrain) return mb::Hypothesis::PLANESTRAIN;
    else if constexpr (THypothesis == UserMaterialHypothesis::PlaneStress) return mb::Hypothesis::PLANESTRESS;
    else return mb::Hypothesis::AXISYMMETRICAL;
}

mb::Behaviour LoadBehaviour(
    const std::string& rLibrary,
    const std::string& rBehaviour,
    const mb::Hypothesis Hypothesis)
{
    // The library manager of MGIS is not made for several threads
    static std::mutex mutex;
    const std::lock_guard<std::mutex> lock(mutex);
    const std::string library = CompiledLibraryUtilities::FindLibrary(rLibrary);
    if (mb::isStandardFiniteStrainBehaviour(library, rBehaviour)) {
        mb::FiniteStrainBehaviourOptions options;
        options.stress_measure = mb::FiniteStrainBehaviourOptions::PK2;
        options.tangent_operator = mb::FiniteStrainBehaviourOptions::DS_DEGL;
        return mb::load(options, library, rBehaviour, Hypothesis);
    }
    return mb::load(library, rBehaviour, Hypothesis);
}

using ParametersType = std::map<std::string, double>;

/**
 * @brief Gives the parameters to a library
 * @details They are global variables of the library, so all the materials with the same behaviour must have the same values, given or by
 * default. The materials that do not exist any more do not count.
 * @return All the parameters. The material must keep them while it exists
 */
std::shared_ptr<const ParametersType> SetBehaviourParameters(
    const mb::Behaviour& rBehaviour,
    const Kratos::Parameters Values)
{
    ParametersType parameters;
    for (const auto& r_name : rBehaviour.params) parameters[r_name] = mb::getParameterDefaultValue<double>(rBehaviour, r_name);
    for (const auto& r_name : rBehaviour.iparams) parameters[r_name] = mb::getParameterDefaultValue<int>(rBehaviour, r_name);
    for (const auto& r_name : rBehaviour.usparams) parameters[r_name] = mb::getParameterDefaultValue<unsigned short>(rBehaviour, r_name);
    for (auto it = Values.begin(); it != Values.end(); ++it) {
        KRATOS_ERROR_IF(parameters.find(it.name()) == parameters.end()) << "The behaviour " << rBehaviour.behaviour << " does not have the parameter \""
            << it.name() << "\". It has: " << rBehaviour.params << rBehaviour.iparams << rBehaviour.usparams << std::endl;
        parameters[it.name()] = it->GetDouble();
    }

    static std::mutex mutex;
    static std::map<std::string, std::vector<std::weak_ptr<const ParametersType>>> materials;
    const std::lock_guard<std::mutex> lock(mutex);
    auto& r_materials = materials[rBehaviour.library + "|" + rBehaviour.behaviour];
    r_materials.erase(std::remove_if(r_materials.begin(), r_materials.end(), [](const auto& rpMaterial) { return rpMaterial.expired(); }), r_materials.end());
    for (const auto& r_material : r_materials) {
        const auto p_other = r_material.lock();
        if (!p_other) continue;
        for (const auto& [r_name, value] : *p_other) {
            const auto it = parameters.find(r_name); // Each modelling hypothesis can have its own parameters
            KRATOS_ERROR_IF(it != parameters.end() && it->second != value) << "The parameters of a library are common to all the materials. \"" << r_name << "\" of "
                << rBehaviour.behaviour << " is " << value << " in other material, and can not be " << it->second << ". Use a material property or other copy of the library." << std::endl;
        }
    }
    for (const auto& r_name : rBehaviour.params) mb::setParameter(rBehaviour, r_name, parameters[r_name]);
    for (const auto& r_name : rBehaviour.iparams) mb::setParameter(rBehaviour, r_name, static_cast<int>(parameters[r_name]));
    for (const auto& r_name : rBehaviour.usparams) mb::setParameter(rBehaviour, r_name, static_cast<unsigned short>(parameters[r_name]));

    const auto p_parameters = std::make_shared<const ParametersType>(std::move(parameters));
    r_materials.push_back(p_parameters);
    return p_parameters;
}

/// Names and sizes of the variables
Kratos::Parameters DescribeVariables(
    const std::vector<mb::Variable>& rVariables,
    const mb::Hypothesis Hypothesis)
{
    Kratos::Parameters result("[]");
    for (const auto& r_variable : rVariables) {
        Kratos::Parameters item("{}");
        item.AddString("name", r_variable.name);
        item.AddString("type", mb::getVariableTypeAsString(r_variable));
        item.AddInt("size", static_cast<int>(mb::getVariableSize(r_variable, Hypothesis)));
        result.Append(item);
    }
    return result;
}

} // namespace MGISConstitutiveLawInternals

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
struct MGISConstitutiveLaw<THypothesis>::Material
{
    /// Internal variable with the name of a variable of Kratos
    template<class TDataType>
    struct Output
    {
        const Variable<TDataType>* pVariable;
        std::size_t Offset;
        std::size_t Size;
        double ShearFactor;
    };

    mgis::behaviour::Behaviour Behaviour;
    std::string Settings;
    bool IsFiniteStrain = false;
    std::size_t TangentSize = 0;
    std::vector<typename BaseType::Field> MaterialProperties;
    std::shared_ptr<const MGISConstitutiveLawInternals::ParametersType> pParameters;
    std::vector<double> InitialState;
    std::vector<Output<double>> ScalarOutputs;
    std::vector<Output<Vector>> TensorOutputs;

    /// Data that must be the same one after a restart
    std::string GetLayout() const
    {
        std::stringstream layout;
        layout << Behaviour.behaviour << "|" << MGISConstitutiveLawInternals::DescribeVariables(Behaviour.isvs, Behaviour.hypothesis).WriteJsonString()
            << MGISConstitutiveLawInternals::DescribeVariables(Behaviour.mps, Behaviour.hypothesis).WriteJsonString()
            << MGISConstitutiveLawInternals::DescribeVariables(Behaviour.esvs, Behaviour.hypothesis).WriteJsonString();
        return layout.str();
    }
};

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
ConstitutiveLaw::Pointer MGISConstitutiveLaw<THypothesis>::Clone() const
{
    return Kratos::make_shared<MGISConstitutiveLaw>(*this);
}

template<UserMaterialHypothesis THypothesis>
ConstitutiveLaw::Pointer MGISConstitutiveLaw<THypothesis>::Create(Kratos::Parameters NewParameters) const
{
    auto p_law = Kratos::make_shared<MGISConstitutiveLaw>();
    p_law->Configure(NewParameters);
    return p_law;
}

template<UserMaterialHypothesis THypothesis>
ConstitutiveLaw::Pointer MGISConstitutiveLaw<THypothesis>::Create(
    Kratos::Parameters NewParameters,
    const Properties& rProperties) const
{
    return Create(NewParameters);
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
Kratos::Parameters MGISConstitutiveLaw<THypothesis>::GetDefaultParameters()
{
    return Kratos::Parameters(R"({
        "name"                     : "",
        "library"                  : "",
        "behaviour"                : "",
        "material_properties"      : {},
        "parameters"               : {},
        "external_state_variables" : {},
        "initial_state_variables"  : {},
        "output_variables"         : {}
    })");
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
void MGISConstitutiveLaw<THypothesis>::Configure(Kratos::Parameters Settings)
{
    KRATOS_TRY

    namespace Internals = MGISConstitutiveLawInternals;
    namespace mb = mgis::behaviour;

    Kratos::Parameters settings = Settings.Clone();
    settings.ValidateAndAssignDefaults(GetDefaultParameters());
    KRATOS_ERROR_IF(settings["library"].GetString().empty() || settings["behaviour"].GetString().empty())
        << "The MGIS law needs the settings \"library\" and \"behaviour\"." << std::endl;

    auto p_material = std::make_shared<Material>();
    p_material->Behaviour = Internals::LoadBehaviour(settings["library"].GetString(), settings["behaviour"].GetString(), Internals::GetHypothesis<THypothesis>());
    p_material->Settings = settings.WriteJsonString();
    const auto& r_behaviour = p_material->Behaviour;
    const std::string error_start = "The behaviour " + r_behaviour.behaviour;

    p_material->IsFiniteStrain = r_behaviour.btype == mb::Behaviour::STANDARDFINITESTRAINBEHAVIOUR;
    KRATOS_ERROR_IF_NOT(p_material->IsFiniteStrain || r_behaviour.btype == mb::Behaviour::STANDARDSTRAINBASEDBEHAVIOUR)
        << error_start << " is not a small strain or a finite strain one." << std::endl;
    KRATOS_ERROR_IF(p_material->IsFiniteStrain && r_behaviour.kinematic != mb::Behaviour::FINITESTRAINKINEMATIC_F_CAUCHY)
        << error_start << " does not use the deformation gradient." << std::endl;
    p_material->TangentSize = mb::getTangentOperatorArraySize(r_behaviour);

    mpMaterial.reset(); // Its parameters are replaced
    p_material->pParameters = Internals::SetBehaviourParameters(r_behaviour, settings["parameters"]);

    // Finds the value of the scalar inputs of the behaviour
    const auto read_fields = [&](const std::string& rSetting, const std::vector<mb::Variable>& rVariables, const std::map<std::string, std::string>& rDefaults) {
        const Kratos::Parameters values = settings[rSetting];
        for (auto it = values.begin(); it != values.end(); ++it) {
            KRATOS_ERROR_IF_NOT(mb::contains(rVariables, it.name())) << error_start << " does not have \"" << it.name() << "\", given in \"" << rSetting
                << "\". It has: " << Internals::DescribeVariables(rVariables, r_behaviour.hypothesis).PrettyPrintJsonString() << std::endl;
        }
        std::vector<typename BaseType::Field> fields;
        for (const auto& r_variable : rVariables) {
            KRATOS_ERROR_IF(r_variable.type != mb::Variable::SCALAR) << "\"" << r_variable.name << "\" of " << r_behaviour.behaviour << " is not a scalar, and can not be given." << std::endl;
            if (values.Has(r_variable.name)) {
                fields.push_back(BaseType::ReadField(r_variable.name, values[r_variable.name]));
                continue;
            }
            const auto it_default = rDefaults.find(r_variable.name);
            const std::string name = it_default == rDefaults.end() ? r_variable.name : it_default->second;
            KRATOS_ERROR_IF_NOT(KratosComponents<Variable<double>>::Has(name)) << error_start << " needs \"" << r_variable.name
                << "\". Give it in \"" << rSetting << "\" with a number or with the name of a variable." << std::endl;
            fields.push_back({r_variable.name, &KratosComponents<Variable<double>>::Get(name), 0.0});
        }
        return fields;
    };
    p_material->MaterialProperties = read_fields("material_properties", r_behaviour.mps, {
        {"YoungModulus", "YOUNG_MODULUS"}, {"PoissonRatio", "POISSON_RATIO"}, {"MassDensity", "DENSITY"}, {"ShearModulus", "SHEAR_MODULUS"},
        {"BulkModulus", "BULK_MODULUS"}, {"ThermalExpansion", "THERMAL_EXPANSION_COEFFICIENT"}, {"YieldStrength", "YIELD_STRESS"}});
    this->mFields = read_fields("external_state_variables", r_behaviour.esvs, {{"Temperature", "TEMPERATURE"}});
    for (auto& r_field : this->mFields) {
        if (r_field.Name == "Temperature" && r_field.pVariable) r_field.Value = 293.15;
    }

    // Internal variables
    p_material->InitialState.assign(mb::getArraySize(r_behaviour.isvs, r_behaviour.hypothesis), 0.0);
    const auto check_state_variable = [&](const std::string& rName) {
        KRATOS_ERROR_IF_NOT(mb::contains(r_behaviour.isvs, rName)) << error_start << " does not have the internal variable \"" << rName << "\". It has: "
            << Internals::DescribeVariables(r_behaviour.isvs, r_behaviour.hypothesis).PrettyPrintJsonString() << std::endl;
    };
    const Kratos::Parameters initial_values = settings["initial_state_variables"];
    for (auto it = initial_values.begin(); it != initial_values.end(); ++it) {
        check_state_variable(it.name());
        const std::size_t offset = mb::getVariableOffset(r_behaviour.isvs, it.name(), r_behaviour.hypothesis);
        const std::size_t size = mb::getVariableSize(mb::getVariable(r_behaviour.isvs, it.name()), r_behaviour.hypothesis);
        const Vector values = it->IsNumber() ? Vector(1, it->GetDouble()) : it->GetVector();
        KRATOS_ERROR_IF(values.size() != size) << "\"" << it.name() << "\" has " << size << " components, and " << values.size() << " are given." << std::endl;
        std::copy(values.begin(), values.end(), p_material->InitialState.begin() + offset);
    }
    const Kratos::Parameters outputs = settings["output_variables"];
    for (auto it = outputs.begin(); it != outputs.end(); ++it) {
        const std::string name = it->GetString();
        check_state_variable(name);
        const std::size_t offset = mb::getVariableOffset(r_behaviour.isvs, name, r_behaviour.hypothesis);
        const auto& r_variable = mb::getVariable(r_behaviour.isvs, name);
        const std::size_t size = mb::getVariableSize(r_variable, r_behaviour.hypothesis);
        if (r_variable.type == mb::Variable::SCALAR) {
            KRATOS_ERROR_IF_NOT(KratosComponents<Variable<double>>::Has(it.name())) << "\"" << it.name() << "\" is not a scalar variable, as \"" << name << "\"." << std::endl;
            p_material->ScalarOutputs.push_back({&KratosComponents<Variable<double>>::Get(it.name()), offset, size, 1.0});
        } else {
            KRATOS_ERROR_IF_NOT(r_variable.type == mb::Variable::STENSOR && KratosComponents<Variable<Vector>>::Has(it.name()))
                << "\"" << name << "\" must be a scalar or a symmetric tensor, and then \"" << it.name() << "\" must be a vector variable." << std::endl;
            const double shear_factor = it.name().find("STRESS") == std::string::npos ? Internals::sqrt_2 : 1.0 / Internals::sqrt_2;
            p_material->TensorOutputs.push_back({&KratosComponents<Variable<Vector>>::Get(it.name()), offset, size, shear_factor});
        }
    }
    mpMaterial = p_material;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
Kratos::Parameters MGISConstitutiveLaw<THypothesis>::GetBehaviourInformation(
    const std::string& rLibrary,
    const std::string& rBehaviour)
{
    KRATOS_TRY

    namespace Internals = MGISConstitutiveLawInternals;
    const auto behaviour = Internals::LoadBehaviour(rLibrary, rBehaviour, Internals::GetHypothesis<THypothesis>());
    Kratos::Parameters result("{}");
    result.AddString("behaviour", behaviour.behaviour);
    result.AddString("hypothesis", mgis::behaviour::toString(behaviour.hypothesis));
    result.AddString("source", behaviour.source);
    result.AddString("tfel_version", behaviour.tfel_version);
    result.AddBool("is_finite_strain", behaviour.btype == mgis::behaviour::Behaviour::STANDARDFINITESTRAINBEHAVIOUR);
    result.AddBool("is_orthotropic", behaviour.symmetry == mgis::behaviour::Behaviour::ORTHOTROPIC);
    result.AddValue("material_properties", Internals::DescribeVariables(behaviour.mps, behaviour.hypothesis));
    result.AddValue("internal_state_variables", Internals::DescribeVariables(behaviour.isvs, behaviour.hypothesis));
    result.AddValue("external_state_variables", Internals::DescribeVariables(behaviour.esvs, behaviour.hypothesis));
    Kratos::Parameters parameters("{}");
    for (const auto& r_name : behaviour.params) parameters.AddDouble(r_name, mgis::behaviour::getParameterDefaultValue<double>(behaviour, r_name));
    for (const auto& r_name : behaviour.iparams) parameters.AddInt(r_name, mgis::behaviour::getParameterDefaultValue<int>(behaviour, r_name));
    for (const auto& r_name : behaviour.usparams) parameters.AddInt(r_name, mgis::behaviour::getParameterDefaultValue<unsigned short>(behaviour, r_name));
    result.AddValue("parameters", parameters);
    return result;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
bool MGISConstitutiveLaw<THypothesis>::IsFiniteStrain() const
{
    return mpMaterial && mpMaterial->IsFiniteStrain;
}

template<UserMaterialHypothesis THypothesis>
std::vector<double> MGISConstitutiveLaw<THypothesis>::GetInitialState() const
{
    return mpMaterial ? mpMaterial->InitialState : std::vector<double>();
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
int MGISConstitutiveLaw<THypothesis>::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const int check = BaseType::Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
    if (check != 0) return check;
    for (const auto& r_property : mpMaterial->MaterialProperties) {
        KRATOS_ERROR_IF(r_property.pVariable && !rMaterialProperties.Has(*r_property.pVariable) && !rMaterialProperties.HasAccessor(*r_property.pVariable))
            << r_property.pVariable->Name() << ", for \"" << r_property.Name << "\" of the behaviour " << mpMaterial->Behaviour.behaviour << ", is not defined in the material." << std::endl;
    }
    return 0;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
bool MGISConstitutiveLaw<THypothesis>::Integrate(
    ConstitutiveLaw::Parameters& rValues,
    StepData& rData) const
{
    namespace Internals = MGISConstitutiveLawInternals;
    constexpr std::size_t size = THypothesis == UserMaterialHypothesis::ThreeDimensional ? 6 : 4;
    constexpr std::size_t full_size = THypothesis == UserMaterialHypothesis::ThreeDimensional ? 9 : 5;
    const Material& r_material = *mpMaterial;

    // Gradients and forces
    std::array<double, full_size> previous_gradients{}, gradients{};
    std::array<double, size> previous_forces, forces{};
    for (std::size_t i = 0; i < size; ++i) {
        previous_forces[i] = (i < 3 ? 1.0 : Internals::sqrt_2) * rData.PreviousStress[Internals::tensor_components[i]];
    }
    if (r_material.IsFiniteStrain) {
        for (std::size_t i = 0; i < full_size; ++i) {
            const auto [row, column] = Internals::full_tensor_components[i];
            previous_gradients[i] = rData.PreviousDeformationGradient(row, column);
            gradients[i] = rData.DeformationGradient(row, column);
        }
    } else {
        for (std::size_t i = 0; i < size; ++i) {
            const double factor = i < 3 ? 1.0 : 1.0 / Internals::sqrt_2;
            previous_gradients[i] = factor * rData.PreviousStrain[Internals::tensor_components[i]];
            gradients[i] = factor * rData.Strain[Internals::tensor_components[i]];
        }
    }

    const Properties& r_properties = rValues.GetMaterialProperties();
    std::vector<double> material_properties;
    material_properties.reserve(r_material.MaterialProperties.size() + 1);
    for (const auto& r_property : r_material.MaterialProperties) {
        material_properties.push_back(r_property.pVariable ? r_properties.GetValue(*r_property.pVariable, rValues.GetElementGeometry(), rValues.GetShapeFunctionsValues(), rValues.GetProcessInfo()) : r_property.Value);
    }
    const double density = r_properties.Has(DENSITY) ? r_properties[DENSITY] : 0.0;

    const std::vector<double> previous_state = rData.State;
    const double previous_stored_energy = rData.StoredEnergy, previous_dissipated_energy = rData.DissipatedEnergy;
    std::vector<double> tangent(std::max<std::size_t>(r_material.TangentSize, 9), 0.0);
    tangent[0] = static_cast<double>(rData.ComputeTangent ? mgis::behaviour::IntegrationType::INTEGRATION_CONSISTENT_TANGENT_OPERATOR : mgis::behaviour::IntegrationType::INTEGRATION_NO_TANGENT_OPERATOR);
    double time_step_factor = 1.0, speed_of_sound = 0.0;
    std::array<char, 512> message{};

    mgis::behaviour::BehaviourDataView view;
    view.error_message = message.data();
    view.dt = rData.DeltaTime;
    view.K = tangent.data();
    view.rdt = &time_step_factor;
    view.speed_of_sound = &speed_of_sound;
    view.s0.gradients = previous_gradients.data();
    view.s0.thermodynamic_forces = previous_forces.data();
    view.s0.mass_density = &density;
    view.s0.material_properties = material_properties.data();
    view.s0.internal_state_variables = previous_state.data();
    view.s0.stored_energy = &previous_stored_energy;
    view.s0.dissipated_energy = &previous_dissipated_energy;
    view.s0.external_state_variables = rData.pPreviousFields->data();
    view.s1.gradients = gradients.data();
    view.s1.thermodynamic_forces = forces.data();
    view.s1.mass_density = &density;
    view.s1.material_properties = material_properties.data();
    view.s1.internal_state_variables = rData.State.data();
    view.s1.stored_energy = &rData.StoredEnergy;
    view.s1.dissipated_energy = &rData.DissipatedEnergy;
    view.s1.external_state_variables = rData.pFields->data();

    // The value 0 means that the result is not reliable
    if (mgis::behaviour::integrate(view, r_material.Behaviour) != 1) {
        message.back() = '\0';
        rData.Message = r_material.Behaviour.behaviour + ": " + (message[0] == '\0' ? "the behaviour has not converged." : message.data());
        return false;
    }

    rData.Stress.fill(0.0);
    for (auto& r_row : rData.Tangent) r_row.fill(0.0);
    for (std::size_t i = 0; i < size; ++i) {
        const double factor = i < 3 ? 1.0 : 1.0 / Internals::sqrt_2;
        rData.Stress[Internals::tensor_components[i]] = factor * forces[i];
        if (!rData.ComputeTangent) continue;
        for (std::size_t j = 0; j < size; ++j) {
            rData.Tangent[Internals::tensor_components[i]][Internals::tensor_components[j]] = factor * (j < 3 ? 1.0 : 1.0 / Internals::sqrt_2) * tangent[i * size + j];
        }
    }
    return true;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
bool MGISConstitutiveLaw<THypothesis>::GetStateVariable(
    const std::vector<double>& rState,
    const Variable<double>& rVariable,
    double& rValue) const
{
    if (!mpMaterial) return false;
    for (const auto& r_output : mpMaterial->ScalarOutputs) {
        if (*r_output.pVariable != rVariable) continue;
        rValue = rState.empty() ? 0.0 : rState[r_output.Offset];
        return true;
    }
    return false;
}

template<UserMaterialHypothesis THypothesis>
bool MGISConstitutiveLaw<THypothesis>::GetStateVariable(
    const std::vector<double>& rState,
    const Variable<Vector>& rVariable,
    Vector& rValue) const
{
    if (!mpMaterial) return false;
    for (const auto& r_output : mpMaterial->TensorOutputs) {
        if (*r_output.pVariable != rVariable) continue;
        typename BaseType::VoigtVector tensor{};
        for (std::size_t i = 0; i < r_output.Size && !rState.empty(); ++i) {
            tensor[MGISConstitutiveLawInternals::tensor_components[i]] = (i < 3 ? 1.0 : r_output.ShearFactor) * rState[r_output.Offset + i];
        }
        this->SetStress(tensor, rValue);
        return true;
    }
    return false;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
void MGISConstitutiveLaw<THypothesis>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    rSerializer.save("Settings", mpMaterial ? mpMaterial->Settings : std::string());
    rSerializer.save("Layout", mpMaterial ? mpMaterial->GetLayout() : std::string());
    rSerializer.save("Version", mpMaterial ? mpMaterial->Behaviour.tfel_version : std::string());
}

template<UserMaterialHypothesis THypothesis>
void MGISConstitutiveLaw<THypothesis>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    std::string settings, layout, version;
    rSerializer.load("Settings", settings);
    rSerializer.load("Layout", layout);
    rSerializer.load("Version", version);
    if (settings.empty()) return;
    Configure(Kratos::Parameters(settings));
    KRATOS_ERROR_IF(layout != mpMaterial->GetLayout()) << "The behaviour " << mpMaterial->Behaviour.behaviour << " of the library has changed since the file was saved." << std::endl;
    KRATOS_WARNING_IF("MGISConstitutiveLaw", version != mpMaterial->Behaviour.tfel_version) << "The file was saved with a library made with TFEL " << version
        << ", and the present one was made with TFEL " << mpMaterial->Behaviour.tfel_version << "." << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

template class MGISConstitutiveLaw<UserMaterialHypothesis::ThreeDimensional>;
template class MGISConstitutiveLaw<UserMaterialHypothesis::PlaneStrain>;
template class MGISConstitutiveLaw<UserMaterialHypothesis::PlaneStress>;
template class MGISConstitutiveLaw<UserMaterialHypothesis::Axisymmetric>;

} // namespace Kratos

#endif // KRATOS_USE_MGIS
