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
#include <limits>

// Project includes
#include "utilities/math_utils.h"

// Application includes
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_constitutive/user_materials/umat_constitutive_law.h"
#include "custom_utilities/compiled_library_utilities.h"

namespace Kratos
{

template<UserMaterialHypothesis THypothesis>
ConstitutiveLaw::Pointer UmatConstitutiveLaw<THypothesis>::Clone() const
{
    return Kratos::make_shared<UmatConstitutiveLaw>(*this);
}

template<UserMaterialHypothesis THypothesis>
ConstitutiveLaw::Pointer UmatConstitutiveLaw<THypothesis>::Create(Kratos::Parameters NewParameters) const
{
    auto p_law = Kratos::make_shared<UmatConstitutiveLaw>();
    p_law->Configure(NewParameters);
    return p_law;
}

template<UserMaterialHypothesis THypothesis>
ConstitutiveLaw::Pointer UmatConstitutiveLaw<THypothesis>::Create(
    Kratos::Parameters NewParameters,
    const Properties& rProperties) const
{
    return Create(NewParameters);
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
Kratos::Parameters UmatConstitutiveLaw<THypothesis>::GetDefaultParameters()
{
    return Kratos::Parameters(R"({
        "name"                      : "",
        "library"                   : "",
        "function"                  : "umat",
        "material_name"             : "MATERIAL",
        "properties"                : [],
        "number_of_state_variables" : 0,
        "initial_state_variables"   : [],
        "finite_strain"             : false,
        "temperature"               : "TEMPERATURE",
        "predefined_fields"         : []
    })");
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
void UmatConstitutiveLaw<THypothesis>::Configure(Kratos::Parameters Settings)
{
    KRATOS_TRY

    Kratos::Parameters settings = Settings.Clone();
    const auto defaults = GetDefaultParameters();
    if (settings.Has("temperature") && !settings["temperature"].IsString()) { // It can also be a number
        const Kratos::Parameters temperature = settings["temperature"].Clone();
        settings.RemoveValue("temperature");
        settings.ValidateAndAssignDefaults(defaults);
        settings.RemoveValue("temperature");
        settings.AddValue("temperature", temperature);
    } else {
        settings.ValidateAndAssignDefaults(defaults);
    }
    KRATOS_ERROR_IF(settings["library"].GetString().empty()) << "The setting \"library\" of the UMAT law is missing." << std::endl;

    std::string name = settings["function"].GetString(), lower = name, upper = name;
    std::transform(name.begin(), name.end(), lower.begin(), [](unsigned char c) { return std::tolower(c); });
    std::transform(name.begin(), name.end(), upper.begin(), [](unsigned char c) { return std::toupper(c); });
    mpFunction = reinterpret_cast<UmatFunction>(CompiledLibraryUtilities::GetFunction(settings["library"].GetString(), {name, lower + "_", lower, upper, lower + "__"}));

    mMaterialName = settings["material_name"].GetString();
    mMaterialName.resize(80, ' ');
    mIsFiniteStrain = settings["finite_strain"].GetBool();

    mProperties.clear();
    for (const auto& r_value : settings["properties"]) mProperties.push_back(BaseType::ReadField("properties", r_value));
    this->mFields.clear();
    this->mFields.push_back(BaseType::ReadField("temperature", settings["temperature"]));
    for (const auto& r_value : settings["predefined_fields"]) this->mFields.push_back(BaseType::ReadField("predefined_fields", r_value));

    const int number_of_state_variables = settings["number_of_state_variables"].GetInt();
    KRATOS_ERROR_IF(number_of_state_variables < 0) << "\"number_of_state_variables\" is negative." << std::endl;
    mInitialState.assign(number_of_state_variables, 0.0);
    const Vector initial_values = settings["initial_state_variables"].size() > 0 ? settings["initial_state_variables"].GetVector() : Vector();
    if (initial_values.size() > 0) {
        KRATOS_ERROR_IF(initial_values.size() != mInitialState.size()) << "\"initial_state_variables\" must have " << number_of_state_variables << " values." << std::endl;
        std::copy(initial_values.begin(), initial_values.end(), mInitialState.begin());
    }
    mSettings = settings.WriteJsonString();

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
void UmatConstitutiveLaw<THypothesis>::ResetMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    BaseType::ResetMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    mCharacteristicLength = ImplicitModelUtilities::CalculateRegularizationLength(rMaterialProperties, rElementGeometry);

    // The element does not give the number of the point
    mPointNumber = 0;
    const Matrix& r_shape_functions = rElementGeometry.ShapeFunctionsValues();
    if (r_shape_functions.size2() == rShapeFunctionsValues.size()) {
        for (std::size_t point = 0; point < r_shape_functions.size1() && mPointNumber == 0; ++point) {
            double difference = 0.0;
            for (std::size_t i = 0; i < r_shape_functions.size2(); ++i) difference += std::abs(r_shape_functions(point, i) - rShapeFunctionsValues[i]);
            if (difference < 1.0e-10) mPointNumber = static_cast<int>(point) + 1;
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
int UmatConstitutiveLaw<THypothesis>::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const int check = BaseType::Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
    if (check != 0) return check;
    for (const auto& r_property : mProperties) {
        KRATOS_ERROR_IF(r_property.pVariable && !rMaterialProperties.Has(*r_property.pVariable) && !rMaterialProperties.HasAccessor(*r_property.pVariable))
            << r_property.pVariable->Name() << ", in the \"properties\" of the UMAT law, is not defined in the material." << std::endl;
    }
    return 0;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
bool UmatConstitutiveLaw<THypothesis>::Integrate(
    ConstitutiveLaw::Parameters& rValues,
    StepData& rData) const
{
    // Position of the components of the library in the vectors of Kratos
    const auto components = [] {
        if constexpr (THypothesis == UserMaterialHypothesis::ThreeDimensional) return std::array<std::size_t, 6>{0, 1, 2, 3, 5, 4};
        else if constexpr (THypothesis == UserMaterialHypothesis::PlaneStress) return std::array<std::size_t, 3>{0, 1, 3};
        else return std::array<std::size_t, 4>{0, 1, 2, 3};
    }();
    constexpr int size = decltype(components){}.size();
    constexpr int number_of_normal_stresses = THypothesis == UserMaterialHypothesis::PlaneStress ? 2 : 3;
    constexpr int number_of_shear_stresses = size - number_of_normal_stresses;

    // Kinematics
    Tensor rotation = IdentityMatrix(3);
    VoigtVector previous_strain = rData.PreviousStrain, strain_increment{}, previous_stress = rData.PreviousStress;
    if (mIsFiniteStrain) {
        // Increment of the displacement gradient in the middle of the step
        const Tensor middle = 0.5 * (rData.PreviousDeformationGradient + rData.DeformationGradient);
        const Tensor difference = rData.DeformationGradient - rData.PreviousDeformationGradient;
        Tensor inverse;
        double determinant;
        MathUtils<double>::InvertMatrix3(middle, inverse, determinant);
        const Tensor gradient = prod(difference, inverse);
        const Tensor spin = 0.5 * (gradient - trans(gradient));
        const Tensor left = IdentityMatrix(3) - 0.5 * spin, right = IdentityMatrix(3) + 0.5 * spin;
        MathUtils<double>::InvertMatrix3(left, inverse, determinant);
        noalias(rotation) = prod(inverse, right);

        const Tensor symmetric = 0.5 * (gradient + trans(gradient));
        strain_increment = BaseType::TensorToStress(symmetric);
        for (std::size_t i = 3; i < 6; ++i) strain_increment[i] *= 2.0;

        const auto rotate = [&rotation](const VoigtVector& rVector) {
            const Tensor auxiliary = prod(rotation, BaseType::StressToTensor(rVector));
            return BaseType::TensorToStress(prod(auxiliary, trans(rotation)));
        };
        previous_stress = rotate(BaseType::PushForwardStress(previous_stress, rData.PreviousDeformationGradient));
        for (std::size_t i = 3; i < 6; ++i) previous_strain[i] *= 0.5;
        previous_strain = rotate(previous_strain);
        for (std::size_t i = 3; i < 6; ++i) previous_strain[i] *= 2.0;
        for (std::size_t i = 0; i < 6; ++i) rData.Strain[i] = previous_strain[i] + strain_increment[i];
    } else {
        for (std::size_t i = 0; i < 6; ++i) strain_increment[i] = rData.Strain[i] - previous_strain[i];
    }

    std::array<double, size> STRESS, STRAN, DSTRAN;
    for (int i = 0; i < size; ++i) {
        STRESS[i] = previous_stress[components[i]];
        STRAN[i] = previous_strain[components[i]];
        DSTRAN[i] = strain_increment[components[i]];
    }
    std::array<double, size * size> DDSDDE{};
    std::array<double, 9> DROT, DFGRD0, DFGRD1; // By columns
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            DROT[i + 3 * j] = rotation(i, j);
            DFGRD0[i + 3 * j] = rData.PreviousDeformationGradient(i, j);
            DFGRD1[i + 3 * j] = rData.DeformationGradient(i, j);
        }
    }

    // Fields and properties. The pointers can not be null, even if there is nothing
    const std::size_t number_of_fields = rData.pFields->size() - 1;
    std::vector<double> PREDEF(std::max<std::size_t>(number_of_fields, 1), 0.0), DPRED(PREDEF);
    for (std::size_t i = 0; i < number_of_fields; ++i) {
        PREDEF[i] = (*rData.pPreviousFields)[i + 1];
        DPRED[i] = (*rData.pFields)[i + 1] - PREDEF[i];
    }
    const double TEMP = (*rData.pPreviousFields)[0];
    const double DTEMP = (*rData.pFields)[0] - TEMP;

    const Properties& r_properties = rValues.GetMaterialProperties();
    const GeometryType& r_geometry = rValues.GetElementGeometry();
    const Vector& r_shape_functions = rValues.GetShapeFunctionsValues();
    const ProcessInfo& r_process_info = rValues.GetProcessInfo();
    std::vector<double> PROPS(std::max<std::size_t>(mProperties.size(), 1), 0.0);
    for (std::size_t i = 0; i < mProperties.size(); ++i) {
        const auto& r_property = mProperties[i];
        if (r_property.pVariable) {
            PROPS[i] = r_properties.GetValue(*r_property.pVariable, r_geometry, r_shape_functions, r_process_info);
        } else {
            PROPS[i] = r_property.Value;
        }
    }
    std::array<double, 3> COORDS{};
    for (std::size_t i = 0; i < std::min(r_geometry.size(), r_shape_functions.size()); ++i) {
        for (std::size_t j = 0; j < 3; ++j) COORDS[j] += r_shape_functions[i] * r_geometry[i].Coordinates()[j];
    }

    const int NDI = number_of_normal_stresses, NSHR = number_of_shear_stresses, NTENS = size;
    const int NSTATV = static_cast<int>(rData.State.size()), NPROPS = static_cast<int>(mProperties.size());
    const double time = rData.Time - rData.DeltaTime;
    const std::array<double, 2> TIME{time, time};
    const std::size_t geometry_id = r_geometry.Id();
    const int NOEL = geometry_id <= static_cast<std::size_t>(std::numeric_limits<int>::max()) ? static_cast<int>(geometry_id) : 0;
    const int ONE = 1, KINC = r_process_info.Has(STEP) ? r_process_info[STEP] : 1;
    double PNEWDT = 1.0, SCD = 0.0, RPL = 0.0, DRPLDT = 0.0, SPD = rData.DissipatedEnergy;
    std::array<double, size> DDSDDT{}, DRPLDE{};
    double empty_state = 0.0;

    mpFunction(
        STRESS.data(), rData.State.empty() ? &empty_state : rData.State.data(), DDSDDE.data(), &rData.StoredEnergy, &SPD, &SCD,
        &RPL, DDSDDT.data(), DRPLDE.data(), &DRPLDT,
        STRAN.data(), DSTRAN.data(), TIME.data(), &rData.DeltaTime,
        &TEMP, &DTEMP, PREDEF.data(), DPRED.data(), mMaterialName.c_str(),
        &NDI, &NSHR, &NTENS, &NSTATV, PROPS.data(), &NPROPS,
        COORDS.data(), DROT.data(), &PNEWDT, &mCharacteristicLength, DFGRD0.data(), DFGRD1.data(),
        &NOEL, &mPointNumber, &ONE, &ONE, &ONE, &KINC,
        mMaterialName.size());

    if (PNEWDT < 1.0) {
        rData.Message = "The subroutine asks for a time step " + std::to_string(PNEWDT) + " times the present one.";
        return false;
    }
    rData.DissipatedEnergy = SPD + SCD;

    rData.Stress.fill(0.0);
    for (auto& r_row : rData.Tangent) r_row.fill(0.0);
    for (int i = 0; i < size; ++i) {
        rData.Stress[components[i]] = STRESS[i];
        for (int j = 0; j < size; ++j) rData.Tangent[components[i]][components[j]] = DDSDDE[i + size * j];
    }
    if (!mIsFiniteStrain) return true;

    // Response in the reference configuration. The Jaumann rate is replaced with the Truesdell rate, which is the push-forward of the rate of the second Piola-Kirchhoff stress
    const auto& r_F = rData.DeformationGradient;
    const Tensor cauchy = BaseType::StressToTensor(rData.Stress);
    constexpr std::array<std::array<std::size_t, 2>, 6> indices = {{{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};
    const auto delta = [](const std::size_t i, const std::size_t j) { return i == j ? 1.0 : 0.0; };
    BoundedMatrix<double, 6, 6> tangent;
    const double jacobian = MathUtils<double>::Det3(r_F);
    for (std::size_t m = 0; m < 6; ++m) {
        const auto [i, j] = indices[m];
        for (std::size_t n = 0; n < 6; ++n) {
            const auto [k, l] = indices[n];
            tangent(m, n) = jacobian * (rData.Tangent[m][n]
                - 0.5 * (delta(i, k) * cauchy(j, l) + delta(i, l) * cauchy(j, k) + delta(j, k) * cauchy(i, l) + delta(j, l) * cauchy(i, k)));
        }
    }
    Tensor inverse;
    double determinant;
    MathUtils<double>::InvertMatrix3(r_F, inverse, determinant);
    const auto pull_back = LogarithmicStrainUtilities::CalculatePushForwardMatrix(inverse);
    const BoundedMatrix<double, 6, 6> auxiliary = prod(pull_back, tangent);
    noalias(tangent) = prod(auxiliary, trans(pull_back));
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j < 6; ++j) rData.Tangent[i][j] = tangent(i, j);
    }
    rData.Stress = BaseType::PullBackStress(rData.Stress, r_F);
    return true;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
void UmatConstitutiveLaw<THypothesis>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    rSerializer.save("Settings", mSettings);
    rSerializer.save("CharacteristicLength", mCharacteristicLength);
    rSerializer.save("PointNumber", mPointNumber);
}

template<UserMaterialHypothesis THypothesis>
void UmatConstitutiveLaw<THypothesis>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    rSerializer.load("Settings", mSettings);
    rSerializer.load("CharacteristicLength", mCharacteristicLength);
    rSerializer.load("PointNumber", mPointNumber);
    if (!mSettings.empty()) Configure(Kratos::Parameters(mSettings));
}

/***********************************************************************************/
/***********************************************************************************/

template class UmatConstitutiveLaw<UserMaterialHypothesis::ThreeDimensional>;
template class UmatConstitutiveLaw<UserMaterialHypothesis::PlaneStrain>;
template class UmatConstitutiveLaw<UserMaterialHypothesis::PlaneStress>;
template class UmatConstitutiveLaw<UserMaterialHypothesis::Axisymmetric>;

} // namespace Kratos
