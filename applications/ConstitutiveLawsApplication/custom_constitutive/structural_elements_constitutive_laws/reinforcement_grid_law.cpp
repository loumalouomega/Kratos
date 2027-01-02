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
#include "includes/global_variables.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_constitutive/structural_elements_constitutive_laws/reinforcement_grid_law.h"
#include "custom_constitutive/wrappers/wrapper_3d_law.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

template<std::size_t TStrainSize>
ReinforcementGridLaw<TStrainSize>::ReinforcementGridLaw(const ReinforcementGridLaw& rOther)
    : BaseType(rOther),
      mpBaseLaw(rOther.mpBaseLaw ? rOther.mpBaseLaw->Clone() : nullptr),
      mGrids(rOther.mGrids)
{
    for (auto& r_grid : mGrids) r_grid.pLaw = r_grid.pLaw->Clone();
}

template<std::size_t TStrainSize>
ConstitutiveLaw::Pointer ReinforcementGridLaw<TStrainSize>::Clone() const
{
    return Kratos::make_shared<ReinforcementGridLaw<TStrainSize>>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
ConstitutiveLaw::Pointer ReinforcementGridLaw<TStrainSize>::Create(
    Kratos::Parameters NewParameters,
    const Properties& rProperties) const
{
    KRATOS_TRY

    auto p_law = Kratos::make_shared<ReinforcementGridLaw<TStrainSize>>();
    if (NewParameters.Has("base_law")) {
        KRATOS_ERROR_IF(TStrainSize == 3) << "The membrane of reinforcement does not have a \"base_law\" of its section, only the ones of the grids." << std::endl;
        p_law->mpBaseLaw = Wrapper3DLaw<6>::CreateLawFromSettings(NewParameters, rProperties, TStrainSize);
    }
    const Kratos::Parameters default_parameters(R"({
        "base_law"        : "TrussConstitutiveLaw",
        "properties_id"   : 0,
        "area"            : 0.0,
        "angle"           : 0.0,
        "offset"          : 0.0,
        "corrosion"       : -1.0,
        "strength_loss"   : 0.0,
        "ductility_loss"  : 0.0,
        "ultimate_strain" : 0.0
    })");
    KRATOS_ERROR_IF_NOT(NewParameters.Has("grids") && NewParameters["grids"].size() > 0) << "The reinforcement needs the list \"grids\"." << std::endl;
    for (auto settings : NewParameters["grids"]) {
        settings.AddMissingParameters(default_parameters);
        for (auto it = settings.begin(); it != settings.end(); ++it) {
            KRATOS_ERROR_IF_NOT(default_parameters.Has(it.name())) << "Unknown setting \"" << it.name() << "\" of a grid. The settings are:\n" << default_parameters.PrettyPrintJsonString() << std::endl;
        }
        Grid grid;
        grid.pLaw = Wrapper3DLaw<6>::CreateLawFromSettings(settings, rProperties, 1);
        grid.PropertiesId = settings["properties_id"].GetInt();
        grid.Area = settings["area"].GetDouble();
        grid.Angle = settings["angle"].GetDouble();
        grid.Offset = settings["offset"].GetDouble();
        grid.Corrosion = settings["corrosion"].GetDouble();
        grid.StrengthLoss = settings["strength_loss"].GetDouble();
        grid.DuctilityLoss = settings["ductility_loss"].GetDouble();
        grid.UltimateStrain = settings["ultimate_strain"].GetDouble();
        KRATOS_ERROR_IF_NOT(grid.Area > 0.0) << "The \"area\" of the grids must be positive. It is the area of steel by unit of width." << std::endl;
        KRATOS_ERROR_IF(grid.Corrosion > 1.0) << "\"corrosion\" is the part of the area that is lost, and it is " << grid.Corrosion << "." << std::endl;
        KRATOS_ERROR_IF(TStrainSize == 3 && grid.Offset != 0.0) << "The membranes do not have curvature, so their grids cannot have \"offset\". Move the nodes, or use ReinforcedShellSectionLaw." << std::endl;
        p_law->mGrids.push_back(grid);
    }
    return p_law;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
void ReinforcementGridLaw<TStrainSize>::GetLawFeatures(Features& rFeatures)
{
    rFeatures.mOptions.Set(TStrainSize == 3 ? PLANE_STRESS_LAW : THREE_DIMENSIONAL_LAW);
    rFeatures.mOptions.Set(INFINITESIMAL_STRAINS);
    rFeatures.mOptions.Set(ANISOTROPIC);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Infinitesimal);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_GreenLagrange);
    rFeatures.mStrainSize = TStrainSize;
    rFeatures.mSpaceDimension = WorkingSpaceDimension();
}

template<std::size_t TStrainSize>
bool ReinforcementGridLaw<TStrainSize>::RequiresInitializeMaterialResponse()
{
    return mpBaseLaw && mpBaseLaw->RequiresInitializeMaterialResponse();
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
void ReinforcementGridLaw<TStrainSize>::InitializeMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    KRATOS_ERROR_IF(mGrids.empty()) << "The reinforcement law does not have any grid. It must be created with its settings." << std::endl;
    if (mpBaseLaw) mpBaseLaw->InitializeMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    for (auto& r_grid : mGrids) {
        r_grid.pLaw->InitializeMaterial(GetProperties(r_grid, rMaterialProperties), rElementGeometry, rShapeFunctionsValues);
        r_grid.MaximumStrain = r_grid.Strain = r_grid.Stress = 0.0;
    }
}

template<std::size_t TStrainSize>
void ReinforcementGridLaw<TStrainSize>::ResetMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    if (mpBaseLaw) mpBaseLaw->ResetMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    for (auto& r_grid : mGrids) {
        r_grid.pLaw->ResetMaterial(GetProperties(r_grid, rMaterialProperties), rElementGeometry, rShapeFunctionsValues);
        r_grid.MaximumStrain = r_grid.Strain = r_grid.Stress = 0.0;
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
const Properties& ReinforcementGridLaw<TStrainSize>::GetProperties(
    const Grid& rGrid,
    const Properties& rMaterialProperties)
{
    if (rGrid.PropertiesId == 0) return rMaterialProperties;
    KRATOS_ERROR_IF_NOT(rMaterialProperties.HasSubProperties(rGrid.PropertiesId)) << "The properties " << rMaterialProperties.Id() << " do not have the sub properties " << rGrid.PropertiesId << " of a grid of reinforcement." << std::endl;
    return rMaterialProperties.GetSubProperties(rGrid.PropertiesId);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
typename ReinforcementGridLaw<TStrainSize>::Response ReinforcementGridLaw<TStrainSize>::CalculateGrid(
    Grid& rGrid,
    ConstitutiveLaw::Parameters& rValues,
    const bool CalculateTangent,
    const bool Finalize) const
{
    Response response;
    const double angle = rGrid.Angle * Globals::Pi / 180.0;
    const double c = std::cos(angle), s = std::sin(angle);
    noalias(response.Projection) = ZeroVector(TStrainSize);
    response.Projection[0] = c * c;
    response.Projection[1] = s * s;
    response.Projection[2] = c * s;
    if constexpr (TStrainSize == 8) for (IndexType i = 0; i < 3; ++i) response.Projection[i + 3] = rGrid.Offset * response.Projection[i];
    response.Strain = inner_prod(response.Projection, rValues.GetStrainVector());

    ConstitutiveLaw::Parameters values(rValues.GetElementGeometry(), GetProperties(rGrid, rValues.GetMaterialProperties()), rValues.GetProcessInfo());
    values.SetShapeFunctionsValues(rValues.GetShapeFunctionsValues());
    const double corrosion = rGrid.Corrosion >= 0.0 ? rGrid.Corrosion : ImplicitModelUtilities::GetParameter(REINFORCEMENT_CORROSION, values, 0.0);

    // The strain of the law is divided by the same factor as the strength, so the elastic modulus does not change
    const double strength = 1.0 - rGrid.StrengthLoss * corrosion;
    KRATOS_ERROR_IF_NOT(strength > 0.0) << "The corrosion " << corrosion << " removes all the strength of the steel." << std::endl;
    Vector strain(1), stress = ZeroVector(1);
    strain[0] = response.Strain / strength;
    Matrix tangent = ZeroMatrix(1, 1);
    values.SetStrainVector(strain);
    values.SetStressVector(stress);
    values.SetConstitutiveMatrix(tangent);
    values.Set(COMPUTE_STRESS);
    values.Set(USE_ELEMENT_PROVIDED_STRAIN);
    rGrid.pLaw->CalculateMaterialResponsePK2(values);
    response.Stress = strength * stress[0];
    if (CalculateTangent) rGrid.pLaw->CalculateValue(values, TANGENT_MODULUS, response.Tangent);

    // Rupture
    response.MaximumStrain = rGrid.MaximumStrain;
    if (rGrid.UltimateStrain > 0.0) {
        const double ultimate_strain = rGrid.UltimateStrain * (1.0 - rGrid.DuctilityLoss * corrosion);
        KRATOS_ERROR_IF_NOT(ultimate_strain > 0.0) << "The corrosion " << corrosion << " removes all the ductility of the steel." << std::endl;
        const bool is_loading = response.Strain / ultimate_strain > rGrid.MaximumStrain;
        if (is_loading) response.MaximumStrain = response.Strain / ultimate_strain;
        constexpr double range = 0.1;
        const double remaining = std::clamp(1.0 - (response.MaximumStrain - 1.0) / range, 0.0, 1.0);
        response.Tangent *= remaining;
        if (is_loading && remaining > 0.0 && remaining < 1.0) response.Tangent -= response.Stress / (range * ultimate_strain);
        response.Stress *= remaining;
    }
    // Stress of the remaining area, and then the force
    if (Finalize) {
        strain[0] = response.Strain / strength;
        if (rGrid.pLaw->RequiresFinalizeMaterialResponse()) rGrid.pLaw->FinalizeMaterialResponsePK2(values);
        rGrid.MaximumStrain = response.MaximumStrain;
        rGrid.Strain = response.Strain;
        rGrid.Stress = response.Stress;
    }
    response.Stress *= 1.0 - corrosion;
    response.Tangent *= 1.0 - corrosion;
    return response;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
void ReinforcementGridLaw<TStrainSize>::InitializeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    if (RequiresInitializeMaterialResponse()) mpBaseLaw->InitializeMaterialResponseCauchy(rValues);
}

template<std::size_t TStrainSize>
void ReinforcementGridLaw<TStrainSize>::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    const auto& r_options = rValues.GetOptions();
    const bool calculate_stress = r_options.Is(COMPUTE_STRESS), calculate_tangent = r_options.Is(COMPUTE_CONSTITUTIVE_TENSOR);
    if (!calculate_stress && !calculate_tangent) return;
    if (mpBaseLaw) {
        mpBaseLaw->CalculateMaterialResponseCauchy(rValues);
    } else {
        if (calculate_stress) rValues.GetStressVector() = ZeroVector(TStrainSize);
        if (calculate_tangent) rValues.GetConstitutiveMatrix() = ZeroMatrix(TStrainSize, TStrainSize);
    }
    const double divisor = TStrainSize == 3 ? rValues.GetMaterialProperties()[THICKNESS] : 1.0;
    for (auto& r_grid : mGrids) {
        const auto response = CalculateGrid(r_grid, rValues, calculate_tangent, false);
        if (calculate_stress) noalias(rValues.GetStressVector()) += r_grid.Area / divisor * response.Stress * response.Projection;
        if (calculate_tangent) noalias(rValues.GetConstitutiveMatrix()) += r_grid.Area / divisor * response.Tangent * outer_prod(response.Projection, response.Projection);
    }

    KRATOS_CATCH("")
}

template<std::size_t TStrainSize>
void ReinforcementGridLaw<TStrainSize>::FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    if (mpBaseLaw && mpBaseLaw->RequiresFinalizeMaterialResponse()) mpBaseLaw->FinalizeMaterialResponseCauchy(rValues);
    for (auto& r_grid : mGrids) CalculateGrid(r_grid, rValues, false, true);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
bool ReinforcementGridLaw<TStrainSize>::Has(const Variable<double>& rThisVariable)
{
    return mpBaseLaw && mpBaseLaw->Has(rThisVariable);
}

template<std::size_t TStrainSize>
bool ReinforcementGridLaw<TStrainSize>::Has(const Variable<Vector>& rThisVariable)
{
    return rThisVariable == REINFORCEMENT_STRESSES || rThisVariable == REINFORCEMENT_STRAINS || (mpBaseLaw && mpBaseLaw->Has(rThisVariable));
}

template<std::size_t TStrainSize>
double& ReinforcementGridLaw<TStrainSize>::GetValue(
    const Variable<double>& rThisVariable,
    double& rValue)
{
    if (mpBaseLaw) mpBaseLaw->GetValue(rThisVariable, rValue);
    return rValue;
}

template<std::size_t TStrainSize>
Vector& ReinforcementGridLaw<TStrainSize>::GetValue(
    const Variable<Vector>& rThisVariable,
    Vector& rValue)
{
    if (rThisVariable == REINFORCEMENT_STRESSES || rThisVariable == REINFORCEMENT_STRAINS) {
        rValue.resize(mGrids.size(), false);
        for (IndexType i = 0; i < mGrids.size(); ++i) rValue[i] = rThisVariable == REINFORCEMENT_STRESSES ? mGrids[i].Stress : mGrids[i].Strain;
    } else if (mpBaseLaw) {
        mpBaseLaw->GetValue(rThisVariable, rValue);
    }
    return rValue;
}

template<std::size_t TStrainSize>
double& ReinforcementGridLaw<TStrainSize>::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<double>& rThisVariable,
    double& rValue)
{
    if (mpBaseLaw) return mpBaseLaw->CalculateValue(rValues, rThisVariable, rValue);
    rValue = 0.0;
    return rValue;
}

template<std::size_t TStrainSize>
Vector& ReinforcementGridLaw<TStrainSize>::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<Vector>& rThisVariable,
    Vector& rValue)
{
    if (rThisVariable == REINFORCEMENT_STRESSES || rThisVariable == REINFORCEMENT_STRAINS) return GetValue(rThisVariable, rValue);
    if (mpBaseLaw) return mpBaseLaw->CalculateValue(rValues, rThisVariable, rValue);
    return BaseType::CalculateValue(rValues, rThisVariable, rValue);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
int ReinforcementGridLaw<TStrainSize>::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mGrids.empty()) << "The reinforcement law does not have any grid. It must be created with its settings." << std::endl;
    if constexpr (TStrainSize == 3) ImplicitModelUtilities::CheckPositive(THICKNESS, rMaterialProperties);
    if (mpBaseLaw) mpBaseLaw->Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
    for (const auto& r_grid : mGrids) {
        const auto& r_properties = GetProperties(r_grid, rMaterialProperties);
        if (r_properties.Has(REINFORCEMENT_CORROSION)) KRATOS_ERROR_IF(r_properties[REINFORCEMENT_CORROSION] < 0.0 || r_properties[REINFORCEMENT_CORROSION] > 1.0) << "REINFORCEMENT_CORROSION must be between 0 and 1." << std::endl;
        r_grid.pLaw->Check(r_properties, rElementGeometry, rCurrentProcessInfo);
    }
    return 0;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
void ReinforcementGridLaw<TStrainSize>::Grid::save(Serializer& rSerializer) const
{
    rSerializer.save("Law", pLaw);
    rSerializer.save("PropertiesId", PropertiesId);
    rSerializer.save("Area", Area);
    rSerializer.save("Angle", Angle);
    rSerializer.save("Offset", Offset);
    rSerializer.save("Corrosion", Corrosion);
    rSerializer.save("StrengthLoss", StrengthLoss);
    rSerializer.save("DuctilityLoss", DuctilityLoss);
    rSerializer.save("UltimateStrain", UltimateStrain);
    rSerializer.save("MaximumStrain", MaximumStrain);
    rSerializer.save("Strain", Strain);
    rSerializer.save("Stress", Stress);
}

template<std::size_t TStrainSize>
void ReinforcementGridLaw<TStrainSize>::Grid::load(Serializer& rSerializer)
{
    rSerializer.load("Law", pLaw);
    rSerializer.load("PropertiesId", PropertiesId);
    rSerializer.load("Area", Area);
    rSerializer.load("Angle", Angle);
    rSerializer.load("Offset", Offset);
    rSerializer.load("Corrosion", Corrosion);
    rSerializer.load("StrengthLoss", StrengthLoss);
    rSerializer.load("DuctilityLoss", DuctilityLoss);
    rSerializer.load("UltimateStrain", UltimateStrain);
    rSerializer.load("MaximumStrain", MaximumStrain);
    rSerializer.load("Strain", Strain);
    rSerializer.load("Stress", Stress);
}

template<std::size_t TStrainSize>
void ReinforcementGridLaw<TStrainSize>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw)
    rSerializer.save("BaseLaw", mpBaseLaw);
    rSerializer.save("Grids", mGrids);
}

template<std::size_t TStrainSize>
void ReinforcementGridLaw<TStrainSize>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw)
    mpBaseLaw = nullptr;
    rSerializer.load("BaseLaw", mpBaseLaw);
    mGrids.clear();
    rSerializer.load("Grids", mGrids);
}

/***********************************************************************************/
/***********************************************************************************/

template class ReinforcementGridLaw<3>;
template class ReinforcementGridLaw<8>;

} // namespace Kratos
