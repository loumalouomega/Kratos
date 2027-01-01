// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#include "custom_constitutive/solid_law_adapter.h"
#include "custom_retention/retention_law_factory.h"
#include "geo_mechanics_application_variables.h"
#include "includes/kratos_components.h"

#include <algorithm>

using namespace std::string_literals;

namespace
{

using namespace Kratos;

// The variables belong to ConstitutiveLawsApplication, and this application does not depend on it
const Variable<double>& GetSuctionVariable(const std::string& rName)
{
    KRATOS_ERROR_IF_NOT(KratosComponents<Variable<double>>::Has(rName))
        << "The variable " << rName << " is not registered. Import ConstitutiveLawsApplication." << std::endl;
    return KratosComponents<Variable<double>>::Get(rName);
}

double CalculateSuction(ConstitutiveLaw::Parameters& rValues, std::size_t BufferIndex)
{
    const auto& r_geometry = rValues.GetElementGeometry();
    const auto& r_N        = rValues.GetShapeFunctionsValues();
    auto        result     = 0.0;
    for (auto i = std::size_t{0}; i < r_geometry.size(); ++i) {
        result += r_N[i] * r_geometry[i].FastGetSolutionStepValue(WATER_PRESSURE, BufferIndex);
    }
    return std::max(result, 0.0);
}

} // namespace

namespace Kratos
{

GeoSolidLawAdapter::GeoSolidLawAdapter(std::unique_ptr<ConstitutiveLawDimension> pConstitutiveDimension)
    : mpConstitutiveDimension(std::move(pConstitutiveDimension))
{
}

GeoSolidLawAdapter::GeoSolidLawAdapter(const GeoSolidLawAdapter& rOther)
    : ConstitutiveLaw(rOther),
      mpConstitutiveDimension(rOther.mpConstitutiveDimension ? rOther.mpConstitutiveDimension->Clone() : nullptr),
      mpBaseLaw(rOther.mpBaseLaw ? rOther.mpBaseLaw->Clone() : nullptr),
      mpRetentionLaw(rOther.mpRetentionLaw ? rOther.mpRetentionLaw->Clone() : nullptr),
      mUsesSuction(rOther.mUsesSuction),
      mInitialStress(rOther.mInitialStress),
      mIsModelInitialized(rOther.mIsModelInitialized),
      mIsBaseLawPrepared(rOther.mIsBaseLawPrepared)
{
}

ConstitutiveLaw::Pointer GeoSolidLawAdapter::Clone() const
{
    return Kratos::make_shared<GeoSolidLawAdapter>(*this);
}

ConstitutiveLaw::Pointer GeoSolidLawAdapter::Create(Kratos::Parameters NewParameters) const
{
    return Create(NewParameters, Properties{});
}

ConstitutiveLaw::Pointer GeoSolidLawAdapter::Create(Kratos::Parameters NewParameters, const Properties& rProperties) const
{
    auto p_result = Kratos::make_shared<GeoSolidLawAdapter>(*this);
    if (NewParameters.Has("uses_suction")) p_result->mUsesSuction = NewParameters["uses_suction"].GetBool();
    if (!NewParameters.Has("base_law")) return p_result;

    auto base_law_settings = NewParameters["base_law"].Clone();
    if (base_law_settings.IsString()) {
        const auto name   = base_law_settings.GetString();
        base_law_settings = Kratos::Parameters{R"({"name" : ""})"};
        base_law_settings["name"].SetString(name);
    }
    // The name can have the name of the application before, as in the rest of the material file
    auto name = base_law_settings["name"].GetString();
    name      = name.substr(name.find_last_of('.') + 1);
    base_law_settings["name"].SetString(name);
    KRATOS_ERROR_IF_NOT(KratosComponents<ConstitutiveLaw>::Has(name))
        << "The base law \"" << name << "\" is not registered." << std::endl;
    p_result->mpBaseLaw = KratosComponents<ConstitutiveLaw>::Get(name).Create(base_law_settings, rProperties);
    p_result->CheckBaseLaw();
    return p_result;
}

void GeoSolidLawAdapter::GetLawFeatures(Features& rFeatures)
{
    rFeatures.mOptions.Set(mpConstitutiveDimension->GetSpatialType());
    rFeatures.mOptions.Set(INFINITESIMAL_STRAINS);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Infinitesimal);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Deformation_Gradient);
    rFeatures.mStrainSize     = GetStrainSize();
    rFeatures.mSpaceDimension = WorkingSpaceDimension();
}

SizeType GeoSolidLawAdapter::WorkingSpaceDimension()
{
    return mpConstitutiveDimension->GetDimension();
}

SizeType GeoSolidLawAdapter::GetStrainSize() const
{
    return mpConstitutiveDimension->GetStrainSize();
}

bool GeoSolidLawAdapter::IsIncremental() { return true; }

ConstitutiveLaw::StrainMeasure GeoSolidLawAdapter::GetStrainMeasure()
{
    return StrainMeasure_Infinitesimal;
}

ConstitutiveLaw::StressMeasure GeoSolidLawAdapter::GetStressMeasure()
{
    return StressMeasure_Cauchy;
}

bool GeoSolidLawAdapter::RequiresInitializeMaterialResponse() { return true; }

bool GeoSolidLawAdapter::RequiresFinalizeMaterialResponse() { return true; }

void GeoSolidLawAdapter::InitializeMaterial(const Properties&   rMaterialProperties,
                                            const GeometryType& rElementGeometry,
                                            const Vector&       rShapeFunctionsValues)
{
    CheckBaseLaw();
    mpBaseLaw->InitializeMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    if (mUsesSuction) mpRetentionLaw = RetentionLawFactory::Clone(rMaterialProperties);
    mIsModelInitialized = false;
    mIsBaseLawPrepared  = false;
}

void GeoSolidLawAdapter::ResetMaterial(const Properties&   rMaterialProperties,
                                       const GeometryType& rElementGeometry,
                                       const Vector&       rShapeFunctionsValues)
{
    mpBaseLaw->ResetMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    mIsModelInitialized = false;
    mIsBaseLawPrepared  = false;
}

void GeoSolidLawAdapter::InitializeMaterialResponseCauchy(Parameters& rValues)
{
    if (mIsModelInitialized) return;
    // The element gives here the stress at the beginning of the stage, and neither its geometry nor the shape functions
    mInitialStress      = rValues.GetStressVector();
    mIsModelInitialized = true;
}

void GeoSolidLawAdapter::PrepareBaseLaw(Parameters& rValues)
{
    if (mIsBaseLawPrepared) return;

    Vector initial_strain = ZeroVector(VOIGT_SIZE_3D);
    Vector initial_stress = ZeroVector(VOIGT_SIZE_3D);
    if (HasInitialState()) {
        const auto& r_strain = GetInitialState().GetInitialStrainVector();
        const auto& r_stress = GetInitialState().GetInitialStressVector();
        std::copy(r_strain.begin(), r_strain.end(), initial_strain.begin());
        std::copy(r_stress.begin(), r_stress.end(), initial_stress.begin());
    } else {
        std::copy(mInitialStress.begin(), mInitialStress.end(), initial_stress.begin());
    }
    if (mUsesSuction) {
        const auto suction = CalculateSuction(
            rValues, rValues.GetElementGeometry()[0].GetBufferSize() > 1 ? std::size_t{1} : std::size_t{0});
        const auto suction_stress = CalculateSuctionStress(rValues.GetMaterialProperties(), suction);
        for (auto i = std::size_t{0}; i < 3; ++i) initial_stress[i] += suction_stress;
        mpBaseLaw->SetValue(GetSuctionVariable("INITIAL_SUCTION"), suction, rValues.GetProcessInfo());
    }
    if (norm_2(initial_stress) > 0.0 || norm_2(initial_strain) > 0.0) {
        mpBaseLaw->SetInitialState(make_intrusive<InitialState>(initial_strain, initial_stress));
    }
    mIsBaseLawPrepared = true;
}

double GeoSolidLawAdapter::CalculateSuctionStress(const Properties& rProperties, double Suction) const
{
    auto retention_parameters = RetentionLaw::Parameters{rProperties};
    retention_parameters.SetFluidPressure(Suction);
    return mpRetentionLaw->CalculateBishopCoefficient(retention_parameters) * rProperties[BIOT_COEFFICIENT] * Suction;
}

template <typename FunctionType>
void GeoSolidLawAdapter::ExecuteIn3D(Parameters& rValues, const FunctionType& rFunction)
{
    KRATOS_TRY

    PrepareBaseLaw(rValues);

    Vector strain  = ZeroVector(VOIGT_SIZE_3D);
    Vector stress  = ZeroVector(VOIGT_SIZE_3D);
    Matrix tangent = ZeroMatrix(VOIGT_SIZE_3D, VOIGT_SIZE_3D);
    std::ranges::copy(rValues.GetStrainVector(), strain.begin());
    Matrix deformation_gradient = IdentityMatrix(3);
    double determinant          = 1.0;

    Parameters values_3d(rValues);
    values_3d.SetStrainVector(strain);
    values_3d.SetStressVector(stress);
    values_3d.SetConstitutiveMatrix(tangent);
    values_3d.SetDeformationGradientF(deformation_gradient);
    values_3d.SetDeterminantF(determinant);
    values_3d.GetOptions().Set(USE_ELEMENT_PROVIDED_STRAIN, true);

    auto suction_stress = 0.0;
    if (mUsesSuction) {
        const auto suction = CalculateSuction(rValues, 0);
        mpBaseLaw->SetValue(GetSuctionVariable("SUCTION"), suction, rValues.GetProcessInfo());
        suction_stress = CalculateSuctionStress(rValues.GetMaterialProperties(), suction);
    }

    rFunction(values_3d, stress, tangent, suction_stress);

    KRATOS_CATCH("")
}

void GeoSolidLawAdapter::CalculateMaterialResponseCauchy(Parameters& rValues)
{
    ExecuteIn3D(rValues, [&](Parameters& rValues3D, const Vector& rStress, const Matrix& rTangent, double SuctionStress) {
        mpBaseLaw->CalculateMaterialResponseCauchy(rValues3D);
        const auto size = GetStrainSize();
        if (rValues.GetOptions().Is(COMPUTE_STRESS)) {
            auto& r_stress = rValues.GetStressVector();
            r_stress.resize(size, false);
            for (auto i = std::size_t{0}; i < size; ++i) r_stress[i] = rStress[i] - (i < 3 ? SuctionStress : 0.0);
        }
        if (rValues.GetOptions().Is(COMPUTE_CONSTITUTIVE_TENSOR)) {
            auto& r_tangent = rValues.GetConstitutiveMatrix();
            r_tangent.resize(size, size, false);
            for (auto i = std::size_t{0}; i < size; ++i) {
                for (auto j = std::size_t{0}; j < size; ++j) r_tangent(i, j) = rTangent(i, j);
            }
        }
    });
}

void GeoSolidLawAdapter::FinalizeMaterialResponseCauchy(Parameters& rValues)
{
    ExecuteIn3D(rValues, [&](Parameters& rValues3D, const Vector&, const Matrix&, double) {
        if (mpBaseLaw->RequiresFinalizeMaterialResponse()) mpBaseLaw->FinalizeMaterialResponseCauchy(rValues3D);
    });
}

bool GeoSolidLawAdapter::Has(const Variable<double>& rVariable)
{
    return mpBaseLaw && mpBaseLaw->Has(rVariable);
}

bool GeoSolidLawAdapter::Has(const Variable<Vector>& rVariable)
{
    return mpBaseLaw && mpBaseLaw->Has(rVariable);
}

double& GeoSolidLawAdapter::GetValue(const Variable<double>& rVariable, double& rValue)
{
    return mpBaseLaw->GetValue(rVariable, rValue);
}

Vector& GeoSolidLawAdapter::GetValue(const Variable<Vector>& rVariable, Vector& rValue)
{
    return mpBaseLaw->GetValue(rVariable, rValue);
}

void GeoSolidLawAdapter::SetValue(const Variable<double>& rVariable, const double& rValue, const ProcessInfo& rProcessInfo)
{
    mpBaseLaw->SetValue(rVariable, rValue, rProcessInfo);
}

void GeoSolidLawAdapter::SetValue(const Variable<Vector>& rVariable, const Vector& rValue, const ProcessInfo& rProcessInfo)
{
    mpBaseLaw->SetValue(rVariable, rValue, rProcessInfo);
}

void GeoSolidLawAdapter::CheckBaseLaw() const
{
    KRATOS_ERROR_IF_NOT(mpBaseLaw) << "The law needs the setting \"base_law\" in the material file, "
                                      "with the name of a three-dimensional law."
                                   << std::endl;
    KRATOS_ERROR_IF_NOT(mpBaseLaw->GetStrainSize() == VOIGT_SIZE_3D)
        << "The base law must have " << VOIGT_SIZE_3D << " strain components, but it has "
        << mpBaseLaw->GetStrainSize() << "." << std::endl;
}

int GeoSolidLawAdapter::Check(const Properties&   rMaterialProperties,
                              const GeometryType& rElementGeometry,
                              const ProcessInfo&  rCurrentProcessInfo) const
{
    CheckBaseLaw();
    if (mUsesSuction) {
        KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(BIOT_COEFFICIENT))
            << "BIOT_COEFFICIENT must be defined if the law uses the suction." << std::endl;
        GetSuctionVariable("SUCTION");
    }
    return mpBaseLaw->Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
}

std::string GeoSolidLawAdapter::Info() const { return "GeoSolidLawAdapter"s; }

void GeoSolidLawAdapter::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw)
    rSerializer.save("ConstitutiveDimension"s, mpConstitutiveDimension);
    rSerializer.save("BaseLaw"s, mpBaseLaw);
    rSerializer.save("RetentionLaw"s, mpRetentionLaw);
    rSerializer.save("UsesSuction"s, mUsesSuction);
    rSerializer.save("InitialStress"s, mInitialStress);
    rSerializer.save("IsModelInitialized"s, mIsModelInitialized);
    rSerializer.save("IsBaseLawPrepared"s, mIsBaseLawPrepared);
}

void GeoSolidLawAdapter::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw)
    rSerializer.load("ConstitutiveDimension"s, mpConstitutiveDimension);
    mpBaseLaw = nullptr;
    rSerializer.load("BaseLaw"s, mpBaseLaw);
    rSerializer.load("RetentionLaw"s, mpRetentionLaw);
    rSerializer.load("UsesSuction"s, mUsesSuction);
    rSerializer.load("InitialStress"s, mInitialStress);
    rSerializer.load("IsModelInitialized"s, mIsModelInitialized);
    rSerializer.load("IsBaseLawPrepared"s, mIsBaseLawPrepared);
}

} // namespace Kratos
