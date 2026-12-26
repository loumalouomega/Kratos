// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Kratos StructuralMechanicsApplication Team
//

// System includes

// External includes

// Project includes
#include "includes/variables.h"

// Application includes
#include "custom_constitutive/integrated_beam_constitutive_law.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

/***********************************************************************************/
/***********************************************************************************/

Integrated3DBeamConstitutiveLaw::Integrated3DBeamConstitutiveLaw()
    : BeamConstitutiveLaw(),
      mpCrossSection(Kratos::make_shared<BeamCrossSection>())
{
}

/***********************************************************************************/
/***********************************************************************************/

Integrated3DBeamConstitutiveLaw::Integrated3DBeamConstitutiveLaw(const Integrated3DBeamConstitutiveLaw& rOther)
    : BeamConstitutiveLaw(rOther),
      mpCrossSection(rOther.mpCrossSection != nullptr ? rOther.mpCrossSection->Clone() : Kratos::make_shared<BeamCrossSection>())
{
}

/***********************************************************************************/
/***********************************************************************************/

ConstitutiveLaw::Pointer Integrated3DBeamConstitutiveLaw::Clone() const
{
    return Kratos::make_shared<Integrated3DBeamConstitutiveLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void Integrated3DBeamConstitutiveLaw::GetLawFeatures(Features& rFeatures)
{
    rFeatures.mStrainSize = 6;
    rFeatures.mSpaceDimension = 3;
}

/***********************************************************************************/
/***********************************************************************************/

void Integrated3DBeamConstitutiveLaw::InitializeMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues
)
{
    KRATOS_TRY

    if (mpCrossSection == nullptr) {
        mpCrossSection = Kratos::make_shared<BeamCrossSection>();
    }
    mpCrossSection->Initialize(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void Integrated3DBeamConstitutiveLaw::ResetMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues
)
{
    if (mpCrossSection != nullptr) {
        mpCrossSection->ResetMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void Integrated3DBeamConstitutiveLaw::CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues)
{
    CalculateMaterialResponseCauchy(rValues);
}

/***********************************************************************************/
/***********************************************************************************/

void Integrated3DBeamConstitutiveLaw::CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues)
{
    CalculateMaterialResponseCauchy(rValues);
}

/***********************************************************************************/
/***********************************************************************************/

void Integrated3DBeamConstitutiveLaw::CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues)
{
    CalculateMaterialResponseCauchy(rValues);
}

/***********************************************************************************/
/***********************************************************************************/

void Integrated3DBeamConstitutiveLaw::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mpCrossSection == nullptr || !mpCrossSection->IsInitialized())
        << "Integrated3DBeamConstitutiveLaw: Cross-section is not initialized." << std::endl;

    auto& r_strain_vector = rValues.GetStrainVector();
    AddInitialStrainVectorContribution(r_strain_vector);

    mpCrossSection->CalculateSectionResponse(rValues, Is2D());

    if (rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_STRESS)) {
        auto& r_stress_vector = rValues.GetStressVector();
        AddInitialStressVectorContribution(r_stress_vector);
        const auto& r_material_properties = rValues.GetMaterialProperties();
        if (r_material_properties.Has(BEAM_PRESTRESS_PK2)) {
            r_stress_vector += r_material_properties[BEAM_PRESTRESS_PK2];
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

bool Integrated3DBeamConstitutiveLaw::RequiresInitializeMaterialResponse()
{
    return (mpCrossSection != nullptr && mpCrossSection->IsInitialized())
        ? mpCrossSection->RequiresInitializeMaterialResponse()
        : false;
}

/***********************************************************************************/
/***********************************************************************************/

bool Integrated3DBeamConstitutiveLaw::RequiresFinalizeMaterialResponse()
{
    // Always finalize so lateral strains are committed at step end
    return (mpCrossSection != nullptr && mpCrossSection->IsInitialized());
}

/***********************************************************************************/
/***********************************************************************************/

void Integrated3DBeamConstitutiveLaw::InitializeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues)
{
    InitializeMaterialResponseCauchy(rValues);
}

void Integrated3DBeamConstitutiveLaw::InitializeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues)
{
    InitializeMaterialResponseCauchy(rValues);
}

void Integrated3DBeamConstitutiveLaw::InitializeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues)
{
    InitializeMaterialResponseCauchy(rValues);
}

void Integrated3DBeamConstitutiveLaw::InitializeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    if (mpCrossSection != nullptr && mpCrossSection->IsInitialized()) {
        const Vector dummy_N;
        mpCrossSection->InitializeSolutionStep(
            rValues.GetMaterialProperties(),
            rValues.GetElementGeometry(),
            dummy_N,
            rValues.GetProcessInfo()
        );
    }
}

/***********************************************************************************/
/***********************************************************************************/

void Integrated3DBeamConstitutiveLaw::FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

void Integrated3DBeamConstitutiveLaw::FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

void Integrated3DBeamConstitutiveLaw::FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

void Integrated3DBeamConstitutiveLaw::FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    if (mpCrossSection != nullptr && mpCrossSection->IsInitialized()) {
        // Ensure fiber stresses/strains reflect the converged step before committing
        if (rValues.IsSetStrainVector()) {
            const auto saved_options = rValues.GetOptions();
            rValues.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, false);
            rValues.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, false);
            mpCrossSection->CalculateSectionResponse(rValues, Is2D());
            rValues.GetOptions() = saved_options;
        }
        const Vector dummy_N;
        mpCrossSection->FinalizeSolutionStep(
            rValues.GetMaterialProperties(),
            rValues.GetElementGeometry(),
            dummy_N,
            rValues.GetProcessInfo()
        );
    }
}

/***********************************************************************************/
/***********************************************************************************/

int Integrated3DBeamConstitutiveLaw::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo
) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mpCrossSection == nullptr)
        << "Integrated3DBeamConstitutiveLaw: CrossSection pointer is null." << std::endl;

    return mpCrossSection->Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

bool Integrated3DBeamConstitutiveLaw::Has(const Variable<double>& rThisVariable)
{
    if (mpCrossSection != nullptr && mpCrossSection->IsInitialized()) {
        if (rThisVariable == CROSS_AREA ||
            rThisVariable == DENSITY ||
            rThisVariable == I22 ||
            rThisVariable == I33 ||
            rThisVariable == IT) {
            return true;
        }
    }
    return BaseType::Has(rThisVariable);
}

/***********************************************************************************/
/***********************************************************************************/

bool Integrated3DBeamConstitutiveLaw::Has(const Variable<Matrix>& rThisVariable)
{
    if (mpCrossSection != nullptr && mpCrossSection->IsInitialized()) {
        if (rThisVariable == CONSTITUTIVE_MATRIX) {
            return true;
        }
    }
    return BaseType::Has(rThisVariable);
}

/***********************************************************************************/
/***********************************************************************************/

double& Integrated3DBeamConstitutiveLaw::GetValue(const Variable<double>& rThisVariable, double& rValue)
{
    if (mpCrossSection != nullptr && mpCrossSection->IsInitialized()) {
        if (rThisVariable == CROSS_AREA) {
            rValue = mpCrossSection->GetCrossArea();
            return rValue;
        } else if (rThisVariable == DENSITY) {
            rValue = mpCrossSection->GetEffectiveDensity();
            return rValue;
        } else if (rThisVariable == I22) {
            rValue = mpCrossSection->GetIy();
            return rValue;
        } else if (rThisVariable == I33) {
            rValue = mpCrossSection->GetIz();
            return rValue;
        } else if (rThisVariable == IT) {
            rValue = mpCrossSection->GetIy() + mpCrossSection->GetIz();
            return rValue;
        }
    }
    return BaseType::GetValue(rThisVariable, rValue);
}

/***********************************************************************************/
/***********************************************************************************/

Matrix& Integrated3DBeamConstitutiveLaw::GetValue(const Variable<Matrix>& rThisVariable, Matrix& rValue)
{
    if (mpCrossSection != nullptr && mpCrossSection->IsInitialized()) {
        if (rThisVariable == CONSTITUTIVE_MATRIX) {
            const auto& r_init = mpCrossSection->GetInitialElasticStiffness();
            if (Is2D()) {
                constexpr std::size_t map_2d[3] = {0, 3, 4};
                rValue.resize(3, 3, false);
                for (IndexType i = 0; i < 3; ++i) {
                    for (IndexType j = 0; j < 3; ++j) {
                        rValue(i, j) = r_init(map_2d[i], map_2d[j]);
                    }
                }
            } else {
                rValue.resize(6, 6, false);
                noalias(rValue) = r_init;
            }
            return rValue;
        }
    }
    return BaseType::GetValue(rThisVariable, rValue);
}

/***********************************************************************************/
/***********************************************************************************/

ConstitutiveLaw::Pointer Integrated2DBeamConstitutiveLaw::Clone() const
{
    return Kratos::make_shared<Integrated2DBeamConstitutiveLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void Integrated2DBeamConstitutiveLaw::GetLawFeatures(Features& rFeatures)
{
    rFeatures.mStrainSize = 3;
    rFeatures.mSpaceDimension = 2;
}

} // namespace Kratos
