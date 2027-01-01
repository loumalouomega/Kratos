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

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "custom_utilities/finalized_step_time.h"
#include "constitutive_laws_application_variables.h"

namespace Kratos
{

/**
 * @class SmallStrainModelLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Common part of the small strain laws whose models always work with the six components of the strain
 * @details The derived laws only have the Cauchy response. The stress measures are the same in small strain.
 * @tparam TVoigtSize The size of the strain vector of the element: three-dimensional (6), axisymmetric (4) and plane strain (3)
 */
template<std::size_t TVoigtSize>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) SmallStrainModelLaw
    : public ConstitutiveLaw
{
public:
    static_assert(TVoigtSize == 3 || TVoigtSize == 4 || TVoigtSize == 6, "Only plane strain, axisymmetric and 3D laws");

    using BaseType = ConstitutiveLaw;
    using ModelStrainType = std::array<double, 6>;

    KRATOS_CLASS_POINTER_DEFINITION(SmallStrainModelLaw);

    SizeType WorkingSpaceDimension() override { return TVoigtSize == 6 ? 3 : 2; }

    SizeType GetStrainSize() const override { return TVoigtSize; }

    StressMeasure GetStressMeasure() override { return StressMeasure_Cauchy; }

    StrainMeasure GetStrainMeasure() override { return StrainMeasure_Infinitesimal; }

    void GetLawFeatures(Features& rFeatures) override;

    bool RequiresInitializeMaterialResponse() override { return false; }

    bool RequiresFinalizeMaterialResponse() override { return true; }

    void InitializeMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override
    {
        mStepTime.Reset();
        this->ResetMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    }

    void CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { this->CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { this->CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { this->CalculateMaterialResponseCauchy(rValues); }

    void InitializeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { this->InitializeMaterialResponseCauchy(rValues); }
    void InitializeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { this->InitializeMaterialResponseCauchy(rValues); }
    void InitializeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { this->InitializeMaterialResponseCauchy(rValues); }

    void FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { this->FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { this->FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { this->FinalizeMaterialResponseCauchy(rValues); }

protected:
    FinalizedStepTime mStepTime; /// Gives the time increment for the models

    /// Position of a component of the element in the vectors of the model
    static constexpr std::size_t GetModelIndex(const std::size_t Index)
    {
        return (TVoigtSize == 3 && Index == 2) ? 3 : Index;
    }

    /// Strain of the element, without the initial strain. If the element only gives the deformation gradient, the strain vector is written
    ModelStrainType CalculateElementStrain(ConstitutiveLaw::Parameters& rValues);

    /// Gives the initial stress. Returns false if there is not any
    bool GetInitialStress(ModelStrainType& rInitialStress);

    /// Writes the results that the element asks for. rTangent[i][j] is the derivative of the stress i with respect to the strain j
    static void SetStress(const ModelStrainType& rStress, Vector& rStressVector);

    static void SetTangent(const std::array<ModelStrainType, 6>& rTangent, Matrix& rConstitutiveMatrix);

private:
    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw)
        rSerializer.save("StepTime", mStepTime);
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw)
        rSerializer.load("StepTime", mStepTime);
    }

}; // Class SmallStrainModelLaw

} // namespace Kratos
