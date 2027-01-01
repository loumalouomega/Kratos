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
#pragma once

// Application includes
#include "custom_constitutive/wrappers/wrapper_3d_law.h"

namespace Kratos
{

/**
 * @class DimensionReductionLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Plane strain (3 components) and axisymmetric (4) laws that use a three-dimensional one
 * @details Plane strain and axisymmetry are the 3D problem with some strains equal to zero, so the law receives the six
 * components and the element takes the ones it needs of the stress and the tangent. The out of plane stress of the last
 * step is in OUT_OF_PLANE_STRESS, and the vectors of the 3D law, such as PLASTIC_STRAIN_VECTOR, have six components.
 * @tparam TVoigtSize The size of the strain vector of the element
 */
template<std::size_t TVoigtSize>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) DimensionReductionLaw
    : public Wrapper3DLaw<TVoigtSize>
{
public:
    static_assert(TVoigtSize == 3 || TVoigtSize == 4, "Only plane strain and axisymmetric laws");

    using BaseType = Wrapper3DLaw<TVoigtSize>;
    using typename BaseType::Data3D;
    using Parameters = ConstitutiveLaw::Parameters;

    KRATOS_CLASS_POINTER_DEFINITION(DimensionReductionLaw);

    using BaseType::BaseType;
    DimensionReductionLaw() = default;
    DimensionReductionLaw(const DimensionReductionLaw& rOther) = default;

    ConstitutiveLaw::Pointer Clone() const override;

    ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters) const override;

    ConstitutiveLaw::Pointer Create(
        Kratos::Parameters NewParameters,
        const Properties& rProperties) const override;

    ConstitutiveLaw::StressMeasure GetStressMeasure() override { return this->BaseLaw().GetStressMeasure(); }

    ConstitutiveLaw::StrainMeasure GetStrainMeasure() override { return this->BaseLaw().GetStrainMeasure(); }

    void GetLawFeatures(ConstitutiveLaw::Features& rFeatures) override;

    /// The out of plane stress is saved at the end of the step
    bool RequiresFinalizeMaterialResponse() override { return true; }

    void CalculateMaterialResponsePK1(Parameters& rValues) override { CalculateResponse(rValues, ConstitutiveLaw::StressMeasure_PK1); }
    void CalculateMaterialResponsePK2(Parameters& rValues) override { CalculateResponse(rValues, ConstitutiveLaw::StressMeasure_PK2); }
    void CalculateMaterialResponseKirchhoff(Parameters& rValues) override { CalculateResponse(rValues, ConstitutiveLaw::StressMeasure_Kirchhoff); }
    void CalculateMaterialResponseCauchy(Parameters& rValues) override { CalculateResponse(rValues, ConstitutiveLaw::StressMeasure_Cauchy); }

    void InitializeMaterialResponsePK1(Parameters& rValues) override { InitializeResponse(rValues, ConstitutiveLaw::StressMeasure_PK1); }
    void InitializeMaterialResponsePK2(Parameters& rValues) override { InitializeResponse(rValues, ConstitutiveLaw::StressMeasure_PK2); }
    void InitializeMaterialResponseKirchhoff(Parameters& rValues) override { InitializeResponse(rValues, ConstitutiveLaw::StressMeasure_Kirchhoff); }
    void InitializeMaterialResponseCauchy(Parameters& rValues) override { InitializeResponse(rValues, ConstitutiveLaw::StressMeasure_Cauchy); }

    void FinalizeMaterialResponsePK1(Parameters& rValues) override { FinalizeResponse(rValues, ConstitutiveLaw::StressMeasure_PK1); }
    void FinalizeMaterialResponsePK2(Parameters& rValues) override { FinalizeResponse(rValues, ConstitutiveLaw::StressMeasure_PK2); }
    void FinalizeMaterialResponseKirchhoff(Parameters& rValues) override { FinalizeResponse(rValues, ConstitutiveLaw::StressMeasure_Kirchhoff); }
    void FinalizeMaterialResponseCauchy(Parameters& rValues) override { FinalizeResponse(rValues, ConstitutiveLaw::StressMeasure_Cauchy); }

    using BaseType::Has;
    bool Has(const Variable<double>& rVariable) override;

    using BaseType::GetValue;
    double& GetValue(const Variable<double>& rVariable, double& rValue) override;

    using BaseType::CalculateValue;
    double& CalculateValue(Parameters& rValues, const Variable<double>& rVariable, double& rValue) override;
    Vector& CalculateValue(Parameters& rValues, const Variable<Vector>& rVariable, Vector& rValue) override;
    Matrix& CalculateValue(Parameters& rValues, const Variable<Matrix>& rVariable, Matrix& rValue) override;

private:
    double mOutOfPlaneStress = 0.0;

    /// Calls a function with the parameters of the 3D law
    template<class TFunction>
    void ExecuteIn3D(
        Parameters& rValues,
        const TFunction& rFunction);

    void CalculateResponse(Parameters& rValues, const ConstitutiveLaw::StressMeasure Measure);

    void InitializeResponse(Parameters& rValues, const ConstitutiveLaw::StressMeasure Measure);

    void FinalizeResponse(Parameters& rValues, const ConstitutiveLaw::StressMeasure Measure);

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
