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

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_utilities/implicit_integrator.h"

namespace Kratos
{

/**
 * @class SmallStrainImplicitLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Constitutive law for any model written for ImplicitIntegrator
 * @details The model always works with the six components of the strain. The law gives the ones that are not zero, for
 * three-dimensional (6), axisymmetric (4) and plane strain (3) elements.
 *
 * If the local problem does not converge, even with substeps, the law throws an error. When LOCAL_INTEGRATION_FAILURE_ALLOWED is
 * true in the ProcessInfo, it returns the elastic prediction instead, and LOCAL_INTEGRATION_FAILED is true in the law
 * until the next successful integration, so the strategy can repeat the step with a smaller increment.
 *
 * @tparam TModel The model. In addition to the interface of ImplicitIntegrator, it must have
 *     explicit TModel(ConstitutiveLaw::Parameters& rValues);
 *     static int Check(const Properties& rMaterialProperties);
 *     static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue);
 * @tparam TVoigtSize The size of the strain vector of the element
 */
template<class TModel, std::size_t TVoigtSize>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) SmallStrainImplicitLaw
    : public ConstitutiveLaw
{
public:
    static_assert(TVoigtSize == 3 || TVoigtSize == 4 || TVoigtSize == 6, "Only plane strain, axisymmetric and 3D laws");
    static_assert(TModel::StrainSize == 6, "The models use the six components of the strain");

    using BaseType = ConstitutiveLaw;
    using IntegratorType = ImplicitIntegrator<TModel>;
    using StrainType = typename IntegratorType::StrainType;
    using StateType = typename IntegratorType::StateType;
    using StateStrainMatrixType = typename IntegratorType::StateStrainMatrixType;

    KRATOS_CLASS_POINTER_DEFINITION(SmallStrainImplicitLaw);

    ConstitutiveLaw::Pointer Clone() const override;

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
        const Vector& rShapeFunctionsValues) override;

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    void CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    void FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override;
    void FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override;
    void FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override;
    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    bool Has(const Variable<bool>& rThisVariable) override;
    bool Has(const Variable<double>& rThisVariable) override;
    bool Has(const Variable<Vector>& rThisVariable) override;

    bool& GetValue(const Variable<bool>& rThisVariable, bool& rValue) override;
    double& GetValue(const Variable<double>& rThisVariable, double& rValue) override;
    Vector& GetValue(const Variable<Vector>& rThisVariable, Vector& rValue) override;

    /// INTERNAL_VARIABLES has the state of the model and the strain at the end of the last step
    void SetValue(
        const Variable<Vector>& rThisVariable,
        const Vector& rValue,
        const ProcessInfo& rCurrentProcessInfo) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

private:
    StateType mState{};                 /// State at the end of the last step
    StrainType mStrain{};               /// Strain at the end of the last step, with the contribution of the initial state
    bool mIntegrationFailed = false;

    /// Position of a component of the element in the vectors of the model
    static constexpr std::size_t GetModelIndex(const std::size_t Index)
    {
        return (TVoigtSize == 3 && Index == 2) ? 3 : Index;
    }

    /// Strain of the element, with the contribution of the initial strain and the initial stress
    StrainType CalculateStrain(
        ConstitutiveLaw::Parameters& rValues,
        const TModel& rModel);

    typename IntegratorType::Result Integrate(
        ConstitutiveLaw::Parameters& rValues,
        const TModel& rModel,
        const StrainType& rStrain,
        StateType& rState,
        StateStrainMatrixType* pStateDerivative);

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

}; // Class SmallStrainImplicitLaw

} // namespace Kratos
