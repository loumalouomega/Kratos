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

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/small_strain_model_law.h"
#include "custom_utilities/implex_integration.h"
#include "custom_utilities/model_integrator.h"

namespace Kratos
{

/**
 * @class SmallStrainImplicitLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Constitutive law for any model written for ImplicitIntegrator or ModelIntegrator
 * @details The model always works with the six components of the strain. The law gives the ones that are not zero, for
 * three-dimensional (6), axisymmetric (4) and plane strain (3) elements.
 *
 * If the local problem does not converge, even with substeps, the law throws an error. When LOCAL_INTEGRATION_FAILURE_ALLOWED is
 * true in the ProcessInfo, it returns the elastic prediction instead, and LOCAL_INTEGRATION_FAILED is true in the law
 * until the next successful integration, so the strategy can repeat the step with a smaller increment.
 *
 * @tparam TModel The model. In addition to the interface of ImplicitIntegrator, it must have
 *     explicit TModel(ConstitutiveLaw::Parameters& rValues), or TModel(ConstitutiveLaw::Parameters& rValues, double CharacteristicLength) for the laws with softening;
 *     static int Check(const Properties& rMaterialProperties);
 *     static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue);
 * It can have, if the state without strain is not zero, such as in the laws whose stiffness depends on the pressure,
 *     StateType CalculateInitialState(const StrainType& rInitialStress) const;
 * if there is a volumetric strain that does not come from the stress, such as the one of the suction (each normal component),
 *     double CalculateFreeStrain() const;
 * if it depends on the suction, which is given to the law with SetValue(SUCTION) or is read by the model,
 *     void SetSuction(double Suction);
 *     void SetInitialSuction(double Suction);       The one without suction strains, which is a parameter of the material if it is not given to the law
 * and if the elasticity is not linear,
 *     double CalculateStrainEnergy(const StateType& rState) const;
 * For the IMPL-EX integration (IMPLEX_INTEGRATION in the properties), with a variable that makes the step linear, it needs
 *     double CalculateImplexVariable(const StateType& rPreviousState, const StateType& rState) const;
 *     void CalculateImplexResponse(const StateType& rPreviousState, const StrainType& rStrainIncrement, double Variable, StrainType& rStress, std::array<StrainType, 6>& rTangent) const;
 * and for the elastic predictor of the path-following strategy,
 *     double CalculateElasticPredictorFunction(const StateType& rPreviousState, const StrainType& rStrainIncrement, double StepSize) const;
 * @tparam TVoigtSize The size of the strain vector of the element
 */
template<class TModel, std::size_t TVoigtSize>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) SmallStrainImplicitLaw
    : public SmallStrainModelLaw<TVoigtSize>
{
public:
    static_assert(TModel::StrainSize == 6, "The models use the six components of the strain");

    using BaseType = SmallStrainModelLaw<TVoigtSize>;
    using GeometryType = ConstitutiveLaw::GeometryType;
    using IntegratorType = typename IntegratorSelector<TModel>::Type;
    using StrainType = typename IntegratorType::StrainType;
    using StateType = typename IntegratorType::StateType;
    using StateStrainMatrixType = typename IntegratorType::StateStrainMatrixType;

    KRATOS_CLASS_POINTER_DEFINITION(SmallStrainImplicitLaw);

    ConstitutiveLaw::Pointer Clone() const override;

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    bool RequiresInitializeMaterialResponse() override { return HasImplex; }

    /// Only for the IMPL-EX integration
    void InitializeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    bool Has(const Variable<bool>& rThisVariable) override;
    bool Has(const Variable<double>& rThisVariable) override;
    bool Has(const Variable<Vector>& rThisVariable) override;

    bool& GetValue(const Variable<bool>& rThisVariable, bool& rValue) override;
    double& GetValue(const Variable<double>& rThisVariable, double& rValue) override;
    Vector& GetValue(const Variable<Vector>& rThisVariable, Vector& rValue) override;

    /// STRAIN_ENERGY, which is the elastic one, and DAMAGE_INCREMENT and INELASTIC_STRAIN_INCREMENT of the step, to choose its size
    double& CalculateValue(
        ConstitutiveLaw::Parameters& rValues,
        const Variable<double>& rThisVariable,
        double& rValue) override;

    /// SUCTION and INITIAL_SUCTION, for the models that use it
    void SetValue(
        const Variable<double>& rThisVariable,
        const double& rValue,
        const ProcessInfo& rCurrentProcessInfo) override;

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
    double mOutOfPlaneStress = 0.0;     /// Only in plane strain, at the end of the last step
    double mCharacteristicLength = 1.0; /// Only for the models that use it

    ImplexIntegration mImplex;

    static constexpr bool HasImplex = requires(const TModel& rModel, const StateType& rState) { rModel.CalculateImplexVariable(rState, rState); };

    static constexpr bool UsesSuction = requires(TModel& rModel) { rModel.SetSuction(0.0); };
    static constexpr bool HasInitialStateOfModel = requires(const TModel& rModel, const StrainType& rStress) { rModel.CalculateInitialState(rStress); };

    bool mIsStateInitialized = false;   /// Only for the models with CalculateInitialState
    double mSuction = -1.0;             /// Only for the models that use it, if it is given with SetValue
    double mInitialSuction = -1.0;

    static constexpr bool UsesCharacteristicLength = std::is_constructible_v<TModel, ConstitutiveLaw::Parameters&, double>;

    TModel CreateModel(ConstitutiveLaw::Parameters& rValues) const
    {
        if constexpr (UsesCharacteristicLength) {
            return TModel(rValues, mCharacteristicLength);
        } else if constexpr (UsesSuction) {
            TModel model(rValues);
            if (mInitialSuction >= 0.0) model.SetInitialSuction(mInitialSuction);
            if (mSuction >= 0.0) model.SetSuction(mSuction);
            return model;
        } else {
            return TModel(rValues);
        }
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
