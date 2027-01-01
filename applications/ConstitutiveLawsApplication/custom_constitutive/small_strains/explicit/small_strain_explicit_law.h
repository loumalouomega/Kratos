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

// Application includes
#include "custom_constitutive/small_strains/small_strain_model_law.h"
#include "custom_utilities/implex_integration.h"

namespace Kratos
{

/**
 * @class SmallStrainExplicitLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Constitutive law for any model whose stress is an explicit function of the strain and the state of the last step, such as the damage models
 * @details The consistent tangent is the derivative with dual numbers. With TANGENT_OPERATOR_ESTIMATION = 3 (secant) in the properties it is the secant
 * matrix, which is more robust with softening.
 *
 * @tparam TModel The model. It must have
 *     static constexpr std::size_t StateSize;        The initial state has zeros
 *     TModel(ConstitutiveLaw::Parameters& rValues, double CharacteristicLength);
 *     static int Check(const Properties& rMaterialProperties);
 *     static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue);
 *     template<class T> void CalculateStress(const std::array<T, 6>& rStrain, const std::array<double, StateSize>& rPreviousState, double DeltaTime,
 *         std::array<T, 6>& rStress, std::array<T, StateSize>& rState) const;
 *     void CalculateSecantMatrix(const std::array<double, 6>& rStrain, const StateType& rState, std::array<std::array<double, 6>, 6>& rMatrix) const;
 * It can have, if the unloading does not go to the origin,
 *     double CalculateStrainEnergy(const std::array<double, 6>& rStress, const StateType& rState) const;
 * and if it depends on the suction, which is given to the law with SetValue(SUCTION) or is read by the model,
 *     void SetSuction(double Suction);
 *     void SetInitialSuction(double Suction);       The one without suction strains, which is a parameter of the material if it is not given to the law
 * If the first component of the state is the damage and there is MaximumDamage, the law can use the IMPL-EX integration (IMPLEX_INTEGRATION in the properties).
 * For the elastic predictor of the path-following strategy it needs
 *     double CalculateElasticPredictorFunction(const std::array<double, 6>& rStrain, const StateType& rPreviousState, double StepSize) const;
 * If it has results that depend on the strain and that are not in the state,
 *     bool CalculateResponseValue(const std::array<double, 6>& rStrain, const Variable<double>& rVariable, double& rValue) const;      Returns false if the variable is not one of them
 * @tparam TVoigtSize The size of the strain vector of the element
 */
template<class TModel, std::size_t TVoigtSize>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) SmallStrainExplicitLaw
    : public SmallStrainModelLaw<TVoigtSize>
{
public:
    using BaseType = SmallStrainModelLaw<TVoigtSize>;
    using GeometryType = ConstitutiveLaw::GeometryType;
    using StrainType = std::array<double, 6>;
    using StateType = std::array<double, TModel::StateSize>;

    KRATOS_CLASS_POINTER_DEFINITION(SmallStrainExplicitLaw);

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

    bool Has(const Variable<double>& rThisVariable) override;
    bool Has(const Variable<Vector>& rThisVariable) override;

    double& GetValue(const Variable<double>& rThisVariable, double& rValue) override;
    Vector& GetValue(const Variable<Vector>& rThisVariable, Vector& rValue) override;

    /// SUCTION and INITIAL_SUCTION, for the models that use it
    void SetValue(
        const Variable<double>& rThisVariable,
        const double& rValue,
        const ProcessInfo& rCurrentProcessInfo) override;

    /// INTERNAL_VARIABLES has the state of the model
    void SetValue(
        const Variable<Vector>& rThisVariable,
        const Vector& rValue,
        const ProcessInfo& rCurrentProcessInfo) override;

    /// The variables of GetValue with the current strain, and STRAIN_ENERGY, which is the recoverable one
    double& CalculateValue(
        ConstitutiveLaw::Parameters& rValues,
        const Variable<double>& rThisVariable,
        double& rValue) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

private:
    StateType mState{};                     /// At the end of the last step
    double mCharacteristicLength = 1.0;
    double mSuction = -1.0;                 /// Only for the models that use it, if it is given with SetValue
    double mInitialSuction = -1.0;

    ImplexIntegration mImplex;

    static constexpr bool HasImplex = requires { TModel::MaximumDamage; };

    static constexpr bool UsesSuction = requires(TModel& rModel) { rModel.SetSuction(0.0); };

    TModel CreateModel(ConstitutiveLaw::Parameters& rValues) const
    {
        TModel model(rValues, mCharacteristicLength);
        if constexpr (UsesSuction) {
            if (mInitialSuction >= 0.0) model.SetInitialSuction(mInitialSuction);
            if (mSuction >= 0.0) model.SetSuction(mSuction);
        }
        return model;
    }

    /// Strain of the element, with the one of the initial stress
    StrainType CalculateStrain(
        ConstitutiveLaw::Parameters& rValues,
        const TModel& rModel);

    /// The results of CalculateResponseValue
    bool HasResponseValue(
        ConstitutiveLaw::Parameters& rValues,
        const Variable<double>& rVariable,
        double& rValue)
    {
        if constexpr (requires(const TModel& rModel) { rModel.CalculateResponseValue(StrainType{}, rVariable, rValue); }) {
            const TModel model = CreateModel(rValues);
            return model.CalculateResponseValue(CalculateStrain(rValues, model), rVariable, rValue);
        } else {
            return false;
        }
    }

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

}; // Class SmallStrainExplicitLaw

} // namespace Kratos
