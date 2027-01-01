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

namespace Kratos
{

/**
 * @class CohesiveLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Constitutive law of an interface, for any model that gives the tractions from the opening
 * @details The strain vector has the sliding (one component in 2D and two in 3D) and then the normal opening, and the stress vector has the tractions in the same order. This is also the order of the laws of the PoromechanicsApplication.
 * For CohesiveInterfaceElement (StructuralMechanicsApplication) and the interface elements of other applications. The consistent tangent is the derivative with dual numbers.
 *
 * @tparam TModel The model. It must have
 *     static constexpr std::size_t StateSize;        The initial state has zeros
 *     explicit TModel(const Properties& rMaterialProperties);      or explicit TModel(ConstitutiveLaw::Parameters& rValues), for parameters with accessors
 *     static int Check(const Properties& rMaterialProperties);
 *     static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue);
 *     template<class T> void CalculateTraction(const std::array<T, 3>& rOpening, const std::array<double, StateSize>& rPreviousState, const ProcessInfo& rProcessInfo,
 *         std::array<T, 3>& rTraction, std::array<T, StateSize>& rState) const;      Two components of sliding and the opening
 *     double CalculateStrainEnergy(const std::array<double, 3>& rOpening, const StateType& rState) const;       The recoverable one
 * and, for the elastic predictor of the path-following strategy,
 *     double CalculateElasticPredictorFunction(const std::array<double, 3>& rOpening, const StateType& rPreviousState, double StepSize) const;
 * @tparam TDim 2 or 3
 */
template<class TModel, std::size_t TDim>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) CohesiveLaw
    : public ConstitutiveLaw
{
public:
    static_assert(TDim == 2 || TDim == 3);

    using BaseType = ConstitutiveLaw;
    using OpeningType = std::array<double, 3>;
    using StateType = std::array<double, TModel::StateSize>;

    KRATOS_CLASS_POINTER_DEFINITION(CohesiveLaw);

    ConstitutiveLaw::Pointer Clone() const override;

    SizeType WorkingSpaceDimension() override { return TDim; }

    SizeType GetStrainSize() const override { return TDim; }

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
        mState.fill(0.0);
    }

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override
    {
        mState.fill(0.0);
    }

    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    bool Has(const Variable<double>& rThisVariable) override;
    bool Has(const Variable<Vector>& rThisVariable) override;

    double& GetValue(const Variable<double>& rThisVariable, double& rValue) override;
    Vector& GetValue(const Variable<Vector>& rThisVariable, Vector& rValue) override;

    /// INTERNAL_VARIABLES has the state of the model
    void SetValue(
        const Variable<Vector>& rThisVariable,
        const Vector& rValue,
        const ProcessInfo& rCurrentProcessInfo) override;

    /// The variables of GetValue with the current opening, and STRAIN_ENERGY, which is the recoverable one, by unit of area
    double& CalculateValue(
        ConstitutiveLaw::Parameters& rValues,
        const Variable<double>& rThisVariable,
        double& rValue) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

private:
    StateType mState{}; /// At the end of the last step

    /// The normal opening is the last component
    static constexpr std::size_t GetModelIndex(const std::size_t Index) { return Index + 1 == TDim ? 2 : Index; }

    static OpeningType GetOpening(const ConstitutiveLaw::Parameters& rValues);

    static TModel CreateModel(ConstitutiveLaw::Parameters& rValues);

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

}; // Class CohesiveLaw

} // namespace Kratos
