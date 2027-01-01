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
#include "constitutive_laws_application_variables.h"
#include "custom_utilities/finalized_step_time.h"

namespace Kratos
{

/// Stress and tangent modulus of an uniaxial model
struct UniaxialResponse
{
    double Stress = 0.0;
    double Tangent = 0.0;
};

/**
 * @class UniaxialLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Constitutive law with one component, for trusses, bars and fibres, of any uniaxial model
 * @details The stress is an explicit function of the strain and of the state at the end of the last step. The stress and
 * TANGENT_MODULUS are the ones that the truss elements need. The stress is always computed with the strain given by the element, because
 * the truss elements do not set the flags.
 *
 * @tparam TModel The model. It must have
 *     static constexpr std::size_t StateSize;
 *     using StateType = std::array<double, StateSize>;      The initial state has zeros
 *     explicit TModel(ConstitutiveLaw::Parameters& rValues);
 *     static int Check(const Properties& rMaterialProperties);
 *     double GetYoungModulus() const;
 *     UniaxialResponse Calculate(double Strain, double DeltaTime, const StateType& rPreviousState, StateType& rState) const;
 *     static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue);
 */
template<class TModel>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) UniaxialLaw
    : public ConstitutiveLaw
{
public:
    using BaseType = ConstitutiveLaw;
    using StateType = typename TModel::StateType;

    KRATOS_CLASS_POINTER_DEFINITION(UniaxialLaw);

    ConstitutiveLaw::Pointer Clone() const override;

    SizeType WorkingSpaceDimension() override { return 3; }

    SizeType GetStrainSize() const override { return 1; }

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

    void CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    void FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }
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

    /// TANGENT_MODULUS and STRAIN_ENERGY, which is the elastic one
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
    FinalizedStepTime mStepTime;

    UniaxialResponse Calculate(
        ConstitutiveLaw::Parameters& rValues,
        StateType& rState);

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

}; // Class UniaxialLaw

} // namespace Kratos
