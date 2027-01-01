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
#include "custom_constitutive/wrappers/wrapper_3d_law.h"

namespace Kratos
{

/**
 * @class ViscousStabilisationLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief A small viscous stress in parallel with any law, to pass the jumps of the softening laws
 * @details The stress is the one of the base law plus the one of a Maxwell branch, with the stiffness k and the relaxation time tau:
 *
 *     d sv / dt + sv / tau = k d eps / dt
 *
 * With a constant strain rate in the step the solution is exact, sv_(n+1) = exp(-dt / tau) sv_n + B d_eps with B = (k tau / dt) (1 - exp(-dt / tau)).
 * In slow loads sv tends to k tau d eps / dt, so the product k tau is what matters. Too much viscosity hides the failure load: compare
 * VISCOUS_STABILISATION_DISSIPATION with STRESS_WORK, which ViscousStabilisationReportProcess does.
 *
 * The base law has the same number of components. It is chosen in the material file, and the parameters are in the properties:
 *
 *     "constitutive_law" : {"name" : "ViscousStabilisation3DLaw", "base_law" : "SmallStrainMuDamage3DLaw"},
 *     "Variables"        : {"VISCOUS_STABILISATION_STIFFNESS" : 1.0e9, "VISCOUS_STABILISATION_TIME" : 0.01, ...}
 *
 * The energies per unit volume at the end of the last step are VISCOUS_STABILISATION_ENERGY (stored), VISCOUS_STABILISATION_DISSIPATION and STRESS_WORK, the work of
 * the total stress. In plane stress the branch does not have the strain of the thickness.
 * @tparam TVoigtSize The size of the strain vector
 */
template<std::size_t TVoigtSize>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) ViscousStabilisationLaw
    : public Wrapper3DLaw<TVoigtSize>
{
public:
    using BaseType = Wrapper3DLaw<TVoigtSize>;
    using Parameters = ConstitutiveLaw::Parameters;
    using StressMeasure = ConstitutiveLaw::StressMeasure;
    using SizeType = ConstitutiveLaw::SizeType;

    KRATOS_CLASS_POINTER_DEFINITION(ViscousStabilisationLaw);

    ViscousStabilisationLaw() = default;

    explicit ViscousStabilisationLaw(ConstitutiveLaw::Pointer pBaseLaw) : BaseType(pBaseLaw) {}

    ConstitutiveLaw::Pointer Clone() const override;

    ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters) const override;

    ConstitutiveLaw::Pointer Create(
        Kratos::Parameters NewParameters,
        const Properties& rProperties) const override;

    SizeType WorkingSpaceDimension() override { return TVoigtSize != 1 && this->mpBaseLaw ? this->mpBaseLaw->WorkingSpaceDimension() : BaseType::WorkingSpaceDimension(); }

    StressMeasure GetStressMeasure() override { return this->BaseLaw().GetStressMeasure(); }

    ConstitutiveLaw::StrainMeasure GetStrainMeasure() override { return this->BaseLaw().GetStrainMeasure(); }

    void GetLawFeatures(ConstitutiveLaw::Features& rFeatures) override { this->BaseLaw().GetLawFeatures(rFeatures); }

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const ConstitutiveLaw::GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    bool RequiresFinalizeMaterialResponse() override { return true; }

    void InitializeMaterialResponsePK1(Parameters& rValues) override { InitializeResponse(rValues, ConstitutiveLaw::StressMeasure_PK1); }
    void InitializeMaterialResponsePK2(Parameters& rValues) override { InitializeResponse(rValues, ConstitutiveLaw::StressMeasure_PK2); }
    void InitializeMaterialResponseKirchhoff(Parameters& rValues) override { InitializeResponse(rValues, ConstitutiveLaw::StressMeasure_Kirchhoff); }
    void InitializeMaterialResponseCauchy(Parameters& rValues) override { InitializeResponse(rValues, ConstitutiveLaw::StressMeasure_Cauchy); }

    void CalculateMaterialResponsePK1(Parameters& rValues) override { CalculateResponse(rValues, ConstitutiveLaw::StressMeasure_PK1); }
    void CalculateMaterialResponsePK2(Parameters& rValues) override { CalculateResponse(rValues, ConstitutiveLaw::StressMeasure_PK2); }
    void CalculateMaterialResponseKirchhoff(Parameters& rValues) override { CalculateResponse(rValues, ConstitutiveLaw::StressMeasure_Kirchhoff); }
    void CalculateMaterialResponseCauchy(Parameters& rValues) override { CalculateResponse(rValues, ConstitutiveLaw::StressMeasure_Cauchy); }

    void FinalizeMaterialResponsePK1(Parameters& rValues) override { FinalizeResponse(rValues, ConstitutiveLaw::StressMeasure_PK1); }
    void FinalizeMaterialResponsePK2(Parameters& rValues) override { FinalizeResponse(rValues, ConstitutiveLaw::StressMeasure_PK2); }
    void FinalizeMaterialResponseKirchhoff(Parameters& rValues) override { FinalizeResponse(rValues, ConstitutiveLaw::StressMeasure_Kirchhoff); }
    void FinalizeMaterialResponseCauchy(Parameters& rValues) override { FinalizeResponse(rValues, ConstitutiveLaw::StressMeasure_Cauchy); }

    using BaseType::Has;
    using BaseType::GetValue;
    using BaseType::CalculateValue;

    bool Has(const Variable<double>& rVariable) override;

    double& GetValue(const Variable<double>& rVariable, double& rValue) override;

    /// TANGENT_MODULUS, which the truss elements need, has the viscous part. The rest of the variables are the ones of the base law
    double& CalculateValue(Parameters& rValues, const Variable<double>& rVariable, double& rValue) override;
    Vector& CalculateValue(Parameters& rValues, const Variable<Vector>& rVariable, Vector& rValue) override { return this->BaseLaw().CalculateValue(rValues, rVariable, rValue); }
    Matrix& CalculateValue(Parameters& rValues, const Variable<Matrix>& rVariable, Matrix& rValue) override { return this->BaseLaw().CalculateValue(rValues, rVariable, rValue); }

    int Check(
        const Properties& rMaterialProperties,
        const ConstitutiveLaw::GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

protected:
    SizeType GetBaseStrainSize() const override { return TVoigtSize; }

private:
    using ComponentsType = std::array<double, TVoigtSize>;

    ComponentsType mStrain{};               /// At the end of the last step, as the rest
    ComponentsType mStress{};               /// Total stress
    ComponentsType mViscousStress{};
    double mStoredEnergy = 0.0;
    double mDissipation = 0.0;
    double mWork = 0.0;

    /// The shear components of the strain are twice the ones of the tensor
    static constexpr std::size_t NumberOfNormalComponents = TVoigtSize == 1 ? 1 : (TVoigtSize == 3 ? 2 : 3);

    /// Coefficients of the step: exp(-dt / tau) and B
    static std::array<double, 2> CalculateCoefficients(Parameters& rValues);

    void InitializeResponse(Parameters& rValues, const StressMeasure Measure);

    void CalculateResponse(Parameters& rValues, const StressMeasure Measure);

    void FinalizeResponse(Parameters& rValues, const StressMeasure Measure);

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

}; // Class ViscousStabilisationLaw

} // namespace Kratos
