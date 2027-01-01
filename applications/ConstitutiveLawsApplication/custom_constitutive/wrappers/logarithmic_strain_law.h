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
#include "custom_utilities/logarithmic_strain_utilities.h"

namespace Kratos
{

/**
 * @class LogarithmicStrainLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Finite strain law made with a small strain one that receives the logarithmic strain
 * @details The small strain law gives the stress T conjugate to E = 1/2 ln(F^T F), and its tangent. The second
 * Piola-Kirchhoff stress and its tangent, which is exact and symmetric if the one of the small strain law is, come from
 * LogarithmicStrainUtilities. See C. Miehe, N. Apel, M. Lambrecht, Anisotropic additive plasticity in the logarithmic strain
 * space, Comput. Methods Appl. Mech. Engrg. 191, 2002.
 *
 * - The elastic and the plastic strains are added in the logarithmic space. With isotropic laws it is equivalent to the
 *   multiplicative decomposition for coaxial loading. It is an approximation with large rotations of the plastic flow and with
 *   large anisotropic plastic strains.
 * - The initial strain and stress are the ones of the logarithmic space.
 * - In plane stress the small strain law solves the thickness strain. As in the other plane stress laws, the determinant of the
 *   deformation gradient is the one in the plane, and the thickness of the element is the initial one.
 * - The variables of the small strain law, such as PLASTIC_STRAIN_VECTOR, have six components in the logarithmic space.
 */
template<std::size_t TVoigtSize>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) LogarithmicStrainLaw
    : public Wrapper3DLaw<TVoigtSize>
{
public:
    using BaseType = Wrapper3DLaw<TVoigtSize>;
    using typename BaseType::Data3D;
    using Utilities = LogarithmicStrainUtilities;

    KRATOS_CLASS_POINTER_DEFINITION(LogarithmicStrainLaw);

    using BaseType::BaseType;
    LogarithmicStrainLaw() = default;
    LogarithmicStrainLaw(const LogarithmicStrainLaw& rOther) = default;

    ConstitutiveLaw::Pointer Clone() const override;

    ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters) const override;

    ConstitutiveLaw::Pointer Create(
        Kratos::Parameters NewParameters,
        const Properties& rProperties) const override;

    ConstitutiveLaw::StressMeasure GetStressMeasure() override { return ConstitutiveLaw::StressMeasure_PK2; }

    ConstitutiveLaw::StrainMeasure GetStrainMeasure() override { return ConstitutiveLaw::StrainMeasure_Deformation_Gradient; }

    void GetLawFeatures(ConstitutiveLaw::Features& rFeatures) override;

    void CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    void InitializeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { InitializeResponse(rValues); }
    void InitializeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { InitializeResponse(rValues); }
    void InitializeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { InitializeResponse(rValues); }
    void InitializeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override { InitializeResponse(rValues); }

    void FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { FinalizeResponse(rValues); }
    void FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { FinalizeResponse(rValues); }
    void FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { FinalizeResponse(rValues); }
    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override { FinalizeResponse(rValues); }

    using BaseType::CalculateValue;
    double& CalculateValue(ConstitutiveLaw::Parameters& rValues, const Variable<double>& rVariable, double& rValue) override;
    Vector& CalculateValue(ConstitutiveLaw::Parameters& rValues, const Variable<Vector>& rVariable, Vector& rValue) override;
    Matrix& CalculateValue(ConstitutiveLaw::Parameters& rValues, const Variable<Matrix>& rVariable, Matrix& rValue) override;

    int Check(
        const Properties& rMaterialProperties,
        const ConstitutiveLaw::GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

private:
    /// Strain, stress and tangent of a plane stress law in the logarithmic space
    struct PlaneStressData
    {
        Matrix DeformationGradient;
        Vector Strain;
        Vector Stress;
        Matrix Tangent;
    };

    /// In plane stress the base law is a plane stress one, because the logarithmic strains in the plane do not depend on the thickness
    bool IsPlaneStress() const { return TVoigtSize == 3 && this->mpBaseLaw && this->mpBaseLaw->GetStrainSize() == 3; }

    ConstitutiveLaw::SizeType GetBaseStrainSize() const override { return IsPlaneStress() ? 3 : 6; }

    /// Calls a function with the parameters of the small strain law
    template<class TFunction>
    void ExecuteInLogarithmicSpace(
        ConstitutiveLaw::Parameters& rValues,
        const TFunction& rFunction);

    void InitializeResponse(ConstitutiveLaw::Parameters& rValues);

    void FinalizeResponse(ConstitutiveLaw::Parameters& rValues);

    /// Response in the initial configuration (PK2), or in the current one (Kirchhoff) multiplied by a factor
    void CalculateResponse(
        ConstitutiveLaw::Parameters& rValues,
        const bool IsSpatial,
        const bool DivideByJacobian);

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
