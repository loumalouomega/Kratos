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
 * @class StressStateReductionLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Plane stress (3 components) and uniaxial (1) laws that use a three-dimensional one
 * @details The element gives some strains (m), and the others (c) are the ones with zero stress. They are computed with
 *
 *     e_c <- e_c - D_cc^-1 s_c     until |s_c| is small
 *
 * and the tangent is the condensed one, D_mm - D_mc D_cc^-1 D_cm. In plane stress (c) are zz, yz and xz, and with uniaxial
 * stress all the components except xx. The thickness strain of the last step is in OUT_OF_PLANE_STRAIN.
 *
 * If there is not a solution, for example when a softening law is unstable in the thickness, there is an error. When the
 * ProcessInfo has LOCAL_INTEGRATION_FAILURE_ALLOWED the law gives instead the stress of the last iteration, and
 * LOCAL_INTEGRATION_FAILED is true so that the strategy can use a smaller step.
 *
 * The strains are small, or the Green-Lagrange ones with small values: the 3D law does not receive the deformation gradient.
 * References:
 * - R. de Borst. The zero-normal-stress condition in plane-stress and shell elastoplasticity. Communications in Applied
 *   Numerical Methods 7, 29-33 (1991).
 * - S. Klinkel, S. Govindjee. Using finite strain 3D-material models in beam and shell elements. Engineering Computations
 *   19, 254-271 (2002).
 * @tparam TVoigtSize The size of the strain vector of the element
 */
template<std::size_t TVoigtSize>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) StressStateReductionLaw
    : public Wrapper3DLaw<TVoigtSize>
{
public:
    static_assert(TVoigtSize == 1 || TVoigtSize == 3, "Only plane stress and uniaxial laws");

    /// Number of components with zero stress
    static constexpr std::size_t ConstrainedSize = TVoigtSize == 3 ? 3 : 5;

    using BaseType = Wrapper3DLaw<TVoigtSize>;
    using typename BaseType::Data3D;
    using Parameters = ConstitutiveLaw::Parameters;
    using ConstrainedVector = std::array<double, ConstrainedSize>;

    KRATOS_CLASS_POINTER_DEFINITION(StressStateReductionLaw);

    using BaseType::BaseType;
    StressStateReductionLaw() = default;
    StressStateReductionLaw(const StressStateReductionLaw& rOther) = default;

    ConstitutiveLaw::Pointer Clone() const override;

    ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters) const override;

    ConstitutiveLaw::Pointer Create(
        Kratos::Parameters NewParameters,
        const Properties& rProperties) const override;

    ConstitutiveLaw::StressMeasure GetStressMeasure() override { return this->BaseLaw().GetStressMeasure(); }

    ConstitutiveLaw::StrainMeasure GetStrainMeasure() override { return this->BaseLaw().GetStrainMeasure(); }

    void GetLawFeatures(ConstitutiveLaw::Features& rFeatures) override;

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const ConstitutiveLaw::GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    /// The strains of the components with zero stress are saved at the end of the step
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
    bool Has(const Variable<bool>& rVariable) override;
    bool Has(const Variable<double>& rVariable) override;

    using BaseType::GetValue;
    bool& GetValue(const Variable<bool>& rVariable, bool& rValue) override;
    double& GetValue(const Variable<double>& rVariable, double& rValue) override;

    /// TANGENT_MODULUS, which the truss elements need, is the one with zero stress in the other directions
    using BaseType::CalculateValue;
    double& CalculateValue(Parameters& rValues, const Variable<double>& rVariable, double& rValue) override;
    Vector& CalculateValue(Parameters& rValues, const Variable<Vector>& rVariable, Vector& rValue) override;
    Matrix& CalculateValue(Parameters& rValues, const Variable<Matrix>& rVariable, Matrix& rValue) override;

private:
    /// Strains of the components with zero stress at the end of the last step
    ConstrainedVector mConstrainedStrain{};

    bool mIntegrationFailed = false;

    /// Position of a component with zero stress in the vectors of the 3D law
    static constexpr std::size_t GetConstrainedIndex3D(const std::size_t Index)
    {
        if constexpr (TVoigtSize == 3) return Index == 0 ? 2 : Index + 3;
        else return Index + 1;
    }

    /// Solves for the strains with zero stress, and then calls a function with the parameters of the 3D law and the condensed tangent
    template<class TFunction>
    void SolveAndExecute(
        Parameters& rValues,
        const ConstitutiveLaw::StressMeasure Measure,
        const TFunction& rFunction);

    /// Strains of the element, also when it only gives the deformation gradient
    void SetElementStrain(
        Parameters& rValues,
        Vector& rStrain3D) const;

    void CalculateResponse(Parameters& rValues, const ConstitutiveLaw::StressMeasure Measure);

    void InitializeResponse(Parameters& rValues, const ConstitutiveLaw::StressMeasure Measure);

    void FinalizeResponse(Parameters& rValues, const ConstitutiveLaw::StressMeasure Measure);

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
