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
#include "custom_utilities/finite_strain_response_utilities.h"
#include "custom_utilities/law_hypothesis.h"

namespace Kratos
{

/**
 * @class HyperelasticPotentialLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Common part of the isotropic hyperelastic laws defined by a potential W = W_iso + U(J)
 * @details The potential always works in three dimensions. This class has the volumetric part, U(J) = K/2 (J - 1)^2, the stress
 * measures and the assumptions of the elements. In plane stress the stretch of the thickness is the solution of S_zz = 0.
 *
 * K is BULK_MODULUS. If it is not given, POISSON_RATIO gives it with the initial shear modulus of the potential.
 *
 * The volumetric and isochoric parts are calculated separately, as the viscoelastic laws at large strain need. The potentials without
 * this division have all their stress in the isochoric part, and HasVolumetricPart is false.
 *
 * If K is much larger than the shear modulus, the displacement elements lock. Use elements with mixed formulation.
 * @tparam THypothesis The assumption of the elements that use the law
 */
template<LawHypothesis THypothesis>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) HyperelasticPotentialLaw
    : public SmallStrainModelLaw<GetHypothesisStrainSize(THypothesis)>
{
public:
    ///@name Type Definitions
    ///@{

    static constexpr std::size_t VoigtSize = GetHypothesisStrainSize(THypothesis);

    using BaseType = SmallStrainModelLaw<VoigtSize>;
    using VoigtVector = FiniteStrainResponseUtilities::VoigtVector;
    using VoigtMatrix = FiniteStrainResponseUtilities::VoigtMatrix;
    using Tensor = FiniteStrainResponseUtilities::Tensor;
    using GeometryType = ConstitutiveLaw::GeometryType;

    KRATOS_CLASS_POINTER_DEFINITION(HyperelasticPotentialLaw);

    /// Energy of a part of the potential, second Piola-Kirchhoff stress and its derivative with respect to the Green-Lagrange strain
    struct Response
    {
        double Energy = 0.0;
        VoigtVector Stress{};
        VoigtMatrix Tangent{};

        Response& operator+=(const Response& rOther);
    };

    /// Right Cauchy-Green tensor
    struct Kinematics
    {
        Tensor C;
        Tensor InverseC;
        double J;

        explicit Kinematics(const Tensor& rC);
    };

    ///@}
    ///@name Operations
    ///@{

    typename ConstitutiveLaw::StressMeasure GetStressMeasure() override { return ConstitutiveLaw::StressMeasure_PK2; }

    typename ConstitutiveLaw::StrainMeasure GetStrainMeasure() override { return ConstitutiveLaw::StrainMeasure_GreenLagrange; }

    void GetLawFeatures(typename ConstitutiveLaw::Features& rFeatures) override;

    bool RequiresFinalizeMaterialResponse() override { return false; }

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override {}

    void CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override {}

    /// STRAIN_ENERGY, and OUT_OF_PLANE_STRAIN (Green-Lagrange) of the plane stress laws
    double& CalculateValue(
        ConstitutiveLaw::Parameters& rValues,
        const Variable<double>& rVariable,
        double& rValue) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

    ///@}
    ///@name Parts of the potential
    ///@{

    virtual bool HasVolumetricPart() const { return true; }

    /// Isochoric part, or the complete potential if it does not have a volumetric part
    virtual Response CalculateIsochoricResponse(
        const Properties& rProperties,
        const Kinematics& rKinematics) const;

    virtual Response CalculateVolumetricResponse(
        const Properties& rProperties,
        const Kinematics& rKinematics) const;

    virtual double GetInitialShearModulus(const Properties& rProperties) const { return 0.0; }

    virtual double GetInitialBulkModulus(const Properties& rProperties) const;

    ///@}

protected:
    ///@name Tools
    ///@{

    /// rTangent += Factor A x B
    static void AddProduct(const double Factor, const VoigtVector& rA, const VoigtVector& rB, VoigtMatrix& rTangent);

    /// rTangent += Factor (A_ik A_jl + A_il A_jk) / 2
    static void AddSymmetricProduct(const double Factor, const Tensor& rA, VoigtMatrix& rTangent);

    /// It is called before the calculation of the response. The laws with memory prepare here the data of the step
    virtual void PrepareResponse(ConstitutiveLaw::Parameters& rValues) {}

    /// Right Cauchy-Green tensor from the strain or from the deformation gradient, and the response with it
    Response CalculateElementResponse(
        ConstitutiveLaw::Parameters& rValues,
        const bool IsSpatial,
        Tensor& rC) const;

    ///@}

private:
    ///@name Private Operations
    ///@{

    Response CalculateResponse(
        const Properties& rProperties,
        const Tensor& rC) const;

    /// Response with zero normal stress in the thickness. It writes C_zz
    Response CalculatePlaneStressResponse(
        const Properties& rProperties,
        Tensor& rC) const;

    void CalculateMaterialResponse(
        ConstitutiveLaw::Parameters& rValues,
        const bool IsSpatial,
        const bool DivideByJacobian);

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    }

    ///@}

}; // Class HyperelasticPotentialLaw

/**
 * @class InvariantHyperelasticLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Hyperelastic law with an isochoric potential W(I1, I2)
 * @tparam TPotential Class with the functions Calculate and Check of the potentials in invariant_potentials.h
 */
template<class TPotential, LawHypothesis THypothesis>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) InvariantHyperelasticLaw
    : public HyperelasticPotentialLaw<THypothesis>
{
public:
    using BaseType = HyperelasticPotentialLaw<THypothesis>;
    using typename BaseType::Response;
    using typename BaseType::Kinematics;
    using typename BaseType::Tensor;

    KRATOS_CLASS_POINTER_DEFINITION(InvariantHyperelasticLaw);

    ConstitutiveLaw::Pointer Clone() const override
    {
        return Kratos::make_shared<InvariantHyperelasticLaw>(*this);
    }

    Response CalculateIsochoricResponse(
        const Properties& rProperties,
        const Kinematics& rKinematics) const override;

    double GetInitialShearModulus(const Properties& rProperties) const override;

    int Check(
        const Properties& rMaterialProperties,
        const ConstitutiveLaw::GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

private:
    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    }

}; // Class InvariantHyperelasticLaw

/**
 * @class StretchHyperelasticLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Hyperelastic law with a potential that is a function of the principal stretches
 * @details The stress and the tangent are calculated in the principal axes. The quotients of differences between two axes come from
 * functions that are exact for any difference of the stretches, also zero, so the equal stretches do not need a perturbation.
 * J.C. Simo, R.L. Taylor, Quasi-incompressible finite elasticity in principal stretches, Comput. Methods Appl. Mech. Engrg. 85, 1991
 * @tparam TPotential Class with the functions of the potentials in stretch_potentials.h
 */
template<class TPotential, LawHypothesis THypothesis>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) StretchHyperelasticLaw
    : public HyperelasticPotentialLaw<THypothesis>
{
public:
    using BaseType = HyperelasticPotentialLaw<THypothesis>;
    using typename BaseType::Response;
    using typename BaseType::Kinematics;
    using typename BaseType::Tensor;
    using typename BaseType::VoigtVector;

    KRATOS_CLASS_POINTER_DEFINITION(StretchHyperelasticLaw);

    ConstitutiveLaw::Pointer Clone() const override
    {
        return Kratos::make_shared<StretchHyperelasticLaw>(*this);
    }

    bool HasVolumetricPart() const override { return TPotential::HasVolumetricPart; }

    Response CalculateIsochoricResponse(
        const Properties& rProperties,
        const Kinematics& rKinematics) const override;

    double GetInitialShearModulus(const Properties& rProperties) const override;

    double GetInitialBulkModulus(const Properties& rProperties) const override;

    int Check(
        const Properties& rMaterialProperties,
        const ConstitutiveLaw::GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

private:
    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    }

}; // Class StretchHyperelasticLaw

} // namespace Kratos
