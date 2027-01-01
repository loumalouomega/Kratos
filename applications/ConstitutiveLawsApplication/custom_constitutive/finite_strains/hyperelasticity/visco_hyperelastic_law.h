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
#include <vector>

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "custom_constitutive/finite_strains/hyperelasticity/hyperelastic_potential_law.h"

namespace Kratos
{

/**
 * @class ViscoHyperelasticLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Viscoelasticity at large strain, for rubber, over any law of HyperelasticPotentialLaw
 * @details The stress is the one of the elastic law plus the ones of some Maxwell branches, which only have the isochoric part of the stress:
 *
 *     S = S_vol + S_iso + sum_i H_i,       dH_i / dt + H_i / t_i = b_i dS_iso / dt
 *
 * b_i are VISCO_HYPERELASTIC_RATIOS, and t_i are VISCO_HYPERELASTIC_TIMES. The parameters of the elastic law are the ones of a very slow load. If the data are a Prony
 * series g_i of the instantaneous modulus, b_i = g_i / (1 - sum_j g_j). Each step is exact if S_iso is linear in the time. J.C. Simo, On a fully three-dimensional
 * finite-strain viscoelastic damage model: formulation and computational aspects, Comput. Methods Appl. Mech. Engrg. 60, 1987. G.A. Holzapfel, On large strain
 * viscoelasticity: continuum formulation and finite element applications to elastomeric structures, Int. J. Numer. Methods Engrg. 39, 1996.
 *
 * Temperature (optional): the times are multiplied by a_T, with log10(a_T) = -WLF_C1 (T - T_0) / (WLF_C2 + T - T_0). T_0 is REFERENCE_TEMPERATURE, and T the TEMPERATURE of the nodes.
 * M.L. Williams, R.F. Landel, J.D. Ferry, The temperature dependence of relaxation mechanisms in amorphous polymers and other glass-forming liquids, J. Am. Chem. Soc. 77, 1955.
 *
 * Mullins effect (optional): S_iso is multiplied by 1 - erf((W_max - W) / (m + b W_max)) / r, where W is the isochoric energy and W_max its largest value until now. The
 * parameters are MULLINS_R, MULLINS_M and MULLINS_BETA (0 by default). R.W. Ogden, D.G. Roxburgh, A pseudo-elastic model for the Mullins effect in filled rubber,
 * Proc. R. Soc. Lond. A 455, 1999.
 *
 * The elastic law is in the material file, and its parameters are in the properties with the ones of this law:
 *
 *     "constitutive_law" : {"name" : "ViscoHyperelastic3DLaw", "base_law" : "HyperElasticMooneyRivlin3DLaw"}
 *
 * STRAIN_ENERGY is the one of the elastic law, without the branches and the Mullins effect. MULLINS_DAMAGE is the factor erf() / r. The laws without volumetric part,
 * as the foam, have viscosity in all their stress.
 * @tparam THypothesis The assumption of the elements that use the law
 */
template<LawHypothesis THypothesis>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) ViscoHyperelasticLaw
    : public HyperelasticPotentialLaw<THypothesis>
{
public:
    ///@name Type Definitions
    ///@{

    using BaseType = HyperelasticPotentialLaw<THypothesis>;
    using typename BaseType::GeometryType;
    using typename BaseType::Kinematics;
    using typename BaseType::Response;
    using typename BaseType::Tensor;
    using typename BaseType::VoigtVector;

    KRATOS_CLASS_POINTER_DEFINITION(ViscoHyperelasticLaw);

    ///@}
    ///@name Life Cycle
    ///@{

    ViscoHyperelasticLaw() = default;

    explicit ViscoHyperelasticLaw(ConstitutiveLaw::Pointer pElasticLaw);

    ViscoHyperelasticLaw(const ViscoHyperelasticLaw& rOther);

    ViscoHyperelasticLaw& operator=(const ViscoHyperelasticLaw& rOther) = delete;

    ///@}
    ///@name Operations
    ///@{

    ConstitutiveLaw::Pointer Clone() const override;

    ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters) const override;

    ConstitutiveLaw::Pointer Create(
        Kratos::Parameters NewParameters,
        const Properties& rProperties) const override;

    bool RequiresFinalizeMaterialResponse() override { return true; }

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    void FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { FinalizeResponse(rValues, false); }
    void FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { FinalizeResponse(rValues, false); }
    void FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { FinalizeResponse(rValues, true); }
    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override { FinalizeResponse(rValues, true); }

    using BaseType::Has;
    using BaseType::GetValue;

    /// MULLINS_DAMAGE, at the end of the last step
    bool Has(const Variable<double>& rVariable) override;

    double& GetValue(const Variable<double>& rVariable, double& rValue) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

    bool HasVolumetricPart() const override { return ElasticLaw().HasVolumetricPart(); }

    /// With the branches. Before, PrepareResponse gives the data of the step
    Response CalculateIsochoricResponse(
        const Properties& rProperties,
        const Kinematics& rKinematics) const override;

    Response CalculateVolumetricResponse(
        const Properties& rProperties,
        const Kinematics& rKinematics) const override { return ElasticLaw().CalculateVolumetricResponse(rProperties, rKinematics); }

    double GetInitialShearModulus(const Properties& rProperties) const override { return ElasticLaw().GetInitialShearModulus(rProperties); }

    double GetInitialBulkModulus(const Properties& rProperties) const override { return ElasticLaw().GetInitialBulkModulus(rProperties); }

    ///@}

protected:
    void PrepareResponse(ConstitutiveLaw::Parameters& rValues) override;

private:
    ///@name Member Variables
    ///@{

    ConstitutiveLaw::Pointer mpElasticLaw = nullptr;

    // State at the end of the last step
    std::vector<VoigtVector> mBranchStresses;
    VoigtVector mElasticStress{};    /// Isochoric, with the Mullins effect
    double mMaximumEnergy = 0.0;
    double mDamage = 0.0;            /// Of Mullins
    double mInverseShift = 0.0;      /// 1 / a_T. Zero before the first step

    // Data of the current step, from PrepareResponse
    std::vector<double> mBranchFactors;
    std::vector<double> mBranchDecays;
    double mCurrentInverseShift = 1.0;
    double mElasticFactor = 1.0;
    VoigtVector mHistory{};

    ///@}
    ///@name Private Operations
    ///@{

    const BaseType& ElasticLaw() const
    {
        KRATOS_ERROR_IF_NOT(mpElasticLaw) << "The law needs the setting \"base_law\" in the material file, with the name of a hyperelastic law." << std::endl;
        return static_cast<const BaseType&>(*mpElasticLaw);
    }

    /// Isochoric stress of the elastic law, with the Mullins effect. It gives the damage
    Response CalculateElasticResponse(
        const Properties& rProperties,
        const Kinematics& rKinematics,
        double& rDamage) const;

    void FinalizeResponse(
        ConstitutiveLaw::Parameters& rValues,
        const bool IsSpatial);

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

    ///@}

}; // Class ViscoHyperelasticLaw

} // namespace Kratos
