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
#include <cmath>
#include <cstddef>

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_constitutive/small_strains/implicit/models/von_mises_flow_model.h"

namespace Kratos
{

/**
 * @class VonMisesIsotropicHardeningModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Von Mises plasticity with linear and exponential isotropic hardening, for ImplicitIntegrator
 * @details The yield stress is
 *
 *     k(p) = YIELD_STRESS + ISOTROPIC_HARDENING_MODULUS p + (EXPONENTIAL_SATURATION_YIELD_STRESS - YIELD_STRESS) (1 - exp(-HARDENING_EXPONENT p))
 *
 * where p is the accumulated plastic strain. The last three parameters are optional. It is the reference model of the implicit
 * integrator, because its solution and its consistent tangent have a closed form, see
 * J.C. Simo, T.J.R. Hughes, Computational Inelasticity, 1998, chapter 3.
 */
class VonMisesIsotropicHardeningModel
    : public VonMisesFlowModel<VonMisesIsotropicHardeningModel>
{
public:
    double YieldStress = 0.0;
    double HardeningModulus = 0.0;
    double SaturationStress = 0.0;      /// Final increment of the yield stress due to the exponential hardening
    double HardeningExponent = 0.0;

    VonMisesIsotropicHardeningModel() = default;

    explicit VonMisesIsotropicHardeningModel(ConstitutiveLaw::Parameters& rValues)
    {
        ImplicitModelUtilities::CalculateElasticModuli(rValues, BulkModulus, ShearModulus);
        YieldStress = ImplicitModelUtilities::GetParameter(YIELD_STRESS, rValues);
        HardeningModulus = ImplicitModelUtilities::GetParameter(ISOTROPIC_HARDENING_MODULUS, rValues, 0.0);
        SaturationStress = ImplicitModelUtilities::GetParameter(EXPONENTIAL_SATURATION_YIELD_STRESS, rValues, YieldStress) - YieldStress;
        HardeningExponent = ImplicitModelUtilities::GetParameter(HARDENING_EXPONENT, rValues, 0.0);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        ImplicitModelUtilities::CheckElasticModuli(rMaterialProperties);
        ImplicitModelUtilities::CheckPositive(YIELD_STRESS, rMaterialProperties);
        KRATOS_ERROR_IF(rMaterialProperties.Has(EXPONENTIAL_SATURATION_YIELD_STRESS) != rMaterialProperties.Has(HARDENING_EXPONENT))
            << "EXPONENTIAL_SATURATION_YIELD_STRESS and HARDENING_EXPONENT must be defined together." << std::endl;
        return 0;
    }

    /// Internal variables that can be written. Returns false if the model does not have the variable
    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == ACCUMULATED_PLASTIC_STRAIN || rVariable == EQUIVALENT_PLASTIC_STRAIN) {
            rValue = rState[6];
            return true;
        }
        return false;
    }

    template<class T>
    T CalculateYieldStress(const T& rPlasticStrain) const
    {
        using std::exp;
        return YieldStress + HardeningModulus * rPlasticStrain + SaturationStress * (1.0 - exp(-HardeningExponent * rPlasticStrain));
    }

    double CalculateHardeningSlope(const double PlasticStrain) const
    {
        return HardeningModulus + SaturationStress * HardeningExponent * std::exp(-HardeningExponent * PlasticStrain);
    }

    template<class T>
    T CalculateResistance(const T& rPlasticIncrement, const T& rPlasticStrain, const double DeltaTime) const
    {
        return CalculateYieldStress(rPlasticStrain);
    }

    std::array<double, 2> CalculateResistanceSlopes(const double PlasticIncrement, const double PlasticStrain, const double DeltaTime) const
    {
        return {0.0, CalculateHardeningSlope(PlasticStrain)};
    }

    /// The step size is the relative excess over the yield stress of the elastic predictor
    double CalculateElasticPredictorFunction(const StateType& rPreviousState, const StrainType& rStrainIncrement, const double StepSize) const
    {
        return CalculateTrialStress(rPreviousState, rStrainIncrement) / CalculateYieldStress(rPreviousState[6]) - 1.0 - StepSize;
    }

    bool IsElastic(const StateType& rPreviousState, const StrainType& rStrainIncrement, const double DeltaTime) const
    {
        return CalculateTrialStress(rPreviousState, rStrainIncrement) <= CalculateYieldStress(rPreviousState[6]);
    }
};

} // namespace Kratos
