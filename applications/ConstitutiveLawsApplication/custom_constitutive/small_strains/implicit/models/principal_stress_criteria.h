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
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_utilities/dual_number.h"

namespace Kratos
{

/**
 * @class PlasticStrainSoftening
 * @ingroup ConstitutiveLawsApplication
 * @brief A strength parameter that falls with the equivalent plastic strain: r + (p - r) exp(-kappa / kappa_f)
 * @details kappa_f is SOFTENING_PLASTIC_STRAIN. With SOFTENING_REFERENCE_LENGTH it is multiplied by the quotient of this length and the size of the
 * element, so the energy of a band of elements does not depend on the mesh
 */
class PlasticStrainSoftening
{
public:
    PlasticStrainSoftening() = default;

    explicit PlasticStrainSoftening(ConstitutiveLaw::Parameters& rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        const Properties& r_properties = rValues.GetMaterialProperties();
        if (!Utilities::HasParameter(SOFTENING_PLASTIC_STRAIN, r_properties)) return;
        mRate = 1.0 / Utilities::GetParameter(SOFTENING_PLASTIC_STRAIN, rValues);
        if (Utilities::HasParameter(SOFTENING_REFERENCE_LENGTH, r_properties)) {
            mRate *= Utilities::CalculateRegularizationLength(r_properties, rValues.GetElementGeometry()) / Utilities::GetParameter(SOFTENING_REFERENCE_LENGTH, rValues);
        }
    }

    static void Check(const Properties& rMaterialProperties)
    {
        for (const auto* p_variable : {&SOFTENING_PLASTIC_STRAIN, &SOFTENING_REFERENCE_LENGTH}) {
            if (ImplicitModelUtilities::HasParameter(*p_variable, rMaterialProperties)) ImplicitModelUtilities::CheckPositive(*p_variable, rMaterialProperties);
        }
    }

    template<class T>
    T Calculate(const double Peak, const double Residual, const T& rPlasticStrain) const
    {
        using std::exp;
        if (mRate == 0.0 || Peak == Residual) return T(Peak);
        return Residual + (Peak - Residual) * exp(-mRate * rPlasticStrain);
    }

private:
    double mRate = 0.0;
};

/**
 * @class HoekBrownCriterion
 * @ingroup ConstitutiveLawsApplication
 * @brief The generalised criterion of Hoek and Brown for rock masses, for PrincipalStressPlasticityModel
 * @details With compression positive, s_1 >= s_2 >= s_3 and q = s_1 - s_3:
 *
 *     q = sigma_ci (m_b s_3 / sigma_ci + s)^a
 *     m_b = m_i exp((GSI - 100) / (28 - 14 D)),  s = exp((GSI - 100) / (9 - 3 D)),  a = 1/2 + (exp(-GSI / 15) - exp(-20 / 3)) / 6
 *
 * It is solved as f = S(q) - s_3 = 0, where S is the value of s_3 on the surface. S is a convex function with a finite derivative, also in the apex,
 * where the one of the usual form is infinite. The direction of the flow is (1 - sin(psi), 0, -(1 + sin(psi))). The dilatancy angle psi is the constant
 * DILATANCY_ANGLE, or it is the one of a potential with the same form and the parameter HOEK_BROWN_DILATION_RATIO * m_b, so 1 is associated flow.
 *
 * The strength reduction divides the shear strength of the Mohr envelope by STRENGTH_REDUCTION_FACTOR, without changing the normal stress. With
 * t = dS/dq = (1 - sin(phi)) / (2 sin(phi)), where phi is the friction angle of the tangent to the envelope, a point (q, S) becomes
 *
 *     1 + 2 t' = sqrt(1 + 4 F^2 t (1 + t)),  q' = q (1 + 2 t') / (F^2 (1 + 2 t)),  S' = S + q t / (1 + 2 t) - q' t' / (1 + 2 t')
 *
 * and t' is also dS'/dq'.
 *
 * E. Hoek, C. Carranza-Torres, B. Corkum, Hoek-Brown failure criterion, 2002 edition, Proc. NARMS-TAC Conference, Toronto, 2002.
 */
class HoekBrownCriterion
{
public:
    static constexpr bool HasCorners = true;

    explicit HoekBrownCriterion(ConstitutiveLaw::Parameters& rValues)
        : mSoftening(rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        const Properties& r_properties = rValues.GetMaterialProperties();
        mStrength = Utilities::GetParameter(UNIAXIAL_COMPRESSIVE_STRENGTH, rValues);
        mUsesIndex = Utilities::HasParameter(GEOLOGICAL_STRENGTH_INDEX, r_properties);
        if (mUsesIndex) {
            mIntactM = Utilities::GetParameter(HOEK_BROWN_MI, rValues);
            mIndex = Utilities::GetParameter(GEOLOGICAL_STRENGTH_INDEX, rValues);
            mResidualIndex = Utilities::GetParameter(RESIDUAL_GEOLOGICAL_STRENGTH_INDEX, rValues, mIndex);
            mDisturbance = Utilities::GetParameter(DISTURBANCE_FACTOR, rValues, 0.0);
        } else {
            mM = Utilities::GetParameter(HOEK_BROWN_MB, rValues);
            mS = Utilities::GetParameter(HOEK_BROWN_S, rValues);
            mA = Utilities::GetParameter(HOEK_BROWN_A, rValues, 0.5);
        }
        mHasConstantDilatancy = Utilities::HasParameter(DILATANCY_ANGLE, r_properties);
        if (mHasConstantDilatancy) mSinDilatancy = std::sin(Utilities::GetParameter(DILATANCY_ANGLE, rValues) * Globals::Pi / 180.0);
        else mDilationRatio = Utilities::GetParameter(HOEK_BROWN_DILATION_RATIO, rValues);
        mReduction = Utilities::GetParameter(STRENGTH_REDUCTION_FACTOR, rValues, 1.0);
    }

    static void Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckPositive(UNIAXIAL_COMPRESSIVE_STRENGTH, rMaterialProperties);
        if (Utilities::HasParameter(GEOLOGICAL_STRENGTH_INDEX, rMaterialProperties)) {
            Utilities::CheckPositive(HOEK_BROWN_MI, rMaterialProperties);
            for (const auto* p_variable : {&GEOLOGICAL_STRENGTH_INDEX, &RESIDUAL_GEOLOGICAL_STRENGTH_INDEX}) {
                if (rMaterialProperties.Has(*p_variable)) KRATOS_ERROR_IF_NOT(rMaterialProperties[*p_variable] > 0.0 && rMaterialProperties[*p_variable] <= 100.0) << p_variable->Name() << " must be between 0 and 100." << std::endl;
            }
            if (rMaterialProperties.Has(DISTURBANCE_FACTOR)) KRATOS_ERROR_IF_NOT(rMaterialProperties[DISTURBANCE_FACTOR] >= 0.0 && rMaterialProperties[DISTURBANCE_FACTOR] <= 1.0) << "DISTURBANCE_FACTOR must be between 0 and 1." << std::endl;
        } else {
            KRATOS_ERROR_IF_NOT(Utilities::HasParameter(HOEK_BROWN_MB, rMaterialProperties)) << "GEOLOGICAL_STRENGTH_INDEX or HOEK_BROWN_MB must be defined." << std::endl;
            Utilities::CheckPositive(HOEK_BROWN_MB, rMaterialProperties);
            Utilities::CheckNotNegative(HOEK_BROWN_S, rMaterialProperties);
            if (rMaterialProperties.Has(HOEK_BROWN_A)) KRATOS_ERROR_IF_NOT(rMaterialProperties[HOEK_BROWN_A] >= 0.5 && rMaterialProperties[HOEK_BROWN_A] <= 1.0) << "HOEK_BROWN_A must be between 0.5 and 1." << std::endl;
        }
        if (rMaterialProperties.Has(DILATANCY_ANGLE)) {
            KRATOS_ERROR_IF_NOT(rMaterialProperties[DILATANCY_ANGLE] >= 0.0 && rMaterialProperties[DILATANCY_ANGLE] < 90.0) << "DILATANCY_ANGLE must be between 0 and 90 degrees." << std::endl;
        } else {
            KRATOS_ERROR_IF_NOT(Utilities::HasParameter(HOEK_BROWN_DILATION_RATIO, rMaterialProperties)) << "DILATANCY_ANGLE or HOEK_BROWN_DILATION_RATIO must be defined." << std::endl;
            Utilities::CheckPositive(HOEK_BROWN_DILATION_RATIO, rMaterialProperties);
        }
        if (Utilities::HasParameter(STRENGTH_REDUCTION_FACTOR, rMaterialProperties)) Utilities::CheckPositive(STRENGTH_REDUCTION_FACTOR, rMaterialProperties);
        PlasticStrainSoftening::Check(rMaterialProperties);
    }

    /// The value of the surface for the largest and the smallest compressions, and the sine of the dilatancy angle
    template<class T>
    void CalculateSurface(const T& rLargest, const T& rSmallest, const T& rPlasticStrain, T& rYield, T& rSinDilatancy) const
    {
        const auto parameters = CalculateParameters(rPlasticStrain);
        T difference = rLargest - rSmallest, stress, slope;
        // The surface continues with the value of the apex
        if (!(difference > 0.0)) difference = T(0.0);
        if (mReduction == 1.0) {
            CalculatePoint(difference, parameters, stress, slope);
        } else {
            const T original = CalculateOriginalDifference(difference, parameters);
            T original_stress, original_slope, reduced_difference;
            CalculatePoint(original, parameters, original_stress, original_slope);
            Reduce(original, original_slope, reduced_difference, slope);
            stress = original_stress + original * original_slope / (1.0 + 2.0 * original_slope) - difference * slope / (1.0 + 2.0 * slope);
        }
        rYield = stress - rSmallest;

        const T sin_friction = 1.0 / (1.0 + 2.0 * slope);
        if (!mHasConstantDilatancy) rSinDilatancy = 1.0 / (1.0 + 2.0 / mDilationRatio * slope);
        else if (sin_friction < mSinDilatancy) rSinDilatancy = sin_friction;
        else rSinDilatancy = T(mSinDilatancy);
    }

    static constexpr bool HasApex()
    {
        return true;
    }

    /// Compression of the apex, which is negative
    template<class T>
    T CalculateApex(const T& rPlasticStrain) const
    {
        const auto parameters = CalculateParameters(rPlasticStrain);
        return -parameters.S * mStrength / parameters.M;
    }

private:
    template<class T>
    struct CriterionParameters
    {
        T M, S, A;
    };

    PlasticStrainSoftening mSoftening;
    double mStrength;
    bool mUsesIndex;
    double mIntactM = 0.0, mIndex = 0.0, mResidualIndex = 0.0, mDisturbance = 0.0;
    double mM = 0.0, mS = 0.0, mA = 0.5;
    bool mHasConstantDilatancy;
    double mSinDilatancy = 0.0, mDilationRatio = 1.0;
    double mReduction;

    template<class T>
    CriterionParameters<T> CalculateParameters(const T& rPlasticStrain) const
    {
        using std::exp;
        if (!mUsesIndex) return {T(mM), T(mS), T(mA)};
        const T index = mSoftening.Calculate(mIndex, mResidualIndex, rPlasticStrain);
        return {mIntactM * exp((index - 100.0) / (28.0 - 14.0 * mDisturbance)), exp((index - 100.0) / (9.0 - 3.0 * mDisturbance)), 0.5 + (exp(index / -15.0) - std::exp(-20.0 / 3.0)) / 6.0};
    }

    /// S(q) and t = dS/dq
    template<class T>
    void CalculatePoint(const T& rDifference, const CriterionParameters<T>& rParameters, T& rStress, T& rSlope) const
    {
        using std::pow;
        T power = T(0.0);
        rSlope = T(0.0);
        if (rDifference > 1.0e-14 * mStrength) {
            power = pow(rDifference / mStrength, 1.0 / rParameters.A);
            rSlope = power * mStrength / (rDifference * rParameters.A * rParameters.M);
        }
        rStress = (power - rParameters.S) * mStrength / rParameters.M;
    }

    /// q' and t'
    template<class T>
    void Reduce(const T& rDifference, const T& rSlope, T& rReducedDifference, T& rReducedSlope) const
    {
        using std::sqrt;
        const double square = mReduction * mReduction;
        const T root = sqrt(1.0 + 4.0 * square * rSlope * (1.0 + rSlope));
        rReducedSlope = 0.5 * (root - 1.0);
        rReducedDifference = rDifference * root / (square * (1.0 + 2.0 * rSlope));
    }

    /// The point of the surface without reduction that gives the difference of stresses of the reduced one
    template<class T>
    T CalculateOriginalDifference(const T& rReducedDifference, const CriterionParameters<T>& rParameters) const
    {
        const double target = GetScalarValue(rReducedDifference);
        if (!(target > 0.0)) return T(0.0);
        const CriterionParameters<DualNumber<1>> parameters = {DualNumber<1>(GetScalarValue(rParameters.M)), DualNumber<1>(GetScalarValue(rParameters.S)), DualNumber<1>(GetScalarValue(rParameters.A))};
        double lower = target * std::min(mReduction, mReduction * mReduction), upper = target * std::max(mReduction, mReduction * mReduction);
        double original = 0.5 * (lower + upper), derivative = 1.0;
        for (std::size_t i = 0; i < 60; ++i) {
            DualNumber<1> stress, slope, reduced, reduced_slope;
            const auto variable = DualNumber<1>::Variable(original, 0);
            CalculatePoint(variable, parameters, stress, slope);
            Reduce(variable, slope, reduced, reduced_slope);
            const double residual = reduced.Value - target;
            derivative = reduced.Derivatives[0];
            (residual > 0.0 ? upper : lower) = original;
            double next = original - residual / derivative;
            if (!(next >= lower && next <= upper)) next = 0.5 * (lower + upper);
            const bool has_converged = std::abs(next - original) <= 1.0e-15 * original;
            original = next;
            if (has_converged) break;
        }
        // One more iteration gives the derivatives
        T stress, slope, reduced, reduced_slope;
        const T value = T(original);
        CalculatePoint(value, rParameters, stress, slope);
        Reduce(value, slope, reduced, reduced_slope);
        return value - (reduced - rReducedDifference) / derivative;
    }
};

/**
 * @class MohrCoulombCriterion
 * @ingroup ConstitutiveLawsApplication
 * @brief The criterion of Mohr and Coulomb with its corners, for PrincipalStressPlasticityModel
 * @details With compression positive: f = (s_1 - s_3) - (s_1 + s_3) sin(phi) - 2 c cos(phi). STRENGTH_REDUCTION_FACTOR divides c and tan(phi)
 */
class MohrCoulombCriterion
{
public:
    static constexpr bool HasCorners = true;

    explicit MohrCoulombCriterion(ConstitutiveLaw::Parameters& rValues)
        : mSoftening(rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        const double reduction = Utilities::GetParameter(STRENGTH_REDUCTION_FACTOR, rValues, 1.0);
        const double cohesion = Utilities::GetParameter(COHESION, rValues), angle = Utilities::GetParameter(FRICTION_ANGLE, rValues);
        mCohesion = cohesion / reduction;
        mResidualCohesion = Utilities::GetParameter(RESIDUAL_COHESION, rValues, cohesion) / reduction;
        mTangent = std::tan(angle * Globals::Pi / 180.0) / reduction;
        mResidualTangent = std::tan(Utilities::GetParameter(RESIDUAL_FRICTION_ANGLE, rValues, angle) * Globals::Pi / 180.0) / reduction;
        mSinDilatancy = std::sin(Utilities::GetParameter(DILATANCY_ANGLE, rValues) * Globals::Pi / 180.0);
    }

    static void Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckNotNegative(COHESION, rMaterialProperties);
        Utilities::CheckDefined(FRICTION_ANGLE, rMaterialProperties);
        Utilities::CheckDefined(DILATANCY_ANGLE, rMaterialProperties);
        if (Utilities::HasParameter(RESIDUAL_COHESION, rMaterialProperties)) Utilities::CheckNotNegative(RESIDUAL_COHESION, rMaterialProperties);
        for (const auto* p_variable : {&FRICTION_ANGLE, &DILATANCY_ANGLE, &RESIDUAL_FRICTION_ANGLE}) {
            if (rMaterialProperties.Has(*p_variable)) KRATOS_ERROR_IF_NOT(rMaterialProperties[*p_variable] >= 0.0 && rMaterialProperties[*p_variable] < 90.0) << p_variable->Name() << " must be between 0 and 90 degrees." << std::endl;
        }
        KRATOS_ERROR_IF(rMaterialProperties.Has(COHESION) && rMaterialProperties.Has(FRICTION_ANGLE) && rMaterialProperties[COHESION] == 0.0 && rMaterialProperties[FRICTION_ANGLE] == 0.0) << "COHESION and FRICTION_ANGLE are zero." << std::endl;
        if (Utilities::HasParameter(STRENGTH_REDUCTION_FACTOR, rMaterialProperties)) Utilities::CheckPositive(STRENGTH_REDUCTION_FACTOR, rMaterialProperties);
        PlasticStrainSoftening::Check(rMaterialProperties);
    }

    template<class T>
    void CalculateSurface(const T& rLargest, const T& rSmallest, const T& rPlasticStrain, T& rYield, T& rSinDilatancy) const
    {
        T cohesion, sin_friction, cos_friction;
        CalculateParameters(rPlasticStrain, cohesion, sin_friction, cos_friction);
        rYield = (rLargest - rSmallest) - (rLargest + rSmallest) * sin_friction - 2.0 * cohesion * cos_friction;
        rSinDilatancy = sin_friction < mSinDilatancy ? sin_friction : T(mSinDilatancy);
    }

    bool HasApex() const
    {
        return mTangent > 0.0 && mResidualTangent > 0.0;
    }

    template<class T>
    T CalculateApex(const T& rPlasticStrain) const
    {
        T cohesion, sin_friction, cos_friction;
        CalculateParameters(rPlasticStrain, cohesion, sin_friction, cos_friction);
        return -cohesion * cos_friction / sin_friction;
    }

protected:
    PlasticStrainSoftening mSoftening;
    double mCohesion, mResidualCohesion, mTangent, mResidualTangent, mSinDilatancy;

    template<class T>
    void CalculateParameters(const T& rPlasticStrain, T& rCohesion, T& rSinFriction, T& rCosFriction) const
    {
        using std::sqrt;
        rCohesion = mSoftening.Calculate(mCohesion, mResidualCohesion, rPlasticStrain);
        const T tangent = mSoftening.Calculate(mTangent, mResidualTangent, rPlasticStrain);
        rCosFriction = 1.0 / sqrt(1.0 + tangent * tangent);
        rSinFriction = tangent * rCosFriction;
    }
};

/**
 * @class SmoothMohrCoulombCriterion
 * @ingroup ConstitutiveLawsApplication
 * @brief The criterion of Mohr and Coulomb without corners, for PrincipalStressPlasticityModel
 * @details With tension positive, and the angle of Lode sin(3 theta) = -3 sqrt(3) / 2 J_3 / J_2^(3/2), between -30 and 30 degrees:
 *
 *     f = I_1 / 3 sin(phi) + sqrt(J_2 K^2 + a^2 sin(phi)^2) - c cos(phi),   K = cos(theta) - sin(phi) sin(theta) / sqrt(3)
 *
 * Near the corners, where |theta| is larger than LODE_ROUNDING_ANGLE (25 degrees by default), K is the polynomial of second degree in sin(3 theta)
 * with the same value and derivatives. a is APEX_ROUNDING c cot(phi) (0.05 by default). The surface is always inside of the one with corners. The potential is the same
 * function with the dilatancy angle, and with the same value of a sin(phi).
 *
 * A. J. Abbo, S. W. Sloan, A smooth hyperbolic approximation to the Mohr-Coulomb yield criterion, Computers & Structures 54, 1995.
 */
class SmoothMohrCoulombCriterion : public MohrCoulombCriterion
{
public:
    static constexpr bool HasCorners = false;

    explicit SmoothMohrCoulombCriterion(ConstitutiveLaw::Parameters& rValues)
        : MohrCoulombCriterion(rValues)
    {
        mApexRounding = ImplicitModelUtilities::GetParameter(APEX_ROUNDING, rValues, 0.05);
        mSinTransition = std::sin(3.0 * ImplicitModelUtilities::GetParameter(LODE_ROUNDING_ANGLE, rValues, 25.0) * Globals::Pi / 180.0);
    }

    static void Check(const Properties& rMaterialProperties)
    {
        MohrCoulombCriterion::Check(rMaterialProperties);
        if (rMaterialProperties.Has(LODE_ROUNDING_ANGLE)) KRATOS_ERROR_IF_NOT(rMaterialProperties[LODE_ROUNDING_ANGLE] > 0.0 && rMaterialProperties[LODE_ROUNDING_ANGLE] <= 29.5) << "LODE_ROUNDING_ANGLE must be between 0 and 29.5 degrees." << std::endl;
        if (rMaterialProperties.Has(APEX_ROUNDING)) KRATOS_ERROR_IF_NOT(rMaterialProperties[APEX_ROUNDING] > 0.0 && rMaterialProperties[APEX_ROUNDING] < 1.0) << "APEX_ROUNDING must be between 0 and 1." << std::endl;
        KRATOS_ERROR_IF(rMaterialProperties.Has(COHESION) && rMaterialProperties[COHESION] == 0.0) << "The smooth criterion of Mohr and Coulomb needs a positive COHESION." << std::endl;
    }

    /// The value of the surface for the three principal compressions, and the direction of the flow
    template<class T>
    void CalculateSurface(const std::array<T, 3>& rStress, const T& rPlasticStrain, T& rYield, std::array<T, 3>& rFlow) const
    {
        using std::sqrt;
        T cohesion, sin_friction, cos_friction;
        CalculateParameters(rPlasticStrain, cohesion, sin_friction, cos_friction);
        const T sin_dilatancy = sin_friction < mSinDilatancy ? sin_friction : T(mSinDilatancy);

        // Tension positive from here
        const T mean = -(rStress[0] + rStress[1] + rStress[2]) / 3.0;
        const std::array<T, 3> deviator = {-rStress[0] - mean, -rStress[1] - mean, -rStress[2] - mean};
        const T j2 = 0.5 * (deviator[0] * deviator[0] + deviator[1] * deviator[1] + deviator[2] * deviator[2]);
        const T rounding = mApexRounding * cohesion * cos_friction;       // a sin(phi)
        const bool has_deviator = GetScalarValue(j2) > 1.0e-24 * GetScalarValue(mean * mean + rounding * rounding);
        T sin_lode = T(0.0), root_j2 = T(0.0);
        if (has_deviator) {
            root_j2 = sqrt(j2);
            sin_lode = -1.5 * std::sqrt(3.0) * deviator[0] * deviator[1] * deviator[2] / (j2 * root_j2);
            if (sin_lode > 1.0) sin_lode = T(1.0);
            else if (sin_lode < -1.0) sin_lode = T(-1.0);
        }
        T factor, derivative;
        CalculateLodeFunction(sin_lode, sin_friction, factor, derivative);
        rYield = mean * sin_friction + sqrt(j2 * factor * factor + rounding * rounding) - cohesion * cos_friction;

        // The gradient of the potential: d(J_2 K^2) = K^2 dJ_2 + 2 J_2 K K' d(sin(3 theta))
        CalculateLodeFunction(sin_lode, sin_dilatancy, factor, derivative);
        const T root = sqrt(j2 * factor * factor + rounding * rounding);
        for (std::size_t i = 0; i < 3; ++i) {
            T term = factor * factor * deviator[i];
            if (has_deviator) {
                const T third = deviator[i] * deviator[i] - 2.0 / 3.0 * j2;       // dJ_3
                term += 2.0 * factor * derivative * (-1.5 * std::sqrt(3.0) * third / root_j2 - 1.5 * sin_lode * deviator[i]);
            }
            rFlow[i] = -(sin_dilatancy / 3.0 + 0.5 * term / root);
        }
    }

    template<class T>
    T CalculateApex(const T& rPlasticStrain) const
    {
        return (1.0 - mApexRounding) * MohrCoulombCriterion::CalculateApex(rPlasticStrain);
    }

    /**
     * @brief Estimation of the stress and the plastic multiplier near the apex, where the deviator is small compared with the rounding
     * @param rTrial The compressions of the elastic prediction
     * @param StiffnessRatio Bulk modulus divided by 2 G
     * @return false if the prediction is not beyond the apex, or if the flow has no volume
     */
    bool EstimateNearApex(
        const std::array<double, 3>& rTrial,
        const double PlasticStrain,
        const double StiffnessRatio,
        std::array<double, 4>& rUnknowns) const
    {
        double cohesion, sin_friction, cos_friction;
        CalculateParameters(PlasticStrain, cohesion, sin_friction, cos_friction);
        const double mean = (rTrial[0] + rTrial[1] + rTrial[2]) / 3.0, apex = CalculateApex(PlasticStrain), sin_dilatancy = std::min(sin_friction, mSinDilatancy);
        if (mean >= apex || sin_dilatancy == 0.0) return false;
        rUnknowns[3] = (apex - mean) / (StiffnessRatio * sin_dilatancy);
        const double factor = 1.0 / (1.0 + 0.5 * rUnknowns[3] / (mApexRounding * cohesion * cos_friction));
        for (std::size_t i = 0; i < 3; ++i) rUnknowns[i] = apex + factor * (rTrial[i] - mean);
        return true;
    }

private:
    double mApexRounding, mSinTransition;

    /// K and its derivative with respect to sin(3 theta)
    template<class T>
    void CalculateLodeFunction(const T& rSinLode, const T& rSinAngle, T& rValue, T& rDerivative) const
    {
        using std::asin;
        using std::cos;
        using std::sin;
        const bool is_near_corner = GetScalarValue(rSinLode) > mSinTransition || GetScalarValue(rSinLode) < -mSinTransition;
        const T point = is_near_corner ? T(GetScalarValue(rSinLode) > 0.0 ? mSinTransition : -mSinTransition) : rSinLode;
        const T angle = asin(point) / 3.0;
        const T slope = rSinAngle / std::sqrt(3.0), sine = sin(angle), cosine = cos(angle), triple_cosine = cos(3.0 * angle);
        rValue = cosine - slope * sine;
        const T first = -sine - slope * cosine;
        rDerivative = first / (3.0 * triple_cosine);
        if (is_near_corner) {
            const T second = (-rValue + 3.0 * first * point / triple_cosine) / (9.0 * triple_cosine * triple_cosine);
            const T distance = rSinLode - point;
            rValue += distance * (rDerivative + 0.5 * second * distance);
            rDerivative += second * distance;
        }
    }
};

} // namespace Kratos
