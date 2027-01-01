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

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_utilities/dual_number.h"
#include "custom_utilities/local_newton_solver.h"
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

/**
 * @class CriticalStateModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Modified Cam-Clay, and the Barcelona Basic Model for unsaturated soils, for SmallStrainImplicitLaw
 * @details With the pressure p and the volumetric strains positive in compression, and v = 1 + e_0, where e_0 is the initial void ratio:
 *
 *     f = q^2 + M^2 (p + p_s) (p - p_0) = 0
 *     p + p_t = p_r exp( v eps_v_e / kappa ),    dp_c / p_c = v / (lambda - kappa) deps_v_p
 *
 * Modified Cam-Clay has p_0 = p_c, p_s = p_t and associated flow. p_t is a small tensile strength (TENSILE_PRESSURE_OFFSET, 0 by default).
 *
 * The Barcelona model, with the suction s and the net stress (the total one plus the pressure of the air):
 *
 *     p_0 / p_ref = (p_c / p_ref)^((lambda - kappa) / (lambda(s) - kappa)),    lambda(s) = lambda ((1 - r) exp(-beta s) + r),    p_s = p_t + k_s s
 *     flow:                deps_v_p : deps_q_p = M^2 (2 p + p_s - p_0) : 2 a q
 *     second surface:      s - s_0 = 0,    ds_0 / (s_0 + p_at) = v / (lambda_s - kappa_s) deps_v_p,    with the same plastic volumetric strain
 *     elastic strain:      deps_v_e = kappa_s / v ds / (s + p_at)
 *
 * Without suction it is the Cam-Clay model, except for the factor a. By default a = M (9 - M) (3 - M) / (9 (6 - M)) lambda / (lambda - kappa), the value of the authors, which gives K_0 = 1 - sin(phi) in one
 * dimensional compression. The second surface is only used if SUCTION_YIELD_LIMIT (the initial s_0) is defined.
 *
 * The elastic stress comes from a potential, so the closed cycles do not create energy. With SHEAR_MODULUS the shear modulus is constant. With POISSON_RATIO it is proportional to the pressure, G = g (p + p_t),
 * with the potential (p_r / k) exp(k eps_v + 3/2 k g eps_q^2), where k = v / kappa. Then the pressure also depends on the shear strain.
 *
 * The initial stress gives the initial elastic strain. The initial p_c is PRE_CONSOLIDATION_STRESS or, with OVER_CONSOLIDATION_RATIO, that number multiplied by the p_c of the surface that contains the initial stress.
 * It is at least the last one. The initial pressure plus p_t must be positive.
 *
 * The strains of the trial and the solution have the same direction in the deviatoric plane, so there are three unknowns: the elastic volumetric strain, the ratio between the elastic shear strain and the one of the
 * trial, and the plastic multiplier. If Newton does not converge the step is divided.
 *
 * Other parameters: CRITICAL_STATE_LINE (M, constant with the Lode angle), NORMAL_COMPRESSION_SLOPE (lambda) and SWELLING_SLOPE (kappa), both in the plane v - ln p, INITIAL_VOID_RATIO. For the suction:
 * COMPRESSION_SLOPE_RATIO (r), SUCTION_STIFFENING_RATE (beta), COLLAPSE_REFERENCE_PRESSURE (p_ref), SUCTION_COHESION_SLOPE (k_s), SUCTION_REFERENCE_PRESSURE (p_at, the atmospheric pressure), SUCTION_SWELLING_SLOPE (kappa_s),
 * SUCTION_COMPRESSION_SLOPE (lambda_s), FLOW_NON_ASSOCIATIVITY (a) and INITIAL_SUCTION (0 by default). The suction is the nodal historical variable SUCTION, or the value given to the law with SetValue.
 *
 * References: K.H. Roscoe, J.B. Burland, On the generalised stress-strain behaviour of wet clay, Engineering Plasticity, 1968. E.E. Alonso, A. Gens, A. Josa, A constitutive model for partially saturated soils,
 * Geotechnique 40, 1990. R.I. Borja, S.R. Lee, Cam-Clay plasticity, part I: implicit integration of elasto-plastic constitutive relations, Comput. Methods Appl. Mech. Engrg. 78, 1990.
 *
 * @tparam TUseSuction false for Cam-Clay, true for the Barcelona model
 */
template<bool TUseSuction>
class CriticalStateModel
{
public:
    static constexpr bool IntegratesItself = true;
    static constexpr std::size_t StrainSize = 6;

    /// Elastic strain, p_c, plastic volumetric strain, p_r and s_0
    static constexpr std::size_t StateSize = 10;

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateStrainMatrixType = std::array<StrainType, StateSize>;

    explicit CriticalStateModel(ConstitutiveLaw::Parameters& rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        const Properties& r_properties = rValues.GetMaterialProperties();
        mSlope = Utilities::GetParameter(CRITICAL_STATE_LINE, rValues);
        mLambda = Utilities::GetParameter(NORMAL_COMPRESSION_SLOPE, rValues);
        mKappa = Utilities::GetParameter(SWELLING_SLOPE, rValues);
        mSpecificVolume = 1.0 + Utilities::GetParameter(INITIAL_VOID_RATIO, rValues);
        mTensilePressure = Utilities::GetParameter(TENSILE_PRESSURE_OFFSET, rValues, 0.0);
        mStiffness = mSpecificVolume / mKappa;
        mHardening = mSpecificVolume / (mLambda - mKappa);
        mHasConstantShearModulus = Utilities::HasParameter(SHEAR_MODULUS, r_properties);
        if (mHasConstantShearModulus) {
            mShearModulus = Utilities::GetParameter(SHEAR_MODULUS, rValues);
        } else {
            const double poisson_ratio = Utilities::GetParameter(POISSON_RATIO, rValues);
            mShearModulus = 1.5 * (1.0 - 2.0 * poisson_ratio) / (1.0 + poisson_ratio) * mStiffness;
        }
        mInitialConsolidation = Utilities::GetParameter(PRE_CONSOLIDATION_STRESS, rValues, 0.0);
        mOverConsolidationRatio = Utilities::GetParameter(OVER_CONSOLIDATION_RATIO, rValues, 1.0);

        if constexpr (TUseSuction) {
            mFlowFactor = Utilities::HasParameter(FLOW_NON_ASSOCIATIVITY, r_properties) ? Utilities::GetParameter(FLOW_NON_ASSOCIATIVITY, rValues)
                : mSlope * (9.0 - mSlope) * (3.0 - mSlope) / (9.0 * (6.0 - mSlope)) * mLambda / (mLambda - mKappa);
            mSlopeRatio = Utilities::GetParameter(COMPRESSION_SLOPE_RATIO, rValues);
            mStiffeningRate = Utilities::GetParameter(SUCTION_STIFFENING_RATE, rValues);
            mReferencePressure = Utilities::GetParameter(COLLAPSE_REFERENCE_PRESSURE, rValues);
            mCohesionSlope = Utilities::GetParameter(SUCTION_COHESION_SLOPE, rValues);
            mAtmosphericPressure = Utilities::GetParameter(SUCTION_REFERENCE_PRESSURE, rValues);
            mSuctionSwelling = Utilities::GetParameter(SUCTION_SWELLING_SLOPE, rValues);
            mInitialSuction = Utilities::GetParameter(INITIAL_SUCTION, rValues, 0.0);
            mHasSuctionSurface = Utilities::HasParameter(SUCTION_YIELD_LIMIT, r_properties);
            if (mHasSuctionSurface) {
                mSuctionLimit = std::max(Utilities::GetParameter(SUCTION_YIELD_LIMIT, rValues), mInitialSuction);
                mSuctionHardening = mSpecificVolume / (Utilities::GetParameter(SUCTION_COMPRESSION_SLOPE, rValues) - mSuctionSwelling);
            }
            mSuction = mInitialSuction;
            const auto& r_geometry = rValues.GetElementGeometry();
            if (r_geometry[0].SolutionStepsDataHas(SUCTION)) {
                const Vector& r_N = rValues.GetShapeFunctionsValues();
                double suction = 0.0;
                for (std::size_t i = 0; i < r_geometry.size(); ++i) suction += r_N[i] * r_geometry[i].FastGetSolutionStepValue(SUCTION);
                SetSuction(suction);
            }
        }
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckPositive(CRITICAL_STATE_LINE, rMaterialProperties);
        Utilities::CheckPositive(SWELLING_SLOPE, rMaterialProperties);
        Utilities::CheckPositive(NORMAL_COMPRESSION_SLOPE, rMaterialProperties);
        Utilities::CheckPositive(INITIAL_VOID_RATIO, rMaterialProperties);
        const double lambda = rMaterialProperties[NORMAL_COMPRESSION_SLOPE], kappa = rMaterialProperties[SWELLING_SLOPE];
        KRATOS_ERROR_IF_NOT(lambda > kappa) << "NORMAL_COMPRESSION_SLOPE must be larger than SWELLING_SLOPE." << std::endl;
        if (Utilities::HasParameter(SHEAR_MODULUS, rMaterialProperties)) {
            Utilities::CheckPositive(SHEAR_MODULUS, rMaterialProperties);
        } else {
            KRATOS_ERROR_IF_NOT(Utilities::HasParameter(POISSON_RATIO, rMaterialProperties)) << "SHEAR_MODULUS or POISSON_RATIO must be defined." << std::endl;
            KRATOS_ERROR_IF_NOT(rMaterialProperties[POISSON_RATIO] > -1.0 && rMaterialProperties[POISSON_RATIO] < 0.5) << "POISSON_RATIO must be between -1 and 0.5." << std::endl;
        }
        KRATOS_ERROR_IF_NOT(Utilities::HasParameter(PRE_CONSOLIDATION_STRESS, rMaterialProperties) || Utilities::HasParameter(OVER_CONSOLIDATION_RATIO, rMaterialProperties))
            << "PRE_CONSOLIDATION_STRESS or OVER_CONSOLIDATION_RATIO must be defined." << std::endl;
        if (rMaterialProperties.Has(OVER_CONSOLIDATION_RATIO)) KRATOS_ERROR_IF_NOT(rMaterialProperties[OVER_CONSOLIDATION_RATIO] >= 1.0) << "OVER_CONSOLIDATION_RATIO must not be smaller than 1." << std::endl;
        if (Utilities::HasParameter(PRE_CONSOLIDATION_STRESS, rMaterialProperties)) Utilities::CheckPositive(PRE_CONSOLIDATION_STRESS, rMaterialProperties);
        if (Utilities::HasParameter(TENSILE_PRESSURE_OFFSET, rMaterialProperties)) Utilities::CheckNotNegative(TENSILE_PRESSURE_OFFSET, rMaterialProperties);

        if constexpr (TUseSuction) {
            Utilities::CheckPositive(COMPRESSION_SLOPE_RATIO, rMaterialProperties);
            KRATOS_ERROR_IF_NOT(lambda * std::min(1.0, rMaterialProperties[COMPRESSION_SLOPE_RATIO]) > kappa) << "NORMAL_COMPRESSION_SLOPE multiplied by COMPRESSION_SLOPE_RATIO must be larger than SWELLING_SLOPE." << std::endl;
            Utilities::CheckPositive(COLLAPSE_REFERENCE_PRESSURE, rMaterialProperties);
            Utilities::CheckPositive(SUCTION_REFERENCE_PRESSURE, rMaterialProperties);
            for (const auto* p_variable : {&SUCTION_STIFFENING_RATE, &SUCTION_COHESION_SLOPE, &SUCTION_SWELLING_SLOPE}) Utilities::CheckNotNegative(*p_variable, rMaterialProperties);
            if (Utilities::HasParameter(FLOW_NON_ASSOCIATIVITY, rMaterialProperties)) Utilities::CheckPositive(FLOW_NON_ASSOCIATIVITY, rMaterialProperties);
            else KRATOS_ERROR_IF_NOT(rMaterialProperties[CRITICAL_STATE_LINE] < 3.0) << "CRITICAL_STATE_LINE must be smaller than 3." << std::endl;
            if (Utilities::HasParameter(SUCTION_YIELD_LIMIT, rMaterialProperties)) {
                Utilities::CheckNotNegative(SUCTION_YIELD_LIMIT, rMaterialProperties);
                Utilities::CheckPositive(SUCTION_COMPRESSION_SLOPE, rMaterialProperties);
                KRATOS_ERROR_IF_NOT(rMaterialProperties[SUCTION_COMPRESSION_SLOPE] > rMaterialProperties[SUCTION_SWELLING_SLOPE]) << "SUCTION_COMPRESSION_SLOPE must be larger than SUCTION_SWELLING_SLOPE." << std::endl;
            }
        }
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == PRE_CONSOLIDATION_STRESS) rValue = rState[6];
        else if (rVariable == PLASTIC_VOLUMETRIC_COMPRESSION) rValue = rState[7];
        else if (TUseSuction && rVariable == SUCTION_YIELD_LIMIT) rValue = rState[9];
        else return false;
        return true;
    }

    /// For the models that have this one in parallel with another one
    void ScaleShearModulus(const double Factor)
    {
        mShearModulus *= Factor;
    }

    void SetSuction(const double Suction)
    {
        mSuction = std::max(Suction, 0.0);
    }

    void SetInitialSuction(const double Suction)
    {
        mInitialSuction = Suction;
        mSuctionLimit = std::max(mSuctionLimit, Suction);
    }

    /// Each normal component of the strain produced by the change of suction, positive in extension
    double CalculateFreeStrain() const
    {
        if constexpr (!TUseSuction) return 0.0;
        else return -mSuctionSwelling / (3.0 * mSpecificVolume) * std::log((mSuction + mAtmosphericPressure) / (mInitialSuction + mAtmosphericPressure));
    }

    StateType CalculateInitialState(const StrainType& rInitialStress) const
    {
        const double pressure = -VoigtOperations::Trace(rInitialStress) / 3.0;
        KRATOS_ERROR_IF_NOT(pressure + mTensilePressure > 0.0) << "The critical state models need an initial compressive stress, but the initial pressure is " << pressure << " and TENSILE_PRESSURE_OFFSET is "
            << mTensilePressure << "." << std::endl;
        const StrainType deviator = VoigtOperations::Deviator(rInitialStress);
        const double q = VoigtOperations::VonMisesNormOfDeviator(deviator);
        StateType state{};
        const double shear_modulus = mHasConstantShearModulus ? mShearModulus : mShearModulus * (pressure + mTensilePressure);
        const double shear_strain = q / (3.0 * shear_modulus);
        const double volumetric_strain = mHasConstantShearModulus ? 0.0 : -1.5 * mShearModulus * shear_strain * shear_strain;
        for (std::size_t i = 0; i < 6; ++i) state[i] = i < 3 ? 0.5 * deviator[i] / shear_modulus - volumetric_strain / 3.0 : deviator[i] / shear_modulus;
        state[8] = pressure + mTensilePressure;

        // The surface through the initial stress
        const double strength_pressure = mTensilePressure + mCohesionSlope * mInitialSuction;
        double consolidation = pressure + q * q / (mSlope * mSlope * (pressure + strength_pressure));
        KRATOS_ERROR_IF_NOT(consolidation > 0.0 || mInitialConsolidation > 0.0) << "With a zero initial stress PRE_CONSOLIDATION_STRESS must be defined." << std::endl;
        if (TUseSuction && consolidation > 0.0) consolidation = mReferencePressure * std::pow(consolidation / mReferencePressure, 1.0 / CalculateCollapseExponent(mInitialSuction));
        state[6] = std::max(consolidation * (mInitialConsolidation > 0.0 ? 1.0 : mOverConsolidationRatio), mInitialConsolidation);
        state[9] = mSuctionLimit;
        return state;
    }

    bool Integrate(
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const double DeltaTime,
        StateType& rState,
        StateStrainMatrixType* pStateDerivative,
        std::size_t& rIterations) const
    {
        constexpr std::size_t maximum_substeps = 256;
        const double size = mStiffness * std::abs(VoigtOperations::Trace(rStrainIncrement));
        for (std::size_t substeps = size > 3.0 ? static_cast<std::size_t>(std::min(size / 3.0, 64.0)) + 1 : 1; substeps <= maximum_substeps; substeps *= 2) {
            if (pStateDerivative) {
                using DualType = DualNumber<6>;
                std::array<DualType, StateSize> state;
                if (!IntegrateWithSubsteps(rPreviousState, rStrainIncrement, substeps, state, rIterations)) continue;
                for (std::size_t i = 0; i < StateSize; ++i) {
                    rState[i] = state[i].Value;
                    (*pStateDerivative)[i] = state[i].Derivatives;
                }
                return true;
            }
            if (IntegrateWithSubsteps(rPreviousState, rStrainIncrement, substeps, rState, rIterations)) return true;
        }
        return false;
    }

    template<class T>
    void CalculateStress(const std::array<T, StateSize>& rState, std::array<T, 6>& rStress) const
    {
        using std::exp;
        std::array<T, 6> strain;
        for (std::size_t i = 0; i < 6; ++i) strain[i] = rState[i];
        const T volumetric_strain = -VoigtOperations::Trace(strain);
        const auto deviator = VoigtOperations::StrainToStressComponents(VoigtOperations::Deviator(strain));
        const T pressure = CalculateShiftedPressure(volumetric_strain, T(2.0 / 3.0 * VoigtOperations::StressContraction(deviator, deviator)), rState[8]);
        const T shear_modulus = mHasConstantShearModulus ? T(mShearModulus) : mShearModulus * pressure;
        for (std::size_t i = 0; i < 6; ++i) rStress[i] = 2.0 * shear_modulus * deviator[i] - (i < 3 ? T(pressure - mTensilePressure) : T(0.0));
    }

    /// The elastic energy, which is zero without elastic strain
    double CalculateStrainEnergy(const StateType& rState) const
    {
        StrainType strain;
        std::copy(rState.begin(), rState.begin() + 6, strain.begin());
        const double volumetric_strain = -VoigtOperations::Trace(strain);
        const auto deviator = VoigtOperations::StrainToStressComponents(VoigtOperations::Deviator(strain));
        const double square = 2.0 / 3.0 * VoigtOperations::StressContraction(deviator, deviator);
        const double energy = (CalculateShiftedPressure(volumetric_strain, square, rState[8]) - rState[8]) / mStiffness - mTensilePressure * volumetric_strain;
        return mHasConstantShearModulus ? energy + 1.5 * mShearModulus * square : energy;
    }

private:
    double mSlope, mLambda, mKappa, mSpecificVolume, mTensilePressure;
    double mStiffness, mHardening;              /// v / kappa and v / (lambda - kappa)
    double mShearModulus;                       /// Or its quotient with the pressure
    bool mHasConstantShearModulus;
    double mInitialConsolidation, mOverConsolidationRatio;
    double mFlowFactor = 1.0;
    double mSlopeRatio = 1.0, mStiffeningRate = 0.0, mReferencePressure = 1.0, mCohesionSlope = 0.0, mAtmosphericPressure = 1.0, mSuctionSwelling = 0.0;
    double mSuction = 0.0, mInitialSuction = 0.0;
    bool mHasSuctionSurface = false;
    double mSuctionLimit = 0.0, mSuctionHardening = 0.0;

    /// The trial state of a substep. The strains are positive in compression
    template<class T>
    struct TrialState
    {
        T VolumetricStrain;             /// Elastic
        T ShearStrainSquare;            /// eps_q^2
        T Consolidation;                /// p_c at the beginning
        T ElasticReference;             /// p_r
        T SuctionStrain;                /// The smallest plastic volumetric strain that the second surface allows in the substep

        template<class TOther>
        TrialState<TOther> Convert() const
        {
            return {TOther(GetScalarValue(VolumetricStrain)), TOther(GetScalarValue(ShearStrainSquare)), TOther(GetScalarValue(Consolidation)), TOther(GetScalarValue(ElasticReference)), TOther(GetScalarValue(SuctionStrain))};
        }
    };

    /// (lambda - kappa) / (lambda(s) - kappa)
    double CalculateCollapseExponent(const double Suction) const
    {
        return (mLambda - mKappa) / (mLambda * ((1.0 - mSlopeRatio) * std::exp(-mStiffeningRate * Suction) + mSlopeRatio) - mKappa);
    }

    /// p + p_t
    template<class T>
    T CalculateShiftedPressure(const T& rVolumetricStrain, const T& rShearStrainSquare, const T& rReference) const
    {
        using std::exp;
        T exponent = mStiffness * rVolumetricStrain;
        if (!mHasConstantShearModulus) exponent += 1.5 * mStiffness * mShearModulus * rShearStrainSquare;
        return rReference * exp(exponent);
    }

    /**
     * @brief The equations of a substep
     * @param rUnknowns Elastic volumetric strain, quotient of the elastic shear strain and the one of the trial, and plastic multiplier
     * @param UsesSuctionSurface If the second surface is active
     */
    template<class T>
    std::array<T, 3> CalculateResidual(
        const std::array<T, 3>& rUnknowns,
        const TrialState<T>& rTrial,
        const bool UsesSuctionSurface) const
    {
        using std::exp;
        using std::pow;
        const T square = rUnknowns[1] * rUnknowns[1] * rTrial.ShearStrainSquare;
        const T shifted_pressure = CalculateShiftedPressure(rUnknowns[0], square, rTrial.ElasticReference);
        const T pressure = shifted_pressure - mTensilePressure;
        const T triple_shear_modulus = mHasConstantShearModulus ? T(3.0 * mShearModulus) : 3.0 * mShearModulus * shifted_pressure;
        const T plastic_strain = UsesSuctionSurface ? rTrial.SuctionStrain : rTrial.VolumetricStrain - rUnknowns[0];
        T yield_pressure = rTrial.Consolidation * exp(mHardening * plastic_strain);
        if constexpr (TUseSuction) yield_pressure = mReferencePressure * pow(T(yield_pressure / mReferencePressure), CalculateCollapseExponent(mSuction));
        const double strength_pressure = mTensilePressure + mCohesionSlope * mSuction;

        std::array<T, 3> residual;
        if (UsesSuctionSurface) residual[0] = mStiffness * (rUnknowns[0] - rTrial.VolumetricStrain + rTrial.SuctionStrain);
        else residual[0] = mStiffness * (rUnknowns[0] - rTrial.VolumetricStrain + rUnknowns[2] * (2.0 * pressure + strength_pressure - yield_pressure) / yield_pressure);
        residual[1] = rUnknowns[1] * (1.0 + rUnknowns[2] * 2.0 * mFlowFactor * triple_shear_modulus / (mSlope * mSlope * yield_pressure)) - 1.0;
        residual[2] = triple_shear_modulus * triple_shear_modulus * square / (mSlope * mSlope * yield_pressure * yield_pressure)
            + (pressure + strength_pressure) * (pressure - yield_pressure) / (yield_pressure * yield_pressure);
        return residual;
    }

    /// The part of the volumetric plastic strain of the first surface
    double CalculateYieldStrain(const std::array<double, 3>& rUnknowns, const TrialState<double>& rTrial, const bool UsesSuctionSurface) const
    {
        const double pressure = CalculateShiftedPressure(rUnknowns[0], rUnknowns[1] * rUnknowns[1] * rTrial.ShearStrainSquare, rTrial.ElasticReference) - mTensilePressure;
        double yield_pressure = rTrial.Consolidation * std::exp(mHardening * (UsesSuctionSurface ? rTrial.SuctionStrain : rTrial.VolumetricStrain - rUnknowns[0]));
        if constexpr (TUseSuction) yield_pressure = mReferencePressure * std::pow(yield_pressure / mReferencePressure, CalculateCollapseExponent(mSuction));
        return rUnknowns[2] * (2.0 * pressure + mTensilePressure + mCohesionSlope * mSuction - yield_pressure) / yield_pressure;
    }

    bool SolveYieldSurface(
        const TrialState<double>& rTrial,
        const bool UsesSuctionSurface,
        std::array<double, 3>& rUnknowns,
        std::size_t& rIterations) const
    {
        typename LocalNewtonSolver<3>::Settings settings;
        settings.Tolerance = 1.0e-11;
        settings.MaximumIterations = 40;
        rUnknowns = {UsesSuctionSurface ? rTrial.VolumetricStrain - rTrial.SuctionStrain : rTrial.VolumetricStrain, 1.0, 0.0};
        const auto result = LocalNewtonSolver<3>::Solve(
            [&](const std::array<double, 3>& rX, std::array<double, 3>& rResidual) { rResidual = CalculateResidual(rX, rTrial, UsesSuctionSurface); },
            [&](const std::array<double, 3>& rX, std::array<std::array<double, 3>, 3>& rJacobian) { rJacobian = CalculateJacobian(rX, rTrial, UsesSuctionSurface); },
            rUnknowns, settings);
        rIterations += result.Iterations;
        return result.Status == LocalSolverStatus::Converged && rUnknowns[1] > 0.0 && rUnknowns[2] >= -1.0e-12 / mStiffness;
    }

    std::array<std::array<double, 3>, 3> CalculateJacobian(
        const std::array<double, 3>& rUnknowns,
        const TrialState<double>& rTrial,
        const bool UsesSuctionSurface) const
    {
        using DualType = DualNumber<3>;
        std::array<DualType, 3> unknowns;
        for (std::size_t i = 0; i < 3; ++i) unknowns[i] = DualType::Variable(rUnknowns[i], i);
        const auto residual = CalculateResidual(unknowns, rTrial.template Convert<DualType>(), UsesSuctionSurface);
        return {residual[0].Derivatives, residual[1].Derivatives, residual[2].Derivatives};
    }

    template<class T>
    bool IntegrateWithSubsteps(
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const std::size_t Substeps,
        std::array<T, StateSize>& rState,
        std::size_t& rIterations) const
    {
        using std::exp;
        using std::log;
        constexpr double tolerance = 1.0e-11;
        for (std::size_t i = 0; i < StateSize; ++i) rState[i] = rPreviousState[i];
        const double fraction = 1.0 / static_cast<double>(Substeps);
        for (std::size_t substep = 0; substep < Substeps; ++substep) {
            std::array<T, 6> strain;
            for (std::size_t i = 0; i < 6; ++i) {
                if constexpr (std::is_same_v<T, double>) strain[i] = rState[i] + fraction * rStrainIncrement[i];
                else strain[i] = rState[i] + fraction * T::Variable(rStrainIncrement[i], i);
            }
            const auto deviator = VoigtOperations::Deviator(strain);
            const auto tensor_deviator = VoigtOperations::StrainToStressComponents(deviator);
            TrialState<T> trial;
            trial.VolumetricStrain = -VoigtOperations::Trace(strain);
            trial.ShearStrainSquare = 2.0 / 3.0 * VoigtOperations::StressContraction(tensor_deviator, tensor_deviator);
            trial.Consolidation = rState[6];
            trial.ElasticReference = rState[8];
            trial.SuctionStrain = mHasSuctionSurface ? T(log((mSuction + mAtmosphericPressure) / (rState[9] + mAtmosphericPressure)) / mSuctionHardening) : T(-1.0e10);
            const auto values = trial.template Convert<double>();

            // The four options
            bool uses_yield_surface = false, uses_suction_surface = values.SuctionStrain > 0.0;
            std::array<double, 3> unknowns = {uses_suction_surface ? values.VolumetricStrain - values.SuctionStrain : values.VolumetricStrain, 1.0, 0.0};
            if (!(CalculateResidual(unknowns, values, uses_suction_surface)[2] <= tolerance)) {
                uses_yield_surface = true;
                uses_suction_surface = false;
                bool is_solved = SolveYieldSurface(values, false, unknowns, rIterations);
                if (is_solved && mHasSuctionSurface) is_solved = values.VolumetricStrain - unknowns[0] >= values.SuctionStrain - tolerance / mStiffness;
                if (!is_solved && mHasSuctionSurface) {
                    uses_suction_surface = true;
                    is_solved = SolveYieldSurface(values, true, unknowns, rIterations) && CalculateYieldStrain(unknowns, values, true) <= values.SuctionStrain + tolerance / mStiffness;
                }
                if (!is_solved) return false;
            }

            // One more iteration, which also gives the derivatives
            std::array<T, 3> solution;
            if (uses_yield_surface) {
                SmallMatrixFactorization<3> jacobian;
                if (!jacobian.Factorize(CalculateJacobian(unknowns, values, uses_suction_surface))) return false;
                for (std::size_t i = 0; i < 3; ++i) solution[i] = unknowns[i];
                const auto residual = CalculateResidual(solution, trial, uses_suction_surface);
                std::array<std::array<double, 3>, 3> inverse;
                for (std::size_t j = 0; j < 3; ++j) {
                    std::array<double, 3> unit{};
                    unit[j] = 1.0;
                    const auto column = jacobian.Solve(unit);
                    for (std::size_t i = 0; i < 3; ++i) inverse[i][j] = column[i];
                }
                for (std::size_t i = 0; i < 3; ++i) {
                    for (std::size_t j = 0; j < 3; ++j) solution[i] -= inverse[i][j] * residual[j];
                }
            } else {
                solution = {uses_suction_surface ? T(trial.VolumetricStrain - trial.SuctionStrain) : trial.VolumetricStrain, T(1.0), T(0.0)};
            }

            if (uses_yield_surface || uses_suction_surface) {
                const T plastic_strain = trial.VolumetricStrain - solution[0];
                rState[6] *= exp(mHardening * plastic_strain);
                rState[7] += plastic_strain;
                if (mHasSuctionSurface) rState[9] = (rState[9] + mAtmosphericPressure) * exp(mSuctionHardening * plastic_strain) - mAtmosphericPressure;
            }
            for (std::size_t i = 0; i < 6; ++i) rState[i] = solution[1] * deviator[i] - (i < 3 ? T(solution[0] / 3.0) : T(0.0));
        }
        return true;
    }
};

using ModifiedCamClayModel = CriticalStateModel<false>;
using BarcelonaBasicModel = CriticalStateModel<true>;

} // namespace Kratos
