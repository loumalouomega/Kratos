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
#include "custom_constitutive/small_strains/implicit/models/von_mises_isotropic_hardening_model.h"
#include "custom_utilities/dual_number.h"
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

/**
 * @class DuctileDamageModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Base of the plasticity of porous metals, for ModelIntegrator
 * @details The step is staggered. The porosity of the yield surface is extrapolated, f_ex = f_n + theta (f_n - f_n-1) dt_n+1 / dt_n, with theta = POROSITY_EXTRAPOLATION (0.5 by default), and it does not change in the step. So the plasticity
 * has two scalar equations, nested and monotonic, which always have one solution. Then the porosity has the growth of the volume and the nucleation, both integrated exactly:
 *
 *     1 - f = (1 - f_n) exp(-tr(d eps_p)) ,   f += NUCLEATION_POROSITY (Phi(p) - Phi(p_n)),   Phi: normal distribution of mean NUCLEATION_STRAIN and deviation NUCLEATION_STRAIN_DEVIATION
 *
 * f is not less than the initial one, POROSITY, and after the coalescence (f > COALESCENCE_POROSITY) it cannot decrease. The error of the method is first order for theta = 0.
 *
 * The yield stress of the matrix is the one of VonMisesIsotropicHardeningModel, or YIELD_STRESS (1 + E p / YIELD_STRESS)^POWER_HARDENING_EXPONENT.
 *
 * References: N. Aravas, On the numerical integration of a class of pressure-dependent plasticity models, International Journal for Numerical Methods in Engineering 24, 1987.
 * Y. Zhang, E. Lorentz, J. Besson, Ductile damage modelling with locking-free regularised GTN model, International Journal for Numerical Methods in Engineering 113, 2018.
 *
 * TDerived gives the plasticity with a fixed porosity:
 *     bool IsElastic(double PreviousPlasticStrain, double Porosity, double q, double s_m) const;
 *     bool Solve(double PreviousPlasticStrain, double Porosity, double q, double s_m, std::array<DualNumber<2>, 3>& rResult, std::size_t& rIterations) const;   p, q and s_m, with their derivatives with respect to the trial q and s_m
 *     double CalculateDamage(double Porosity) const;
 */
template<class TDerived>
class DuctileDamageModel
{
public:
    static constexpr bool IntegratesItself = true;
    static constexpr std::size_t StrainSize = 6;
    static constexpr std::size_t StateSize = 10; /// Elastic strain, p, f, its rate, and the porosity of the yield surface of the step

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateStrainMatrixType = std::array<StrainType, StateSize>;

    explicit DuctileDamageModel(ConstitutiveLaw::Parameters& rValues)
        : mMatrix(rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        mPowerExponent = Utilities::GetParameter(POWER_HARDENING_EXPONENT, rValues, 0.0);
        mInitialPorosity = Utilities::GetParameter(POROSITY, rValues);
        mCoalescencePorosity = Utilities::GetParameter(COALESCENCE_POROSITY, rValues, 1.0);
        mNucleationPorosity = Utilities::GetParameter(NUCLEATION_POROSITY, rValues, 0.0);
        mNucleationStrain = Utilities::GetParameter(NUCLEATION_STRAIN, rValues, 0.0);
        mNucleationDeviation = Utilities::GetParameter(NUCLEATION_STRAIN_DEVIATION, rValues, 1.0);
        mTheta = Utilities::GetParameter(POROSITY_EXTRAPOLATION, rValues, 0.5);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        VonMisesIsotropicHardeningModel::Check(rMaterialProperties);
        Utilities::CheckNotNegative(POROSITY, rMaterialProperties);
        KRATOS_ERROR_IF(rMaterialProperties[POROSITY] >= 1.0) << "POROSITY must be smaller than 1." << std::endl;
        if (Utilities::HasParameter(COALESCENCE_POROSITY, rMaterialProperties)) Utilities::CheckPositive(COALESCENCE_POROSITY, rMaterialProperties);
        if (Utilities::HasParameter(POWER_HARDENING_EXPONENT, rMaterialProperties)) Utilities::CheckNotNegative(POWER_HARDENING_EXPONENT, rMaterialProperties);
        if (Utilities::HasParameter(POROSITY_EXTRAPOLATION, rMaterialProperties)) Utilities::CheckNotNegative(POROSITY_EXTRAPOLATION, rMaterialProperties);
        if (Utilities::HasParameter(NUCLEATION_POROSITY, rMaterialProperties)) {
            Utilities::CheckNotNegative(NUCLEATION_POROSITY, rMaterialProperties);
            Utilities::CheckPositive(NUCLEATION_STRAIN, rMaterialProperties);
            Utilities::CheckPositive(NUCLEATION_STRAIN_DEVIATION, rMaterialProperties);
        }
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == POROSITY) rValue = rState[7];
        else if (rVariable == ACCUMULATED_PLASTIC_STRAIN || rVariable == EQUIVALENT_PLASTIC_STRAIN) rValue = rState[6];
        else return false;
        return true;
    }

    StateType CalculateInitialState(const StrainType& rInitialStress) const
    {
        StateType state{};
        const double mean = VoigtOperations::Trace(rInitialStress) / 3.0;
        for (std::size_t i = 0; i < 3; ++i) state[i] = (rInitialStress[i] - mean) / (2.0 * mMatrix.ShearModulus) + mean / (3.0 * mMatrix.BulkModulus);
        for (std::size_t i = 3; i < 6; ++i) state[i] = rInitialStress[i] / mMatrix.ShearModulus;
        state[7] = state[9] = mInitialPorosity;
        return state;
    }

    template<class T>
    void CalculateElasticStress(const std::array<T, 6>& rElasticStrain, std::array<T, 6>& rStress) const
    {
        rStress = VoigtOperations::ElasticStress(rElasticStrain, mMatrix.BulkModulus, mMatrix.ShearModulus);
    }

    bool Integrate(
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const double DeltaTime,
        StateType& rState,
        StateStrainMatrixType* pStateDerivative,
        std::size_t& rIterations) const
    {
        using DualType = DualNumber<6>;
        std::array<DualType, 6> trial;
        bool is_same_strain = true;
        for (std::size_t i = 0; i < 6; ++i) {
            trial[i] = DualType::Variable(rPreviousState[i] + rStrainIncrement[i], i);
            is_same_strain = is_same_strain && rStrainIncrement[i] == 0.0;
        }
        const double previous_plastic_strain = rPreviousState[6], previous_porosity = rPreviousState[7];
        // After the end of the step the surface is the one of the step, so the stress does not change
        const double porosity = DeltaTime == 0.0 && is_same_strain ? rPreviousState[9] : std::clamp(previous_porosity + mTheta * DeltaTime * rPreviousState[8], 0.0, 0.999);

        rState = rPreviousState;
        for (std::size_t i = 0; i < 6; ++i) rState[i] = trial[i].Value;
        rState[9] = porosity;
        if (pStateDerivative) {
            for (auto& r_row : *pStateDerivative) r_row.fill(0.0);
            for (std::size_t i = 0; i < 6; ++i) (*pStateDerivative)[i][i] = 1.0;
        }

        const DualType trace = VoigtOperations::Trace(trial);
        const auto deviator = VoigtOperations::Deviator(trial);
        const auto stress_deviator = VoigtOperations::StrainToStressComponents(deviator);
        const DualType square = VoigtOperations::StressContraction(stress_deviator, stress_deviator);
        const double floor = 1.0e-9 * mMatrix.YieldStress; // Without it, the direction of a hydrostatic stress does not exist
        DualType q = square.Value > 0.0 ? 2.0 * mMatrix.ShearModulus * sqrt(1.5 * square) : DualType(0.0);
        if (q.Value < floor) q = DualType(floor);
        const DualType mean = mMatrix.BulkModulus * trace;
        const auto& r_derived = static_cast<const TDerived&>(*this);
        const auto set_rate = [&]() { rState[8] = DeltaTime > 0.0 ? (rState[7] - previous_porosity) / DeltaTime : (is_same_strain ? rPreviousState[8] : 0.0); };
        if (r_derived.IsElastic(previous_plastic_strain, porosity, q.Value, mean.Value)) {
            set_rate();
            return true;
        }

        std::array<DualNumber<2>, 3> solution;
        if (!r_derived.Solve(previous_plastic_strain, porosity, q.Value, mean.Value, solution, rIterations)) return false;
        rIterations = std::max<std::size_t>(rIterations, 1);
        std::array<DualType, 3> values;
        for (std::size_t i = 0; i < 3; ++i) {
            values[i].Value = solution[i].Value;
            for (std::size_t j = 0; j < 6; ++j) values[i].Derivatives[j] = solution[i].Derivatives[0] * q.Derivatives[j] + solution[i].Derivatives[1] * mean.Derivatives[j];
        }
        const DualType ratio = values[1] / q, volumetric = values[2] / mMatrix.BulkModulus;
        for (std::size_t i = 0; i < 6; ++i) {
            DualType strain = ratio * deviator[i];
            if (i < 3) strain += volumetric / 3.0;
            rState[i] = strain.Value;
            if (pStateDerivative) (*pStateDerivative)[i] = strain.Derivatives;
        }
        rState[6] = values[0].Value;
        rState[7] = CalculatePorosity(previous_porosity, previous_plastic_strain, values[0].Value, trace.Value - volumetric.Value);
        set_rate();
        return true;
    }

protected:
    VonMisesIsotropicHardeningModel mMatrix;
    double mInitialPorosity, mCoalescencePorosity;

    template<class T>
    T CalculateMatrixStress(const T& rPlasticStrain) const
    {
        using std::pow;
        if (mPowerExponent == 0.0) return mMatrix.CalculateYieldStress(rPlasticStrain);
        const double young_modulus = 9.0 * mMatrix.BulkModulus * mMatrix.ShearModulus / (3.0 * mMatrix.BulkModulus + mMatrix.ShearModulus);
        return mMatrix.YieldStress * pow(T(1.0 + young_modulus / mMatrix.YieldStress * rPlasticStrain), mPowerExponent);
    }

    /// Root of a function that decreases in an interval where its sign changes, with secants that always keep the interval
    template<class TFunction>
    static double FindRoot(const TFunction& rFunction, double Lower, double Upper, std::size_t& rIterations)
    {
        double lower_value = rFunction(Lower), upper_value = rFunction(Upper);
        if (!(lower_value > 0.0)) return Lower;
        if (!(upper_value < 0.0)) return Upper;
        int side = 0;
        for (int i = 0; i < 200 && Upper - Lower > 4.0e-16 * std::max(std::abs(Lower), std::abs(Upper)); ++i) {
            double x = i % 8 == 7 ? 0.5 * (Lower + Upper) : Lower + (Upper - Lower) * lower_value / (lower_value - upper_value);
            if (!(x > Lower && x < Upper)) x = 0.5 * (Lower + Upper);
            if (!(x > Lower && x < Upper)) break;
            const double value = rFunction(x);
            ++rIterations;
            if (value == 0.0) return x;
            if (value > 0.0) {
                Lower = x;
                lower_value = value;
                if (side == 1) upper_value *= 0.5;
                side = 1;
            } else {
                Upper = x;
                upper_value = value;
                if (side == -1) lower_value *= 0.5;
                side = -1;
            }
        }
        return 0.5 * (Lower + Upper);
    }

    /// Derivatives of the solution of two equations, whose residuals have the derivatives of the two unknowns and the two trial stresses
    static bool CalculateImplicitDerivatives(const std::array<DualNumber<4>, 2>& rResiduals, std::array<std::array<double, 2>, 2>& rDerivatives)
    {
        const auto& r_a = rResiduals[0].Derivatives;
        const auto& r_b = rResiduals[1].Derivatives;
        const double determinant = r_a[0] * r_b[1] - r_a[1] * r_b[0];
        if (!(std::abs(determinant) > 0.0)) return false;
        for (std::size_t j = 0; j < 2; ++j) {
            rDerivatives[0][j] = -(r_b[1] * r_a[2 + j] - r_a[1] * r_b[2 + j]) / determinant;
            rDerivatives[1][j] = -(r_a[0] * r_b[2 + j] - r_b[0] * r_a[2 + j]) / determinant;
        }
        return true;
    }

private:
    double mPowerExponent, mNucleationPorosity, mNucleationStrain, mNucleationDeviation, mTheta;

    double CalculatePorosity(const double PreviousPorosity, const double PreviousPlasticStrain, const double PlasticStrain, const double VolumetricPlasticStrain) const
    {
        double porosity = 1.0 - (1.0 - PreviousPorosity) * std::exp(-VolumetricPlasticStrain);
        if (mNucleationPorosity > 0.0) {
            const auto distribution = [&](const double Strain) { return 0.5 * std::erfc(-(Strain - mNucleationStrain) / (std::sqrt(2.0) * mNucleationDeviation)); };
            porosity += mNucleationPorosity * (distribution(PlasticStrain) - distribution(PreviousPlasticStrain));
        }
        porosity = std::max(porosity, PreviousPorosity > mCoalescencePorosity ? PreviousPorosity : mInitialPorosity);
        return std::min(porosity, 0.999);
    }
};

/**
 * @class GTNModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Gurson, Tvergaard and Needleman, for SmallStrainImplicitLaw
 * @details With the yield stress s of the matrix and the damage d = q1 f*,
 *
 *     (q / s)^2 + 2 d cosh(3 q2 s_m / (2 s)) - 1 - d^2 = 0 ,     stress : d eps_p = (1 - f) s dp
 *     f* = f until f_c, and then f* = f_c + (1 / q1 - f_c) / (f_F - f_c) (f - f_c)
 *
 * with q1 = TVERGAARD_Q1 (1.5 by default), q2 = TVERGAARD_Q2 (1), f_c = COALESCENCE_POROSITY and f_F = FAILURE_POROSITY. The flow is associated. p is the plastic strain of the matrix, and not the one of the average. d is not larger than 0.99, so the
 * broken material keeps 1 % of the strength. With POROSITY = 0 it is the plasticity of von Mises.
 *
 * The points of the surface are q = (1 - d) s cos(a), sinh(3 q2 s_m / (4 s)) = (1 - d) sin(a) / (2 sqrt(d)), and the unknowns of the step are p and the angle a, without singularities in the pure shear and in the hydrostatic stress.
 *
 * A.L. Gurson, Continuum theory of ductile rupture by void nucleation and growth, Journal of Engineering Materials and Technology 99, 1977. V. Tvergaard, A. Needleman, Analysis of the cup-cone fracture in a round tensile bar, Acta Metallurgica 32,
 * 1984.
 */
class GTNModel
    : public DuctileDamageModel<GTNModel>
{
public:
    using BaseType = DuctileDamageModel<GTNModel>;

    explicit GTNModel(ConstitutiveLaw::Parameters& rValues)
        : BaseType(rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        mQ1 = Utilities::GetParameter(TVERGAARD_Q1, rValues, 1.5);
        mQ2 = Utilities::GetParameter(TVERGAARD_Q2, rValues, 1.0);
        mAcceleration = 1.0;
        if (mCoalescencePorosity < 1.0) mAcceleration = (1.0 / mQ1 - mCoalescencePorosity) / (Utilities::GetParameter(FAILURE_POROSITY, rValues) - mCoalescencePorosity);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        BaseType::Check(rMaterialProperties);
        double q1 = 1.5;
        for (const auto* p_variable : {&TVERGAARD_Q1, &TVERGAARD_Q2}) if (Utilities::HasParameter(*p_variable, rMaterialProperties)) Utilities::CheckPositive(*p_variable, rMaterialProperties);
        if (rMaterialProperties.Has(TVERGAARD_Q1)) q1 = rMaterialProperties[TVERGAARD_Q1];
        KRATOS_ERROR_IF(Utilities::HasParameter(COALESCENCE_POROSITY, rMaterialProperties) != Utilities::HasParameter(FAILURE_POROSITY, rMaterialProperties)) << "COALESCENCE_POROSITY and FAILURE_POROSITY must be defined together." << std::endl;
        if (rMaterialProperties.Has(COALESCENCE_POROSITY) && rMaterialProperties.Has(FAILURE_POROSITY)) {
            KRATOS_ERROR_IF_NOT(rMaterialProperties[COALESCENCE_POROSITY] < rMaterialProperties[FAILURE_POROSITY] && rMaterialProperties[FAILURE_POROSITY] <= 1.0 / q1)
                << "FAILURE_POROSITY must be larger than COALESCENCE_POROSITY, and not larger than 1 / TVERGAARD_Q1." << std::endl;
        }
        return 0;
    }

    double CalculateDamage(const double Porosity) const
    {
        const double effective = Porosity <= mCoalescencePorosity ? Porosity : mCoalescencePorosity + mAcceleration * (Porosity - mCoalescencePorosity);
        return std::clamp(mQ1 * effective, 1.0e-14, 0.99);
    }

    bool IsElastic(const double PreviousPlasticStrain, const double Porosity, const double q, const double Mean) const
    {
        const double s = CalculateMatrixStress(PreviousPlasticStrain), d = CalculateDamage(Porosity), argument = 1.5 * mQ2 * Mean / s;
        return std::abs(argument) < 300.0 && q * q / (s * s) + 2.0 * d * std::cosh(argument) - 1.0 - d * d <= 1.0e-12;
    }

    bool Solve(const double PreviousPlasticStrain, const double Porosity, const double q, const double Mean, std::array<DualNumber<2>, 3>& rResult, std::size_t& rIterations) const
    {
        const Step step{PreviousPlasticStrain, CalculateDamage(Porosity), Porosity, std::abs(Mean)};
        // The angle, for a plastic strain. The increments of the strains cannot be negative
        const double half_pi = 0.5 * Globals::Pi;
        const auto find_angle = [&](const double PlasticStrain) {
            const double s = CalculateMatrixStress(PlasticStrain), ratio = q / ((1.0 - step.Damage) * s), sine = 2.0 * std::sqrt(step.Damage) / (1.0 - step.Damage) * std::sinh(std::min(300.0, 0.75 * mQ2 * step.Mean / s));
            const double lower = ratio < 1.0 ? std::acos(ratio) : 0.0, upper = sine < 1.0 ? std::asin(sine) : half_pi;
            if (lower >= upper) return -1.0; // Elastic
            return FindRoot([&](const double Angle) { return CalculateFlowResidual<double>(step, PlasticStrain, Angle, q, step.Mean); }, lower, upper, rIterations);
        };
        const auto work = [&](const double PlasticStrain) {
            const double angle = find_angle(PlasticStrain);
            return angle < 0.0 ? -1.0 : CalculateWorkResidual<double>(step, PlasticStrain, angle, q, step.Mean);
        };
        double lower = PreviousPlasticStrain, increment = (q + step.Mean) / mMatrix.ShearModulus + 1.0e-12;
        for (int i = 0; work(lower + increment) > 0.0; ++i) {
            if (i == 100) return false;
            lower += increment;
            increment *= 3.0;
        }
        const double plastic_strain = FindRoot(work, lower, lower + increment, rIterations);
        const double angle = find_angle(plastic_strain);
        if (angle < 0.0 || !std::isfinite(angle)) return false;

        using DualType = DualNumber<4>;
        const DualType p = DualType::Variable(plastic_strain, 0), a = DualType::Variable(angle, 1), dual_q = DualType::Variable(q, 2), dual_mean = DualType::Variable(step.Mean, 3);
        std::array<std::array<double, 2>, 2> derivatives;
        if (!CalculateImplicitDerivatives({CalculateFlowResidual(step, p, a, dual_q, dual_mean), CalculateWorkResidual(step, p, a, dual_q, dual_mean)}, derivatives)) return false;
        const DualNumber<2> final_p = CreateDual(plastic_strain, derivatives[0]), final_a = CreateDual(angle, derivatives[1]);
        rResult[0] = final_p;
        const auto stress = CalculateStress(step, final_p, final_a);
        rResult[1] = stress[0];
        rResult[2] = stress[1];
        if (Mean < 0.0) {
            rResult[2] = -rResult[2];
            for (auto& r_value : rResult) r_value.Derivatives[1] = -r_value.Derivatives[1];
        }
        return true;
    }

private:
    struct Step { double PreviousPlasticStrain, Damage, Porosity, Mean; };

    double mQ1, mQ2, mAcceleration;

    static DualNumber<2> CreateDual(const double Value, const std::array<double, 2>& rDerivatives)
    {
        DualNumber<2> result(Value);
        result.Derivatives = rDerivatives;
        return result;
    }

    /// q and the mean stress
    template<class T>
    std::array<T, 2> CalculateStress(const Step& rStep, const T& rPlasticStrain, const T& rAngle) const
    {
        using std::cos;
        using std::sin;
        using std::sqrt;
        using std::log;
        const T s = CalculateMatrixStress(rPlasticStrain);
        const T z = (1.0 - rStep.Damage) / (2.0 * std::sqrt(rStep.Damage)) * sin(rAngle);
        return {(1.0 - rStep.Damage) * s * cos(rAngle), 4.0 * s / (3.0 * mQ2) * log(z + sqrt(z * z + 1.0))};
    }

    /// 2 q d_eps_v = 3 q2 d s sinh(3 q2 s_m / (2 s)) d_eps_q, divided by s. It decreases with the angle
    template<class T>
    T CalculateFlowResidual(const Step& rStep, const T& rPlasticStrain, const T& rAngle, const T& rTrialQ, const T& rTrialMean) const
    {
        using std::sin;
        using std::cos;
        using std::sqrt;
        const auto stress = CalculateStress(rStep, rPlasticStrain, rAngle);
        // 2 d sinh(2 y) = 4 d sinh(y) cosh(y)
        const T z = (1.0 - rStep.Damage) / (2.0 * std::sqrt(rStep.Damage)) * sin(rAngle);
        return 2.0 * (1.0 - rStep.Damage) * cos(rAngle) * (rTrialMean - stress[1]) / mMatrix.BulkModulus - 6.0 * mQ2 * rStep.Damage * z * sqrt(z * z + 1.0) * (rTrialQ - stress[0]) / (3.0 * mMatrix.ShearModulus);
    }

    /// stress : d_eps_p / s - (1 - f) dp
    template<class T>
    T CalculateWorkResidual(const Step& rStep, const T& rPlasticStrain, const T& rAngle, const T& rTrialQ, const T& rTrialMean) const
    {
        const auto stress = CalculateStress(rStep, rPlasticStrain, rAngle);
        return (stress[0] * (rTrialQ - stress[0]) / (3.0 * mMatrix.ShearModulus) + stress[1] * (rTrialMean - stress[1]) / mMatrix.BulkModulus) / CalculateMatrixStress(rPlasticStrain) - (1.0 - rStep.Porosity) * (rPlasticStrain - rStep.PreviousPlasticStrain);
    }
};

/**
 * @class RousselierModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Rousselier, for SmallStrainImplicitLaw
 * @details With rho = (1 - f) / (1 - POROSITY), D = ROUSSELIER_D and s_1 = ROUSSELIER_STRESS,
 *
 *     q / rho + D f* s_1 exp(s_m / (rho s_1)) - R(p) = 0 ,     d eps_p = dp (3/2 dev(s) / q + 1/3 D f* exp(s_m / (rho s_1)) I)
 *     f* = f until f_c, and then f* = f_c + A (f - f_c)
 *
 * with f_c = COALESCENCE_POROSITY and A = POROSITY_ACCELERATION. After FAILURE_POROSITY the resistance R and s_1 decrease linearly until 1 % of their values when the porosity is 1.5 times FAILURE_POROSITY. In contrast with GTN, the surface has a corner
 * in the hydrostatic axis, so q can be zero, and the porosity also grows in a pure shear.
 *
 * G. Rousselier, Ductile fracture models and their potential in local approach of fracture, Nuclear Engineering and Design 105, 1987.
 */
class RousselierModel
    : public DuctileDamageModel<RousselierModel>
{
public:
    using BaseType = DuctileDamageModel<RousselierModel>;

    explicit RousselierModel(ConstitutiveLaw::Parameters& rValues)
        : BaseType(rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        mD = Utilities::GetParameter(ROUSSELIER_D, rValues);
        mStress = Utilities::GetParameter(ROUSSELIER_STRESS, rValues);
        mAcceleration = Utilities::GetParameter(POROSITY_ACCELERATION, rValues, 1.0);
        mFailurePorosity = Utilities::GetParameter(FAILURE_POROSITY, rValues, 1.0);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        BaseType::Check(rMaterialProperties);
        Utilities::CheckPositive(ROUSSELIER_D, rMaterialProperties);
        Utilities::CheckPositive(ROUSSELIER_STRESS, rMaterialProperties);
        for (const auto* p_variable : {&POROSITY_ACCELERATION, &FAILURE_POROSITY}) if (Utilities::HasParameter(*p_variable, rMaterialProperties)) Utilities::CheckPositive(*p_variable, rMaterialProperties);
        return 0;
    }

    /// The loss of resistance after the failure
    double CalculateDamage(const double Porosity) const { return std::clamp((Porosity - mFailurePorosity) / (0.5 * mFailurePorosity), 0.0, 0.99); }

    bool IsElastic(const double PreviousPlasticStrain, const double Porosity, const double q, const double Mean) const
    {
        const Step step(*this, PreviousPlasticStrain, Porosity);
        return q / step.Density + step.Growth * step.Stress * std::exp(std::min(600.0, Mean / (step.Density * step.Stress))) <= (1.0 + 1.0e-12) * step.Resistance * CalculateMatrixStress(PreviousPlasticStrain);
    }

    bool Solve(const double PreviousPlasticStrain, const double Porosity, const double q, const double Mean, std::array<DualNumber<2>, 3>& rResult, std::size_t& rIterations) const
    {
        const Step step(*this, PreviousPlasticStrain, Porosity);
        // The mean stress, for a plastic strain
        const auto find_mean = [&](const double PlasticStrain) {
            const auto residual = [&](const double Value) { return CalculateVolumetricResidual<double>(step, PlasticStrain, Value, Mean); };
            double increment = step.Density * step.Stress, upper = Mean;
            while (residual(upper - increment) < 0.0) {
                upper -= increment;
                increment *= 2.0;
            }
            return FindRoot(residual, upper - increment, upper, rIterations);
        };
        const auto yield = [&](const double PlasticStrain) { return CalculateYieldResidual<double>(step, PlasticStrain, find_mean(PlasticStrain), q); };
        double lower = PreviousPlasticStrain, increment = (q + std::abs(Mean)) / mMatrix.ShearModulus + 1.0e-12;
        for (int i = 0; yield(lower + increment) > 0.0; ++i) {
            if (i == 100) return false;
            lower += increment;
            increment *= 3.0;
        }
        const double plastic_strain = FindRoot(yield, lower, lower + increment, rIterations), mean = find_mean(plastic_strain);
        if (!std::isfinite(plastic_strain) || !std::isfinite(mean)) return false;

        using DualType = DualNumber<4>;
        const DualType p = DualType::Variable(plastic_strain, 0), m = DualType::Variable(mean, 1), dual_q = DualType::Variable(q, 2), dual_mean = DualType::Variable(Mean, 3);
        std::array<std::array<double, 2>, 2> derivatives;
        if (!CalculateImplicitDerivatives({CalculateVolumetricResidual(step, p, m, dual_mean), CalculateYieldResidual(step, p, m, dual_q)}, derivatives)) return false;
        rResult[0] = DualNumber<2>(plastic_strain);
        rResult[0].Derivatives = derivatives[0];
        rResult[2] = DualNumber<2>(mean);
        rResult[2].Derivatives = derivatives[1];
        rResult[1] = CalculateShear(step, rResult[0], DualNumber<2>::Variable(q, 0));
        return true;
    }

private:
    struct Step
    {
        double PreviousPlasticStrain, Density, Growth, Resistance, Stress;

        Step(const RousselierModel& rModel, const double ThisPlasticStrain, const double Porosity)
            : PreviousPlasticStrain(ThisPlasticStrain),
              Density((1.0 - Porosity) / (1.0 - rModel.mInitialPorosity)),
              Growth(rModel.mD * (Porosity <= rModel.mCoalescencePorosity ? Porosity : rModel.mCoalescencePorosity + rModel.mAcceleration * (Porosity - rModel.mCoalescencePorosity))),
              Resistance(1.0 - rModel.CalculateDamage(Porosity)),
              Stress(Resistance * rModel.mStress)
        {
        }
    };

    double mD, mStress, mAcceleration, mFailurePorosity;

    template<class T>
    T CalculateExponential(const Step& rStep, const T& rMean) const
    {
        using std::exp;
        const T argument = rMean / (rStep.Density * rStep.Stress);
        return GetScalarValue(argument) < 600.0 ? exp(argument) : T(std::exp(600.0));
    }

    /// In the corner q would be zero, and also the stiffness to the shear strains. A small part of the trial value is kept
    template<class T>
    T CalculateShear(const Step& rStep, const T& rPlasticStrain, const T& rTrialQ) const
    {
        const T result = rTrialQ - 3.0 * mMatrix.ShearModulus * (rPlasticStrain - rStep.PreviousPlasticStrain);
        const T minimum = 1.0e-4 * rTrialQ;
        return GetScalarValue(result) > GetScalarValue(minimum) ? result : minimum;
    }

    template<class T>
    T CalculateVolumetricResidual(const Step& rStep, const T& rPlasticStrain, const T& rMean, const T& rTrialMean) const
    {
        return rTrialMean - mMatrix.BulkModulus * rStep.Growth * (rPlasticStrain - rStep.PreviousPlasticStrain) * CalculateExponential(rStep, rMean) - rMean;
    }

    template<class T>
    T CalculateYieldResidual(const Step& rStep, const T& rPlasticStrain, const T& rMean, const T& rTrialQ) const
    {
        return CalculateShear(rStep, rPlasticStrain, rTrialQ) / rStep.Density + rStep.Growth * rStep.Stress * CalculateExponential(rStep, rMean) - rStep.Resistance * CalculateMatrixStress(rPlasticStrain);
    }
};

} // namespace Kratos
