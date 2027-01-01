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

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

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

/// Operations of ChabocheEquations with tensors
struct ChabocheTensorSpace
{
    static constexpr std::size_t Size = 6;
    static constexpr double KinematicFactor = 2.0 / 3.0;    /// X = KinematicFactor C a
    static constexpr double FlowFactor = 1.5;               /// N = FlowFactor Z / J(Z), and N:N = FlowFactor

    template<class TA, class TB>
    static auto Contraction(const std::array<TA, Size>& rA, const std::array<TB, Size>& rB) { return VoigtOperations::StressContraction(rA, rB); }
};

/// Operations of ChabocheEquations with the axial components of an uniaxial stress state
struct ChabocheUniaxialSpace
{
    static constexpr std::size_t Size = 1;
    static constexpr double KinematicFactor = 1.0;
    static constexpr double FlowFactor = 1.0;

    template<class TA, class TB>
    static auto Contraction(const std::array<TA, Size>& rA, const std::array<TB, Size>& rB) { return rA[0] * rB[0]; }
};

/**
 * @class ChabocheEquations
 * @ingroup ConstitutiveLawsApplication
 * @brief Plasticity and viscoplasticity of metals with several back stresses (Chaboche)
 * @details The equations are, with s the deviator of the stress, J the von Mises norm and p_h the hardening strain, whose rate is the one of p,
 *
 *     f = J(s - X) - R,   X = sum_i 2/3 C_i(p_h) a_i,   d_eps_p = N dp,   N = 3/2 (s - X) / J(s - X)
 *     da_i = N dp - g_i(p_h) ( d_i a_i + (1 - d_i) (a_i:N) 2/3 N ) dp - (a_i / tau_i) ( J(X_i) / M_i )^(m_i - 1) dt
 *     R = YIELD_STRESS + r + r_2(p_h),   dr = b (Q(q) - r) dp
 *     r_2 = H p_h + Q_2 (1 - exp(-b_2 p_h)) + A ( (1 + p_h / p_0)^c - 1 ),   and R >= LUDERS_YIELD_STRESS
 *     f <= 0 without viscosity, and dp/dt = < f / NORTON_K >^NORTON_N with it
 *     C_i(p_h) = C_i ( 1 + (k - 1) exp(-w p_h) ),   g_i(p_h) = g_i ( g_inf + (1 - g_inf) exp(-b p_h) )
 *
 * With this definition of C_i, with the factor 2/3, a tension test without previous strain gives, without the optional terms,
 *
 *     stress = YIELD_STRESS + Q (1 - exp(-b p)) + sum_i C_i / g_i (1 - exp(-g_i p))
 *
 * Parameters:
 * - CHABOCHE_C, CHABOCHE_GAMMA: vectors with up to MaximumNumberOfBackStresses values. YIELD_STRESS.
 * - YIELD_STRESS_INFINITY and ISOTROPIC_HARDENING_EXPONENT: Q = YIELD_STRESS_INFINITY - YIELD_STRESS, and b.
 * - NORTON_K and NORTON_N: viscosity. The units of NORTON_K depend on the unit of time.
 * - Coefficients that change with the strain: CHABOCHE_C_RATIO (k), CHABOCHE_C_EXPONENT (w) and CHABOCHE_GAMMA_RATIO (g_inf).
 * - More isotropic hardening: ISOTROPIC_HARDENING_MODULUS (H), SECOND_HARDENING_STRESS (Q_2), SECOND_HARDENING_EXPONENT (b_2), POWER_HARDENING_STRESS (A),
 *   POWER_HARDENING_STRAIN (p_0), POWER_HARDENING_EXPONENT (c) and LUDERS_YIELD_STRESS.
 * - Loads that are not proportional: CHABOCHE_DELTA, a vector with the d_i. With 1 (default) it is the usual model, and with 0 there is less ratcheting.
 * - Static recovery: CHABOCHE_RECOVERY_TIME (tau_i, 0 to deactivate it), CHABOCHE_RECOVERY_STRESS (M_i) and CHABOCHE_RECOVERY_EXPONENT (m_i), vectors.
 * - Memory of the strain range: Q = Q_M + (Q_0 - Q_M) exp(-2 mu q), with CHABOCHE_MEMORY_Q0, CHABOCHE_MEMORY_QM and CHABOCHE_MEMORY_MU. The plastic strain is always inside
 *   a sphere with radius q. When it goes out, a part CHABOCHE_MEMORY_ETA of the distance increases q, and the other part moves the center.
 * - HARDENING_RESTORATION_RATE: inverse of a time. The hardening variables are reduced with the factor exp(-rate dt), for example in the annealing.
 * - The scalar parameters can depend on the temperature with an accessor. For the vectors, CHABOCHE_TEMPERATURE_TABLE has the rows [T, C_1 ... C_n, g_1 ... g_n].
 *   The variables are the a_i, and not the X_i, so a change of temperature without stress does not give plastic strains.
 *
 * In a step the recovery is applied first, with its exact solution. Then the exponential functions of the equations of a_i and r are integrated with constant
 * direction N and constant coefficients, with the values of the end of the step. For a given dp,
 *
 *     a_i = e_i (a_n - 2/3 alpha_i N) + ( 2/3 alpha_i exp(-g_i dp) + (1 - exp(-g_i dp)) / g_i ) N,   e_i = exp(-d_i g_i dp),   alpha_i = a_n:N
 *
 * so N has the direction of Z = s_trial - sum_i 2/3 C_i e_i a_n, and the only unknown is dp. The uniaxial tests have no error
 * with constant coefficients. In other cases the method is of first order.
 *
 * References: J.-L. Chaboche, A review of some plasticity and viscoplasticity constitutive theories, Int. J. Plasticity 24, 2008.
 * J. Lemaitre, J.-L. Chaboche, Mechanics of Solid Materials, Cambridge University Press, 1990.
 * H. Burlet, G. Cailletaud, Numerical techniques for cyclic plasticity at variable temperature, Eng. Comput. 3, 1986.
 * J.-L. Chaboche, K. Dang Van, G. Cordier, Modelization of the strain memory effect on the cyclic hardening of 316 stainless steel, SMiRT-5, 1979.
 */
template<class TSpace>
class ChabocheEquations
{
public:
    static constexpr std::size_t MaximumNumberOfBackStresses = 5;
    static constexpr std::size_t Size = TSpace::Size;

    template<class T>
    using TensorType = std::array<T, Size>; /// Without the factor 2 in the shear components

    /// Internal variables
    template<class T>
    struct Variables
    {
        T AccumulatedStrain = T(0.0);       /// p
        T HardeningStrain = T(0.0);         /// p_h
        T Drag = T(0.0);                    /// r
        T MemoryRadius = T(0.0);            /// q
        TensorType<T> PlasticStrain{};
        TensorType<T> MemoryCenter{};
        std::array<TensorType<T>, MaximumNumberOfBackStresses> BackStrains{};
    };
    static constexpr std::size_t VariablesSize = 4 + (2 + MaximumNumberOfBackStresses) * Size;

    template<class T, std::size_t TSize>
    static void ReadVariables(const std::array<T, TSize>& rState, std::size_t Position, Variables<T>& rVariables)
    {
        ForEach(rVariables, [&](T& rValue) { rValue = rState[Position++]; });
    }

    template<class T, std::size_t TSize>
    static void WriteVariables(Variables<T> Values, std::size_t Position, std::array<T, TSize>& rState)
    {
        ForEach(Values, [&](const T& rValue) { rState[Position++] = rValue; });
    }

    /// Change of the number type, without derivatives
    template<class T>
    static Variables<T> Convert(Variables<double> Values)
    {
        std::array<T, VariablesSize> values;
        std::size_t position = 0;
        ForEach(Values, [&](const double& rValue) { values[position++] = T(rValue); });
        Variables<T> result;
        ReadVariables(values, 0, result);
        return result;
    }

    explicit ChabocheEquations(ConstitutiveLaw::Parameters& rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        const Properties& r_properties = rValues.GetMaterialProperties();
        mYieldStress = Utilities::GetParameter(YIELD_STRESS, rValues);
        mSaturation = Utilities::GetParameter(YIELD_STRESS_INFINITY, rValues, mYieldStress) - mYieldStress;
        mExponent = Utilities::GetParameter(ISOTROPIC_HARDENING_EXPONENT, rValues, 0.0);
        mResistance = Utilities::GetParameter(NORTON_K, rValues, 0.0);
        mNortonExponent = Utilities::GetParameter(NORTON_N, rValues, 1.0);
        mCRatio = Utilities::GetParameter(CHABOCHE_C_RATIO, rValues, 1.0);
        mCExponent = Utilities::GetParameter(CHABOCHE_C_EXPONENT, rValues, 0.0);
        mGammaRatio = Utilities::GetParameter(CHABOCHE_GAMMA_RATIO, rValues, 1.0);
        mLinearModulus = Utilities::GetParameter(ISOTROPIC_HARDENING_MODULUS, rValues, 0.0);
        mSecondStress = Utilities::GetParameter(SECOND_HARDENING_STRESS, rValues, 0.0);
        mSecondExponent = Utilities::GetParameter(SECOND_HARDENING_EXPONENT, rValues, 0.0);
        mPowerStress = Utilities::GetParameter(POWER_HARDENING_STRESS, rValues, 0.0);
        mPowerStrain = Utilities::GetParameter(POWER_HARDENING_STRAIN, rValues, 1.0);
        mPowerExponent = Utilities::GetParameter(POWER_HARDENING_EXPONENT, rValues, 0.0);
        mLudersStress = Utilities::GetParameter(LUDERS_YIELD_STRESS, rValues, 0.0);
        mRestorationRate = Utilities::GetParameter(HARDENING_RESTORATION_RATE, rValues, 0.0);
        mMemoryExponent = Utilities::GetParameter(CHABOCHE_MEMORY_MU, rValues, 0.0);
        mHasMemory = mMemoryExponent > 0.0;
        if (mHasMemory) {
            mInitialMemoryStress = Utilities::GetParameter(CHABOCHE_MEMORY_Q0, rValues);
            mFinalMemoryStress = Utilities::GetParameter(CHABOCHE_MEMORY_QM, rValues);
            mMemoryEta = Utilities::GetParameter(CHABOCHE_MEMORY_ETA, rValues, 0.5);
        }

        mDelta.fill(1.0);
        mRecoveryTime.fill(0.0);
        mRecoveryStress.fill(1.0);
        mRecoveryExponent.fill(1.0);
        if (r_properties.Has(CHABOCHE_TEMPERATURE_TABLE)) {
            InterpolateTable(r_properties[CHABOCHE_TEMPERATURE_TABLE], CalculateTemperature(rValues));
        } else {
            mNumberOfBackStresses = r_properties[CHABOCHE_C].size();
            Read(CHABOCHE_C, r_properties, mC);
            Read(CHABOCHE_GAMMA, r_properties, mGamma);
        }
        Read(CHABOCHE_DELTA, r_properties, mDelta);
        Read(CHABOCHE_RECOVERY_TIME, r_properties, mRecoveryTime);
        Read(CHABOCHE_RECOVERY_STRESS, r_properties, mRecoveryStress);
        Read(CHABOCHE_RECOVERY_EXPONENT, r_properties, mRecoveryExponent);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckNotNegative(YIELD_STRESS, rMaterialProperties);
        for (const auto* p_variable : {&ISOTROPIC_HARDENING_EXPONENT, &NORTON_K, &CHABOCHE_C_RATIO, &CHABOCHE_C_EXPONENT, &CHABOCHE_GAMMA_RATIO, &SECOND_HARDENING_EXPONENT,
            &LUDERS_YIELD_STRESS, &HARDENING_RESTORATION_RATE, &CHABOCHE_MEMORY_MU}) {
            if (Utilities::HasParameter(*p_variable, rMaterialProperties)) Utilities::CheckNotNegative(*p_variable, rMaterialProperties);
        }
        for (const auto* p_variable : {&NORTON_N, &POWER_HARDENING_STRAIN}) {
            if (Utilities::HasParameter(*p_variable, rMaterialProperties)) Utilities::CheckPositive(*p_variable, rMaterialProperties);
        }
        if (Utilities::HasParameter(NORTON_K, rMaterialProperties)) Utilities::CheckDefined(NORTON_N, rMaterialProperties);
        if (Utilities::HasParameter(CHABOCHE_MEMORY_MU, rMaterialProperties)) {
            Utilities::CheckDefined(CHABOCHE_MEMORY_Q0, rMaterialProperties);
            Utilities::CheckDefined(CHABOCHE_MEMORY_QM, rMaterialProperties);
            Utilities::CheckPositive(ISOTROPIC_HARDENING_EXPONENT, rMaterialProperties);
        }
        KRATOS_ERROR_IF(rMaterialProperties.Has(CHABOCHE_MEMORY_ETA) && !(rMaterialProperties[CHABOCHE_MEMORY_ETA] > 0.0 && rMaterialProperties[CHABOCHE_MEMORY_ETA] <= 1.0))
            << "CHABOCHE_MEMORY_ETA must be between 0 and 1." << std::endl;

        std::size_t number;
        const auto check_values = [](const auto& rBegin, const auto& rEnd, const std::string& rName) {
            KRATOS_ERROR_IF(std::any_of(rBegin, rEnd, [](const double Value) { return !(Value >= 0.0); })) << rName << " has negative values." << std::endl;
        };
        if (rMaterialProperties.Has(CHABOCHE_TEMPERATURE_TABLE)) {
            const Matrix& r_table = rMaterialProperties[CHABOCHE_TEMPERATURE_TABLE];
            KRATOS_ERROR_IF(r_table.size1() == 0 || r_table.size2() % 2 == 0) << "The rows of CHABOCHE_TEMPERATURE_TABLE must have the temperature, the values of C and the ones of gamma." << std::endl;
            number = (r_table.size2() - 1) / 2;
            for (std::size_t i = 1; i < r_table.size1(); ++i) {
                KRATOS_ERROR_IF_NOT(r_table(i, 0) > r_table(i - 1, 0)) << "The temperatures of CHABOCHE_TEMPERATURE_TABLE must increase." << std::endl;
            }
            for (std::size_t i = 0; i < r_table.size1(); ++i) {
                for (std::size_t j = 1; j < r_table.size2(); ++j) KRATOS_ERROR_IF_NOT(r_table(i, j) >= 0.0) << "CHABOCHE_TEMPERATURE_TABLE has negative parameters." << std::endl;
            }
        } else {
            KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(CHABOCHE_C)) << "CHABOCHE_C is not defined." << std::endl;
            KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(CHABOCHE_GAMMA)) << "CHABOCHE_GAMMA is not defined." << std::endl;
            number = rMaterialProperties[CHABOCHE_C].size();
        }
        KRATOS_ERROR_IF(number > MaximumNumberOfBackStresses) << "There are " << number << " back stresses. The maximum is " << MaximumNumberOfBackStresses << "." << std::endl;
        for (const auto* p_variable : {&CHABOCHE_C, &CHABOCHE_GAMMA, &CHABOCHE_DELTA, &CHABOCHE_RECOVERY_TIME, &CHABOCHE_RECOVERY_STRESS, &CHABOCHE_RECOVERY_EXPONENT}) {
            if (!rMaterialProperties.Has(*p_variable)) continue;
            const Vector& r_values = rMaterialProperties[*p_variable];
            KRATOS_ERROR_IF(r_values.size() != number) << p_variable->Name() << " has " << r_values.size() << " values instead of " << number << "." << std::endl;
            check_values(r_values.begin(), r_values.end(), p_variable->Name());
        }
        if (rMaterialProperties.Has(CHABOCHE_DELTA)) {
            const Vector& r_values = rMaterialProperties[CHABOCHE_DELTA];
            KRATOS_ERROR_IF(std::any_of(r_values.begin(), r_values.end(), [](const double Value) { return Value > 1.0; })) << "The values of CHABOCHE_DELTA must be between 0 and 1." << std::endl;
        }
        if (rMaterialProperties.Has(CHABOCHE_RECOVERY_EXPONENT)) {
            const Vector& r_exponents = rMaterialProperties[CHABOCHE_RECOVERY_EXPONENT];
            for (std::size_t i = 0; i < number; ++i) {
                KRATOS_ERROR_IF(r_exponents[i] < 1.0) << "The values of CHABOCHE_RECOVERY_EXPONENT must be 1 or more." << std::endl;
                KRATOS_ERROR_IF(r_exponents[i] > 1.0 && !(rMaterialProperties.Has(CHABOCHE_RECOVERY_STRESS) && rMaterialProperties[CHABOCHE_RECOVERY_STRESS][i] > 0.0))
                    << "CHABOCHE_RECOVERY_STRESS is needed and it must be positive." << std::endl;
            }
        }
        return 0;
    }

    /**
     * @brief Solution of a step
     * @param rTrialStress Deviator of the stress without plastic flow, with the derivatives with respect to TStrainSize components of the strain
     * @param rPrevious Variables at the beginning of the step
     * @param Stiffness Reduction of the equivalent stress with dp: 3 mu, or E with uniaxial stress
     * @param rPlasticIncrement Increment of the plastic strain, as a tensor
     * @param rIterations Number of iterations. It is zero in an elastic step
     * @return false if there is no solution
     */
    template<std::size_t TStrainSize>
    bool Solve(
        const TensorType<DualNumber<TStrainSize>>& rTrialStress,
        const Variables<double>& rPrevious,
        const double Stiffness,
        const double DeltaTime,
        const bool ComputeDerivatives,
        TensorType<DualNumber<TStrainSize>>& rPlasticIncrement,
        Variables<DualNumber<TStrainSize>>& rVariables,
        std::size_t& rIterations) const
    {
        rIterations = 0;
        const Variables<double> recovered = CalculateRecovery(rPrevious, DeltaTime);
        TensorType<double> trial_stress;
        for (std::size_t i = 0; i < Size; ++i) trial_stress[i] = rTrialStress[i].Value;

        TensorType<double> increment;
        Variables<double> variables;
        const double initial_excess = Evaluate(trial_stress, recovered, Stiffness, 0.0, increment, variables);
        const double tolerance = 1.0e-13 * (mYieldStress + TSpace::FlowFactor * Norm(trial_stress));
        const bool is_viscous = mResistance > 0.0;
        if (!std::isfinite(initial_excess)) return false;
        double plastic_increment = 0.0;
        if (initial_excess > tolerance && (!is_viscous || DeltaTime > 0.0)) {
            if (!SolveIncrement(trial_stress, recovered, Stiffness, DeltaTime, initial_excess, plastic_increment, rIterations)) return false;
        }
        if (plastic_increment == 0.0) {
            rIterations = 0;
            rPlasticIncrement.fill(DualNumber<TStrainSize>(0.0));
            rVariables = Convert<DualNumber<TStrainSize>>(recovered);
            return true;
        }
        if (!ComputeDerivatives) {
            Evaluate(trial_stress, recovered, Stiffness, plastic_increment, increment, variables);
            for (std::size_t i = 0; i < Size; ++i) rPlasticIncrement[i] = increment[i];
            rVariables = Convert<DualNumber<TStrainSize>>(variables);
            return true;
        }

        // The last derivative is the one with respect to dp. The equation gives d(dp)/d(strain), and then the total derivatives
        using DualType = DualNumber<TStrainSize + 1>;
        TensorType<DualType> dual_stress, dual_increment;
        for (std::size_t i = 0; i < Size; ++i) {
            dual_stress[i] = rTrialStress[i].Value;
            std::copy(rTrialStress[i].Derivatives.begin(), rTrialStress[i].Derivatives.end(), dual_stress[i].Derivatives.begin());
        }
        const DualType dual_plastic_increment = DualType::Variable(plastic_increment, TStrainSize);
        Variables<DualType> dual_variables;
        DualType excess = Evaluate(dual_stress, recovered, Stiffness, dual_plastic_increment, dual_increment, dual_variables);
        if (is_viscous) excess -= CalculateViscousStress(dual_plastic_increment, DeltaTime);
        const double slope = excess.Derivatives[TStrainSize];
        if (!std::isfinite(slope) || slope == 0.0) return false;
        std::array<double, TStrainSize> increment_derivative;
        for (std::size_t j = 0; j < TStrainSize; ++j) increment_derivative[j] = -excess.Derivatives[j] / slope;
        const auto total_derivative = [&](const DualType& rValue) {
            DualNumber<TStrainSize> result(rValue.Value);
            for (std::size_t j = 0; j < TStrainSize; ++j) result.Derivatives[j] = rValue.Derivatives[j] + rValue.Derivatives[TStrainSize] * increment_derivative[j];
            return result;
        };
        for (std::size_t i = 0; i < Size; ++i) rPlasticIncrement[i] = total_derivative(dual_increment[i]);
        std::array<DualNumber<TStrainSize>, VariablesSize> values;
        std::size_t position = 0;
        ForEach(dual_variables, [&](const DualType& rValue) { values[position++] = total_derivative(rValue); });
        ReadVariables(values, 0, rVariables);
        return true;
    }

    double GetYieldStress() const { return mYieldStress; }

private:
    using ParametersArray = std::array<double, MaximumNumberOfBackStresses>;

    double mYieldStress, mSaturation, mExponent, mResistance, mNortonExponent, mCRatio, mCExponent, mGammaRatio;
    double mLinearModulus, mSecondStress, mSecondExponent, mPowerStress, mPowerStrain, mPowerExponent, mLudersStress, mRestorationRate;
    double mMemoryExponent, mInitialMemoryStress = 0.0, mFinalMemoryStress = 0.0, mMemoryEta = 0.5;
    bool mHasMemory;
    std::size_t mNumberOfBackStresses = 0;
    ParametersArray mC{}, mGamma{}, mDelta, mRecoveryTime, mRecoveryStress, mRecoveryExponent;

    template<class T, class TFunction>
    static void ForEach(Variables<T>& rVariables, TFunction&& rFunction)
    {
        rFunction(rVariables.AccumulatedStrain);
        rFunction(rVariables.HardeningStrain);
        rFunction(rVariables.Drag);
        rFunction(rVariables.MemoryRadius);
        for (auto& r_value : rVariables.PlasticStrain) rFunction(r_value);
        for (auto& r_value : rVariables.MemoryCenter) rFunction(r_value);
        for (auto& r_tensor : rVariables.BackStrains) {
            for (auto& r_value : r_tensor) rFunction(r_value);
        }
    }

    static void Read(const Variable<Vector>& rVariable, const Properties& rProperties, ParametersArray& rValues)
    {
        if (!rProperties.Has(rVariable)) return;
        const Vector& r_vector = rProperties[rVariable];
        for (std::size_t i = 0; i < std::min(r_vector.size(), MaximumNumberOfBackStresses); ++i) rValues[i] = r_vector[i];
    }

    static double CalculateTemperature(ConstitutiveLaw::Parameters& rValues)
    {
        const auto& r_geometry = rValues.GetElementGeometry();
        const Vector& r_N = rValues.GetShapeFunctionsValues();
        double temperature = 0.0;
        for (std::size_t i = 0; i < r_geometry.size(); ++i) temperature += r_N[i] * r_geometry[i].FastGetSolutionStepValue(TEMPERATURE);
        return temperature;
    }

    void InterpolateTable(const Matrix& rTable, const double Temperature)
    {
        mNumberOfBackStresses = (rTable.size2() - 1) / 2;
        std::size_t row = 0;
        while (row + 2 < rTable.size1() && Temperature > rTable(row + 1, 0)) ++row;
        const std::size_t next = std::min(row + 1, rTable.size1() - 1);
        const double length = rTable(next, 0) - rTable(row, 0);
        const double factor = length > 0.0 ? std::clamp((Temperature - rTable(row, 0)) / length, 0.0, 1.0) : 0.0;
        for (std::size_t i = 0; i < mNumberOfBackStresses; ++i) {
            const std::size_t j = 1 + i, k = 1 + mNumberOfBackStresses + i;
            mC[i] = (1.0 - factor) * rTable(row, j) + factor * rTable(next, j);
            mGamma[i] = (1.0 - factor) * rTable(row, k) + factor * rTable(next, k);
        }
    }

    template<class T>
    static T Norm(const TensorType<T>& rTensor)
    {
        using std::sqrt;
        return sqrt(TSpace::Contraction(rTensor, rTensor));
    }

    /// (1 - exp(-x)) / x
    template<class T>
    static T CalculateMeanExponential(const T& rX)
    {
        using std::exp;
        if (GetScalarValue(rX) < 1.0e-4) return 1.0 - rX * (0.5 - rX * (1.0 / 6.0 - rX / 24.0));
        return (1.0 - exp(-1.0 * rX)) / rX;
    }

    template<class T>
    T CalculateViscousStress(const T& rPlasticIncrement, const double DeltaTime) const
    {
        using std::exp;
        using std::log;
        return mResistance * exp((log(rPlasticIncrement) - std::log(DeltaTime)) / mNortonExponent);
    }

    /// The recovery with time at constant plastic strain has an exact solution
    Variables<double> CalculateRecovery(const Variables<double>& rPrevious, const double DeltaTime) const
    {
        Variables<double> variables = rPrevious;
        if (!(DeltaTime > 0.0)) return variables;
        for (std::size_t i = 0; i < mNumberOfBackStresses; ++i) {
            if (!(mRecoveryTime[i] > 0.0)) continue;
            const double time = DeltaTime / mRecoveryTime[i];
            double factor;
            if (mRecoveryExponent[i] > 1.0) {
                const double modulus = mC[i] * (1.0 + (mCRatio - 1.0) * std::exp(-mCExponent * rPrevious.HardeningStrain));
                const double stress = std::sqrt(TSpace::FlowFactor) * TSpace::KinematicFactor * modulus * Norm(rPrevious.BackStrains[i]) / mRecoveryStress[i];
                const double exponent = mRecoveryExponent[i] - 1.0;
                factor = std::pow(1.0 + exponent * std::pow(stress, exponent) * time, -1.0 / exponent);
            } else {
                factor = std::exp(-time);
            }
            for (auto& r_value : variables.BackStrains[i]) r_value *= factor;
        }
        if (mRestorationRate > 0.0) {
            const double factor = std::exp(-mRestorationRate * DeltaTime);
            variables.HardeningStrain *= factor;
            variables.Drag *= factor;
            variables.MemoryRadius *= factor;
            for (auto& r_tensor : variables.BackStrains) {
                for (auto& r_value : r_tensor) r_value *= factor;
            }
            for (std::size_t i = 0; i < Size; ++i) {
                variables.MemoryCenter[i] = variables.PlasticStrain[i] + factor * (variables.MemoryCenter[i] - variables.PlasticStrain[i]);
            }
        }
        return variables;
    }

    /// Variables at the end of the step for an increment dp, and J(s - X) - R
    template<class T>
    T Evaluate(
        const TensorType<T>& rTrialStress,
        const Variables<double>& rPrevious,
        const double Stiffness,
        const T& rPlasticIncrement,
        TensorType<T>& rTensorIncrement,
        Variables<T>& rVariables) const
    {
        using std::exp;
        using std::log;
        const T minus_increment = -1.0 * rPlasticIncrement;
        rVariables.AccumulatedStrain = rPrevious.AccumulatedStrain + rPlasticIncrement;
        const T hardening_strain = rPrevious.HardeningStrain + rPlasticIncrement;
        rVariables.HardeningStrain = hardening_strain;

        // Flow direction
        const T modulus_factor = 1.0 + (mCRatio - 1.0) * exp(-mCExponent * hardening_strain);
        const T gamma_factor = mGammaRatio + (1.0 - mGammaRatio) * exp(-mExponent * hardening_strain);
        std::array<T, MaximumNumberOfBackStresses> modulus, gamma, decay;
        TensorType<T> direction = rTrialStress;
        for (std::size_t i = 0; i < mNumberOfBackStresses; ++i) {
            modulus[i] = mC[i] * modulus_factor;
            gamma[i] = mGamma[i] * gamma_factor;
            decay[i] = exp(mDelta[i] * gamma[i] * minus_increment);
            const T factor = TSpace::KinematicFactor * modulus[i] * decay[i];
            for (std::size_t j = 0; j < Size; ++j) direction[j] -= factor * rPrevious.BackStrains[i][j];
        }
        const T square = TSpace::Contraction(direction, direction);
        T equivalent_stress(0.0);
        if (GetScalarValue(square) > 0.0) {
            using std::sqrt;
            equivalent_stress = sqrt(TSpace::FlowFactor * square);
            const T factor = TSpace::FlowFactor / equivalent_stress;
            for (auto& r_value : direction) r_value *= factor;
        }
        T excess = equivalent_stress - Stiffness * rPlasticIncrement;

        // Back stresses
        for (std::size_t i = 0; i < mNumberOfBackStresses; ++i) {
            const T exponent = gamma[i] * rPlasticIncrement;
            const T projection = TSpace::Contraction(rPrevious.BackStrains[i], direction);
            const T total_decay = exp(-1.0 * exponent);
            const T growth = CalculateMeanExponential(exponent) * rPlasticIncrement;
            excess += TSpace::KinematicFactor * modulus[i] * projection * (decay[i] - total_decay) - modulus[i] * growth;
            const T factor = projection * (total_decay - decay[i]) / TSpace::FlowFactor + growth;
            for (std::size_t j = 0; j < Size; ++j) rVariables.BackStrains[i][j] = decay[i] * rPrevious.BackStrains[i][j] + factor * direction[j];
        }

        // Plastic strain and memory of its range
        for (std::size_t j = 0; j < Size; ++j) {
            rTensorIncrement[j] = rPlasticIncrement * direction[j];
            rVariables.PlasticStrain[j] = rPrevious.PlasticStrain[j] + rTensorIncrement[j];
            rVariables.MemoryCenter[j] = rPrevious.MemoryCenter[j];
        }
        rVariables.MemoryRadius = rPrevious.MemoryRadius;
        T saturation(mSaturation);
        if (mHasMemory) {
            TensorType<T> distance;
            for (std::size_t j = 0; j < Size; ++j) distance[j] = rVariables.PlasticStrain[j] - rPrevious.MemoryCenter[j];
            const T square_distance = TSpace::Contraction(distance, distance) / TSpace::FlowFactor;
            if (GetScalarValue(square_distance) > rPrevious.MemoryRadius * rPrevious.MemoryRadius) {
                using std::sqrt;
                const T length = sqrt(square_distance);
                const T excess_length = length - rPrevious.MemoryRadius;
                rVariables.MemoryRadius += mMemoryEta * excess_length;
                const T factor = (1.0 - mMemoryEta) * excess_length / length;
                for (std::size_t j = 0; j < Size; ++j) rVariables.MemoryCenter[j] += factor * distance[j];
            }
            saturation = mFinalMemoryStress + (mInitialMemoryStress - mFinalMemoryStress) * exp(-2.0 * mMemoryExponent * rVariables.MemoryRadius);
        }

        // Isotropic hardening
        rVariables.Drag = saturation + (rPrevious.Drag - saturation) * exp(mExponent * minus_increment);
        T radius = mYieldStress + rVariables.Drag + mLinearModulus * hardening_strain;
        if (mSecondStress != 0.0) radius += mSecondStress * (1.0 - exp(-mSecondExponent * hardening_strain));
        if (mPowerStress != 0.0) radius += mPowerStress * (exp(mPowerExponent * log(1.0 + hardening_strain / mPowerStrain)) - 1.0);
        if (GetScalarValue(radius) < mLudersStress) radius = T(mLudersStress);
        return excess - radius;
    }

    /**
     * @brief Newton method inside an interval for dp, or for its logarithm if there is viscosity
     * @details Without viscosity the function is J(s - X) - R. With it, the equation is written with logarithms, which are almost straight lines
     */
    bool SolveIncrement(
        const TensorType<double>& rTrialStress,
        const Variables<double>& rPrevious,
        const double Stiffness,
        const double DeltaTime,
        const double InitialExcess,
        double& rPlasticIncrement,
        std::size_t& rIterations) const
    {
        using DualType = DualNumber<1>;
        TensorType<DualType> trial_stress, increment;
        for (std::size_t i = 0; i < Size; ++i) trial_stress[i] = rTrialStress[i];
        Variables<DualType> variables;
        const bool is_viscous = mResistance > 0.0;

        // Value and slope of a decreasing function of x
        const auto function = [&](const double X) {
            const DualType x = DualType::Variable(X, 0);
            const DualType plastic_increment = is_viscous ? exp(x) : x;
            DualType excess = Evaluate(trial_stress, rPrevious, Stiffness, plastic_increment, increment, variables);
            if (is_viscous) {
                if (!(excess.Value > 0.0)) return DualType(-std::numeric_limits<double>::infinity());
                excess = log(excess / mResistance) - (x - std::log(DeltaTime)) / mNortonExponent;
            }
            return excess;
        };

        // Interval with the solution
        double lower, upper;
        if (is_viscous) {
            upper = std::log(InitialExcess / Stiffness);
            double width = 1.0;
            for (std::size_t i = 0; function(upper).Value > 0.0; ++i, width *= 2.0) {
                if (i == 60) return false;
                upper += width;
            }
            lower = upper;
            for (width = 1.0; function(lower).Value <= 0.0; width *= 2.0) {
                upper = lower;
                lower -= width;
                if (lower < -700.0) { // The increment is too small for a real number
                    rPlasticIncrement = 0.0;
                    return true;
                }
            }
        } else {
            lower = 0.0;
            upper = InitialExcess / Stiffness;
            for (std::size_t i = 0; function(upper).Value > 0.0; ++i) {
                if (i == 60) return false;
                lower = upper;
                upper *= 2.0;
            }
        }

        double x = is_viscous ? lower : 0.5 * (lower + upper);
        for (std::size_t iteration = 0; iteration < 200; ++iteration) {
            const DualType value = function(x);
            ++rIterations;
            if (std::isnan(value.Value)) return false;
            if (value.Value == 0.0) break;
            (value.Value > 0.0 ? lower : upper) = x;
            const double previous = x;
            x = std::isfinite(value.Value) ? x - value.Value / value.Derivatives[0] : 0.5 * (lower + upper);
            if (!(x > lower && x < upper)) x = 0.5 * (lower + upper);
            if (std::abs(x - previous) <= 2.0e-16 * std::abs(x) || x == lower || x == upper) break;
        }
        rPlasticIncrement = is_viscous ? std::exp(x) : x;
        return true;
    }
};

} // namespace Kratos
