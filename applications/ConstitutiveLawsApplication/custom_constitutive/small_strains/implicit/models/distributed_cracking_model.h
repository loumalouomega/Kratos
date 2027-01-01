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
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

/**
 * @class DistributedCrackingModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Damage in tension and compression of reinforced concrete, where the reinforcement makes many cracks with a regular spacing. For SmallStrainImplicitLaw
 * @details The elastic stress is the sum of s+ and s-, the parts of the positive and negative principal strains, and of the positive or negative trace:
 *
 *     s = C(c) (A(a) s+ + s-)
 *     A(a) = (1 - a) / e(a),   e(a) = 1 - a + w/2 (m_0 a + (D_1 - m_0) a^r)
 *     C(c) = (1 + q tanh((c - 1) / q)) / c,   q = f_c / f_0 - 1
 *
 * - In tension, the damage a from 0 to 1 is the solution of (S+ + S- / A(a)) / f_t = e(a), where S+ and S- are the values of s+ and s- in the direction of the largest strain. So a compression
 *   in the other directions does not damage the material.
 * - In compression, c is the largest value in the history of the largest compression of s-, divided by f_0. The stress grows until f_c without softening.
 *
 * In a tension without lateral strains, s = (1 - a) f_t when the strain is e(a) f_t / E_c, with E_c = K + 4 G / 3. The dissipated energy is w f_t^2 / (2 E_c), and w = 2 E_c FRACTURE_ENERGY / (CRACK_SPACING f_t^2).
 *
 * Parameters: YOUNG_MODULUS, POISSON_RATIO, YIELD_STRESS_TENSION (f_t), YIELD_STRESS_COMPRESSION (f_c), DAMAGE_ONSET_STRESS_COMPRESSION (f_0, not smaller than 2 f_t), FRACTURE_ENERGY, and the optional ones
 * CRACK_SPACING (if it is not given, the size of the element is used, as in plain concrete with only one crack), SOFTENING_SHAPE_PARAMETER (p, 1 by default. It defines m_0, D_1 and r), and
 * DAMAGE_RELAXATION_TIME: the damage in tension tends to the value of these equations with this time, which helps the convergence.
 *
 * With a = 1 there is a stiffness of 1e-6 in tension. There are no permanent strains.
 *
 * - After the first crack the slope of the concrete is approximately -E / (w m_0 / 2 - 1), where m_0 = 0.907 if p = 1. Only if the stiffness of the bars is larger (the area ratio multiplied by their Young modulus) the strains are
 *   uniform and the result does not depend on the mesh. With less steel the damage is in one row of elements, and DAMAGE_RELAXATION_TIME or control of the crack opening can be necessary.
 * - In plane stress, the strength in tension is f_t until the lateral compression is f_0. In biaxial tests it is smaller: 1 + 0.8 s_2 / f_c (Kupfer and Gerstle, 1973).
 *
 * Model of the manual R7.01.47 of Code_Aster. The tension part is from E. Lorentz, A nonlocal damage model for plain concrete consistent with cohesive fracture, Int. J. Fract. 207, 2017.
 */
class DistributedCrackingModel
{
public:
    static constexpr bool IntegratesItself = true;
    static constexpr std::size_t StrainSize = 6;
    static constexpr std::size_t StateSize = 14; /// The strain, the stress, and both damages

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateStrainMatrixType = std::array<StrainType, StateSize>;

    DistributedCrackingModel(ConstitutiveLaw::Parameters& rValues, const double CharacteristicLength)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CalculateElasticModuli(rValues, mBulkModulus, mShearModulus);
        mTensileStrength = Utilities::GetParameter(YIELD_STRESS_TENSION, rValues);
        mOnsetStress = Utilities::GetParameter(DAMAGE_ONSET_STRESS_COMPRESSION, rValues);
        mCompressionRatio = Utilities::GetParameter(YIELD_STRESS_COMPRESSION, rValues) / mOnsetStress - 1.0;
        mRelaxationTime = Utilities::GetParameter(DAMAGE_RELAXATION_TIME, rValues, 0.0);

        const double spacing = Utilities::GetParameter(CRACK_SPACING, rValues, CharacteristicLength), fracture_energy = Utilities::GetParameter(FRACTURE_ENERGY, rValues);
        const double shape = Utilities::GetParameter(SOFTENING_SHAPE_PARAMETER, rValues, 1.0), confined_modulus = mBulkModulus + 4.0 * mShearModulus / 3.0;
        const double ductility = 2.0 * confined_modulus * fracture_energy / (spacing * mTensileStrength * mTensileStrength), minimum = 4.0 / (3.0 * Globals::Pi) * std::pow(shape + 2.0, 1.5);
        KRATOS_ERROR_IF_NOT(ductility > minimum) << "The spacing of the cracks " << spacing << " is too large for FRACTURE_ENERGY, and the stress-strain curve has a snap-back. The largest one is "
            << spacing * ductility / minimum << "." << std::endl;
        const double initial = 1.5 * Globals::Pi * std::pow(shape + 2.0, -1.5), final = 0.75 * Globals::Pi * std::sqrt(1.0 + shape);
        mExponent = (2.0 * (final - 1.0) - initial) / (2.0 - initial);
        mLinearFactor = 0.5 * ductility * initial - 1.0;
        mPowerFactor = 0.5 * ductility * (final - initial);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        const auto& r_properties = rMaterialProperties;
        Utilities::CheckElasticModuli(r_properties);
        for (const auto* p_variable : {&YIELD_STRESS_TENSION, &YIELD_STRESS_COMPRESSION, &DAMAGE_ONSET_STRESS_COMPRESSION, &FRACTURE_ENERGY}) Utilities::CheckPositive(*p_variable, r_properties);
        if (Utilities::HasParameter(CRACK_SPACING, r_properties)) Utilities::CheckPositive(CRACK_SPACING, r_properties);
        else KRATOS_WARNING_ONCE("DistributedCrackingModel") << "CRACK_SPACING is not defined. The size of each element is used." << std::endl;
        if (Utilities::HasParameter(DAMAGE_RELAXATION_TIME, r_properties)) Utilities::CheckNotNegative(DAMAGE_RELAXATION_TIME, r_properties);
        if (r_properties.Has(SOFTENING_SHAPE_PARAMETER)) {
            KRATOS_ERROR_IF_NOT(r_properties[SOFTENING_SHAPE_PARAMETER] >= -0.2 && r_properties[SOFTENING_SHAPE_PARAMETER] <= 9.0) << "SOFTENING_SHAPE_PARAMETER must be between -0.2 and 9." << std::endl;
        }
        if (r_properties.Has(DAMAGE_ONSET_STRESS_COMPRESSION)) {
            const double onset = r_properties[DAMAGE_ONSET_STRESS_COMPRESSION];
            if (r_properties.Has(YIELD_STRESS_COMPRESSION)) KRATOS_ERROR_IF_NOT(r_properties[YIELD_STRESS_COMPRESSION] > onset) << "YIELD_STRESS_COMPRESSION must be larger than DAMAGE_ONSET_STRESS_COMPRESSION." << std::endl;
            if (r_properties.Has(YIELD_STRESS_TENSION)) KRATOS_ERROR_IF(onset < 2.0 * r_properties[YIELD_STRESS_TENSION]) << "DAMAGE_ONSET_STRESS_COMPRESSION must not be smaller than two times YIELD_STRESS_TENSION." << std::endl;
        }
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == DAMAGE_TENSION) rValue = rState[TensionDamage];
        else if (rVariable == DAMAGE_COMPRESSION) rValue = rState[CompressionDamage];
        else return false;
        return true;
    }

    StateType CalculateInitialState(const StrainType& rInitialStress) const
    {
        StateType state{};
        const double volumetric = VoigtOperations::Trace(rInitialStress) / (9.0 * mBulkModulus);
        const StrainType deviator = VoigtOperations::Deviator(rInitialStress);
        StrainType strain;
        for (std::size_t i = 0; i < 6; ++i) strain[i] = i < 3 ? 0.5 * deviator[i] / mShearModulus + volumetric : deviator[i] / mShearModulus;
        Update(StateType{}, strain, 0.0, state, nullptr);
        KRATOS_ERROR_IF(state[TensionDamage] > 0.0 || state[CompressionDamage] > 0.0) << "The initial stress is outside of the elastic domain of the concrete." << std::endl;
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
        StrainType strain;
        for (std::size_t i = 0; i < 6; ++i) strain[i] = rPreviousState[i] + rStrainIncrement[i];
        rIterations += Update(rPreviousState, strain, DeltaTime, rState, pStateDerivative);
        return true;
    }

    template<class T>
    void CalculateStress(const std::array<T, StateSize>& rState, std::array<T, 6>& rStress) const
    {
        std::copy(rState.begin() + 6, rState.begin() + 12, rStress.begin());
    }

    double CalculateStrainEnergy(const StateType& rState) const
    {
        StrainType strain;
        std::copy(rState.begin(), rState.begin() + 6, strain.begin());
        const auto values = VoigtOperations::PrincipalValues(strain, true);
        const double lame = mBulkModulus - 2.0 * mShearModulus / 3.0, trace = values[0] + values[1] + values[2];
        std::array<double, 2> energies{}; // Tension and compression
        energies[trace > 0.0 ? 0 : 1] += 0.5 * lame * trace * trace;
        for (const double value : values) energies[value > 0.0 ? 0 : 1] += mShearModulus * value * value;
        return (1.0 - rState[CompressionDamage]) * (CalculateTensionFactor(rState[TensionDamage]) * energies[0] + energies[1]);
    }

private:
    static constexpr std::size_t TensionDamage = 12, CompressionDamage = 13;
    static constexpr double ResidualStiffness = 1.0e-6;

    double mBulkModulus, mShearModulus, mTensileStrength, mOnsetStress, mCompressionRatio, mRelaxationTime;
    double mExponent, mLinearFactor, mPowerFactor;

    template<class T>
    T CalculateHardening(const T& rDamage) const
    {
        using std::pow;
        return 1.0 + mLinearFactor * rDamage + (rDamage > 0.0 ? T(mPowerFactor * pow(rDamage, mExponent)) : T(0.0));
    }

    template<class T>
    T CalculateTensionFactor(const T& rDamage) const
    {
        return ResidualStiffness + (1.0 - ResidualStiffness) * (1.0 - rDamage) / CalculateHardening(rDamage);
    }

    /// C(c) as a function of c
    template<class T>
    T CalculateCompressionFactor(const T& rMaximum) const
    {
        using std::tanh;
        return (1.0 + mCompressionRatio * tanh(T((rMaximum - 1.0) / mCompressionRatio))) / rMaximum;
    }

    /// The inverse, because the state has the damage 1 - C
    double CalculateMaximumCompression(const double Damage) const
    {
        if (Damage <= 0.0) return 1.0;
        double lower = 1.0, upper = (1.0 + mCompressionRatio) / (1.0 - Damage);
        for (std::size_t i = 0; i < 200 && upper - lower > 1.0e-15 * upper; ++i) {
            const double middle = 0.5 * (lower + upper);
            (1.0 - CalculateCompressionFactor(middle) < Damage ? lower : upper) = middle;
        }
        return upper;
    }

    /// Positive if the damage must grow. It is the criterion multiplied by (1 - a)
    template<class T>
    T CalculateCriterion(const T& rDamage, const T& rPositiveStress, const T& rNegativeStress) const
    {
        const T hardening = CalculateHardening(rDamage);
        return (1.0 - rDamage) * (rPositiveStress / mTensileStrength - hardening) + rNegativeStress / mTensileStrength * hardening;
    }

    /// Newton inside of an interval that always has the solution
    double SolveDamage(const double Previous, const double PositiveStress, const double NegativeStress, std::size_t& rIterations) const
    {
        if (CalculateCriterion(Previous, PositiveStress, NegativeStress) <= 0.0) return Previous;
        const bool has_compression = NegativeStress < 0.0;
        if (!has_compression && PositiveStress >= mTensileStrength * CalculateHardening(1.0)) return 1.0;
        using DualType = DualNumber<1>;
        double lower = Previous, upper = 1.0, damage = 0.5 * (lower + upper);
        for (std::size_t i = 0; i < 100; ++i) {
            ++rIterations;
            const DualType variable = DualType::Variable(damage, 0);
            // Without S- the solution a = 1 is removed
            const DualType value = has_compression ? CalculateCriterion(variable, DualType(PositiveStress), DualType(NegativeStress)) : PositiveStress / mTensileStrength - CalculateHardening(variable);
            (value.Value > 0.0 ? lower : upper) = damage;
            double next = damage - value.Value / value.Derivatives[0];
            if (!(next > lower && next < upper)) next = 0.5 * (lower + upper);
            const double change = std::abs(next - damage);
            damage = next;
            if (change < 1.0e-15 || upper - lower < 1.0e-15) break;
        }
        return damage;
    }

    std::size_t Update(
        const StateType& rPreviousState,
        const StrainType& rStrain,
        const double DeltaTime,
        StateType& rState,
        StateStrainMatrixType* pStateDerivative) const
    {
        using DualType = DualNumber<3>;
        std::size_t iterations = 0;
        std::array<std::array<double, 3>, 3> directions;
        VoigtOperations::PrincipalDirections(rStrain, true, directions);
        std::array<StrainType, 3> projections;
        std::array<DualType, 3> strains;
        for (std::size_t i = 0; i < 3; ++i) {
            projections[i] = CalculateProjection(directions, i, i);
            double value = 0.0;
            for (std::size_t k = 0; k < 6; ++k) value += projections[i][k] * rStrain[k];
            strains[i] = DualType::Variable(value, i);
        }

        // The parts of the elastic stress
        const double lame = mBulkModulus - 2.0 * mShearModulus / 3.0;
        const DualType trace = strains[0] + strains[1] + strains[2];
        std::array<DualType, 3> positive, negative, stresses;
        std::size_t largest = 0, smallest = 0;
        for (std::size_t i = 0; i < 3; ++i) {
            positive[i] = (trace > 0.0 ? lame * trace : DualType(0.0)) + (strains[i] > 0.0 ? 2.0 * mShearModulus * strains[i] : DualType(0.0));
            negative[i] = (trace > 0.0 ? DualType(0.0) : lame * trace) + (strains[i] > 0.0 ? DualType(0.0) : 2.0 * mShearModulus * strains[i]);
            if (strains[i] > strains[largest]) largest = i;
            if (strains[i] < strains[smallest]) smallest = i;
        }

        DualType tension_damage(rPreviousState[TensionDamage]), compression_damage(rPreviousState[CompressionDamage]);
        const double solution = SolveDamage(rPreviousState[TensionDamage], positive[largest].Value, negative[largest].Value, iterations);
        if (solution > rPreviousState[TensionDamage]) {
            tension_damage = DualType(solution);
            if (solution < 1.0) {
                // The derivative of the implicit equation
                const DualNumber<1> slope = CalculateCriterion(DualNumber<1>::Variable(solution, 0), DualNumber<1>(positive[largest].Value), DualNumber<1>(negative[largest].Value));
                const DualType value = CalculateCriterion(DualType(solution), positive[largest], negative[largest]);
                for (std::size_t j = 0; j < 3; ++j) tension_damage.Derivatives[j] = -value.Derivatives[j] / slope.Derivatives[0];
            }
            if (mRelaxationTime > 0.0) {
                const double factor = DeltaTime / (mRelaxationTime + DeltaTime);
                tension_damage = (1.0 - factor) * rPreviousState[TensionDamage] + factor * tension_damage;
            }
        }
        const DualType compression = -negative[smallest] / mOnsetStress;
        if (compression > 1.0) {
            const DualType damage = 1.0 - CalculateCompressionFactor(compression);
            if (compression.Value > CalculateMaximumCompression(rPreviousState[CompressionDamage])) compression_damage = damage;
        }

        const DualType tension_factor = CalculateTensionFactor(tension_damage);
        for (std::size_t i = 0; i < 3; ++i) stresses[i] = (1.0 - compression_damage) * (tension_factor * positive[i] + negative[i]);

        for (std::size_t k = 0; k < 6; ++k) {
            rState[k] = rStrain[k];
            rState[6 + k] = 0.0;
            for (std::size_t i = 0; i < 3; ++i) rState[6 + k] += stresses[i].Value * projections[i][k];
        }
        rState[TensionDamage] = tension_damage.Value;
        rState[CompressionDamage] = compression_damage.Value;
        if (!pStateDerivative) return iterations;

        auto& r_derivative = *pStateDerivative;
        r_derivative = StateStrainMatrixType{};
        for (std::size_t k = 0; k < 6; ++k) r_derivative[k][k] = 1.0;
        for (std::size_t j = 0; j < 3; ++j) {
            for (std::size_t l = 0; l < 6; ++l) {
                for (std::size_t i = 0; i < 3; ++i) {
                    for (std::size_t k = 0; k < 6; ++k) r_derivative[6 + k][l] += stresses[i].Derivatives[j] * projections[i][k] * projections[j][l];
                }
                r_derivative[TensionDamage][l] += tension_damage.Derivatives[j] * projections[j][l];
                r_derivative[CompressionDamage][l] += compression_damage.Derivatives[j] * projections[j][l];
            }
        }
        // The rotation of the directions
        const double size = std::max({std::abs(strains[0].Value), std::abs(strains[1].Value), std::abs(strains[2].Value)});
        for (std::size_t i = 0; i < 2; ++i) {
            for (std::size_t j = i + 1; j < 3; ++j) {
                const double difference = strains[i].Value - strains[j].Value;
                const double ratio = std::abs(difference) > 1.0e-8 * size ? (stresses[i].Value - stresses[j].Value) / difference
                    : 0.5 * (stresses[i].Derivatives[i] - stresses[i].Derivatives[j] + stresses[j].Derivatives[j] - stresses[j].Derivatives[i]);
                const StrainType projection = CalculateProjection(directions, i, j);
                for (std::size_t k = 0; k < 6; ++k) {
                    for (std::size_t l = 0; l < 6; ++l) r_derivative[6 + k][l] += 2.0 * ratio * projection[k] * projection[l];
                }
            }
        }
        return iterations;
    }

    /// Symmetric part of the product of two directions, with the components of a stress
    static StrainType CalculateProjection(const std::array<std::array<double, 3>, 3>& rDirections, const std::size_t I, const std::size_t J)
    {
        const std::array<double, 3> a{rDirections[0][I], rDirections[1][I], rDirections[2][I]}, b{rDirections[0][J], rDirections[1][J], rDirections[2][J]};
        return {a[0] * b[0], a[1] * b[1], a[2] * b[2], 0.5 * (a[0] * b[1] + a[1] * b[0]), 0.5 * (a[1] * b[2] + a[2] * b[1]), 0.5 * (a[0] * b[2] + a[2] * b[0])};
    }
};

} // namespace Kratos
