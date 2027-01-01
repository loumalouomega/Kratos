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
#include "custom_constitutive/small_strains/implicit/models/critical_state_model.h"
#include "custom_utilities/dual_number.h"
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

/**
 * @class ParallelElementsInShear
 * @ingroup ConstitutiveLawsApplication
 * @brief The model of Iwan in parallel: elastic and perfectly plastic elements with the same deviatoric strain
 * @details The element i has the shear modulus G_i and it yields with the shear strain g_i. The modulus are the ones that make the curve of monotonic shear
 * pass through the points (g_i, tau(g_i)) of the backbone:
 *
 *     tau(g) = G_0 g / (1 + (g / g_ref)^n)
 *
 * with G_0 = SHEAR_MODULUS, g_ref = REFERENCE_SHEAR_STRAIN and n = BACKBONE_EXPONENT (1 by default). There are NUMBER_OF_YIELD_SURFACES points (10 by default), with a constant
 * quotient between each one and the next, from MINIMUM_SURFACE_STRAIN (1e-5) to MAXIMUM_SURFACE_STRAIN (1e-2). Instead of the function,
 * BACKBONE_SHEAR_STRAINS and BACKBONE_MODULUS_RATIOS give the points as a table of G / G_0. After the last point the stress is constant. The unloading and the reloading follow
 * the rule of Masing, without any other parameter.
 *
 * With dimensionless numbers, the modulus of each element is the quotient with G_0. An equivalent shear strain g = sqrt(2 e : e) is used for any
 * deviatoric strain e, so the surfaces are the ones of von Mises.
 *
 * W. D. Iwan, On a class of models for the yielding behavior of continuous and composite systems, J. Appl. Mech. 34, 1967.
 */
class ParallelElementsInShear
{
public:
    static constexpr std::size_t MaximumNumberOfElements = 20;
    /// The deviatoric elastic strain of each element, with the components of a stress
    static constexpr std::size_t StateSize = 6 * MaximumNumberOfElements;

    ParallelElementsInShear() = default;

    /**
     * @param rValues The parameters of the law
     * @param ElasticRatio Fraction of G_0 of another component, which acts in parallel and is elastic for the calibration
     */
    ParallelElementsInShear(ConstitutiveLaw::Parameters& rValues, const double ElasticRatio = 0.0)
    {
        namespace Utilities = ImplicitModelUtilities;
        const Properties& r_properties = rValues.GetMaterialProperties();
        std::array<double, MaximumNumberOfElements> stresses;
        if (r_properties.Has(BACKBONE_SHEAR_STRAINS)) {
            const Vector& r_strains = r_properties[BACKBONE_SHEAR_STRAINS];
            const Vector& r_ratios = r_properties[BACKBONE_MODULUS_RATIOS];
            mSize = r_strains.size();
            for (std::size_t i = 0; i < mSize; ++i) {
                mStrains[i] = r_strains[i];
                stresses[i] = r_strains[i] * r_ratios[i];
            }
        } else {
            mSize = r_properties.Has(NUMBER_OF_YIELD_SURFACES) ? static_cast<std::size_t>(r_properties[NUMBER_OF_YIELD_SURFACES]) : 10;
            const double reference = Utilities::GetParameter(REFERENCE_SHEAR_STRAIN, rValues), exponent = Utilities::GetParameter(BACKBONE_EXPONENT, rValues, 1.0);
            const double minimum = Utilities::GetParameter(MINIMUM_SURFACE_STRAIN, rValues, 1.0e-5), maximum = Utilities::GetParameter(MAXIMUM_SURFACE_STRAIN, rValues, 1.0e-2);
            for (std::size_t i = 0; i < mSize; ++i) {
                mStrains[i] = minimum * std::pow(maximum / minimum, static_cast<double>(i) / static_cast<double>(mSize - 1));
                stresses[i] = mStrains[i] / (1.0 + std::pow(mStrains[i] / reference, exponent));
            }
        }

        // The slopes of the curve. Each element is the difference between two of them
        double slope = stresses[0] / mStrains[0] - ElasticRatio;
        for (std::size_t i = 0; i < mSize; ++i) {
            slope = std::max(slope, 0.0);
            double next = 0.0;
            if (i + 1 < mSize) next = std::min(slope, std::max((stresses[i + 1] - stresses[i]) / (mStrains[i + 1] - mStrains[i]) - ElasticRatio, 0.0));
            mModuli[i] = slope - next;
            mTotalModulus += mModuli[i];
            slope = next;
        }
    }

    static void Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        if (rMaterialProperties.Has(BACKBONE_SHEAR_STRAINS)) {
            KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(BACKBONE_MODULUS_RATIOS)) << "BACKBONE_MODULUS_RATIOS is not defined." << std::endl;
            const Vector& r_strains = rMaterialProperties[BACKBONE_SHEAR_STRAINS];
            const Vector& r_ratios = rMaterialProperties[BACKBONE_MODULUS_RATIOS];
            KRATOS_ERROR_IF(r_strains.size() != r_ratios.size() || r_strains.size() == 0 || r_strains.size() > MaximumNumberOfElements)
                << "BACKBONE_SHEAR_STRAINS and BACKBONE_MODULUS_RATIOS must have the same size, between 1 and " << MaximumNumberOfElements << "." << std::endl;
            double strain = 0.0, stress = 0.0, slope = 1.0;
            for (std::size_t i = 0; i < r_strains.size(); ++i) {
                KRATOS_ERROR_IF_NOT(r_strains[i] > strain) << "BACKBONE_SHEAR_STRAINS must be positive and increasing." << std::endl;
                const double next = r_strains[i] * r_ratios[i], new_slope = (next - stress) / (r_strains[i] - strain);
                KRATOS_ERROR_IF(new_slope < 0.0 || new_slope > slope * (1.0 + 1.0e-10)) << "The curve of BACKBONE_SHEAR_STRAINS and BACKBONE_MODULUS_RATIOS must have an increasing stress with a decreasing slope, which is not larger than 1. "
                    << "It is not so in the point " << i + 1 << "." << std::endl;
                strain = r_strains[i];
                stress = next;
                slope = new_slope;
            }
            return;
        }
        Utilities::CheckPositive(REFERENCE_SHEAR_STRAIN, rMaterialProperties);
        if (Utilities::HasParameter(BACKBONE_EXPONENT, rMaterialProperties)) {
            Utilities::CheckPositive(BACKBONE_EXPONENT, rMaterialProperties);
            KRATOS_ERROR_IF(rMaterialProperties.Has(BACKBONE_EXPONENT) && rMaterialProperties[BACKBONE_EXPONENT] > 1.0) << "BACKBONE_EXPONENT is larger than 1, so the strength would fall with the strain." << std::endl;
        }
        for (const auto* p_variable : {&MINIMUM_SURFACE_STRAIN, &MAXIMUM_SURFACE_STRAIN}) {
            if (Utilities::HasParameter(*p_variable, rMaterialProperties)) Utilities::CheckPositive(*p_variable, rMaterialProperties);
        }
        const double minimum = rMaterialProperties.Has(MINIMUM_SURFACE_STRAIN) ? rMaterialProperties[MINIMUM_SURFACE_STRAIN] : 1.0e-5;
        const double maximum = rMaterialProperties.Has(MAXIMUM_SURFACE_STRAIN) ? rMaterialProperties[MAXIMUM_SURFACE_STRAIN] : 1.0e-2;
        KRATOS_ERROR_IF_NOT(maximum > minimum) << "MAXIMUM_SURFACE_STRAIN must be larger than MINIMUM_SURFACE_STRAIN." << std::endl;
        if (rMaterialProperties.Has(NUMBER_OF_YIELD_SURFACES)) {
            const int number = rMaterialProperties[NUMBER_OF_YIELD_SURFACES];
            KRATOS_ERROR_IF(number < 2 || number > static_cast<int>(MaximumNumberOfElements)) << "NUMBER_OF_YIELD_SURFACES must be between 2 and " << MaximumNumberOfElements << "." << std::endl;
        }
    }

    /// The sum of the moduli, which is the modulus of very small strains, divided by G_0
    double GetTotalModulus() const
    {
        return mTotalModulus;
    }

    /// Shear stress divided by G_0 in monotonic loading, with the strains of yielding multiplied by StrainScale
    double CalculateBackboneStress(const double ShearStrain, const double StrainScale) const
    {
        double stress = 0.0;
        for (std::size_t i = 0; i < mSize; ++i) stress += mModuli[i] * std::min(ShearStrain, StrainScale * mStrains[i]);
        return stress;
    }

    double CalculateStrength(const double StrainScale) const
    {
        double stress = 0.0;
        for (std::size_t i = 0; i < mSize; ++i) stress += mModuli[i] * StrainScale * mStrains[i];
        return stress;
    }

    /**
     * @brief The state after monotonic loading with a deviatoric strain
     * @param rDeviatoricStrain With the components of a stress
     */
    void CalculateMonotonicState(const std::array<double, 6>& rDeviatoricStrain, const double StrainScale, double* pState) const
    {
        const double equivalent = std::sqrt(2.0 * VoigtOperations::StressContraction(rDeviatoricStrain, rDeviatoricStrain));
        for (std::size_t i = 0; i < mSize; ++i) {
            const double factor = equivalent > StrainScale * mStrains[i] ? StrainScale * mStrains[i] / equivalent : 1.0;
            for (std::size_t j = 0; j < 6; ++j) pState[6 * i + j] = factor * rDeviatoricStrain[j];
        }
    }

    /**
     * @brief The return of each element
     * @param pPreviousState The elastic strains of the elements
     * @param rIncrement The increment of the deviatoric strain, with the components of a stress
     * @param pState The new elastic strains of the elements
     * @param rStress The deviatoric stress divided by 2 G_0
     * @return true if any element yields
     */
    template<class T>
    bool Integrate(
        const double* pPreviousState,
        const std::array<T, 6>& rIncrement,
        const double StrainScale,
        T* pState,
        std::array<T, 6>& rStress) const
    {
        using std::sqrt;
        bool has_yielded = false;
        for (auto& r_component : rStress) r_component = T(0.0);
        for (std::size_t i = 0; i < mSize; ++i) {
            std::array<T, 6> strain;
            for (std::size_t j = 0; j < 6; ++j) strain[j] = pPreviousState[6 * i + j] + rIncrement[j];
            const T square = 2.0 * VoigtOperations::StressContraction(strain, strain);
            const double limit = StrainScale * mStrains[i];
            if (square > limit * limit) {
                const T factor = limit / sqrt(square);
                for (auto& r_component : strain) r_component *= factor;
                has_yielded = true;
            }
            for (std::size_t j = 0; j < 6; ++j) {
                pState[6 * i + j] = strain[j];
                rStress[j] += mModuli[i] * strain[j];
            }
        }
        return has_yielded;
    }

    /// The sum of the stresses of the elements, divided by 2 G_0
    template<class T>
    std::array<T, 6> CalculateStress(const T* pState) const
    {
        std::array<T, 6> stress;
        for (auto& r_component : stress) r_component = T(0.0);
        for (std::size_t i = 0; i < mSize; ++i) {
            for (std::size_t j = 0; j < 6; ++j) stress[j] += mModuli[i] * pState[6 * i + j];
        }
        return stress;
    }

    /// Divided by G_0
    double CalculateStrainEnergy(const double* pState) const
    {
        double energy = 0.0;
        for (std::size_t i = 0; i < mSize; ++i) {
            std::array<double, 6> strain;
            std::copy(pState + 6 * i, pState + 6 * i + 6, strain.begin());
            energy += mModuli[i] * VoigtOperations::StressContraction(strain, strain);
        }
        return energy;
    }

private:
    std::size_t mSize = 0;
    double mTotalModulus = 0.0;
    std::array<double, MaximumNumberOfElements> mStrains{}, mModuli{};
};

/**
 * @class IwanModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Cyclic behaviour of soils with small strains, for SmallStrainImplicitLaw: the shear modulus falls and the damping grows with the strain
 * @details The deviatoric stress is the one of ParallelElementsInShear, and the volumetric behaviour is elastic with the POISSON_RATIO of very small strains.
 * With PRESSURE_EXPONENT the moduli are the ones of the initial state, with the initial pressure p_0:
 *
 *     G_0 = SHEAR_MODULUS (p_0 / REFERENCE_PRESSURE)^PRESSURE_EXPONENT,  g_ref = REFERENCE_SHEAR_STRAIN (p_0 / REFERENCE_PRESSURE)^REFERENCE_STRAIN_EXPONENT
 *
 * They do not change after it, so a closed cycle below the first surface does not produce energy. The initial shear stress is a monotonic loading from zero.
 *
 * The state has the elastic strain (the one that gives the stress with the elastic moduli), the factors of the modulus and the strains, and the elastic strains of the elements.
 */
class IwanModel
{
public:
    static constexpr bool IntegratesItself = true;
    static constexpr std::size_t StrainSize = 6;
    static constexpr std::size_t StateSize = 8 + ParallelElementsInShear::StateSize;

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateStrainMatrixType = std::array<StrainType, StateSize>;

    explicit IwanModel(ConstitutiveLaw::Parameters& rValues)
        : mElements(rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        const double poisson_ratio = Utilities::GetParameter(POISSON_RATIO, rValues);
        mShearModulus = Utilities::GetParameter(SHEAR_MODULUS, rValues);
        mBulkModulus = 2.0 * mShearModulus * (1.0 + poisson_ratio) / (3.0 * (1.0 - 2.0 * poisson_ratio));
        mPressureExponent = Utilities::GetParameter(PRESSURE_EXPONENT, rValues, 0.0);
        mStrainExponent = Utilities::GetParameter(REFERENCE_STRAIN_EXPONENT, rValues, 0.0);
        mReferencePressure = Utilities::GetParameter(REFERENCE_PRESSURE, rValues, 0.0);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckPositive(SHEAR_MODULUS, rMaterialProperties);
        Utilities::CheckDefined(POISSON_RATIO, rMaterialProperties);
        if (rMaterialProperties.Has(POISSON_RATIO)) KRATOS_ERROR_IF_NOT(rMaterialProperties[POISSON_RATIO] > -1.0 && rMaterialProperties[POISSON_RATIO] < 0.5) << "POISSON_RATIO must be between -1 and 0.5." << std::endl;
        for (const auto* p_variable : {&PRESSURE_EXPONENT, &REFERENCE_STRAIN_EXPONENT}) {
            if (!Utilities::HasParameter(*p_variable, rMaterialProperties)) continue;
            Utilities::CheckNotNegative(*p_variable, rMaterialProperties);
            Utilities::CheckPositive(REFERENCE_PRESSURE, rMaterialProperties);
        }
        ParallelElementsInShear::Check(rMaterialProperties);
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        return false;
    }

    StateType CalculateInitialState(const StrainType& rInitialStress) const
    {
        StateType state{};
        state[6] = state[7] = 1.0;
        const double pressure = -VoigtOperations::Trace(rInitialStress) / 3.0;
        if (mPressureExponent > 0.0 || mStrainExponent > 0.0) {
            KRATOS_ERROR_IF_NOT(pressure > 0.0) << "With PRESSURE_EXPONENT or REFERENCE_STRAIN_EXPONENT the law needs an initial compressive stress, but the initial pressure is " << pressure << "." << std::endl;
            state[6] = std::pow(pressure / mReferencePressure, mPressureExponent);
            state[7] = std::pow(pressure / mReferencePressure, mStrainExponent);
        }
        const double shear_modulus = state[6] * mShearModulus;
        StrainType deviator = VoigtOperations::Deviator(rInitialStress);
        const double stress = std::sqrt(0.5 * VoigtOperations::StressContraction(deviator, deviator)) / shear_modulus;
        for (std::size_t i = 0; i < 6; ++i) state[i] = (i < 3 ? 0.5 : 1.0) * deviator[i] / (shear_modulus * mElements.GetTotalModulus()) - (i < 3 ? pressure / (3.0 * state[6] * mBulkModulus) : 0.0);
        if (stress > 0.0) {
            const double strain = InvertBackbone(stress, state[7]);
            for (auto& r_component : deviator) r_component *= 0.5 * strain / (stress * shear_modulus);
            mElements.CalculateMonotonicState(deviator, state[7], state.data() + 8);
        }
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
        if (pStateDerivative) {
            using DualType = DualNumber<6>;
            std::array<DualType, 6> increment;
            for (std::size_t i = 0; i < 6; ++i) increment[i] = DualType::Variable(rStrainIncrement[i], i);
            std::array<DualType, StateSize> state;
            rIterations = Update(rPreviousState, increment, state) ? 1 : 0;
            for (std::size_t i = 0; i < StateSize; ++i) {
                rState[i] = state[i].Value;
                (*pStateDerivative)[i] = state[i].Derivatives;
            }
        } else {
            rIterations = Update(rPreviousState, rStrainIncrement, rState) ? 1 : 0;
        }
        return true;
    }

    template<class T>
    void CalculateStress(const std::array<T, StateSize>& rState, std::array<T, 6>& rStress) const
    {
        std::array<T, 6> strain;
        for (std::size_t i = 0; i < 6; ++i) strain[i] = rState[i];
        const double scale = GetScalarValue(rState[6]);
        rStress = VoigtOperations::ElasticStress(strain, scale * mBulkModulus, scale * mShearModulus * mElements.GetTotalModulus());
    }

    double CalculateStrainEnergy(const StateType& rState) const
    {
        const double volumetric_strain = rState[0] + rState[1] + rState[2];
        return rState[6] * (0.5 * mBulkModulus * volumetric_strain * volumetric_strain + mShearModulus * mElements.CalculateStrainEnergy(rState.data() + 8));
    }

private:
    ParallelElementsInShear mElements;
    double mShearModulus, mBulkModulus, mPressureExponent, mStrainExponent, mReferencePressure;

    double InvertBackbone(const double Stress, const double StrainScale) const
    {
        KRATOS_ERROR_IF(Stress > mElements.CalculateStrength(StrainScale)) << "The initial shear stress is larger than the strength of the model. The quotients with the shear modulus are "
            << Stress << " and " << mElements.CalculateStrength(StrainScale) << "." << std::endl;
        double lower = 0.0, upper = Stress / mElements.GetTotalModulus();
        while (mElements.CalculateBackboneStress(upper, StrainScale) < Stress * (1.0 - 1.0e-14)) upper *= 2.0;
        for (std::size_t i = 0; i < 200 && upper - lower > 1.0e-15 * upper; ++i) {
            const double middle = 0.5 * (lower + upper);
            (mElements.CalculateBackboneStress(middle, StrainScale) < Stress ? lower : upper) = middle;
        }
        return upper;
    }

    template<class T>
    bool Update(
        const StateType& rPreviousState,
        const std::array<T, 6>& rStrainIncrement,
        std::array<T, StateSize>& rState) const
    {
        for (std::size_t i = 0; i < StateSize; ++i) rState[i] = T(rPreviousState[i]);
        const auto increment = VoigtOperations::StrainToStressComponents(VoigtOperations::Deviator(rStrainIncrement));
        std::array<T, 6> stress;
        const bool has_yielded = mElements.Integrate(rPreviousState.data() + 8, increment, rPreviousState[7], rState.data() + 8, stress);
        const T volumetric_strain = rPreviousState[0] + rPreviousState[1] + rPreviousState[2] + VoigtOperations::Trace(rStrainIncrement);
        for (std::size_t i = 0; i < 6; ++i) rState[i] = (i < 3 ? 1.0 : 2.0) / mElements.GetTotalModulus() * stress[i] + (i < 3 ? T(volumetric_strain / 3.0) : T(0.0));
        return has_yielded;
    }
};

/**
 * @class CamClayIwanModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Modified Cam-Clay in parallel with the elements of Iwan, for SmallStrainImplicitLaw
 * @details Both have the same deviatoric strain and the same pressure, and the Iwan elements do not have plastic volume. The modified Cam-Clay model has the fraction
 * CRITICAL_STATE_SHEAR_RATIO of SHEAR_MODULUS, and the elements have the rest. They are calibrated with the same backbone as IwanModel, when Cam-Clay is elastic.
 * With small strains the elements give the modulus and the damping. With large ones, Cam-Clay gives the volume and the strength:
 *
 *     q = M p + sqrt(3) tau_max,   where tau_max is the sum of the strengths of the elements
 *
 * With 1 it is modified Cam-Clay. The idea of the combination is in the manual R7.01.44 of Code_Aster (model CSSM). Here the elasticity and the hardening of Cam-Clay are the ones
 * of CriticalStateModel, and the surfaces do not depend on the pressure.
 *
 * The state has the elastic strain, the state of CriticalStateModel, and the elastic strains of the elements.
 */
class CamClayIwanModel
{
public:
    static constexpr bool IntegratesItself = true;
    static constexpr std::size_t StrainSize = 6;
    static constexpr std::size_t ElementsPosition = 6 + ModifiedCamClayModel::StateSize;
    static constexpr std::size_t StateSize = ElementsPosition + ParallelElementsInShear::StateSize;

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateStrainMatrixType = std::array<StrainType, StateSize>;

    explicit CamClayIwanModel(ConstitutiveLaw::Parameters& rValues)
        : mCamClay(rValues),
          mRatio(ImplicitModelUtilities::GetParameter(CRITICAL_STATE_SHEAR_RATIO, rValues)),
          mShearModulus(ImplicitModelUtilities::GetParameter(SHEAR_MODULUS, rValues)),
          mElements(rValues, mRatio)
    {
        mCamClay.ScaleShearModulus(mRatio);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckPositive(SHEAR_MODULUS, rMaterialProperties);
        Utilities::CheckPositive(CRITICAL_STATE_SHEAR_RATIO, rMaterialProperties);
        KRATOS_ERROR_IF(rMaterialProperties.Has(CRITICAL_STATE_SHEAR_RATIO) && rMaterialProperties[CRITICAL_STATE_SHEAR_RATIO] > 1.0) << "CRITICAL_STATE_SHEAR_RATIO is larger than 1." << std::endl;
        ParallelElementsInShear::Check(rMaterialProperties);
        return ModifiedCamClayModel::Check(rMaterialProperties);
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        return ModifiedCamClayModel::GetInternalVariable(GetCamClayState(rState), rVariable, rValue);
    }

    StateType CalculateInitialState(const StrainType& rInitialStress) const
    {
        const double pressure = VoigtOperations::Trace(rInitialStress) / 3.0;
        StrainType deviator = VoigtOperations::Deviator(rInitialStress);
        const double stress = std::sqrt(0.5 * VoigtOperations::StressContraction(deviator, deviator)) / mShearModulus;
        // The strain of monotonic loading, with Cam-Clay elastic
        double lower = 0.0, upper = stress / mRatio;
        for (std::size_t i = 0; i < 200 && upper - lower > 1.0e-15 * upper; ++i) {
            const double middle = 0.5 * (lower + upper);
            (mRatio * middle + mElements.CalculateBackboneStress(middle, 1.0) < stress ? lower : upper) = middle;
        }
        StrainType stress_of_cam_clay;
        for (std::size_t i = 0; i < 6; ++i) stress_of_cam_clay[i] = (stress > 0.0 ? mRatio * upper / stress * deviator[i] : 0.0) + (i < 3 ? pressure : 0.0);

        StateType state{};
        const auto cam_clay_state = mCamClay.CalculateInitialState(stress_of_cam_clay);
        std::copy(cam_clay_state.begin(), cam_clay_state.end(), state.begin() + 6);
        if (stress > 0.0) {
            for (auto& r_component : deviator) r_component *= 0.5 * upper / (stress * mShearModulus);
            mElements.CalculateMonotonicState(deviator, 1.0, state.data() + ElementsPosition);
        }
        CalculateElasticStrain(state);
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
        ModifiedCamClayModel::StateType cam_clay_state;
        ModifiedCamClayModel::StateStrainMatrixType cam_clay_derivative;
        if (!mCamClay.Integrate(GetCamClayState(rPreviousState), rStrainIncrement, DeltaTime, cam_clay_state, pStateDerivative ? &cam_clay_derivative : nullptr, rIterations)) return false;

        bool has_yielded;
        if (pStateDerivative) {
            using DualType = DualNumber<6>;
            std::array<DualType, 6> strain_increment;
            for (std::size_t i = 0; i < 6; ++i) strain_increment[i] = DualType::Variable(rStrainIncrement[i], i);
            std::array<DualType, StateSize> state;
            for (auto& r_component : state) r_component = DualType(0.0);
            for (std::size_t i = 0; i < ModifiedCamClayModel::StateSize; ++i) {
                state[6 + i].Value = cam_clay_state[i];
                state[6 + i].Derivatives = cam_clay_derivative[i];
            }
            has_yielded = UpdateElements(rPreviousState, strain_increment, state);
            for (std::size_t i = 0; i < StateSize; ++i) {
                rState[i] = state[i].Value;
                (*pStateDerivative)[i] = state[i].Derivatives;
            }
        } else {
            rState.fill(0.0);
            std::copy(cam_clay_state.begin(), cam_clay_state.end(), rState.begin() + 6);
            has_yielded = UpdateElements(rPreviousState, rStrainIncrement, rState);
        }
        if (has_yielded) rIterations = std::max<std::size_t>(rIterations, 1);
        return true;
    }

    template<class T>
    void CalculateStress(const std::array<T, StateSize>& rState, std::array<T, 6>& rStress) const
    {
        std::array<T, ModifiedCamClayModel::StateSize> cam_clay_state;
        std::copy(rState.begin() + 6, rState.begin() + ElementsPosition, cam_clay_state.begin());
        mCamClay.CalculateStress(cam_clay_state, rStress);
        const auto stress = mElements.CalculateStress(rState.data() + ElementsPosition);
        for (std::size_t i = 0; i < 6; ++i) rStress[i] += 2.0 * mShearModulus * stress[i];
    }

    double CalculateStrainEnergy(const StateType& rState) const
    {
        return mCamClay.CalculateStrainEnergy(GetCamClayState(rState)) + mShearModulus * mElements.CalculateStrainEnergy(rState.data() + ElementsPosition);
    }

private:
    ModifiedCamClayModel mCamClay;
    double mRatio, mShearModulus;
    ParallelElementsInShear mElements;

    static ModifiedCamClayModel::StateType GetCamClayState(const StateType& rState)
    {
        ModifiedCamClayModel::StateType state;
        std::copy(rState.begin() + 6, rState.begin() + ElementsPosition, state.begin());
        return state;
    }

    template<class T>
    bool UpdateElements(
        const StateType& rPreviousState,
        const std::array<T, 6>& rStrainIncrement,
        std::array<T, StateSize>& rState) const
    {
        const auto increment = VoigtOperations::StrainToStressComponents(VoigtOperations::Deviator(rStrainIncrement));
        std::array<T, 6> stress;
        const bool has_yielded = mElements.Integrate(rPreviousState.data() + ElementsPosition, increment, 1.0, rState.data() + ElementsPosition, stress);
        CalculateElasticStrain(rState);
        return has_yielded;
    }

    /// The deviatoric strain that gives the deviatoric stress with the initial modulus, and the volumetric one of Cam-Clay
    template<class T>
    void CalculateElasticStrain(std::array<T, StateSize>& rState) const
    {
        std::array<T, 6> cam_clay_strain;
        std::copy(rState.begin() + 6, rState.begin() + 12, cam_clay_strain.begin());
        const auto deviator = VoigtOperations::Deviator(cam_clay_strain);
        const auto stress = mElements.CalculateStress(rState.data() + ElementsPosition);
        const double total = mRatio + mElements.GetTotalModulus();
        for (std::size_t i = 0; i < 6; ++i) rState[i] = (mRatio * deviator[i] + (i < 3 ? 1.0 : 2.0) * stress[i]) / total + (cam_clay_strain[i] - deviator[i]);
    }
};

} // namespace Kratos
