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
 * @class HardeningSoilSmallModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Double hardening of soils (shear and cap) with the stiffness of small strains, for SmallStrainImplicitLaw
 * @details With compression positive, s3 the smallest stress, a = COHESION / tan(FRICTION_ANGLE) and R = (s3 + a) / (REFERENCE_PRESSURE + a), the moduli are
 *
 *     E_50 = SECANT_MODULUS_50 R^m,   E_ur = UNLOADING_MODULUS R^m,   m = PRESSURE_EXPONENT
 *
 * The moduli do not fall below the ones of R = 0.01. The surfaces are:
 *
 * - Shear: q_a / E_50 q / (q_a - q) - 2 q / E_ur = g_p, until the strength of Mohr-Coulomb q_f, with q_a = q_f / FAILURE_RATIO (0.9 by default). It is the hyperbola of a drained triaxial
 *   test. The dilatancy is the one of Rowe with DILATANCY_ANGLE at failure, and zero instead of a contraction.
 * - Cap: q^2 / alpha^2 + p^2 = p_p^2, with associated flow. In tension p is zero here. alpha and the hardening of p_p are computed here, so that in a compression without lateral
 *   strains with a vertical stress REFERENCE_PRESSURE the tangent modulus is OEDOMETER_MODULUS and the quotient of the stresses is NORMAL_EARTH_PRESSURE_COEFFICIENT
 *   (1 - sin(FRICTION_ANGLE) by default). This is exact without cohesion.
 *
 * Instead of the corners of Mohr-Coulomb, q is divided by the function of the Lode angle of Willam and Warnke, which is exact in triaxial compression and extension.
 * The plastic deviatoric strain has the direction of the deviatoric stress. So the return has two stresses and two multipliers as unknowns.
 *
 * With SMALL_STRAIN_SHEAR_MODULUS (G_0 with the reference pressure) the elastic modulus is multiplied by G / G_ur, where
 *
 *     G = G_0 / (1 + 0.385 g / REFERENCE_SHEAR_STRAIN)^2 >= G_ur
 *
 * and g is the strain since the last reversal: the norm of the product of the strain history and the direction of the increment. Each principal direction
 * of the increment in which the sign changes loses its history. The hardening of the shear surface is multiplied by (G / G_ur)^(1 + E_ur / (2 E_50)), so the plastic strains do not hide
 * the small strain stiffness in the first loading. In it the initial modulus is somewhat smaller than G_0, because there is a plastic
 * strain from the beginning. After a reversal it is G_0.
 *
 * The moduli use the stress of the beginning of each substep, so there is no elastic potential. The tangent is numerical.
 *
 * The state has the elastic strain, the stress, g_p, p_p and the strain history.
 *
 * T. Schanz, P. A. Vermeer, P. G. Bonnier, The hardening soil model: formulation and verification, Beyond 2000 in Computational Geotechnics, 1999.
 * T. Benz, Small-strain stiffness of soils and its numerical consequences, PhD thesis, University of Stuttgart, 2007.
 */
class HardeningSoilSmallModel
{
public:
    static constexpr bool IntegratesItself = true;
    static constexpr std::size_t StrainSize = 6;
    static constexpr std::size_t StateSize = 20;

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateStrainMatrixType = std::array<StrainType, StateSize>;

    explicit HardeningSoilSmallModel(ConstitutiveLaw::Parameters& rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        Initialize([&rValues](const Variable<double>& rVariable) { return Utilities::GetParameter(rVariable, rValues); },
            [&rValues](const Variable<double>& rVariable) { return Utilities::HasParameter(rVariable, rValues.GetMaterialProperties()); });
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        const auto& r_properties = rMaterialProperties;
        for (const auto* p_variable : {&SECANT_MODULUS_50, &UNLOADING_MODULUS, &OEDOMETER_MODULUS, &REFERENCE_PRESSURE, &FRICTION_ANGLE}) Utilities::CheckPositive(*p_variable, r_properties);
        for (const auto* p_variable : {&COHESION, &DILATANCY_ANGLE, &PRESSURE_EXPONENT}) Utilities::CheckNotNegative(*p_variable, r_properties);
        Utilities::CheckDefined(POISSON_RATIO, r_properties);
        for (const auto* p_variable : {&SECANT_MODULUS_50, &UNLOADING_MODULUS, &OEDOMETER_MODULUS, &REFERENCE_PRESSURE, &FRICTION_ANGLE, &COHESION, &DILATANCY_ANGLE, &PRESSURE_EXPONENT, &POISSON_RATIO,
            &NORMAL_EARTH_PRESSURE_COEFFICIENT, &FAILURE_RATIO, &OVER_CONSOLIDATION_RATIO, &SMALL_STRAIN_SHEAR_MODULUS, &REFERENCE_SHEAR_STRAIN}) {
            if (r_properties.HasAccessor(*p_variable)) return 0; // Without the values nothing else can be checked
        }
        KRATOS_ERROR_IF_NOT(r_properties[POISSON_RATIO] > -1.0 && r_properties[POISSON_RATIO] < 0.5) << "POISSON_RATIO must be between -1 and 0.5." << std::endl;
        KRATOS_ERROR_IF_NOT(r_properties[FRICTION_ANGLE] < 90.0) << "FRICTION_ANGLE must be smaller than 90 degrees." << std::endl;
        KRATOS_ERROR_IF(r_properties[DILATANCY_ANGLE] > r_properties[FRICTION_ANGLE]) << "DILATANCY_ANGLE must not be larger than FRICTION_ANGLE." << std::endl;
        KRATOS_ERROR_IF_NOT(r_properties[UNLOADING_MODULUS] > 2.0 * r_properties[SECANT_MODULUS_50]) << "UNLOADING_MODULUS must be larger than two times SECANT_MODULUS_50." << std::endl;
        if (r_properties.Has(FAILURE_RATIO)) KRATOS_ERROR_IF_NOT(r_properties[FAILURE_RATIO] > 0.0 && r_properties[FAILURE_RATIO] < 1.0) << "FAILURE_RATIO must be between 0 and 1." << std::endl;
        if (r_properties.Has(OVER_CONSOLIDATION_RATIO)) KRATOS_ERROR_IF(r_properties[OVER_CONSOLIDATION_RATIO] < 1.0) << "OVER_CONSOLIDATION_RATIO must not be smaller than 1." << std::endl;
        if (r_properties.Has(NORMAL_EARTH_PRESSURE_COEFFICIENT)) KRATOS_ERROR_IF_NOT(r_properties[NORMAL_EARTH_PRESSURE_COEFFICIENT] > 0.0 && r_properties[NORMAL_EARTH_PRESSURE_COEFFICIENT] < 1.0)
            << "NORMAL_EARTH_PRESSURE_COEFFICIENT must be between 0 and 1." << std::endl;
        if (r_properties.Has(SMALL_STRAIN_SHEAR_MODULUS)) {
            Utilities::CheckPositive(REFERENCE_SHEAR_STRAIN, r_properties);
            const double unloading = 0.5 * r_properties[UNLOADING_MODULUS] / (1.0 + r_properties[POISSON_RATIO]);
            KRATOS_ERROR_IF(r_properties[SMALL_STRAIN_SHEAR_MODULUS] < unloading) << "SMALL_STRAIN_SHEAR_MODULUS must not be smaller than the shear modulus of UNLOADING_MODULUS, which is " << unloading << "." << std::endl;
        }
        // The calibration of the cap gives an error if it is not possible
        HardeningSoilSmallModel model;
        model.Initialize([&r_properties](const Variable<double>& rVariable) { return r_properties[rVariable]; }, [&r_properties](const Variable<double>& rVariable) { return r_properties.Has(rVariable); });
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == EQUIVALENT_PLASTIC_STRAIN) rValue = rState[PlasticShearStrain];
        else if (rVariable == PRE_CONSOLIDATION_STRESS) rValue = rState[CapPressure];
        else return false;
        return true;
    }

    StateType CalculateInitialState(const StrainType& rInitialStress) const
    {
        StateType state{};
        std::copy(rInitialStress.begin(), rInitialStress.end(), state.begin() + StressPosition);
        const Invariants stress = CalculateInvariants(rInitialStress);
        const double smallest = stress.Pressure - stress.Shear / 3.0;
        KRATOS_ERROR_IF(stress.Pressure + mAttraction < 0.0) << "The initial pressure is " << stress.Pressure << ", a tension larger than the strength of the soil." << std::endl;
        const double strength = CalculateStrength(smallest);
        KRATOS_ERROR_IF(stress.Shear > strength * (1.0 + 1.0e-6) + 1.0e-9 * mReferencePressure) << "The initial stress is outside of the strength of the soil: the equivalent shear stress is " << stress.Shear
            << " and the strength is " << strength << "." << std::endl;
        if (stress.Shear > 0.0) state[PlasticShearStrain] = CalculatePlasticShearStrain(std::min(stress.Shear, strength), smallest);
        const double cap_pressure = std::max(stress.Pressure, 0.0);
        state[CapPressure] = std::max(mOverConsolidationRatio * std::sqrt(stress.Shear * stress.Shear / mCapShapeSquare + cap_pressure * cap_pressure), MinimumStressRatio * mReferencePressure);

        const Moduli moduli = CalculateModuli(smallest);
        AddElasticStrain(rInitialStress, moduli.Bulk, moduli.Shear, state);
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
        double largest = 0.0;
        for (const double component : rStrainIncrement) largest = std::max(largest, std::abs(component));

        // The moduli of each substep are constant, so the change of the stress in each one is limited
        StrainType previous_stress;
        std::copy(rPreviousState.begin() + StressPosition, rPreviousState.begin() + StressPosition + 6, previous_stress.begin());
        const Invariants stress = CalculateInvariants(previous_stress);
        const Moduli moduli = CalculateModuli(stress.Pressure - stress.Shear / 3.0);
        const double quotient = moduli.Young * largest / (MaximumStressChange * std::max(stress.Pressure + mAttraction, MinimumStressRatio * mReferencePressure));
        std::size_t substeps = static_cast<std::size_t>(std::ceil(std::clamp(quotient, 1.0, 100.0)));

        for (std::size_t i = 0; i < 5; ++i, substeps *= 2) {
            if (!IntegrateWithSubsteps(rPreviousState, rStrainIncrement, substeps, rState, rIterations)) continue;
            return !pStateDerivative || CalculateDerivative(rPreviousState, rStrainIncrement, largest, substeps, rState, *pStateDerivative);
        }
        return false;
    }

    template<class T>
    void CalculateStress(const std::array<T, StateSize>& rState, std::array<T, 6>& rStress) const
    {
        std::copy(rState.begin() + StressPosition, rState.begin() + StressPosition + 6, rStress.begin());
    }

private:
    static constexpr std::size_t StressPosition = 6, PlasticShearStrain = 12, CapPressure = 13, HistoryPosition = 14;
    static constexpr double MinimumStressRatio = 1.0e-2;    /// Smallest quotient with the reference stress for the moduli
    static constexpr double MaximumStressChange = 0.2;      /// In each substep, divided by the pressure
    static constexpr double HistoryTolerance = 1.0e-10;     /// Smaller increments of strain do not produce a reversal
    static constexpr double ApexStiffness = 1.0e-6;         /// Elastic fraction in the apex, to avoid a zero tangent

    struct Invariants
    {
        double Pressure;    /// Positive in compression
        double Shear;       /// The one of von Mises, divided by the function of the Lode angle
        double LodeFactor;
    };

    struct Moduli
    {
        double Young, Bulk, Shear;
    };

    double mSecantModulus, mUnloadingModulus, mPoissonRatio, mExponent, mReferencePressure, mAttraction, mFailureRatio, mOverConsolidationRatio;
    double mSinFriction, mSinCritical;
    double mCapShapeSquare, mCapStiffness, mCapReference;
    double mSmallStrainRatio = 1.0, mReferenceStrain = 1.0;
    bool mHasSmallStrains = false;

    HardeningSoilSmallModel() = default;

    template<class TGet, class THas>
    void Initialize(TGet&& rGet, THas&& rHas)
    {
        mSecantModulus = rGet(SECANT_MODULUS_50);
        mUnloadingModulus = rGet(UNLOADING_MODULUS);
        mPoissonRatio = rGet(POISSON_RATIO);
        mExponent = rGet(PRESSURE_EXPONENT);
        mReferencePressure = rGet(REFERENCE_PRESSURE);
        mFailureRatio = rHas(FAILURE_RATIO) ? rGet(FAILURE_RATIO) : 0.9;
        mOverConsolidationRatio = rHas(OVER_CONSOLIDATION_RATIO) ? rGet(OVER_CONSOLIDATION_RATIO) : 1.0;
        const double friction = rGet(FRICTION_ANGLE) * Globals::Pi / 180.0;
        const double sin_dilatancy = std::sin(rGet(DILATANCY_ANGLE) * Globals::Pi / 180.0);
        mSinFriction = std::sin(friction);
        mSinCritical = (mSinFriction - sin_dilatancy) / (1.0 - mSinFriction * sin_dilatancy);
        mAttraction = rGet(COHESION) / std::tan(friction);
        if (rHas(SMALL_STRAIN_SHEAR_MODULUS)) {
            mHasSmallStrains = true;
            mSmallStrainRatio = rGet(SMALL_STRAIN_SHEAR_MODULUS) * 2.0 * (1.0 + mPoissonRatio) / mUnloadingModulus;
            mReferenceStrain = rGet(REFERENCE_SHEAR_STRAIN);
        }

        // The cap. Without lateral strains the stresses grow with a constant quotient, so the rates of all the other strains are known
        const double coefficient = rHas(NORMAL_EARTH_PRESSURE_COEFFICIENT) ? rGet(NORMAL_EARTH_PRESSURE_COEFFICIENT) : 1.0 - mSinFriction;
        const double oedometer_modulus = rGet(OEDOMETER_MODULUS);
        const double lateral = coefficient * mReferencePressure, shear = mReferencePressure - lateral, pressure = (mReferencePressure + 2.0 * lateral) / 3.0;
        KRATOS_ERROR_IF_NOT(shear < CalculateStrength(lateral)) << "NORMAL_EARTH_PRESSURE_COEFFICIENT is " << coefficient << ", which is outside of the strength of the soil." << std::endl;
        const auto plastic_strain = CalculatePlasticShearStrain(DualNumber<1>::Variable(shear, 0), DualNumber<1>(lateral));
        const auto plastic_strain_lateral = CalculatePlasticShearStrain(DualNumber<1>(shear), DualNumber<1>::Variable(lateral, 0));
        const double rate = plastic_strain.Derivatives[0] * (1.0 - coefficient) + plastic_strain_lateral.Derivatives[0] * coefficient;
        const double sin_dilatancy_lateral = CalculateSinDilatancy(shear, lateral);
        const Moduli moduli = CalculateModuli(lateral);
        const double volumetric_rate = 1.0 / oedometer_modulus - (1.0 + 2.0 * coefficient) / (3.0 * moduli.Bulk) + rate * sin_dilatancy_lateral;
        const double deviatoric_rate = 2.0 / (3.0 * oedometer_modulus) - (1.0 - coefficient) / (3.0 * moduli.Shear) - 0.5 * rate * (1.0 - sin_dilatancy_lateral / 3.0);
        KRATOS_ERROR_IF_NOT(volumetric_rate > 0.0 && deviatoric_rate > 0.0) << "There is no cap that gives OEDOMETER_MODULUS = " << oedometer_modulus << " with a coefficient of earth pressure " << coefficient
            << ". The strains without the cap are already " << (volumetric_rate > 0.0 ? "larger in shear. Use a smaller OEDOMETER_MODULUS, or a larger SECANT_MODULUS_50 or NORMAL_EARTH_PRESSURE_COEFFICIENT."
            : "larger in volume. Use a smaller OEDOMETER_MODULUS or a larger UNLOADING_MODULUS.") << std::endl;
        mCapShapeSquare = shear * volumetric_rate / (pressure * deviatoric_rate);
        mCapReference = std::sqrt(shear * shear / mCapShapeSquare + pressure * pressure);
        mCapStiffness = mCapReference / (mReferencePressure * volumetric_rate);
    }

    template<class T>
    T CalculateStrength(const T& rSmallestStress) const
    {
        return 2.0 * mSinFriction / (1.0 - mSinFriction) * (rSmallestStress + mAttraction);
    }

    template<class T>
    T CalculateStiffnessRatio(const T& rSmallestStress) const
    {
        using std::pow;
        const T ratio = (rSmallestStress + mAttraction) / (mReferencePressure + mAttraction);
        return ratio > MinimumStressRatio ? T(pow(ratio, mExponent)) : T(std::pow(MinimumStressRatio, mExponent));
    }

    /// Without the factor of the small strains
    Moduli CalculateModuli(const double SmallestStress) const
    {
        Moduli moduli;
        moduli.Young = mUnloadingModulus * CalculateStiffnessRatio(SmallestStress);
        moduli.Bulk = moduli.Young / (3.0 * (1.0 - 2.0 * mPoissonRatio));
        moduli.Shear = moduli.Young / (2.0 * (1.0 + mPoissonRatio));
        return moduli;
    }

    /// The hyperbola
    template<class T>
    T CalculatePlasticShearStrain(const T& rShear, const T& rSmallestStress) const
    {
        const T ratio = CalculateStiffnessRatio(rSmallestStress), asymptote = CalculateStrength(rSmallestStress) / mFailureRatio;
        return asymptote * rShear / (mSecantModulus * ratio * (asymptote - rShear)) - 2.0 * rShear / (mUnloadingModulus * ratio);
    }

    /// Its inverse, and not larger than the strength
    template<class T>
    T CalculateYieldShear(const T& rPlasticShearStrain, const T& rSmallestStress) const
    {
        using std::sqrt;
        const T strength = CalculateStrength(rSmallestStress);
        if (!(strength > 0.0) || !(rPlasticShearStrain > 0.0)) return strength > 0.0 ? T(rPlasticShearStrain * mSecantModulus * mUnloadingModulus / (mUnloadingModulus - 2.0 * mSecantModulus) * CalculateStiffnessRatio(rSmallestStress)) : strength;
        const T ratio = CalculateStiffnessRatio(rSmallestStress), asymptote = strength / mFailureRatio;
        const T strain = rPlasticShearStrain * ratio;
        const T coefficient = asymptote * (1.0 / mSecantModulus - 2.0 / mUnloadingModulus) + strain;
        const T shear = 2.0 * strain * asymptote / (coefficient + sqrt(T(coefficient * coefficient + 8.0 * strain * asymptote / mUnloadingModulus)));
        return shear < strength ? shear : strength;
    }

    template<class T>
    T CalculateSinDilatancy(const T& rShear, const T& rSmallestStress) const
    {
        const T denominator = rShear + 2.0 * (rSmallestStress + mAttraction);
        if (!(denominator > 0.0)) return T((mSinFriction - mSinCritical) / (1.0 - mSinFriction * mSinCritical));
        T sin_mobilised = rShear / denominator;
        if (sin_mobilised > mSinFriction) sin_mobilised = T(mSinFriction);
        if (!(sin_mobilised > mSinCritical)) return T(0.0);
        return (sin_mobilised - mSinCritical) / (1.0 - sin_mobilised * mSinCritical);
    }

    /// Willam and Warnke: 1 in triaxial compression, and (3 - sin) / (3 + sin) in extension
    Invariants CalculateInvariants(const StrainType& rStress) const
    {
        Invariants invariants;
        invariants.Pressure = -VoigtOperations::Trace(rStress) / 3.0;
        const StrainType deviator = VoigtOperations::Deviator(rStress);
        const double norm = VoigtOperations::VonMisesNormOfDeviator(deviator);
        invariants.LodeFactor = 1.0;
        if (norm > 0.0) {
            StrainType direction;
            for (std::size_t i = 0; i < 6; ++i) direction[i] = -deviator[i] / norm;
            const double angle = Globals::Pi / 3.0 - std::acos(std::clamp(13.5 * VoigtOperations::Determinant(direction), -1.0, 1.0)) / 3.0;
            const double e = (3.0 - mSinFriction) / (3.0 + mSinFriction), cosine = std::cos(angle), factor = 4.0 * (1.0 - e * e) * cosine * cosine;
            invariants.LodeFactor = (2.0 * (1.0 - e * e) * cosine + (2.0 * e - 1.0) * std::sqrt(factor + 5.0 * e * e - 4.0 * e)) / (factor + (1.0 - 2.0 * e) * (1.0 - 2.0 * e));
        }
        invariants.Shear = norm / invariants.LodeFactor;
        return invariants;
    }

    static void AddElasticStrain(const StrainType& rStressIncrement, const double BulkModulus, const double ShearModulus, StateType& rState)
    {
        const double volumetric = VoigtOperations::Trace(rStressIncrement) / (9.0 * BulkModulus);
        const StrainType deviator = VoigtOperations::Deviator(rStressIncrement);
        for (std::size_t i = 0; i < 6; ++i) rState[i] += i < 3 ? 0.5 * deviator[i] / ShearModulus + volumetric : deviator[i] / ShearModulus;
    }

    using MatrixType = std::array<std::array<double, 3>, 3>;

    /// From the components of a stress
    static MatrixType ToMatrix(const StrainType& rVector)
    {
        return {{{rVector[0], rVector[3], rVector[5]}, {rVector[3], rVector[1], rVector[4]}, {rVector[5], rVector[4], rVector[2]}}};
    }

    /// The directions in which the increment has the opposite sign lose the history
    static void UpdateHistoryAfterReversal(const StrainType& rDirection, StateType& rState)
    {
        MatrixType vectors;
        VoigtOperations::PrincipalDirections(rDirection, false, vectors);
        StrainType history;
        std::copy(rState.begin() + HistoryPosition, rState.end(), history.begin());
        const MatrixType increment = ToMatrix(rDirection), old = ToMatrix(history);
        MatrixType rotated{};
        std::array<double, 3> values{};
        for (std::size_t a = 0; a < 3; ++a) {
            for (std::size_t i = 0; i < 3; ++i) {
                for (std::size_t j = 0; j < 3; ++j) {
                    values[a] += vectors[i][a] * increment[i][j] * vectors[j][a];
                    for (std::size_t b = 0; b < 3; ++b) rotated[a][b] += vectors[i][a] * old[i][j] * vectors[j][b];
                }
            }
        }
        std::array<double, 3> factors;
        bool is_changed = false;
        for (std::size_t a = 0; a < 3; ++a) {
            const bool is_reversed = rotated[a][a] * values[a] < 0.0;
            factors[a] = is_reversed ? 1.0 / std::sqrt(1.0 + rotated[a][a]) : 1.0;
            is_changed = is_changed || is_reversed;
        }
        if (!is_changed) return;
        for (std::size_t a = 0; a < 3; ++a) {
            for (std::size_t b = 0; b < 3; ++b) rotated[a][b] = factors[a] * factors[b] * (rotated[a][b] + (a == b ? 1.0 : 0.0)) - (a == b ? 1.0 : 0.0);
        }
        static constexpr std::array<std::array<std::size_t, 2>, 6> indices{{{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};
        for (std::size_t k = 0; k < 6; ++k) {
            double value = 0.0;
            for (std::size_t a = 0; a < 3; ++a) {
                for (std::size_t b = 0; b < 3; ++b) value += vectors[indices[k][0]][a] * rotated[a][b] * vectors[indices[k][1]][b];
            }
            rState[HistoryPosition + k] = value;
        }
    }

    /// Norm of the product of the history and the direction. It is the difference of the axial and the lateral strains in a triaxial test
    static double CalculateHistoryStrain(const double* pHistory, const StrainType& rDirection)
    {
        StrainType history;
        std::copy(pHistory, pHistory + 6, history.begin());
        const MatrixType a = ToMatrix(history), b = ToMatrix(rDirection);
        double square = 0.0;
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                const double component = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
                square += component * component;
            }
        }
        return std::sqrt(3.0 * square / VoigtOperations::StressContraction(rDirection, rDirection));
    }

    /// Average of G / G_ur between two strains of the history. The integral of the tangent modulus has a closed form, so the result does not depend on the increments
    double CalculateAverageSmallStrainFactor(const double Start, const double End) const
    {
        constexpr double constant = 0.385;
        const double limit = mReferenceStrain / constant * (std::sqrt(mSmallStrainRatio) - 1.0);
        const auto integral = [&](const double Strain) {
            const double first = std::min(Strain, limit);
            return mSmallStrainRatio * first / (1.0 + constant * first / mReferenceStrain) + Strain - first;
        };
        if (std::abs(End - Start) > 1.0e-6 * mReferenceStrain) return (integral(End) - integral(Start)) / (End - Start);
        const double strain = 0.5 * (Start + End), factor = 1.0 + constant * strain / mReferenceStrain;
        return std::max(mSmallStrainRatio / (factor * factor), 1.0);
    }

    bool IntegrateWithSubsteps(
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const std::size_t Substeps,
        StateType& rState,
        std::size_t& rIterations) const
    {
        rState = rPreviousState;
        StrainType increment;
        for (std::size_t i = 0; i < 6; ++i) increment[i] = rStrainIncrement[i] / static_cast<double>(Substeps);
        const StrainType direction = VoigtOperations::StrainToStressComponents(VoigtOperations::Deviator(increment));
        double largest = 0.0;
        for (const double component : direction) largest = std::max(largest, std::abs(component));
        const bool has_history = mHasSmallStrains && largest > 0.0;
        if (has_history && largest * static_cast<double>(Substeps) > HistoryTolerance) UpdateHistoryAfterReversal(direction, rState);
        for (std::size_t i = 0; i < Substeps; ++i) {
            double factor = 1.0;
            if (mHasSmallStrains) {
                double start = 0.0, end = 0.0;
                if (has_history) {
                    start = CalculateHistoryStrain(rState.data() + HistoryPosition, direction);
                    for (std::size_t j = 0; j < 6; ++j) rState[HistoryPosition + j] += direction[j];
                    end = CalculateHistoryStrain(rState.data() + HistoryPosition, direction);
                }
                factor = CalculateAverageSmallStrainFactor(start, end);
            }
            if (!IntegrateSubstep(increment, factor, rState, rIterations)) return false;
        }
        return true;
    }

    struct TrialState
    {
        double Pressure, Norm, LodeFactor, PlasticShearStrain, CapPressure, Bulk, Shear, HardeningFactor, Scale;
    };

    /**
     * @param rUnknowns The pressure, the shear stress divided by the Lode factor and the two multipliers, with dimensionless values
     */
    template<class T>
    std::array<T, 4> CalculateResidual(const std::array<T, 4>& rUnknowns, const TrialState& rTrial, const bool HasShear, const bool HasCap) const
    {
        using std::sqrt;
        const T pressure = rTrial.Scale * rUnknowns[0], shear = rTrial.Scale * rUnknowns[1];
        const T shear_multiplier = rTrial.Scale / rTrial.Shear * rUnknowns[2], cap_multiplier = rTrial.Scale / rTrial.Shear * rUnknowns[3];
        const T smallest = pressure - shear / 3.0;
        const T sin_dilatancy = CalculateSinDilatancy(shear, smallest);
        const T cap_pressure = pressure > 0.0 ? pressure : T(0.0);
        const T cap_norm = sqrt(T(shear * shear / mCapShapeSquare + cap_pressure * cap_pressure + 1.0e-24 * rTrial.Scale * rTrial.Scale));
        const T cap_volumetric_strain = cap_multiplier * cap_pressure / cap_norm;
        const T volumetric_strain = cap_volumetric_strain - shear_multiplier * sin_dilatancy;
        const T deviatoric_strain = 0.5 * shear_multiplier * (1.0 - sin_dilatancy / 3.0) + cap_multiplier * shear / (rTrial.LodeFactor * mCapShapeSquare * cap_norm);

        std::array<T, 4> residual;
        residual[0] = (pressure - rTrial.Pressure + rTrial.Bulk * volumetric_strain) / rTrial.Scale;
        residual[1] = (rTrial.LodeFactor * shear - rTrial.Norm + 3.0 * rTrial.Shear * deviatoric_strain) / rTrial.Scale;
        if (HasShear) residual[2] = (shear - CalculateYieldShear(T(rTrial.PlasticShearStrain + rTrial.HardeningFactor * shear_multiplier), smallest)) / rTrial.Scale;
        else residual[2] = rUnknowns[2];
        if (HasCap) residual[3] = (cap_norm - CalculateCapPressure(rTrial.CapPressure, cap_volumetric_strain)) / rTrial.Scale;
        else residual[3] = rUnknowns[3];
        return residual;
    }

    /// The integral of the rate mCapStiffness (p_p / mCapReference)^m
    template<class T>
    T CalculateCapPressure(const double Previous, const T& rVolumetricStrain) const
    {
        using std::exp;
        using std::pow;
        if (!(rVolumetricStrain > 0.0)) return Previous + mCapStiffness * std::pow(Previous / mCapReference, mExponent) * rVolumetricStrain;
        if (std::abs(1.0 - mExponent) < 1.0e-8) return Previous * exp(T(mCapStiffness / mCapReference * rVolumetricStrain));
        const T power = std::pow(Previous / mCapReference, 1.0 - mExponent) + (1.0 - mExponent) * mCapStiffness / mCapReference * rVolumetricStrain;
        // With m > 1 the pressure tends to infinite with a finite strain
        return power > 1.0e-3 ? T(mCapReference * pow(power, 1.0 / (1.0 - mExponent))) : T(mCapReference * std::pow(1.0e-3, 1.0 / (1.0 - mExponent)));
    }

    bool IntegrateSubstep(const StrainType& rIncrement, const double SmallStrainFactor, StateType& rState, std::size_t& rIterations) const
    {
        StrainType previous_stress;
        std::copy(rState.begin() + StressPosition, rState.begin() + StressPosition + 6, previous_stress.begin());
        const Invariants previous = CalculateInvariants(previous_stress);
        const double previous_smallest = previous.Pressure - previous.Shear / 3.0;
        const Moduli moduli = CalculateModuli(previous_smallest);

        TrialState trial;
        trial.Bulk = SmallStrainFactor * moduli.Bulk;
        trial.Shear = SmallStrainFactor * moduli.Shear;
        trial.HardeningFactor = std::pow(SmallStrainFactor, 1.0 + 0.5 * mUnloadingModulus / mSecantModulus);
        StrainType stress = VoigtOperations::ElasticStress(rIncrement, trial.Bulk, trial.Shear);
        for (std::size_t i = 0; i < 6; ++i) stress[i] += previous_stress[i];
        const Invariants elastic = CalculateInvariants(stress);
        trial.Pressure = elastic.Pressure;
        trial.LodeFactor = elastic.LodeFactor;
        trial.Norm = elastic.Shear * elastic.LodeFactor;
        trial.PlasticShearStrain = rState[PlasticShearStrain];
        trial.CapPressure = rState[CapPressure];
        trial.Scale = std::max({std::abs(elastic.Pressure), elastic.Shear, previous.Pressure, MinimumStressRatio * mReferencePressure});

        constexpr double tolerance = 1.0e-10;
        std::array<double, 4> solution{elastic.Pressure / trial.Scale, elastic.Shear / trial.Scale, 0.0, 0.0};
        const auto is_admissible = [&](const std::array<double, 4>& rUnknowns) {
            if (rUnknowns[1] < 0.0 || rUnknowns[2] < -tolerance || rUnknowns[3] < -tolerance || rUnknowns[0] * trial.Scale + mAttraction < 0.0) return false;
            const auto residual = CalculateResidual(rUnknowns, trial, true, true);
            return residual[2] < tolerance && residual[3] < tolerance;
        };
        bool is_solved = is_admissible(solution), is_apex = false;
        if (!is_solved) {
            const auto elastic_residual = CalculateResidual(solution, trial, true, true);
            using Option = std::array<bool, 2>;
            std::array<Option, 3> options{Option{true, false}, Option{false, true}, Option{true, true}};
            if (elastic_residual[2] < tolerance) std::swap(options[0], options[1]);
            const std::array<std::array<double, 2>, 2> starts{{{previous.Pressure, previous.Shear}, {std::max(elastic.Pressure, 0.0), std::min(elastic.Shear, std::max(CalculateStrength(previous_smallest), 0.0))}}};
            for (std::size_t i = 0; i < options.size() && !is_solved; ++i) {
                for (std::size_t j = 0; j < starts.size() && !is_solved; ++j) {
                    solution = {starts[j][0] / trial.Scale, starts[j][1] / trial.Scale, 0.0, 0.0};
                    is_solved = Solve(trial, options[i][0], options[i][1], solution, rIterations) && is_admissible(solution);
                }
            }
            if (!is_solved) {
                if (elastic.Pressure + mAttraction > 1.0e-3 * trial.Scale) return false;
                is_apex = true;
            }
        }

        const double pressure = is_apex ? -mAttraction + ApexStiffness * (elastic.Pressure + mAttraction) : solution[0] * trial.Scale;
        const double shear_factor = is_apex ? ApexStiffness : (trial.Norm > 0.0 ? solution[1] * trial.Scale * trial.LodeFactor / trial.Norm : 0.0);
        StrainType stress_increment;
        const StrainType deviator = VoigtOperations::Deviator(stress);
        for (std::size_t i = 0; i < 6; ++i) {
            const double component = shear_factor * deviator[i] - (i < 3 ? pressure : 0.0);
            stress_increment[i] = component - previous_stress[i];
            rState[StressPosition + i] = component;
        }
        AddElasticStrain(stress_increment, trial.Bulk, trial.Shear, rState);
        if (!is_apex) {
            const double strain_scale = trial.Scale / trial.Shear;
            rState[PlasticShearStrain] += trial.HardeningFactor * strain_scale * std::max(solution[2], 0.0);
            if (solution[3] > 0.0 && pressure > 0.0) {
                const double shear = solution[1] * trial.Scale;
                rState[CapPressure] = CalculateCapPressure(trial.CapPressure, strain_scale * solution[3] * pressure / std::sqrt(shear * shear / mCapShapeSquare + pressure * pressure));
            }
        }
        return true;
    }

    bool Solve(const TrialState& rTrial, const bool HasShear, const bool HasCap, std::array<double, 4>& rUnknowns, std::size_t& rIterations) const
    {
        typename LocalNewtonSolver<4>::Settings settings;
        settings.Tolerance = 1.0e-12;
        settings.MaximumIterations = 50;
        const auto residual = [&](const std::array<double, 4>& rValues, std::array<double, 4>& rResidual) {
            rResidual = CalculateResidual(rValues, rTrial, HasShear, HasCap);
        };
        const auto jacobian = [&](const std::array<double, 4>& rValues, std::array<std::array<double, 4>, 4>& rJacobian) {
            using DualType = DualNumber<4>;
            std::array<DualType, 4> values;
            for (std::size_t i = 0; i < 4; ++i) values[i] = DualType::Variable(rValues[i], i);
            const auto dual_residual = CalculateResidual(values, rTrial, HasShear, HasCap);
            for (std::size_t i = 0; i < 4; ++i) rJacobian[i] = dual_residual[i].Derivatives;
        };
        const auto result = LocalNewtonSolver<4>::Solve(residual, jacobian, rUnknowns, settings);
        rIterations += result.Iterations;
        return result.ResidualNorm < 1.0e-10;
    }

    /// Central differences with the same substeps
    bool CalculateDerivative(
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const double LargestIncrement,
        const std::size_t Substeps,
        const StateType& rState,
        StateStrainMatrixType& rDerivative) const
    {
        const double perturbation = std::clamp(1.0e-3 * LargestIncrement, 1.0e-10, 1.0e-7);
        std::size_t iterations = 0;
        for (std::size_t j = 0; j < 6; ++j) {
            StrainType increment = rStrainIncrement;
            StateType forward, backward;
            increment[j] = rStrainIncrement[j] + perturbation;
            const bool has_forward = IntegrateWithSubsteps(rPreviousState, increment, Substeps, forward, iterations);
            increment[j] = rStrainIncrement[j] - perturbation;
            const bool has_backward = IntegrateWithSubsteps(rPreviousState, increment, Substeps, backward, iterations);
            if (!has_forward && !has_backward) return false;
            if (!has_forward) forward = rState;
            if (!has_backward) backward = rState;
            const double length = (has_forward && has_backward ? 2.0 : 1.0) * perturbation;
            for (std::size_t i = 0; i < StateSize; ++i) rDerivative[i][j] = (forward[i] - backward[i]) / length;
        }
        return true;
    }
};

} // namespace Kratos
