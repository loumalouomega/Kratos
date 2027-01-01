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

// System includes
#include <algorithm>
#include <cmath>

// Project includes
#include "includes/checks.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "structural_mechanics_application_variables.h"
#include "custom_constitutive/structural_elements_constitutive_laws/reinforced_concrete_plate_constitutive_law.h"
#include "custom_utilities/dual_number.h"
#include "custom_utilities/local_newton_solver.h"

namespace Kratos
{

namespace
{

/// Components xx, yy and xy of a symmetric tensor
template<class T>
using PlaneTensor = std::array<T, 3>;

/// The part with positive principal values
template<class T>
PlaneTensor<T> PositivePart(const PlaneTensor<T>& rTensor)
{
    using std::sqrt;
    const T center = 0.5 * (rTensor[0] + rTensor[1]), difference = 0.5 * (rTensor[0] - rTensor[1]);
    const T square = difference * difference + rTensor[2] * rTensor[2];
    if (center >= 0.0 && center * center >= square) return rTensor;
    if (center <= 0.0 && center * center >= square) return {T(0.0), T(0.0), T(0.0)};
    const T radius = sqrt(square); // It is not zero here
    const T factor = (center + radius) / (2.0 * radius), smallest = center - radius;
    return {factor * (rTensor[0] - smallest), factor * (rTensor[1] - smallest), factor * rTensor[2]};
}

template<class T>
T SquaredNorm(const PlaneTensor<T>& rTensor)
{
    return rTensor[0] * rTensor[0] + rTensor[1] * rTensor[1] + 2.0 * rTensor[2] * rTensor[2];
}

class PlateModel
{
public:
    using StateType = ReinforcedConcretePlateConstitutiveLaw::StateType;
    static constexpr std::size_t Size = 8;

    template<class T>
    struct Response
    {
        PlaneTensor<T> Force, Moment;
        T Energy;                       /// Without the hardening
        std::array<T, 2> DamageForces;  /// Divided by k_0
    };

    explicit PlateModel(const Properties& rProperties)
    {
        const double young = rProperties[YOUNG_MODULUS], poisson = rProperties[POISSON_RATIO], thickness = rProperties[THICKNESS];
        const double bending_young = rProperties.Has(BENDING_YOUNG_MODULUS) ? rProperties[BENDING_YOUNG_MODULUS] : young;
        mLambdaMembrane = young * thickness * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
        mMuMembrane = 0.5 * young * thickness / (1.0 + poisson);
        const double inertia = thickness * thickness * thickness / 12.0;
        mLambdaBending = bending_young * inertia * poisson / (1.0 - poisson * poisson);
        mMuBending = 0.5 * bending_young * inertia / (1.0 + poisson);
        mTensionRatio = rProperties[CRACKED_TENSION_RATIO];
        mBendingRatio = rProperties[CRACKED_BENDING_RATIO];
        mCompressionRatio = rProperties.Has(CRACKED_COMPRESSION_RATIO) ? rProperties[CRACKED_COMPRESSION_RATIO] : 1.0;

        // The thresholds are the ones of the strains of cracking, with free lateral strains
        const double strain = rProperties[CRACKING_FORCE] / (young * thickness), axial = 0.5 * mLambdaMembrane * (1.0 - 2.0 * poisson) * (1.0 - 2.0 * poisson) + mMuMembrane, lateral = mMuMembrane * poisson * poisson;
        const double tension = 0.5 * (1.0 - mTensionRatio) * strain * strain;
        mThreshold = tension * axial;
        if (mCompressionRatio < 1.0) {
            // Two linear equations for the threshold and 1 / a_c
            const double compression_strain = rProperties[COMPRESSION_DAMAGE_FORCE] / (young * thickness), quotient = compression_strain * compression_strain / (strain * strain);
            const double inverse = tension * (axial - quotient * lateral) / (0.5 * (1.0 - mCompressionRatio) * strain * strain * (quotient * axial - lateral));
            KRATOS_ERROR_IF_NOT(inverse > 0.0) << "COMPRESSION_DAMAGE_FORCE must be between " << std::sqrt(lateral / axial) << " and " << std::sqrt(axial / lateral)
                << " times CRACKING_FORCE. With a larger one the lateral extension cracks the plate before." << std::endl;
            mCompressionParameter = 1.0 / inverse;
            mThreshold += 0.5 * (1.0 - mCompressionRatio) * strain * strain * lateral * inverse;
        }
        const double curvature = rProperties[CRACKING_MOMENT] / (bending_young * inertia);
        mBendingParameter = (1.0 - mBendingRatio) * (0.5 * mLambdaBending * (1.0 - poisson) * (1.0 - poisson) + mMuBending) * curvature * curvature / mThreshold;

        mHasSteel = rProperties.Has(STEEL_YIELD_STRESS);
        if (mHasSteel) {
            const double yield_stress = rProperties[STEEL_YIELD_STRESS];
            const std::array<double, 4> areas{rProperties[STEEL_AREA_X_TOP], rProperties[STEEL_AREA_Y_TOP], rProperties[STEEL_AREA_X_BOTTOM], rProperties[STEEL_AREA_Y_BOTTOM]};
            const double hardening = rProperties.Has(STEEL_HARDENING_MODULUS) ? rProperties[STEEL_HARDENING_MODULUS] : 0.0;
            mLeverArm = rProperties[STEEL_LEVER_ARM];
            for (std::size_t i = 0; i < 2; ++i) {
                mYieldForces[i] = {areas[2 * i] * yield_stress, areas[2 * i + 1] * yield_stress};
                mHardening[i] = 0.5 * hardening * (areas[2 * i] + areas[2 * i + 1]);
            }
            // Upper bound of the derivative of the forces of both faces
            mStepStiffness = mMuMembrane / (1.0 - poisson) + 4.0 * (mLambdaBending + mMuBending) / (mLeverArm * mLeverArm);
        }
    }

    double GetThreshold() const
    {
        return mThreshold;
    }

    double CalculateHardeningEnergy(const StateType& rState) const
    {
        double energy = 0.0;
        for (std::size_t i = 0; i < 2; ++i) energy += 0.5 * mHardening[i] * SquaredNorm(PlaneTensor<double>{rState[2 + 3 * i], rState[3 + 3 * i], rState[4 + 3 * i]});
        return energy;
    }

    /// @param rStrain The membrane strain and the curvature, with tensor components
    template<class T>
    Response<T> CalculateResponse(const std::array<T, 6>& rStrain, const std::array<T, Size>& rState) const
    {
        PlaneTensor<T> membrane, curvature;
        for (std::size_t i = 0; i < 3; ++i) {
            membrane[i] = rStrain[i];
            curvature[i] = rStrain[3 + i];
            if (mHasSteel) {
                membrane[i] -= 0.5 * (rState[2 + i] + rState[5 + i]);
                curvature[i] -= (rState[2 + i] - rState[5 + i]) / mLeverArm;
            }
        }

        // The factors and minus their derivatives
        std::array<T, 2> tension, compression, bending, tension_rate, compression_rate, bending_rate;
        for (std::size_t j = 0; j < 2; ++j) {
            CalculateFactor(rState[j], 1.0, mTensionRatio, tension[j], tension_rate[j]);
            CalculateFactor(rState[j], mCompressionParameter, mCompressionRatio, compression[j], compression_rate[j]);
            CalculateFactor(rState[j], mBendingParameter, mBendingRatio, bending[j], bending_rate[j]);
        }
        const T tension_factor = 0.5 * (tension[0] + tension[1]), compression_factor = 0.5 * (compression[0] + compression[1]);

        Response<T> response;

        // Membrane. The strain of the thickness makes the energy minimum, so it does not appear in the derivatives
        const T trace = membrane[0] + membrane[1];
        const bool is_extension = trace > 0.0;
        const T lambda = mLambdaMembrane * (is_extension ? tension_factor : compression_factor);
        const T total_trace = trace * (2.0 * mMuMembrane) / (lambda + 2.0 * mMuMembrane), thickness_strain = total_trace - trace;
        const PlaneTensor<T> positive = PositivePart(membrane);
        const PlaneTensor<T> negative{membrane[0] - positive[0], membrane[1] - positive[1], membrane[2] - positive[2]};
        const T positive_square = SquaredNorm(positive), negative_square = SquaredNorm(negative);
        for (std::size_t i = 0; i < 3; ++i) response.Force[i] = 2.0 * mMuMembrane * (tension_factor * positive[i] + compression_factor * negative[i]) + (i < 2 ? T(lambda * total_trace) : T(0.0));
        response.Energy = 0.5 * lambda * total_trace * total_trace + mMuMembrane * (tension_factor * positive_square + compression_factor * negative_square + thickness_strain * thickness_strain);
        const T volumetric_energy = 0.5 * mLambdaMembrane * total_trace * total_trace;

        // Bending. The positive curvature extends the face with z > 0
        const T bending_trace = curvature[0] + curvature[1];
        const std::size_t trace_face = bending_trace > 0.0 ? 0 : 1;
        const PlaneTensor<T> bending_positive = PositivePart(curvature);
        const PlaneTensor<T> bending_negative{curvature[0] - bending_positive[0], curvature[1] - bending_positive[1], curvature[2] - bending_positive[2]};
        const std::array<T, 2> squares{SquaredNorm(bending_positive), SquaredNorm(bending_negative)};
        for (std::size_t i = 0; i < 3; ++i) response.Moment[i] = 2.0 * mMuBending * (bending[0] * bending_positive[i] + bending[1] * bending_negative[i]) + (i < 2 ? T(mLambdaBending * bending[trace_face] * bending_trace) : T(0.0));
        const T bending_volumetric = 0.5 * mLambdaBending * bending_trace * bending_trace;
        response.Energy += bending[trace_face] * bending_volumetric + mMuBending * (bending[0] * squares[0] + bending[1] * squares[1]);

        for (std::size_t j = 0; j < 2; ++j) {
            T force = 0.5 * ((is_extension ? tension_rate[j] : compression_rate[j]) * volumetric_energy + mMuMembrane * (tension_rate[j] * positive_square + compression_rate[j] * negative_square))
                + bending_rate[j] * mMuBending * squares[j];
            if (j == trace_face) force += bending_rate[j] * bending_volumetric;
            response.DamageForces[j] = force / mThreshold;
        }
        return response;
    }

    /**
     * @brief Both the damage and the plasticity are written as projections, so there is no list of active mechanisms
     * @details increment = <increment + driving force>, where <> is the positive part of a number or a tensor
     */
    template<std::size_t TSize, class T>
    std::array<T, TSize> CalculateResidual(const Response<T>& rResponse, const std::array<T, Size>& rState, const StateType& rPrevious) const
    {
        using std::sqrt;
        std::array<T, TSize> residual;
        for (std::size_t j = 0; j < 2; ++j) {
            // The square root multiplied by (1 + d) is almost a linear function of the damage
            const T force = rResponse.DamageForces[j];
            const T drive = (force > 1.0e-12 ? T(sqrt(force) - 1.0) : T(force * 1.0e6 - 1.0)) * (1.0 + rState[j]);
            const T increment = rState[j] - rPrevious[j], trial = increment + drive;
            residual[j] = trial > 0.0 ? T(-drive / (1.0 + rPrevious[j])) : increment;
        }
        if constexpr (TSize == Size) {
            for (std::size_t i = 0; i < 2; ++i) {
                PlaneTensor<T> increment, trial;
                for (std::size_t k = 0; k < 3; ++k) {
                    const std::size_t position = 2 + 3 * i + k;
                    increment[k] = rState[position] - rPrevious[position];
                    if (!mHasSteel) {
                        residual[position] = increment[k];
                        continue;
                    }
                    trial[k] = increment[k] + CalculateYieldForce(rResponse, rState, i, k) / mMuMembrane;
                }
                if (!mHasSteel) continue;
                const PlaneTensor<T> projection = PositivePart(trial);
                const double scale = 1.0 / mStrainScale;
                for (std::size_t k = 0; k < 3; ++k) residual[2 + 3 * i + k] = scale * (increment[k] - projection[k]);
            }
        }
        return residual;
    }

    /**
     * @brief The state for a total strain
     * @details Newton can fail with large strains, because the equations have corners. For a constant damage the plastic strains make a convex function minimum, so the method of the projected gradient
     * always gets closer to them. It is slow, and it is only used to find a better beginning for Newton
     */
    bool Solve(const std::array<double, 6>& rStrain, const StateType& rPrevious, StateType& rState) const
    {
        // Only the damage
        rState = rPrevious;
        RelaxDamage(rStrain, rPrevious, rState);
        if (SolveLocalSystem<2>(rStrain, rPrevious, rState) && !HasYielded(CalculateResponse(rStrain, rState), rState)) return true;

        StateType start = rPrevious;
        for (std::size_t i = 0; i < 2; ++i) start[i] = rState[i] >= rPrevious[i] ? rState[i] : rPrevious[i];
        Relax(rStrain, rPrevious, start, 10);
        for (std::size_t i = 0; i < 100; ++i) {
            rState = start;
            if (SolveLocalSystem<Size>(rStrain, rPrevious, rState)) return true;
            Relax(rStrain, rPrevious, start, 20 + 10 * i);
        }
        return false;
    }

    /// The plastic strains change in this step
    bool IsPlastic(const StateType& rPrevious, const StateType& rState) const
    {
        return !std::equal(rPrevious.begin() + 2, rPrevious.end(), rState.begin() + 2);
    }

    /// d(N, M) / d(E, K) with the derivative of the implicit equations. TSize is 2 without changes of the plastic strains
    template<std::size_t TSize>
    void CalculateTangent(const std::array<double, 6>& rStrain, const StateType& rPrevious, const StateType& rState, std::array<std::array<double, 6>, 6>& rTangent) const
    {
        using DualType = DualNumber<TSize + 6>;
        std::array<DualType, 6> strain;
        std::array<DualType, Size> state;
        for (std::size_t i = 0; i < Size; ++i) state[i] = i < TSize ? DualType::Variable(rState[i], i) : DualType(rState[i]);
        for (std::size_t i = 0; i < 6; ++i) strain[i] = DualType::Variable(rStrain[i], TSize + i);
        const auto response = CalculateResponse(strain, state);
        const auto residual = CalculateResidual<TSize>(response, state, rPrevious);
        typename LocalNewtonSolver<TSize>::MatrixType jacobian;
        for (std::size_t i = 0; i < TSize; ++i) std::copy(residual[i].Derivatives.begin(), residual[i].Derivatives.begin() + TSize, jacobian[i].begin());
        SmallMatrixFactorization<TSize> factorization;
        const bool is_regular = factorization.Factorize(jacobian); // If it is singular, the derivative with a constant state is used
        for (std::size_t j = 0; j < 6; ++j) {
            std::array<double, TSize> right_hand_side{};
            if (is_regular) {
                for (std::size_t i = 0; i < TSize; ++i) right_hand_side[i] = residual[i].Derivatives[TSize + j];
                right_hand_side = factorization.Solve(right_hand_side);
            }
            for (std::size_t i = 0; i < 6; ++i) {
                const auto& r_component = i < 3 ? response.Force[i] : response.Moment[i - 3];
                rTangent[i][j] = r_component.Derivatives[TSize + j];
                for (std::size_t k = 0; k < TSize; ++k) rTangent[i][j] -= r_component.Derivatives[k] * right_hand_side[k];
            }
        }
    }

private:
    static constexpr double mStrainScale = 1.0e-3;

    double mLambdaMembrane, mMuMembrane, mLambdaBending, mMuBending;
    double mTensionRatio, mCompressionRatio, mBendingRatio;
    double mCompressionParameter = 1.0, mBendingParameter, mThreshold;
    bool mHasSteel;
    double mLeverArm = 1.0, mStepStiffness = 1.0;
    std::array<std::array<double, 2>, 2> mYieldForces{};
    std::array<double, 2> mHardening{};

    template<class T>
    static void CalculateFactor(const T& rDamage, const double Parameter, const double Ratio, T& rFactor, T& rRate)
    {
        const T denominator = Parameter + rDamage;
        rFactor = (Parameter + Ratio * rDamage) / denominator;
        rRate = Parameter * (1.0 - Ratio) / (denominator * denominator);
    }

    /// Estimate of the damages when only they change
    void RelaxDamage(const std::array<double, 6>& rStrain, const StateType& rPrevious, StateType& rState) const
    {
        for (std::size_t iteration = 0; iteration < 8; ++iteration) {
            const auto response = CalculateResponse(rStrain, rState);
            bool has_changed = false;
            for (std::size_t j = 0; j < 2; ++j) {
                const double damage = CalculateNextDamage(response.DamageForces[j], rState[j], rPrevious[j]);
                has_changed = has_changed || std::abs(damage - rState[j]) > 1.0e-3 * (1.0 + damage);
                rState[j] = damage;
            }
            if (!has_changed) return;
        }
    }

    /// It is exact if only the bending or only the membrane is important, with the parameter 1 or the one of bending
    double CalculateNextDamage(const double Force, const double Damage, const double PreviousDamage) const
    {
        return std::max(PreviousDamage, Damage + std::min(1.0, mBendingParameter) * (1.0 + Damage) * (std::sqrt(Force) - 1.0));
    }

    bool HasYielded(const Response<double>& rResponse, const StateType& rState) const
    {
        if (!mHasSteel) return false;
        for (std::size_t i = 0; i < 2; ++i) {
            PlaneTensor<double> force;
            for (std::size_t k = 0; k < 3; ++k) force[k] = CalculateYieldForce(rResponse, rState, i, k);
            const double difference = 0.5 * (force[0] - force[1]);
            if (0.5 * (force[0] + force[1]) + std::sqrt(difference * difference + force[2] * force[2]) > 1.0e-14 * mMuMembrane) return true;
        }
        return false;
    }

    /// Projected gradient with the acceleration of Nesterov for the plastic strains, and a fixed point for the damages
    void Relax(const std::array<double, 6>& rStrain, const StateType& rPrevious, StateType& rState, const std::size_t Iterations) const
    {
        StateType extrapolated = rState;
        double weight = 1.0;
        for (std::size_t iteration = 0; iteration < Iterations; ++iteration) {
            const auto response = CalculateResponse(rStrain, extrapolated);
            StateType next;
            for (std::size_t j = 0; j < 2; ++j) next[j] = CalculateNextDamage(response.DamageForces[j], extrapolated[j], rPrevious[j]);
            for (std::size_t i = 0; i < 2; ++i) {
                PlaneTensor<double> trial;
                for (std::size_t k = 0; k < 3; ++k) {
                    const std::size_t position = 2 + 3 * i + k;
                    trial[k] = extrapolated[position] - rPrevious[position] + CalculateYieldForce(response, extrapolated, i, k) / (mStepStiffness + mHardening[i]);
                }
                const PlaneTensor<double> projection = mHasSteel ? PositivePart(trial) : PlaneTensor<double>{};
                for (std::size_t k = 0; k < 3; ++k) next[2 + 3 * i + k] = rPrevious[2 + 3 * i + k] + projection[k];
            }
            const double next_weight = 0.5 * (1.0 + std::sqrt(1.0 + 4.0 * weight * weight));
            extrapolated = next;
            for (std::size_t i = 2; i < Size; ++i) extrapolated[i] += (weight - 1.0) / next_weight * (next[i] - rState[i]);
            weight = next_weight;
            rState = next;
        }
    }

    /// Force of a face minus the ones of the hardening and the yielding
    template<class T>
    T CalculateYieldForce(const Response<T>& rResponse, const std::array<T, Size>& rState, const std::size_t Face, const std::size_t Component) const
    {
        T force = 0.5 * rResponse.Force[Component] + (Face == 0 ? 1.0 : -1.0) / mLeverArm * rResponse.Moment[Component] - mHardening[Face] * rState[2 + 3 * Face + Component];
        if (Component < 2) force -= mYieldForces[Face][Component];
        return force;
    }

    template<std::size_t TSize>
    bool SolveLocalSystem(const std::array<double, 6>& rStrain, const StateType& rPrevious, StateType& rState) const
    {
        typename LocalNewtonSolver<TSize>::Settings settings;
        settings.Tolerance = 1.0e-12;
        settings.MaximumIterations = 50;
        using UnknownsType = typename LocalNewtonSolver<TSize>::VectorType;
        UnknownsType unknowns;
        std::copy(rState.begin(), rState.begin() + TSize, unknowns.begin());
        StateType state = rState;
        const auto residual = [&](const UnknownsType& rValues, UnknownsType& rResidual) {
            std::copy(rValues.begin(), rValues.end(), state.begin());
            rResidual = CalculateResidual<TSize>(CalculateResponse(rStrain, state), state, rPrevious);
        };
        const auto jacobian = [&](const UnknownsType& rValues, typename LocalNewtonSolver<TSize>::MatrixType& rJacobian) {
            using DualType = DualNumber<TSize>;
            std::array<DualType, 6> strain;
            std::array<DualType, Size> dual_state;
            for (std::size_t i = 0; i < 6; ++i) strain[i] = DualType(rStrain[i]);
            for (std::size_t i = 0; i < Size; ++i) dual_state[i] = i < TSize ? DualType::Variable(rValues[i], i) : DualType(rState[i]);
            const auto dual_residual = CalculateResidual<TSize>(CalculateResponse(strain, dual_state), dual_state, rPrevious);
            for (std::size_t i = 0; i < TSize; ++i) rJacobian[i] = dual_residual[i].Derivatives;
        };
        const auto result = LocalNewtonSolver<TSize>::Solve(residual, jacobian, unknowns, settings);
        std::copy(unknowns.begin(), unknowns.end(), rState.begin());
        return result.ResidualNorm < 1.0e-9 && rState[0] > rPrevious[0] - 1.0e-9 && rState[1] > rPrevious[1] - 1.0e-9;
    }
};

std::array<double, 6> GetTensorStrain(const Vector& rStrain)
{
    return {rStrain[0], rStrain[1], 0.5 * rStrain[2], rStrain[3], rStrain[4], 0.5 * rStrain[5]};
}

void SolvePlate(const PlateModel& rModel, const std::array<double, 6>& rStrain, const ReinforcedConcretePlateConstitutiveLaw::StateType& rPrevious, ReinforcedConcretePlateConstitutiveLaw::StateType& rState)
{
    KRATOS_ERROR_IF_NOT(rModel.Solve(rStrain, rPrevious, rState)) << "The integration of the law of reinforced concrete plates has not converged. The strain is ("
        << rStrain[0] << ", " << rStrain[1] << ", " << rStrain[2] << ") and the curvature is (" << rStrain[3] << ", " << rStrain[4] << ", " << rStrain[5] << ")." << std::endl;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

ConstitutiveLaw::Pointer ReinforcedConcretePlateConstitutiveLaw::Clone() const
{
    return Kratos::make_shared<ReinforcedConcretePlateConstitutiveLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

int ReinforcedConcretePlateConstitutiveLaw::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const auto& r_properties = rMaterialProperties;
    const int check = BaseType::Check(r_properties, rElementGeometry, rCurrentProcessInfo);
    for (const auto* p_variable : {&CRACKING_FORCE, &CRACKING_MOMENT, &CRACKED_TENSION_RATIO, &CRACKED_BENDING_RATIO}) {
        KRATOS_ERROR_IF_NOT(r_properties.Has(*p_variable)) << p_variable->Name() << " is not defined." << std::endl;
    }
    KRATOS_ERROR_IF_NOT(r_properties[CRACKING_FORCE] > 0.0 && r_properties[CRACKING_MOMENT] > 0.0) << "CRACKING_FORCE and CRACKING_MOMENT must be positive." << std::endl;
    for (const auto* p_variable : {&CRACKED_TENSION_RATIO, &CRACKED_BENDING_RATIO}) {
        KRATOS_ERROR_IF_NOT(r_properties[*p_variable] > 0.0 && r_properties[*p_variable] < 1.0) << p_variable->Name() << " must be between 0 and 1." << std::endl;
    }
    if (r_properties.Has(BENDING_YOUNG_MODULUS)) KRATOS_ERROR_IF_NOT(r_properties[BENDING_YOUNG_MODULUS] > 0.0) << "BENDING_YOUNG_MODULUS must be positive." << std::endl;
    if (r_properties.Has(CRACKED_COMPRESSION_RATIO)) {
        KRATOS_ERROR_IF_NOT(r_properties[CRACKED_COMPRESSION_RATIO] > 0.0 && r_properties[CRACKED_COMPRESSION_RATIO] <= 1.0) << "CRACKED_COMPRESSION_RATIO must be between 0 and 1." << std::endl;
        if (r_properties[CRACKED_COMPRESSION_RATIO] < 1.0) KRATOS_ERROR_IF_NOT(r_properties.Has(COMPRESSION_DAMAGE_FORCE)) << "COMPRESSION_DAMAGE_FORCE is not defined, and CRACKED_COMPRESSION_RATIO is smaller than 1." << std::endl;
    }
    if (r_properties.Has(STEEL_YIELD_STRESS)) {
        KRATOS_ERROR_IF_NOT(r_properties[STEEL_YIELD_STRESS] > 0.0) << "STEEL_YIELD_STRESS must be positive." << std::endl;
        for (const auto* p_variable : {&STEEL_AREA_X_TOP, &STEEL_AREA_Y_TOP, &STEEL_AREA_X_BOTTOM, &STEEL_AREA_Y_BOTTOM}) {
            KRATOS_ERROR_IF_NOT(r_properties.Has(*p_variable) && r_properties[*p_variable] >= 0.0) << p_variable->Name() << " is not defined or it is negative." << std::endl;
        }
        KRATOS_ERROR_IF_NOT(r_properties.Has(STEEL_LEVER_ARM) && r_properties[STEEL_LEVER_ARM] > 0.0 && r_properties[STEEL_LEVER_ARM] <= r_properties[THICKNESS])
            << "STEEL_LEVER_ARM must be defined, positive and not larger than THICKNESS." << std::endl;
        if (r_properties.Has(STEEL_HARDENING_MODULUS)) KRATOS_ERROR_IF(r_properties[STEEL_HARDENING_MODULUS] < 0.0) << "STEEL_HARDENING_MODULUS is negative." << std::endl;
    }
    const PlateModel model(r_properties); // Error if there is no solution for the thresholds
    return check;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcedConcretePlateConstitutiveLaw::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    const auto& r_options = rValues.GetOptions();
    const bool compute_tangent = r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
    if (!compute_tangent && r_options.IsNot(ConstitutiveLaw::COMPUTE_STRESS)) return;

    const Properties& r_properties = rValues.GetMaterialProperties();
    Vector& r_strain = rValues.GetStrainVector();
    AddInitialStrainVectorContribution(r_strain);
    const PlateModel model(r_properties);
    const auto strain = GetTensorStrain(r_strain);
    StateType state;
    SolvePlate(model, strain, mState, state);

    Matrix elastic_matrix;
    CalculateGeneralizedConstitutiveMatrix(elastic_matrix, r_properties, rValues.GetElementGeometry());

    if (r_options.Is(ConstitutiveLaw::COMPUTE_STRESS)) {
        Vector& r_stress = rValues.GetStressVector();
        if (r_stress.size() != 8) r_stress.resize(8, false);
        const auto response = model.CalculateResponse(strain, state);
        for (std::size_t i = 0; i < 3; ++i) {
            r_stress[i] = response.Force[i];
            r_stress[3 + i] = response.Moment[i];
        }
        for (std::size_t i = 6; i < 8; ++i) r_stress[i] = elastic_matrix(i, i) * r_strain[i];
        AddInitialStressVectorContribution(r_stress);
    }

    if (compute_tangent) {
        Matrix& r_tangent = rValues.GetConstitutiveMatrix();
        if (r_tangent.size1() != 8 || r_tangent.size2() != 8) r_tangent.resize(8, 8, false);
        noalias(r_tangent) = ZeroMatrix(8, 8);
        std::array<std::array<double, 6>, 6> tangent;
        if (model.IsPlastic(mState, state)) model.CalculateTangent<PlateModel::Size>(strain, mState, state, tangent);
        else model.CalculateTangent<2>(strain, mState, state, tangent);
        for (std::size_t i = 0; i < 6; ++i) {
            for (std::size_t j = 0; j < 6; ++j) r_tangent(i, j) = (j % 3 == 2 ? 0.5 : 1.0) * tangent[i][j];
        }
        for (std::size_t i = 6; i < 8; ++i) r_tangent(i, i) = elastic_matrix(i, i);
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcedConcretePlateConstitutiveLaw::FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

void ReinforcedConcretePlateConstitutiveLaw::FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

void ReinforcedConcretePlateConstitutiveLaw::FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

void ReinforcedConcretePlateConstitutiveLaw::FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    Vector strain = rValues.GetStrainVector();
    AddInitialStrainVectorContribution(strain);
    StateType state;
    SolvePlate(PlateModel(rValues.GetMaterialProperties()), GetTensorStrain(strain), mState, state);
    mState = state;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

bool ReinforcedConcretePlateConstitutiveLaw::Has(const Variable<double>& rThisVariable)
{
    return rThisVariable == DAMAGE_TOP_FACE || rThisVariable == DAMAGE_BOTTOM_FACE;
}

bool ReinforcedConcretePlateConstitutiveLaw::Has(const Variable<Vector>& rThisVariable)
{
    return rThisVariable == PLASTIC_STRAIN_VECTOR || BaseType::Has(rThisVariable);
}

double& ReinforcedConcretePlateConstitutiveLaw::GetValue(
    const Variable<double>& rThisVariable,
    double& rValue)
{
    if (rThisVariable == DAMAGE_TOP_FACE) rValue = mState[0];
    else if (rThisVariable == DAMAGE_BOTTOM_FACE) rValue = mState[1];
    return rValue;
}

Vector& ReinforcedConcretePlateConstitutiveLaw::GetValue(
    const Variable<Vector>& rThisVariable,
    Vector& rValue)
{
    if (rThisVariable != PLASTIC_STRAIN_VECTOR) return BaseType::GetValue(rThisVariable, rValue);
    rValue.resize(6, false);
    for (std::size_t i = 0; i < 6; ++i) rValue[i] = (i % 3 == 2 ? 2.0 : 1.0) * mState[2 + i];
    return rValue;
}

double& ReinforcedConcretePlateConstitutiveLaw::CalculateValue(
    ConstitutiveLaw::Parameters& rParameterValues,
    const Variable<double>& rThisVariable,
    double& rValue)
{
    rValue = 0.0;
    if (Has(rThisVariable)) return GetValue(rThisVariable, rValue);
    if (rThisVariable == STRAIN_ENERGY) {
        const Properties& r_properties = rParameterValues.GetMaterialProperties();
        const PlateModel model(r_properties);
        Vector strain = rParameterValues.GetStrainVector();
        AddInitialStrainVectorContribution(strain);
        const auto tensor_strain = GetTensorStrain(strain);
        StateType state;
        SolvePlate(model, tensor_strain, mState, state);
        rValue = model.CalculateResponse(tensor_strain, state).Energy + model.CalculateHardeningEnergy(state);
        Matrix elastic_matrix;
        CalculateGeneralizedConstitutiveMatrix(elastic_matrix, r_properties, rParameterValues.GetElementGeometry());
        for (std::size_t i = 6; i < 8; ++i) rValue += 0.5 * elastic_matrix(i, i) * strain[i] * strain[i];
    }
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

void ReinforcedConcretePlateConstitutiveLaw::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ReissnerMindlinShellElasticConstitutiveLaw)
    rSerializer.save("State", mState);
}

void ReinforcedConcretePlateConstitutiveLaw::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ReissnerMindlinShellElasticConstitutiveLaw)
    rSerializer.load("State", mState);
}

} // namespace Kratos
