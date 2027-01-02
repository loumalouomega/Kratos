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

// Application includes
#include "custom_constitutive/discrete/discrete_law_utilities.h"
#include "custom_constitutive/discrete/footing_component.h"

namespace Kratos
{

Parameters FootingComponent::GetDefaults()
{
    return Parameters(R"({
        "length_y"               : 0.0,
        "length_z"               : 0.0,
        "vertical_stiffness"     : 0.0,
        "horizontal_stiffness"   : [0.0, 0.0],
        "rotational_stiffness"   : [0.0, 0.0],
        "torsional_stiffness"    : 0.0,
        "friction_angle"         : 0.0,
        "cohesion"               : 0.0,
        "sliding_hardening"      : 0.0,
        "initial_capacity"       : 0.0,
        "capacity"               : 0.0,
        "bearing_hardening"      : 0.0,
        "horizontal_hardening"   : 0.0,
        "rotational_hardening"   : 0.0
    })");
}

FootingComponent::FootingComponent(Parameters Settings)
{
    using DiscreteLawInternals::ReadPositive;
    using DiscreteLawInternals::ReadNotNegative;

    for (const std::string name : {"horizontal_stiffness", "rotational_stiffness"}) KRATOS_ERROR_IF(Settings[name].size() != 2) << "\"" << name << "\" of the footing must have two values, of Y and Z." << std::endl;
    mStiffness = {ReadPositive(Settings, "vertical_stiffness"), Settings["horizontal_stiffness"][0].GetDouble(), Settings["horizontal_stiffness"][1].GetDouble(), Settings["rotational_stiffness"][0].GetDouble(), Settings["rotational_stiffness"][1].GetDouble()};
    for (const double value : mStiffness) KRATOS_ERROR_IF_NOT(value > 0.0) << "The stiffnesses of the footing must be positive." << std::endl;
    // The moment around Y loads the side of the axis Z
    mLengths = {0.0, 0.0, 0.0, ReadPositive(Settings, "length_z"), ReadPositive(Settings, "length_y")};
    mTorsionalStiffness = ReadNotNegative(Settings, "torsional_stiffness");
    mTangent = std::tan(ReadNotNegative(Settings, "friction_angle") * Globals::Pi / 180.0);
    mCohesion = ReadNotNegative(Settings, "cohesion");
    mSlidingHardening = ReadNotNegative(Settings, "sliding_hardening");
    mCapacity = ReadNotNegative(Settings, "capacity");
    mInitialCapacity = ReadNotNegative(Settings, "initial_capacity");
    mBearingHardening = ReadNotNegative(Settings, "bearing_hardening");
    mHorizontalHardening = ReadNotNegative(Settings, "horizontal_hardening");
    mRotationalHardening = ReadNotNegative(Settings, "rotational_hardening");
    mCanSlide = mTangent > 0.0 || mCohesion > 0.0;
    mCanSink = mCapacity > 0.0;
    if (mInitialCapacity == 0.0) mInitialCapacity = mCapacity;
    KRATOS_ERROR_IF(mInitialCapacity > mCapacity) << "\"initial_capacity\" is larger than \"capacity\"." << std::endl;
    KRATOS_ERROR_IF(mInitialCapacity < mCapacity && mBearingHardening == 0.0) << "With \"initial_capacity\" the footing needs \"bearing_hardening\"." << std::endl;
    mState.assign(Size + 1, 0.0);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TNumber>
TNumber FootingComponent::SmoothAbsolute(const TNumber& rSquare) const
{
    // For ratios of forces
    constexpr double tolerance = 1.0e-3;
    return rSquare / (sqrt(rSquare + tolerance * tolerance) + tolerance);
}

template<class TNumber>
FootingComponent::Array<TNumber> FootingComponent::CalculateElasticDisplacement(const Array<TNumber>& rForce) const
{
    using std::abs;
    Array<TNumber> result;
    for (std::size_t i = 0; i < Size; ++i) result[i] = rForce[i] / mStiffness[i];
    for (std::size_t i = 3; i < Size; ++i) {
        const TNumber m = 2.0 * abs(rForce[i]) / (mLengths[i] * rForce[0]);
        if (GetScalarValue(m) <= 1.0 / 3.0) continue;
        const TNumber g = 4.0 / (9.0 * (1.0 - m) * (1.0 - m)), energy = 1.0 / 6.0 + 4.0 / 9.0 * (1.0 / (1.0 - m) - 1.5);
        result[0] += rForce[0] * mLengths[i] * mLengths[i] / (12.0 * mStiffness[i]) * (2.0 * energy - m * g);
        result[i] = rForce[0] * mLengths[i] / (6.0 * mStiffness[i]) * g * (GetScalarValue(rForce[i]) < 0.0 ? -1.0 : 1.0);
    }
    return result;
}

FootingComponent::Array<FootingComponent::Dual> FootingComponent::CalculateElasticForce(const Array<Dual>& rDisplacement) const
{
    Array<Dual> force;
    force.fill(Dual(0.0));
    const auto get_ratio = [&](const Dual& rN, const std::size_t Index) { // m
        const Dual t = abs(rDisplacement[Index]) * (6.0 * mStiffness[Index] / mLengths[Index]) / rN;
        return t.Value <= 1.0 ? t / 3.0 : 1.0 - 2.0 / (3.0 * sqrt(t));
    };
    Dual rise(0.0);
    for (std::size_t i = 3; i < Size; ++i) rise += 0.5 * mLengths[i] * abs(rDisplacement[i]);
    if ((rDisplacement[0] + rise).Value <= 0.0) return force;
    const auto residual = [&](const Dual& rN) {
        if (rN.Value <= 0.0) return rDisplacement[0] + rise;
        Dual result = rDisplacement[0] - rN / mStiffness[0];
        for (std::size_t i = 3; i < Size; ++i) {
            const Dual m = get_ratio(rN, i);
            if (m.Value <= 1.0 / 3.0) continue;
            result -= rN * mLengths[i] * mLengths[i] / (12.0 * mStiffness[i]) * (2.0 * (1.0 / 6.0 + 4.0 / 9.0 * (1.0 / (1.0 - m) - 1.5)) - m * 4.0 / (9.0 * (1.0 - m) * (1.0 - m)));
        }
        return result;
    };
    bool is_lifted = rDisplacement[0].Value <= 0.0;
    for (std::size_t i = 3; i < Size; ++i) is_lifted = is_lifted || get_ratio(mStiffness[0] * rDisplacement[0], i).Value > 1.0 / 3.0;
    force[0] = is_lifted ? DiscreteLawInternals::SolveDecreasing<Dual>(residual, 0.0, mStiffness[0] * std::max(std::abs(rDisplacement[0].Value), rise.Value)) : mStiffness[0] * rDisplacement[0];
    for (std::size_t i = 1; i < 3; ++i) force[i] = mStiffness[i] * rDisplacement[i];
    for (std::size_t i = 3; i < Size; ++i) force[i] = get_ratio(force[0], i) * force[0] * mLengths[i] * (rDisplacement[i].Value < 0.0 ? -0.5 : 0.5);
    return force;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TNumber>
TNumber FootingComponent::CalculateSliding(const Array<TNumber>& rForce, const State<TNumber>& rState, Array<TNumber>& rFlow) const
{
    using std::sqrt;
    using std::abs;
    rFlow.fill(TNumber(0.0));
    TNumber square(0.0);
    for (std::size_t i = 1; i < 3; ++i) {
        rFlow[i] = rForce[i] - mSlidingHardening * rState.Plastic[i] * rForce[0];
        square += rFlow[i] * rFlow[i];
    }
    if (GetScalarValue(square) == 0.0) return TNumber(-mTangent * rForce[0]);
    const TNumber norm = sqrt(square);
    for (std::size_t i = 1; i < 3; ++i) rFlow[i] /= norm;
    TNumber area(mLengths[3] * mLengths[4]);
    for (std::size_t i = 3; i < Size; ++i) {
        const TNumber m = 2.0 * abs(rForce[i]) / (mLengths[i] * rForce[0]);
        if (GetScalarValue(m) > 1.0 / 3.0) area *= 1.5 * (1.0 - m);
    }
    return norm - mTangent * rForce[0] - mCohesion * area;
}

template<class TNumber>
TNumber FootingComponent::CalculateBearing(const Array<TNumber>& rForce, const State<TNumber>& rState, Array<TNumber>& rFlow) const
{
    using std::sqrt;
    using std::exp;
    constexpr double tolerance = 1.0e-3;
    const double range = mCapacity - mInitialCapacity;
    TNumber capacity(mCapacity);
    if (range > 0.0) capacity -= range * exp(-mBearingHardening / range * rState.Multiplier);

    // Ratios with their derivatives with respect to the loads
    Array<TNumber> ratios;
    ratios[0] = TNumber(0.0);
    for (std::size_t i = 1; i < 3; ++i) ratios[i] = rForce[i] / rForce[0] - mHorizontalHardening * rState.Plastic[i];
    for (std::size_t i = 3; i < Size; ++i) ratios[i] = 2.0 * rForce[i] / (mLengths[i] * rForce[0]) - mRotationalHardening * rState.Plastic[i];
    const TNumber square = ratios[1] * ratios[1] + ratios[2] * ratios[2];
    const TNumber h = SmoothAbsolute(square), one = 1.0 - h;
    std::array<TNumber, 2> m;
    for (std::size_t i = 0; i < 2; ++i) m[i] = SmoothAbsolute(ratios[i + 3] * ratios[i + 3]);
    const TNumber product = (1.0 - m[0]) * (1.0 - m[1]);
    const TNumber shape = one * one * one * product;

    // Derivatives of the plastic potential for each ratio. With only one load they are the ones of the surface
    const TNumber weight = 9.0 * one * one * one * one;
    const TNumber norm = sqrt(weight * square + ratios[3] * ratios[3] + ratios[4] * ratios[4] + tolerance * tolerance);
    Array<TNumber> derivatives;
    for (std::size_t i = 1; i < Size; ++i) derivatives[i] = (i < 3 ? -weight : TNumber(-1.0)) * ratios[i] / norm;
    rFlow[0] = TNumber(1.0);
    for (std::size_t i = 1; i < Size; ++i) {
        const double factor = i < 3 ? 1.0 : 2.0 / mLengths[i];
        rFlow[0] += capacity * derivatives[i] * factor * rForce[i] / (rForce[0] * rForce[0]);
        rFlow[i] = -capacity * derivatives[i] * factor / rForce[0];
    }
    return rForce[0] - capacity * shape;
}

template<class TNumber>
FootingComponent::State<TNumber> FootingComponent::GetState(const State<TNumber>& rOld, const std::array<TNumber, NumberOfUnknowns>& rUnknowns) const
{
    State<TNumber> result;
    for (std::size_t i = 0; i < Size; ++i) result.Plastic[i] = rOld.Plastic[i] + rUnknowns[Size + 2 + i] / GetScale(i);
    result.Multiplier = rOld.Multiplier + rUnknowns[Size + 1] / mStiffness[0];
    return result;
}

template<class TNumber>
std::array<TNumber, FootingComponent::NumberOfUnknowns> FootingComponent::CalculateResiduals(const Array<TNumber>& rDisplacement, const State<TNumber>& rOld, const std::array<TNumber, NumberOfUnknowns>& rUnknowns, const std::array<bool, 2>& rIsActive) const
{
    Array<TNumber> force, sliding_flow, bearing_flow;
    std::copy(rUnknowns.begin(), rUnknowns.begin() + Size, force.begin());
    const auto state = GetState(rOld, rUnknowns);
    const auto elastic = CalculateElasticDisplacement(force);
    std::array<TNumber, NumberOfUnknowns> result;
    result[Size] = rIsActive[0] ? CalculateSliding(force, state, sliding_flow) : rUnknowns[Size];
    result[Size + 1] = rIsActive[1] ? CalculateBearing(force, state, bearing_flow) : rUnknowns[Size + 1];
    for (std::size_t i = 0; i < Size; ++i) {
        result[i] = GetScale(i) * (elastic[i] + state.Plastic[i] - rDisplacement[i]);
        result[Size + 2 + i] = rUnknowns[Size + 2 + i];
        if (rIsActive[0]) result[Size + 2 + i] -= GetScale(i) / mStiffness[1] * rUnknowns[Size] * sliding_flow[i];
        if (rIsActive[1]) result[Size + 2 + i] -= GetScale(i) / mStiffness[0] * rUnknowns[Size + 1] * bearing_flow[i];
    }
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

namespace
{

/// Solves A X = B with partial pivoting. B has several columns
template<std::size_t TSize, std::size_t TColumns>
bool SolveDense(std::array<std::array<double, TSize>, TSize> A, std::array<std::array<double, TColumns>, TSize>& rB)
{
    for (std::size_t k = 0; k < TSize; ++k) {
        std::size_t pivot = k;
        for (std::size_t i = k + 1; i < TSize; ++i) if (std::abs(A[i][k]) > std::abs(A[pivot][k])) pivot = i;
        if (!(std::abs(A[pivot][k]) > 0.0) || !std::isfinite(A[pivot][k])) return false;
        std::swap(A[k], A[pivot]);
        std::swap(rB[k], rB[pivot]);
        for (std::size_t i = 0; i < TSize; ++i) {
            if (i == k) continue;
            const double factor = A[i][k] / A[k][k];
            for (std::size_t j = k; j < TSize; ++j) A[i][j] -= factor * A[k][j];
            for (std::size_t j = 0; j < TColumns; ++j) rB[i][j] -= factor * rB[k][j];
        }
    }
    for (std::size_t k = 0; k < TSize; ++k) for (double& r_value : rB[k]) r_value /= A[k][k];
    return true;
}

} // namespace

bool FootingComponent::SolvePlastic(const Array<double>& rDisplacement, const State<double>& rOld, const std::array<bool, 2>& rIsActive, Unknowns& rX) const
{
    constexpr std::size_t size = NumberOfUnknowns;
    using LocalDual = DualNumber<size>;
    const auto is_admissible = [&](const Unknowns& rValues) {
        if (!(rValues[0] > 0.0)) return false;
        for (std::size_t i = 3; i < Size; ++i) if (!(2.0 * std::abs(rValues[i]) < mLengths[i] * rValues[0])) return false;
        return true;
    };
    const auto get_norm = [](const std::array<double, size>& rValues) {
        double square = 0.0;
        for (const double value : rValues) square += value * value;
        return std::sqrt(square);
    };
    if (!is_admissible(rX)) return false;
    Array<LocalDual> displacement;
    std::copy(rDisplacement.begin(), rDisplacement.end(), displacement.begin());
    State<LocalDual> old;
    std::copy(rOld.Plastic.begin(), rOld.Plastic.end(), old.Plastic.begin());
    old.Multiplier = LocalDual(rOld.Multiplier);
    double norm = get_norm(CalculateResiduals(rDisplacement, rOld, rX, rIsActive));
    const double tolerance = 1.0e-12 * (std::abs(rX[0]) + std::abs(rX[1]) + std::abs(rX[2]));
    for (int iteration = 0; iteration < 30; ++iteration) {
        std::array<LocalDual, size> x;
        for (std::size_t i = 0; i < size; ++i) x[i] = LocalDual::Variable(rX[i], i);
        const auto residuals = CalculateResiduals(displacement, old, x, rIsActive);
        std::array<std::array<double, size>, size> jacobian;
        std::array<std::array<double, 1>, size> step;
        for (std::size_t i = 0; i < size; ++i) {
            step[i][0] = residuals[i].Value;
            for (std::size_t j = 0; j < size; ++j) jacobian[i][j] = residuals[i].Derivatives[j];
        }
        if (!SolveDense(jacobian, step)) return false;
        double factor = 1.0, new_norm = 0.0;
        Unknowns trial;
        for (int i = 0; ; ++i) {
            if (i == 12) return norm <= 1.0e3 * tolerance; // The round-off does not let it decrease
            for (std::size_t j = 0; j < size; ++j) trial[j] = rX[j] - factor * step[j][0];
            if (is_admissible(trial)) {
                new_norm = get_norm(CalculateResiduals(rDisplacement, rOld, trial, rIsActive));
                if (new_norm <= tolerance || new_norm < (1.0 - 1.0e-4 * factor) * norm) break;
            }
            factor *= 0.5;
        }
        rX = trial;
        norm = new_norm;
        if (norm <= tolerance) return true;
    }
    return false;
}

bool FootingComponent::Integrate(const Array<Dual>& rDisplacement, State<Dual>& rState, Array<Dual>& rForce) const
{
    Array<double> previous_force;
    for (std::size_t i = 0; i < Size; ++i) previous_force[i] = rForce[i].Value;

    Array<Dual> elastic, flow;
    for (std::size_t i = 0; i < Size; ++i) elastic[i] = rDisplacement[i] - rState.Plastic[i];
    rForce = CalculateElasticForce(elastic);
    if (rForce[0].Value <= 0.0) return true;

    Array<double> displacement, force;
    State<double> old;
    for (std::size_t i = 0; i < Size; ++i) {
        displacement[i] = rDisplacement[i].Value;
        old.Plastic[i] = rState.Plastic[i].Value;
        force[i] = rForce[i].Value;
    }
    old.Multiplier = rState.Multiplier.Value;
    const auto get_violations = [&](const Array<double>& rTrialForce, const State<double>& rTrialState) {
        Array<double> trial_flow;
        const double tolerance = 1.0e-10 * (rTrialForce[0] + (mCanSink ? 0.0 : mCohesion * mLengths[3] * mLengths[4]));
        return std::array<bool, 2>{mCanSlide && CalculateSliding(rTrialForce, rTrialState, trial_flow) > tolerance, mCanSink && CalculateBearing(rTrialForce, rTrialState, trial_flow) > tolerance};
    };
    std::array<bool, 2> is_active = get_violations(force, old);
    if (!is_active[0] && !is_active[1]) return true;

    // Starting points: the elastic forces, the same with loads that are far from the corners, and the last ones
    constexpr std::size_t size = NumberOfUnknowns;
    std::array<Array<double>, 3> starts{force, force, previous_force};
    for (std::size_t i = 1; i < Size; ++i) {
        const double limit = (i < 3 ? 0.2 : 0.25 * mLengths[i]) * force[0];
        starts[1][i] = std::clamp(force[i], -limit, limit);
    }
    Unknowns x;
    const auto solve = [&](const std::array<bool, 2>& rSet) {
        for (const auto& r_start : starts) {
            x.fill(0.0);
            std::copy(r_start.begin(), r_start.end(), x.begin());
            if (SolvePlastic(displacement, old, rSet, x)) return true;
        }
        return false;
    };

    // Active set
    bool is_solved = false;
    for (int i = 0; i < 4 && !is_solved; ++i) {
        if (!solve(is_active)) return false;
        is_solved = true;
        for (std::size_t j = 0; j < 2; ++j) {
            if (is_active[j] && x[Size + j] < 0.0) {
                is_active[j] = false;
                is_solved = false;
            }
        }
        if (!is_solved) continue;
        Array<double> new_force;
        std::copy(x.begin(), x.begin() + Size, new_force.begin());
        const auto violations = get_violations(new_force, GetState(old, x));
        for (std::size_t j = 0; j < 2; ++j) {
            if (violations[j] && !is_active[j]) {
                is_active[j] = true;
                is_solved = false;
            }
        }
    }
    if (!is_solved) return false;

    // Derivatives of the solution, with the ones of the start of this part of the step
    using LocalDual = DualNumber<size>;
    std::array<LocalDual, size> local;
    for (std::size_t i = 0; i < size; ++i) local[i] = LocalDual::Variable(x[i], i);
    Array<LocalDual> local_displacement;
    State<LocalDual> local_old;
    for (std::size_t i = 0; i < Size; ++i) {
        local_displacement[i] = LocalDual(displacement[i]);
        local_old.Plastic[i] = LocalDual(old.Plastic[i]);
    }
    local_old.Multiplier = LocalDual(old.Multiplier);
    const auto jacobian_rows = CalculateResiduals(local_displacement, local_old, local, is_active);
    std::array<Dual, size> unknowns;
    for (std::size_t i = 0; i < size; ++i) unknowns[i] = Dual(x[i]);
    const auto explicit_part = CalculateResiduals(rDisplacement, rState, unknowns, is_active);
    std::array<std::array<double, size>, size> jacobian;
    std::array<std::array<double, Size>, size> derivatives;
    for (std::size_t i = 0; i < size; ++i) {
        for (std::size_t j = 0; j < size; ++j) jacobian[i][j] = jacobian_rows[i].Derivatives[j];
        for (std::size_t j = 0; j < Size; ++j) derivatives[i][j] = -explicit_part[i].Derivatives[j];
    }
    if (!SolveDense(jacobian, derivatives)) return false;
    for (std::size_t i = 0; i < size; ++i) for (std::size_t j = 0; j < Size; ++j) unknowns[i].Derivatives[j] = derivatives[i][j];
    std::copy(unknowns.begin(), unknowns.begin() + Size, rForce.begin());
    rState = GetState(rState, unknowns);
    return true;
}

/***********************************************************************************/
/***********************************************************************************/

void FootingComponent::AddResponse(ConstitutiveLaw::Parameters& rValues, const Input& rInput, Response& rResponse, const bool Finalize)
{
    Array<Dual> displacement, force;
    Array<double> previous;
    State<Dual> state;
    double largest = 0.0;
    for (std::size_t i = 0; i < Size; ++i) {
        const double sign = i == 0 ? -1.0 : 1.0;
        displacement[i] = Dual::Variable(sign * rInput.Displacement[mDirections[i]], i);
        state.Plastic[i] = Dual(mState[i]);
        previous[i] = sign * rInput.PreviousDisplacement[mDirections[i]];
        // Of the force, with respect to the limits
        const double scale = mCanSink ? mCapacity : mCohesion * mLengths[3] * mLengths[4];
        if (scale > 0.0) largest = std::max(largest, mStiffness[i] * std::abs(displacement[i].Value - previous[i]) / (scale * (i < 3 ? 1.0 : mLengths[i])));
    }
    state.Multiplier = Dual(mState[Size]);

    for (std::size_t i = 0; i < Size; ++i) force[i] = Dual(previous[i] - mState[i]);
    force = CalculateElasticForce(force);

    // Parts of the step, which are divided if they do not converge
    double time = 0.0, step = 1.0 / std::clamp(std::ceil(largest / 0.05), 1.0, 100.0);
    while (time < 1.0) {
        const double end = time + step > 1.0 - 1.0e-10 ? 1.0 : time + step;
        Array<Dual> current;
        for (std::size_t i = 0; i < Size; ++i) current[i] = previous[i] + end * (displacement[i] - previous[i]);
        State<Dual> new_state = state;
        Array<Dual> new_force = force;
        if (Integrate(current, new_state, new_force)) {
            state = new_state;
            force = new_force;
            time = end;
        } else if (force[0].Value < 1.0e-4 * mCapacity && step < 1.0e-3) {
            // At the end of the contact the load is in a corner of the surface without size, so the small rest of the force is removed
            force.fill(Dual(0.0));
            time = end;
        } else {
            step *= 0.5;
            KRATOS_ERROR_IF(step < 1.0e-6) << "The law of the footing does not converge. Displacements of the element: " << rInput.Displacement << ", previous ones: " << rInput.PreviousDisplacement << ", part of the step: " << time << ", last forces: " << force[0].Value << " "
                << force[1].Value << " " << force[2].Value << " " << force[3].Value << " " << force[4].Value << ", plastic displacements: " << state.Plastic[0].Value << " " << state.Plastic[1].Value << " " << state.Plastic[2].Value << " "
                << state.Plastic[3].Value << " " << state.Plastic[4].Value << std::endl;
        }
    }

    for (std::size_t i = 0; i < Size; ++i) {
        const double sign = i == 0 ? -1.0 : 1.0;
        rResponse.Force[mDirections[i]] += sign * force[i].Value;
        for (std::size_t j = 0; j < Size; ++j) rResponse.Stiffness(mDirections[i], mDirections[j]) += sign * (j == 0 ? -1.0 : 1.0) * force[i].Derivatives[j];
    }
    rResponse.Force[3] += mTorsionalStiffness * rInput.Displacement[3];
    rResponse.Stiffness(3, 3) += mTorsionalStiffness;
    if (Finalize) {
        for (std::size_t i = 0; i < Size; ++i) mState[i] = state.Plastic[i].Value;
        mState[Size] = state.Multiplier.Value;
    }
}

} // namespace Kratos
