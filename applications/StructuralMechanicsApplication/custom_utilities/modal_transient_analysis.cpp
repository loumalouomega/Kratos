//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once


// System includes
#include <algorithm>
#include <cmath>
#include <limits>

// Project includes
#include "utilities/math_utils.h"

// Application includes
#include "modal_transient_analysis.h"

namespace Kratos
{

namespace
{

using LocalVector = ModalTransientAnalysis::LocalVector;

double LocalDot(const LocalVector& rFirst, const LocalVector& rSecond)
{
    return rFirst[0] * rSecond[0] + rFirst[1] * rSecond[1] + rFirst[2] * rSecond[2];
}

/// Obstacle with the shape of a plane or a hole
class ModalShockConnection : public ModalTransientAnalysis::Connection
{
public:
    explicit ModalShockConnection(Parameters Settings)
    {
        mIsCircle = Settings["shape"].GetString() == "circle";
        KRATOS_ERROR_IF(!mIsCircle && Settings["shape"].GetString() != "plane") << "The \"shape\" of a shock must be \"plane\" or \"circle\", and not \"" << Settings["shape"].GetString() << "\"" << std::endl;
        mGap = Settings["gap"].GetDouble();
        mNormalStiffness = Settings["normal_stiffness"].GetDouble();
        mNormalDamping = Settings["normal_damping"].GetDouble();
        mTangentialStiffness = Settings["tangential_stiffness"].GetDouble();
        mTangentialDamping = Settings["tangential_damping"].GetDouble();
        mStaticFriction = Settings["static_friction"].GetDouble();
        mDynamicFriction = Settings["dynamic_friction"].GetDouble();
        if (mDynamicFriction < 0.0) mDynamicFriction = mStaticFriction;
        const auto velocity = Settings["surface_velocity"].GetVector();
        KRATOS_ERROR_IF(velocity.size() != 3) << "\"surface_velocity\" needs three components" << std::endl;
        std::copy(velocity.begin(), velocity.end(), mSurfaceVelocity.begin());
        KRATOS_ERROR_IF(mNormalStiffness <= 0.0) << "The shocks need a positive \"normal_stiffness\"" << std::endl;
        KRATOS_ERROR_IF(mNormalDamping < 0.0 || mTangentialDamping < 0.0 || mStaticFriction < 0.0) << "The dampings and the friction of a shock cannot be negative" << std::endl;
        KRATOS_ERROR_IF(mDynamicFriction > mStaticFriction) << "\"dynamic_friction\" cannot be larger than \"static_friction\"" << std::endl;
        KRATOS_ERROR_IF(mStaticFriction > 0.0 && mTangentialStiffness <= 0.0) << "The friction needs a positive \"tangential_stiffness\"" << std::endl;
        KRATOS_ERROR_IF(mIsCircle && mGap < 0.0) << "The \"gap\" of a circle cannot be negative" << std::endl;
    }

    /// The elongation of the tangential spring
    std::size_t NumberOfStates() const override { return 3; }

    void Calculate(const LocalVector& rDisplacement, const LocalVector& rVelocity, const double* pStates, LocalVector& rForce, double* pRates, double& rNormalForce, double& rFrictionPower) const override
    {
        LocalVector normal, tangential_velocity, friction;
        rNormalForce = CalculateNormalForce(rDisplacement, rVelocity, normal);
        for (std::size_t i = 0; i < 3; ++i) rForce[i] = -rNormalForce * normal[i];
        rFrictionPower = 0.0;
        for (std::size_t i = 0; i < 3; ++i) pRates[i] = 0.0;
        if (rNormalForce == 0.0 || mStaticFriction == 0.0) return;

        const double size = CalculateTrialFriction(rVelocity, pStates, normal, tangential_velocity, friction);
        // The implicit equations can lack a solution if the force is discontinuous, so there the change is at the end of the step
        const bool is_sliding = mIsSliding || (mIsExplicit && size > mStaticFriction * rNormalForce);
        const double limit = (is_sliding ? mDynamicFriction : mStaticFriction) * rNormalForce;
        const double factor = size > limit ? limit / size : 1.0;
        for (std::size_t i = 0; i < 3; ++i) {
            rForce[i] -= factor * friction[i];
            pRates[i] = tangential_velocity[i];
        }
        if (is_sliding || size > limit) rFrictionPower = factor * LocalDot(friction, tangential_velocity);
    }

    void FinishStep(const LocalVector& rDisplacement, const LocalVector& rVelocity, double* pStates) override
    {
        LocalVector normal, tangential_velocity, friction;
        const double normal_force = CalculateNormalForce(rDisplacement, rVelocity, normal);
        if (normal_force == 0.0 || mStaticFriction == 0.0) {
            for (std::size_t i = 0; i < 3; ++i) pStates[i] = 0.0;
            mIsSliding = false;
            return;
        }
        const double size = CalculateTrialFriction(rVelocity, pStates, normal, tangential_velocity, friction);
        const double product = pStates[0] * normal[0] + pStates[1] * normal[1] + pStates[2] * normal[2];
        for (std::size_t i = 0; i < 3; ++i) pStates[i] -= product * normal[i];
        mIsSliding = size > (mIsSliding ? mDynamicFriction : mStaticFriction) * normal_force;
        if (mIsSliding) for (std::size_t i = 0; i < 3; ++i) pStates[i] = (mDynamicFriction * normal_force / size * friction[i] - mTangentialDamping * tangential_velocity[i]) / mTangentialStiffness;
    }

    /// The penetrations are usually much smaller than the displacements
    double GetStateScale(const double Displacement) const override { return 1.0e-3 * Displacement; }

    bool IsStepTooLarge(const LocalVector& rDisplacement, const LocalVector& rVelocity, const double* pStates) const override
    {
        if (mStaticFriction == 0.0) return false;
        LocalVector normal, tangential_velocity, friction;
        const double normal_force = CalculateNormalForce(rDisplacement, rVelocity, normal);
        const double size = CalculateTrialFriction(rVelocity, pStates, normal, tangential_velocity, friction);
        return LocalDot(friction, tangential_velocity) < 0.0 && size > 1.05 * (mIsSliding ? mDynamicFriction : mStaticFriction) * normal_force && normal_force > 0.0;
    }

    void Reset(const bool IsExplicit) override
    {
        mIsSliding = false;
        mIsExplicit = IsExplicit;
    }

private:
    bool mIsCircle;
    double mGap, mNormalStiffness, mNormalDamping, mTangentialStiffness, mTangentialDamping, mStaticFriction, mDynamicFriction;
    LocalVector mSurfaceVelocity;
    bool mIsSliding = false;
    bool mIsExplicit = true;

    double CalculateNormalForce(const LocalVector& rDisplacement, const LocalVector& rVelocity, LocalVector& rNormal) const
    {
        rNormal = {1.0, 0.0, 0.0};
        double distance = rDisplacement[0];
        if (mIsCircle) {
            distance = std::hypot(rDisplacement[0], rDisplacement[1]);
            if (distance > 0.0) rNormal = {rDisplacement[0] / distance, rDisplacement[1] / distance, 0.0};
        }
        if (distance <= mGap) return 0.0;
        return std::max(0.0, mNormalStiffness * (distance - mGap) + mNormalDamping * LocalDot(rNormal, rVelocity));
    }

    /// The force of the spring and the damper without the limit, and its size
    double CalculateTrialFriction(const LocalVector& rVelocity, const double* pStates, const LocalVector& rNormal, LocalVector& rTangentialVelocity, LocalVector& rFriction) const
    {
        for (std::size_t i = 0; i < 3; ++i) rTangentialVelocity[i] = rVelocity[i] - mSurfaceVelocity[i];
        const double normal_velocity = LocalDot(rTangentialVelocity, rNormal);
        const double normal_state = pStates[0] * rNormal[0] + pStates[1] * rNormal[1] + pStates[2] * rNormal[2];
        for (std::size_t i = 0; i < 3; ++i) {
            rTangentialVelocity[i] -= normal_velocity * rNormal[i];
            rFriction[i] = mTangentialStiffness * (pStates[i] - normal_state * rNormal[i]) + mTangentialDamping * rTangentialVelocity[i];
        }
        return std::sqrt(LocalDot(rFriction, rFriction));
    }
};

/// C |v|^a sign(v), and linear under a given velocity. With an exponent lower than one the slope is infinite for a zero velocity
class ModalDamperConnection : public ModalTransientAnalysis::Connection
{
public:
    explicit ModalDamperConnection(Parameters Settings) : mCoefficient(Settings["coefficient"].GetDouble()), mExponent(Settings["exponent"].GetDouble()), mLinearVelocity(Settings["linear_velocity"].GetDouble())
    {
        KRATOS_ERROR_IF(mCoefficient < 0.0 || mExponent <= 0.0) << "A damper needs a positive \"coefficient\" and a positive \"exponent\"" << std::endl;
    }

    std::size_t NumberOfStates() const override { return 0; }

    void Calculate(const LocalVector& rDisplacement, const LocalVector& rVelocity, const double* pStates, LocalVector& rForce, double* pRates, double& rNormalForce, double& rFrictionPower) const override
    {
        const double velocity = std::abs(rVelocity[0]);
        const double size = velocity < mLinearVelocity ? std::pow(mLinearVelocity, mExponent - 1.0) * velocity : std::pow(velocity, mExponent);
        rForce = {-mCoefficient * std::copysign(size, rVelocity[0]), 0.0, 0.0};
        rNormalForce = 0.0;
        rFrictionPower = -rForce[0] * rVelocity[0];
    }

private:
    double mCoefficient, mExponent, mLinearVelocity;
};

/// Spring in parallel with a spring and a damper in series, whose force is the state
class ModalZenerConnection : public ModalTransientAnalysis::Connection
{
public:
    explicit ModalZenerConnection(Parameters Settings)
        : mStiffness(Settings["stiffness"].GetDouble()), mSeriesStiffness(Settings["series_stiffness"].GetDouble()), mDamping(Settings["damping"].GetDouble())
    {
        KRATOS_ERROR_IF(mStiffness < 0.0 || mSeriesStiffness <= 0.0 || mDamping <= 0.0) << "The connection \"zener\" needs a positive \"series_stiffness\" and \"damping\"" << std::endl;
    }

    std::size_t NumberOfStates() const override { return 1; }

    void Calculate(const LocalVector& rDisplacement, const LocalVector& rVelocity, const double* pStates, LocalVector& rForce, double* pRates, double& rNormalForce, double& rFrictionPower) const override
    {
        rForce = {-mStiffness * rDisplacement[0] - pStates[0], 0.0, 0.0};
        pRates[0] = mSeriesStiffness * (rVelocity[0] - pStates[0] / mDamping);
        rNormalForce = 0.0;
        rFrictionPower = pStates[0] * pStates[0] / mDamping;
    }

    double GetStateScale(const double Displacement) const override { return 1.0e-3 * mSeriesStiffness * Displacement; }

private:
    double mStiffness, mSeriesStiffness, mDamping;
};

/// The impulse and the work are after the states of each connection
constexpr std::size_t NumberOfIntegrals = 2;

constexpr std::size_t MaximumNumberOfStates = 8;

} // namespace

/***********************************************************************************/
/***********************************************************************************/

double ModalTransientAnalysis::Load::GetValue(const double Time) const
{
    if (Time <= Times.front()) return Values.front();
    if (Time >= Times.back()) return Values.back();
    const std::size_t i = std::distance(Times.begin(), std::upper_bound(Times.begin(), Times.end(), Time));
    return Values[i - 1] + (Values[i] - Values[i - 1]) * (Time - Times[i - 1]) / (Times[i] - Times[i - 1]);
}

/***********************************************************************************/
/***********************************************************************************/

ModalTransientAnalysis::ModalTransientAnalysis(
    const Vector& rMasses,
    const Vector& rStiffnesses,
    const Vector& rDampings
    ) : mSize(rMasses.size()), mMasses(rMasses), mStiffnesses(rStiffnesses), mDampings(rDampings),
        mInitialDisplacements(ZeroVector(rMasses.size())), mInitialVelocities(ZeroVector(rMasses.size()))
{
    KRATOS_ERROR_IF(mSize == 0) << "There are no modes" << std::endl;
    KRATOS_ERROR_IF(rStiffnesses.size() != mSize || rDampings.size() != mSize) << "The masses, the stiffnesses and the dampings of the modes need the same size" << std::endl;
    for (const double mass : rMasses) KRATOS_ERROR_IF(!(mass > 0.0)) << "The generalised masses must be positive" << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

void ModalTransientAnalysis::AddLoad(
    const Vector& rGeneralisedForces,
    const Vector& rTimes,
    const Vector& rValues)
{
    KRATOS_ERROR_IF(rGeneralisedForces.size() != mSize) << "The load has " << rGeneralisedForces.size() << " generalised forces, and there are " << mSize << " modes" << std::endl;
    KRATOS_ERROR_IF(rTimes.size() == 0 || rTimes.size() != rValues.size()) << "The table of a load needs the same number of times and values" << std::endl;
    for (std::size_t i = 1; i < rTimes.size(); ++i) KRATOS_ERROR_IF(rTimes[i] <= rTimes[i - 1]) << "The times of the table of a load must increase" << std::endl;
    mLoads.push_back({rGeneralisedForces, std::vector<double>(rTimes.begin(), rTimes.end()), std::vector<double>(rValues.begin(), rValues.end())});
}

/***********************************************************************************/
/***********************************************************************************/

std::size_t ModalTransientAnalysis::AddConnection(
    const Matrix& rRelativeModes,
    Parameters Settings)
{
    KRATOS_ERROR_IF(rRelativeModes.size1() != 3 || rRelativeModes.size2() != mSize) << "The relative modes of a connection need three rows and " << mSize << " columns" << std::endl;
    KRATOS_ERROR_IF_NOT(Settings.Has("type")) << "The connection does not have \"type\"" << std::endl;
    const auto type = Settings["type"].GetString();
    ConnectionData data;
    data.RestTime = 0.0;
    if (type == "shock") {
        Settings.ValidateAndAssignDefaults(Parameters(R"({
            "type"                 : "shock",
            "shape"                : "plane",
            "gap"                  : 0.0,
            "normal_stiffness"     : 0.0,
            "normal_damping"       : 0.0,
            "tangential_stiffness" : 0.0,
            "tangential_damping"   : 0.0,
            "static_friction"      : 0.0,
            "dynamic_friction"     : -1.0,
            "surface_velocity"     : [0.0, 0.0, 0.0],
            "rest_time"            : 0.0
        })"));
        data.pConnection = std::make_shared<ModalShockConnection>(Settings);
        data.RestTime = Settings["rest_time"].GetDouble();
    } else if (type == "damper") {
        Settings.ValidateAndAssignDefaults(Parameters(R"({"type" : "damper", "coefficient" : 0.0, "exponent" : 1.0, "linear_velocity" : 0.0})"));
        data.pConnection = std::make_shared<ModalDamperConnection>(Settings);
    } else if (type == "zener") {
        Settings.ValidateAndAssignDefaults(Parameters(R"({"type" : "zener", "stiffness" : 0.0, "series_stiffness" : 0.0, "damping" : 0.0})"));
        data.pConnection = std::make_shared<ModalZenerConnection>(Settings);
    } else {
        KRATOS_ERROR << "Unknown type of connection \"" << type << "\". Available options are: \"shock\", \"damper\", \"zener\"" << std::endl;
    }
    data.RelativeModes = rRelativeModes;
    data.FirstState = mNumberOfStates;
    mNumberOfStates += data.pConnection->NumberOfStates() + NumberOfIntegrals;
    mConnections.push_back(data);
    return mConnections.size() - 1;
}

/***********************************************************************************/
/***********************************************************************************/

void ModalTransientAnalysis::SetInitialConditions(
    const Vector& rDisplacements,
    const Vector& rVelocities)
{
    KRATOS_ERROR_IF(rDisplacements.size() != mSize || rVelocities.size() != mSize) << "The initial conditions need one value for each mode" << std::endl;
    mInitialDisplacements = rDisplacements;
    mInitialVelocities = rVelocities;
}

/***********************************************************************************/
/***********************************************************************************/

void ModalTransientAnalysis::Solve(
    const Vector& rTimes,
    Parameters Settings)
{
    KRATOS_TRY

    Settings.ValidateAndAssignDefaults(Parameters(R"({
        "integrator"              : "runge_kutta",
        "relative_tolerance"      : 1.0e-6,
        "absolute_tolerance"      : 0.0,
        "time_step"               : 0.0,
        "maximum_number_of_steps" : 100000000
    })"));
    KRATOS_ERROR_IF(rTimes.size() == 0) << "There are no times for the results" << std::endl;
    for (std::size_t i = 1; i < rTimes.size(); ++i) KRATOS_ERROR_IF(rTimes[i] <= rTimes[i - 1]) << "The times of the results must increase" << std::endl;

    for (auto* p_results : {&mDisplacements, &mVelocities, &mAccelerations}) p_results->resize(rTimes.size(), mSize, false);
    for (auto& r_connection : mConnections) {
        r_connection.Forces.resize(rTimes.size(), 3, false);
        r_connection.Displacements.resize(rTimes.size(), 3, false);
        r_connection.Integrals.resize(rTimes.size(), NumberOfIntegrals, false);
        r_connection.Events.clear();
        r_connection.IsInContact = false;
        r_connection.ImpulseAtStart = r_connection.WorkAtStart = 0.0;
        r_connection.pConnection->Reset(Settings["integrator"].GetString() != "implicit");
    }
    mNumberOfSteps = mNumberOfRejectedSteps = 0;

    const auto integrator = Settings["integrator"].GetString();
    if (integrator == "exact") SolveExactly(rTimes);
    else if (integrator == "runge_kutta") SolveWithRungeKutta(rTimes, Settings);
    else if (integrator == "implicit") SolveImplicitly(rTimes, Settings);
    else KRATOS_ERROR << "Unknown integrator \"" << integrator << "\". Available options are: \"exact\", \"runge_kutta\", \"implicit\"" << std::endl;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix ModalTransientAnalysis::GetConnectionEvents(const std::size_t Index) const
{
    const auto& r_events = mConnections.at(Index).Events;
    Matrix events(r_events.size(), 5);
    for (std::size_t i = 0; i < r_events.size(); ++i) {
        for (std::size_t j = 0; j < 5; ++j) events(i, j) = r_events[i][j];
        events(i, 1) -= events(i, 0);
    }
    return events;
}

/***********************************************************************************/
/***********************************************************************************/

void ModalTransientAnalysis::GetRelativeMotion(
    const ConnectionData& rConnection,
    const Vector& rY,
    LocalVector& rDisplacement,
    LocalVector& rVelocity) const
{
    for (std::size_t i = 0; i < 3; ++i) {
        rDisplacement[i] = rVelocity[i] = 0.0;
        for (std::size_t j = 0; j < mSize; ++j) {
            rDisplacement[i] += rConnection.RelativeModes(i, j) * rY[j];
            rVelocity[i] += rConnection.RelativeModes(i, j) * rY[mSize + j];
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

void ModalTransientAnalysis::CalculateRates(
    const double Time,
    const Vector& rY,
    Vector& rRates) const
{
    for (std::size_t i = 0; i < mSize; ++i) {
        rRates[i] = rY[mSize + i];
        rRates[mSize + i] = -mDampings[i] * rY[mSize + i] - mStiffnesses[i] * rY[i];
    }
    for (const auto& r_load : mLoads) {
        const double value = r_load.GetValue(Time);
        for (std::size_t i = 0; i < mSize; ++i) rRates[mSize + i] += value * r_load.GeneralisedForces[i];
    }
    LocalVector displacement, velocity, force;
    for (const auto& r_connection : mConnections) {
        GetRelativeMotion(r_connection, rY, displacement, velocity);
        const std::size_t first = 2 * mSize + r_connection.FirstState, number = r_connection.pConnection->NumberOfStates();
        r_connection.pConnection->Calculate(displacement, velocity, &rY[0] + first, force, &rRates[0] + first, rRates[first + number], rRates[first + number + 1]);
        for (std::size_t j = 0; j < 3; ++j) if (force[j] != 0.0) for (std::size_t i = 0; i < mSize; ++i) rRates[mSize + i] += r_connection.RelativeModes(j, i) * force[j];
    }
    for (std::size_t i = 0; i < mSize; ++i) rRates[mSize + i] /= mMasses[i];
}

/***********************************************************************************/
/***********************************************************************************/

void ModalTransientAnalysis::CalculateJacobian(
    const Vector& rY,
    Matrix& rJacobian) const
{
    const std::size_t size = 2 * mSize + mNumberOfStates;
    rJacobian = ZeroMatrix(size, size);
    for (std::size_t i = 0; i < mSize; ++i) {
        rJacobian(i, mSize + i) = 1.0;
        rJacobian(mSize + i, i) = -mStiffnesses[i] / mMasses[i];
        rJacobian(mSize + i, mSize + i) = -mDampings[i] / mMasses[i];
    }

    // The connections only have a few variables, so their derivatives are numerical: displacements, velocities and states
    LocalVector force, new_force;
    std::array<double, MaximumNumberOfStates> states{}, rates{}, new_rates{};
    for (const auto& r_connection : mConnections) {
        const std::size_t first = 2 * mSize + r_connection.FirstState, number = r_connection.pConnection->NumberOfStates();
        std::array<LocalVector, 2> motion;
        GetRelativeMotion(r_connection, rY, motion[0], motion[1]);
        for (std::size_t i = 0; i < number; ++i) states[i] = rY[first + i];
        r_connection.pConnection->Calculate(motion[0], motion[1], states.data(), force, rates.data(), rates[number], rates[number + 1]);
        double state_size = 0.0;
        for (std::size_t i = 0; i < number; ++i) state_size = std::max(state_size, std::abs(states[i]));

        for (std::size_t k = 0; k < 6 + number; ++k) {
            double& r_value = k < 6 ? motion[k / 3][k % 3] : states[k - 6];
            const double value = r_value;
            const double reference = k < 6 ? std::sqrt(LocalDot(motion[k / 3], motion[k / 3])) : state_size;
            const double step = 1.0e-7 * (reference > 0.0 ? reference : 1.0e-3);
            r_value += step;
            r_connection.pConnection->Calculate(motion[0], motion[1], states.data(), new_force, new_rates.data(), new_rates[number], new_rates[number + 1]);
            r_value = value;

            const auto add_column = [&](const std::size_t Column, const double Factor) {
                for (std::size_t j = 0; j < 3; ++j) {
                    const double derivative = (new_force[j] - force[j]) / step * Factor;
                    if (derivative != 0.0) for (std::size_t i = 0; i < mSize; ++i) rJacobian(mSize + i, Column) += r_connection.RelativeModes(j, i) * derivative / mMasses[i];
                }
                for (std::size_t j = 0; j < number + NumberOfIntegrals; ++j) rJacobian(first + j, Column) += (new_rates[j] - rates[j]) / step * Factor;
            };
            if (k < 6) for (std::size_t i = 0; i < mSize; ++i) add_column((k / 3) * mSize + i, r_connection.RelativeModes(k % 3, i));
            else add_column(first + k - 6, 1.0);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

bool ModalTransientAnalysis::SolveImplicitStage(
    const double Time,
    const double Factor,
    const Vector& rBase,
    const Vector& rScales,
    Vector& rY,
    Vector& rRates) const
{
    const std::size_t size = rBase.size();
    Matrix jacobian;
    Vector residual(size), correction(size);
    for (std::size_t iteration = 0; iteration < 25; ++iteration) {
        CalculateRates(Time, rY, rRates);
        noalias(residual) = rBase + Factor * rRates - rY;
        CalculateJacobian(rY, jacobian);
        jacobian *= -Factor;
        for (std::size_t i = 0; i < size; ++i) jacobian(i, i) += 1.0;
        MathUtils<double>::Solve(jacobian, correction, residual);
        noalias(rY) += correction;
        double error = 0.0;
        for (std::size_t i = 0; i < size; ++i) error = std::max(error, std::abs(correction[i]) / std::max(rScales[i], std::abs(rY[i])));
        if (!std::isfinite(error)) return false;
        if (error < 1.0e-9) {
            // Consistent with the solution, without the error of the rates of a stiff problem
            noalias(rRates) = (rY - rBase) / Factor;
            return true;
        }
    }
    return false;
}

/***********************************************************************************/
/***********************************************************************************/

void ModalTransientAnalysis::FinishStep(
    const double Time,
    Vector& rY)
{
    LocalVector displacement, velocity, force;
    std::array<double, MaximumNumberOfStates> rates;
    for (auto& r_connection : mConnections) {
        GetRelativeMotion(r_connection, rY, displacement, velocity);
        const std::size_t first = 2 * mSize + r_connection.FirstState, number = r_connection.pConnection->NumberOfStates();
        r_connection.pConnection->FinishStep(displacement, velocity, &rY[0] + first);

        double normal_force, power;
        r_connection.pConnection->Calculate(displacement, velocity, &rY[0] + first, force, rates.data(), normal_force, power);
        const double impulse = rY[first + number], work = rY[first + number + 1];
        auto& r_events = r_connection.Events;
        if (normal_force > 0.0) {
            if (!r_connection.IsInContact) {
                // A rebound after a short time belongs to the same contact
                if (r_events.empty() || Time - r_events.back()[1] > r_connection.RestTime) r_events.push_back({Time, Time, 0.0, 0.0, 0.0});
                r_connection.IsInContact = true;
            }
            r_events.back()[3] = std::max(r_events.back()[3], normal_force);
        }
        if (r_connection.IsInContact) {
            auto& r_event = r_events.back();
            r_event[1] = Time;
            r_event[2] += impulse - r_connection.ImpulseAtStart;
            r_event[4] += work - r_connection.WorkAtStart;
            if (normal_force == 0.0) r_connection.IsInContact = false;
        }
        r_connection.ImpulseAtStart = impulse;
        r_connection.WorkAtStart = work;
    }
}

/***********************************************************************************/
/***********************************************************************************/

void ModalTransientAnalysis::SaveResults(
    const std::size_t Index,
    const double Time,
    const Vector& rY)
{
    Vector rates(rY.size());
    CalculateRates(Time, rY, rates);
    for (std::size_t i = 0; i < mSize; ++i) {
        mDisplacements(Index, i) = rY[i];
        mVelocities(Index, i) = rY[mSize + i];
        mAccelerations(Index, i) = rates[mSize + i];
    }
    LocalVector displacement, velocity, force;
    std::array<double, MaximumNumberOfStates> state_rates;
    double normal_force, power;
    for (auto& r_connection : mConnections) {
        GetRelativeMotion(r_connection, rY, displacement, velocity);
        const std::size_t first = 2 * mSize + r_connection.FirstState, number = r_connection.pConnection->NumberOfStates();
        r_connection.pConnection->Calculate(displacement, velocity, &rY[0] + first, force, state_rates.data(), normal_force, power);
        for (std::size_t i = 0; i < 3; ++i) {
            r_connection.Forces(Index, i) = force[i];
            r_connection.Displacements(Index, i) = displacement[i];
        }
        for (std::size_t i = 0; i < NumberOfIntegrals; ++i) r_connection.Integrals(Index, i) = rY[first + number + i];
    }
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<double> ModalTransientAnalysis::GetStops(const Vector& rTimes) const
{
    const double first = rTimes[0], last = rTimes[rTimes.size() - 1];
    std::vector<double> stops(rTimes.begin(), rTimes.end());
    for (const auto& r_load : mLoads) for (const double time : r_load.Times) if (time > first && time < last) stops.push_back(time);
    std::sort(stops.begin(), stops.end());
    // The times that only differ in the rounding are one, and the one of the results is found with the same tolerance
    const double tolerance = 1.0e-12 * (std::abs(last) + std::abs(first));
    stops.erase(std::unique(stops.begin(), stops.end(), [&](const double First, const double Second) { return Second - First <= tolerance; }), stops.end());
    return stops;
}

/***********************************************************************************/
/***********************************************************************************/

void ModalTransientAnalysis::SolveExactly(const Vector& rTimes)
{
    KRATOS_ERROR_IF_NOT(mConnections.empty()) << "The integrator \"exact\" cannot have connections. Use \"runge_kutta\" or \"implicit\"" << std::endl;
    const auto stops = GetStops(rTimes);
    const double tolerance = 1.0e-12 * (std::abs(rTimes[0]) + std::abs(rTimes[rTimes.size() - 1]));

    // For each mode, exp(dt A) with (q, v, p, p')' = A (q, v, p, p')
    std::vector<BoundedMatrix<double, 4, 4>> exponentials(mSize);
    const auto calculate_exponentials = [&](const double DeltaTime) {
        for (std::size_t i = 0; i < mSize; ++i) {
            BoundedMatrix<double, 4, 4> matrix = ZeroMatrix(4, 4);
            // The velocity is multiplied by the size of the step, so all the components have similar sizes
            matrix(0, 1) = 1.0;
            matrix(1, 0) = -mStiffnesses[i] / mMasses[i] * DeltaTime * DeltaTime;
            matrix(1, 1) = -mDampings[i] / mMasses[i] * DeltaTime;
            matrix(1, 2) = DeltaTime * DeltaTime / mMasses[i];
            matrix(2, 3) = DeltaTime;
            const double norm = std::max({1.0, std::abs(matrix(1, 0)), std::abs(matrix(1, 1))});
            const int squarings = std::max(0, static_cast<int>(std::ceil(std::log2(norm))) + 3);
            matrix *= std::ldexp(1.0, -squarings);
            // The increment of the exponential over the identity, which does not lose the small terms: (I + E)^2 = I + 2 E + E^2
            BoundedMatrix<double, 4, 4> increment = matrix, term = matrix;
            for (int k = 2; k <= 12; ++k) {
                term = prod(term, matrix) / static_cast<double>(k);
                noalias(increment) += term;
            }
            for (int k = 0; k < squarings; ++k) increment = 2.0 * increment + BoundedMatrix<double, 4, 4>(prod(increment, increment));
            for (std::size_t j = 0; j < 4; ++j) increment(j, j) += 1.0;
            for (std::size_t j = 0; j < 4; ++j) increment(1, j) /= DeltaTime;
            for (std::size_t j = 0; j < 4; ++j) increment(j, 1) *= DeltaTime;
            exponentials[i] = increment;
        }
    };

    Vector y(2 * mSize), loads(mSize), new_loads(mSize);
    for (std::size_t i = 0; i < mSize; ++i) {
        y[i] = mInitialDisplacements[i];
        y[mSize + i] = mInitialVelocities[i];
    }
    const auto calculate_loads = [&](const double Time, Vector& rLoads) {
        noalias(rLoads) = ZeroVector(mSize);
        for (const auto& r_load : mLoads) noalias(rLoads) += r_load.GetValue(Time) * r_load.GeneralisedForces;
    };
    calculate_loads(stops[0], loads);
    SaveResults(0, stops[0], y);
    std::size_t result = 1;
    double last_delta_time = -1.0;
    for (std::size_t step = 1; step < stops.size(); ++step) {
        const double delta_time = stops[step] - stops[step - 1];
        if (std::abs(delta_time - last_delta_time) > 1.0e-13 * (std::abs(stops[step]) + delta_time)) {
            calculate_exponentials(delta_time);
            last_delta_time = delta_time;
        }
        calculate_loads(stops[step], new_loads);
        for (std::size_t i = 0; i < mSize; ++i) {
            const auto& r_matrix = exponentials[i];
            const double slope = (new_loads[i] - loads[i]) / delta_time, displacement = y[i], velocity = y[mSize + i];
            y[i] = r_matrix(0, 0) * displacement + r_matrix(0, 1) * velocity + r_matrix(0, 2) * loads[i] + r_matrix(0, 3) * slope;
            y[mSize + i] = r_matrix(1, 0) * displacement + r_matrix(1, 1) * velocity + r_matrix(1, 2) * loads[i] + r_matrix(1, 3) * slope;
        }
        loads = new_loads;
        ++mNumberOfSteps;
        if (result < rTimes.size() && std::abs(rTimes[result] - stops[step]) <= tolerance) SaveResults(result++, stops[step], y);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void ModalTransientAnalysis::SolveWithRungeKutta(
    const Vector& rTimes,
    Parameters Settings)
{
    static constexpr std::array<std::array<double, 6>, 7> a{{
        {},
        {1.0 / 5.0},
        {3.0 / 40.0, 9.0 / 40.0},
        {44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0},
        {19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0},
        {9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0},
        {35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0}}};
    static constexpr std::array<double, 7> c{0.0, 0.2, 0.3, 0.8, 8.0 / 9.0, 1.0, 1.0};
    static constexpr std::array<double, 7> e{71.0 / 57600.0, 0.0, -71.0 / 16695.0, 71.0 / 1920.0, -17253.0 / 339200.0, 22.0 / 525.0, -1.0 / 40.0};

    const double relative_tolerance = Settings["relative_tolerance"].GetDouble(), absolute_tolerance = Settings["absolute_tolerance"].GetDouble();
    const double maximum_step = Settings["time_step"].GetDouble() > 0.0 ? Settings["time_step"].GetDouble() : std::numeric_limits<double>::max();
    const std::size_t maximum_number_of_steps = Settings["maximum_number_of_steps"].GetInt();
    KRATOS_ERROR_IF(relative_tolerance <= 0.0) << "\"relative_tolerance\" must be positive" << std::endl;

    const auto stops = GetStops(rTimes);
    const double tolerance = 1.0e-12 * (std::abs(rTimes[0]) + std::abs(rTimes[rTimes.size() - 1]));
    const std::size_t size = 2 * mSize + mNumberOfStates;
    Vector y = ZeroVector(size), new_y(size), trial(size);
    for (std::size_t i = 0; i < mSize; ++i) {
        y[i] = mInitialDisplacements[i];
        y[mSize + i] = mInitialVelocities[i];
    }
    std::array<Vector, 7> k;
    for (auto& r_k : k) r_k.resize(size, false);

    // The errors are relative to the largest value until now of the displacements, the velocities and the states of each connection. The integrals do not have an effect on the solution
    std::vector<std::array<std::size_t, 2>> groups{{0, mSize}, {mSize, 2 * mSize}};
    for (auto& r_connection : mConnections) {
        const std::size_t first = 2 * mSize + r_connection.FirstState, number = r_connection.pConnection->NumberOfStates();
        r_connection.Group = number > 0 ? groups.size() : 0;
        if (number > 0) groups.push_back({first, first + number});
    }
    std::vector<double> largest(groups.size(), 0.0);

    // Without an initial value, a part of the static response to the loads avoids very small steps at the start
    const double duration = stops.back() - stops.front();
    for (const auto& r_load : mLoads) {
        double value = 0.0;
        for (const double load_value : r_load.Values) value = std::max(value, std::abs(load_value));
        for (std::size_t i = 0; i < mSize; ++i) {
            const double stiffness = std::max(mStiffnesses[i], mMasses[i] / (duration * duration));
            const double displacement = 1.0e-3 * value * std::abs(r_load.GeneralisedForces[i]) / stiffness;
            largest[0] = std::max(largest[0], displacement);
            largest[1] = std::max(largest[1], displacement * std::sqrt(stiffness / mMasses[i]));
        }
    }

    // A hundredth of the shortest period
    double frequency = 0.0;
    for (std::size_t i = 0; i < mSize; ++i) frequency = std::max(frequency, std::sqrt(std::abs(mStiffnesses[i]) / mMasses[i]));
    double step = std::min(maximum_step, frequency > 0.0 ? 0.06 / frequency : 1.0e-3 * (stops.back() - stops.front()));

    FinishStep(stops[0], y);
    SaveResults(0, stops[0], y);
    std::size_t result = 1;
    for (std::size_t stop = 1; stop < stops.size(); ++stop) {
        double time = stops[stop - 1];
        bool is_end = false;
        while (!is_end) {
            const double left = stops[stop] - time;
            is_end = step >= left * (1.0 - 1.0e-10);
            const double delta_time = is_end ? left : step;
            for (std::size_t i = 0; i < 7; ++i) {
                trial = y;
                for (std::size_t j = 0; j < i; ++j) if (a[i][j] != 0.0) noalias(trial) += delta_time * a[i][j] * k[j];
                // The last stage is the solution
                if (i == 6) new_y = trial;
                CalculateRates(time + c[i] * delta_time, trial, k[i]);
            }
            double error = 0.0;
            for (std::size_t group = 0; group < groups.size(); ++group) {
                double value = 0.0, difference = 0.0;
                for (std::size_t i = groups[group][0]; i < groups[group][1]; ++i) {
                    double d = 0.0;
                    for (std::size_t j = 0; j < 7; ++j) d += e[j] * k[j][i];
                    difference = std::max(difference, std::abs(d) * delta_time);
                    value = std::max({value, std::abs(new_y[i]), std::abs(y[i])});
                }
                const double scale = absolute_tolerance + relative_tolerance * std::max(value, largest[group]);
                if (difference > 0.0) error = std::max(error, difference / scale);
            }
            double factor = std::isfinite(error) ? std::min(5.0, std::max(0.2, 0.9 * std::pow(std::max(error, 1.0e-10), -0.2))) : 0.1;
            bool is_accepted = error <= 1.0;
            if (std::isfinite(error)) {
                LocalVector displacement, velocity;
                for (const auto& r_connection : mConnections) {
                    GetRelativeMotion(r_connection, new_y, displacement, velocity);
                    const double scale = r_connection.pConnection->GetStateScale(std::sqrt(LocalDot(displacement, displacement)));
                    if (r_connection.Group > 0) largest[r_connection.Group] = std::max(largest[r_connection.Group], scale);
                    if (r_connection.pConnection->IsStepTooLarge(displacement, velocity, &new_y[0] + 2 * mSize + r_connection.FirstState)) {
                        is_accepted = false;
                        factor = std::min(factor, 0.25);
                    }
                }
            }
            if (!is_accepted) {
                ++mNumberOfRejectedSteps;
                is_end = false;
                step = factor * delta_time;
                KRATOS_ERROR_IF(step < 1.0e-14 * std::max(std::abs(time), stops.back() - stops.front())) << "The size of the step is too small in the time " << time << ". Use the integrator \"implicit\" or a larger tolerance" << std::endl;
                continue;
            }
            for (std::size_t group = 0; group < groups.size(); ++group) for (std::size_t i = groups[group][0]; i < groups[group][1]; ++i) largest[group] = std::max(largest[group], std::abs(new_y[i]));
            y = new_y;
            time = is_end ? stops[stop] : time + delta_time;
            // A short step at the end of an interval does not make the next ones smaller
            step = std::min(maximum_step, is_end ? std::max(step, factor * delta_time) : factor * delta_time);
            FinishStep(time, y);
            ++mNumberOfSteps;
            KRATOS_ERROR_IF(mNumberOfSteps > maximum_number_of_steps) << "More than " << maximum_number_of_steps << " steps in the time " << time << std::endl;
        }
        if (result < rTimes.size() && std::abs(rTimes[result] - stops[stop]) <= tolerance) SaveResults(result++, stops[stop], y);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void ModalTransientAnalysis::SolveImplicitly(
    const Vector& rTimes,
    Parameters Settings)
{
    const double maximum_step = Settings["time_step"].GetDouble();
    KRATOS_ERROR_IF(maximum_step <= 0.0) << "The integrator \"implicit\" needs \"time_step\"" << std::endl;
    const std::size_t maximum_number_of_steps = Settings["maximum_number_of_steps"].GetInt();
    const double gamma = 1.0 - std::sqrt(0.5);

    const auto stops = GetStops(rTimes);
    const double tolerance = 1.0e-12 * (std::abs(rTimes[0]) + std::abs(rTimes[rTimes.size() - 1]));
    const std::size_t size = 2 * mSize + mNumberOfStates;
    Vector y = ZeroVector(size), new_y(size), base(size), scales = ZeroVector(size), rates_1(size), rates_2(size);
    for (std::size_t i = 0; i < mSize; ++i) {
        y[i] = mInitialDisplacements[i];
        y[mSize + i] = mInitialVelocities[i];
    }

    FinishStep(stops[0], y);
    SaveResults(0, stops[0], y);
    std::size_t result = 1;
    for (std::size_t stop = 1; stop < stops.size(); ++stop) {
        double time = stops[stop - 1];
        const double first_step = (stops[stop] - time) / std::ceil((stops[stop] - time) / maximum_step * (1.0 - 1.0e-10));
        double step = first_step;
        bool is_end = false;
        while (!is_end) {
            const double left = stops[stop] - time;
            is_end = step >= left * (1.0 - 1.0e-8);
            const double delta_time = is_end ? left : step;

            // The tolerance of the small components is relative to the largest ones
            double largest_displacement = 0.0, largest_velocity = 0.0;
            CalculateRates(time, y, rates_1);
            for (std::size_t i = 0; i < mSize; ++i) {
                largest_velocity = std::max({largest_velocity, scales[mSize + i], std::abs(y[mSize + i]), std::abs(rates_1[mSize + i]) * delta_time});
                largest_displacement = std::max({largest_displacement, scales[i], std::abs(y[i])});
            }
            largest_displacement = std::max(largest_displacement, largest_velocity * delta_time);
            for (std::size_t i = 0; i < size; ++i) scales[i] = i < mSize ? largest_displacement : (i < 2 * mSize ? largest_velocity : std::max({scales[i], std::abs(y[i]), std::abs(rates_1[i]) * delta_time}));
            for (std::size_t i = 2 * mSize; i < size; ++i) scales[i] = std::max(scales[i], std::numeric_limits<double>::min());
            for (const auto& r_connection : mConnections) {
                // The elongations and the integrals start with zero
                const std::size_t first = 2 * mSize + r_connection.FirstState, number = r_connection.pConnection->NumberOfStates();
                for (std::size_t i = 0; i < number + NumberOfIntegrals; ++i) scales[first + i] = std::max(scales[first + i], largest_displacement);
            }

            new_y = y;
            bool is_converged = SolveImplicitStage(time + gamma * delta_time, gamma * delta_time, y, scales, new_y, rates_1);
            if (is_converged) {
                noalias(base) = y + (1.0 - gamma) * delta_time * rates_1;
                is_converged = SolveImplicitStage(time + delta_time, gamma * delta_time, base, scales, new_y, rates_2);
            }
            if (!is_converged) {
                ++mNumberOfRejectedSteps;
                is_end = false;
                step = 0.25 * delta_time;
                KRATOS_ERROR_IF(step < 1.0e-8 * first_step) << "The iterations do not converge in the time " << time << std::endl;
                continue;
            }
            y = new_y;
            time = is_end ? stops[stop] : time + delta_time;
            step = std::min(first_step, 2.0 * step);
            FinishStep(time, y);
            ++mNumberOfSteps;
            KRATOS_ERROR_IF(mNumberOfSteps > maximum_number_of_steps) << "More than " << maximum_number_of_steps << " steps in the time " << time << std::endl;
        }
        if (result < rTimes.size() && std::abs(rTimes[result] - stops[stop]) <= tolerance) SaveResults(result++, stops[stop], y);
    }
}

} // namespace Kratos
