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
#include <array>
#include <cmath>
#include <numbers>

// Project includes
#include "utilities/math_utils.h"

// Application includes
#include "custom_constitutive/discrete/breathing_crack_component.h"
#include "custom_constitutive/discrete/discrete_law_utilities.h"

namespace Kratos
{

Parameters BreathingCrackComponent::GetDefaults()
{
    return Parameters(R"({"stiffness" : 0.0, "angular_stiffness" : [], "shaft_angle" : "0.0"})");
}

/***********************************************************************************/
/***********************************************************************************/

BreathingCrackComponent::BreathingCrackComponent(Parameters Settings)
    : mStiffness(DiscreteLawInternals::ReadPositive(Settings, "stiffness")),
      mShaftAngle(Settings["shaft_angle"].GetString())
{
    KRATOS_TRY

    const Parameters table = Settings["angular_stiffness"];
    const std::size_t size = table.size();
    KRATOS_ERROR_IF(size < 3) << "\"angular_stiffness\" needs at least three pairs [angle in degrees, value]." << std::endl;
    for (std::size_t i = 0; i < size; ++i) {
        const Vector pair = table[i].GetVector();
        KRATOS_ERROR_IF(pair.size() != 2) << "\"angular_stiffness\" needs pairs [angle in degrees, value]." << std::endl;
        KRATOS_ERROR_IF_NOT(pair[1] > 0.0) << "The values of \"angular_stiffness\" must be positive." << std::endl;
        mAngles.push_back(pair[0] * std::numbers::pi / 180.0);
        mValues.push_back(pair[1]);
        KRATOS_ERROR_IF(i > 0 && mAngles[i] <= mAngles[i - 1]) << "The angles of \"angular_stiffness\" must be sorted." << std::endl;
    }
    const double turn = 2.0 * std::numbers::pi;
    // The point of 360 degrees can be in the table
    if (std::abs(mAngles.back() - mAngles.front() - turn) < 1.0e-9) {
        KRATOS_ERROR_IF(std::abs(mValues.back() - mValues.front()) > 1.0e-9 * mValues.front()) << "The first and the last values of \"angular_stiffness\" are for the same angle, and they are different." << std::endl;
        mAngles.back() = mAngles.front() + turn;
        mValues.back() = mValues.front();
    } else {
        KRATOS_ERROR_IF(mAngles.back() - mAngles.front() > turn) << "The angles of \"angular_stiffness\" must be in one turn." << std::endl;
        mAngles.push_back(mAngles.front() + turn);
        mValues.push_back(mValues.front());
    }

    // Second derivatives of the periodic spline
    const std::size_t intervals = mAngles.size() - 1;
    KRATOS_ERROR_IF(intervals < 3) << "\"angular_stiffness\" needs at least three different angles." << std::endl;
    Matrix system = ZeroMatrix(intervals, intervals);
    Vector right_side(intervals), curvatures(intervals);
    for (std::size_t i = 0; i < intervals; ++i) {
        const std::size_t previous = (i + intervals - 1) % intervals, next = (i + 1) % intervals;
        const double h_previous = mAngles[previous + 1] - mAngles[previous], h = mAngles[i + 1] - mAngles[i];
        system(i, previous) += h_previous / 6.0;
        system(i, i) += (h_previous + h) / 3.0;
        system(i, next) += h / 6.0;
        right_side[i] = (mValues[i + 1] - mValues[i]) / h - (mValues[previous + 1] - mValues[previous]) / h_previous;
    }
    MathUtils<double>::Solve(system, curvatures, right_side);
    mCurvatures.assign(curvatures.begin(), curvatures.end());
    mCurvatures.push_back(mCurvatures.front());

    for (int degrees = 0; degrees < 360; ++degrees) {
        const auto [k, slope, curvature] = CalculateStiffness(degrees * std::numbers::pi / 180.0);
        if (k <= 0.0 || k * (k + 0.5 * curvature) <= 0.25 * slope * slope) {
            KRATOS_WARNING("BreathingCrackComponent") << "The energy is not convex around " << degrees << " degrees, so the solution may not be unique. Smooth the values of \"angular_stiffness\"." << std::endl;
            break;
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

BreathingCrackComponent::BreathingCrackComponent(const BreathingCrackComponent& rOther)
    : DiscreteComponent(rOther),
      mStiffness(rOther.mStiffness),
      mAngles(rOther.mAngles),
      mValues(rOther.mValues),
      mCurvatures(rOther.mCurvatures),
      mShaftAngle(rOther.mShaftAngle)
{
}

/***********************************************************************************/
/***********************************************************************************/

std::array<double, 3> BreathingCrackComponent::CalculateStiffness(double Angle) const
{
    const double turn = 2.0 * std::numbers::pi;
    Angle -= turn * std::floor((Angle - mAngles.front()) / turn);
    std::size_t i = std::upper_bound(mAngles.begin(), mAngles.end(), Angle) - mAngles.begin();
    i = std::min(std::max<std::size_t>(i, 1), mAngles.size() - 1) - 1;
    const double h = mAngles[i + 1] - mAngles[i], a = (mAngles[i + 1] - Angle) / h, b = 1.0 - a;
    return {
        a * mValues[i] + b * mValues[i + 1] + ((a * a * a - a) * mCurvatures[i] + (b * b * b - b) * mCurvatures[i + 1]) * h * h / 6.0,
        (mValues[i + 1] - mValues[i]) / h + ((3.0 * b * b - 1.0) * mCurvatures[i + 1] - (3.0 * a * a - 1.0) * mCurvatures[i]) * h / 6.0,
        a * mCurvatures[i] + b * mCurvatures[i + 1]};
}

/***********************************************************************************/
/***********************************************************************************/

void BreathingCrackComponent::AddResponse(ConstitutiveLaw::Parameters& rValues, const Input& rInput, Response& rResponse, const bool Finalize)
{
    const double y = rInput.Displacement[4], z = rInput.Displacement[5];
    const double norm = std::hypot(y, z);
    if (norm == 0.0) {
        // Without rotation there is no direction. Any positive stiffness starts the iterations
        double mean = 0.0;
        for (std::size_t i = 0; i + 1 < mAngles.size(); ++i) mean += 0.5 * (mValues[i] + mValues[i + 1]) * (mAngles[i + 1] - mAngles[i]);
        for (int i = 4; i < 6; ++i) rResponse.Stiffness(i, i) += mStiffness * mean / (2.0 * std::numbers::pi);
        return;
    }

    // The matrices are in the direction of the rotation (r) and the normal one (n), so the angle of the shaft is only in k
    const double shaft_angle = mShaftAngle.CallFunction(0.0, 0.0, 0.0, rValues.GetProcessInfo()[TIME]);
    const auto [k, slope, curvature] = CalculateStiffness(std::atan2(z, y) - shaft_angle);
    const double c = y / norm, s = z / norm;
    const double radial = mStiffness * k * norm, normal = 0.5 * mStiffness * slope * norm;
    rResponse.Force[4] += radial * c - normal * s;
    rResponse.Force[5] += radial * s + normal * c;
    const double rr = mStiffness * k, rn = 0.5 * mStiffness * slope, nn = mStiffness * (k + 0.5 * curvature);
    rResponse.Stiffness(4, 4) += rr * c * c - 2.0 * rn * c * s + nn * s * s;
    rResponse.Stiffness(4, 5) += (rr - nn) * c * s + rn * (c * c - s * s);
    rResponse.Stiffness(5, 4) += (rr - nn) * c * s + rn * (c * c - s * s);
    rResponse.Stiffness(5, 5) += rr * s * s + 2.0 * rn * c * s + nn * c * c;
}

} // namespace Kratos
