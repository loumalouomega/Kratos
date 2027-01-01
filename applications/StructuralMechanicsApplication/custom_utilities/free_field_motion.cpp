//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//


// System includes
#include <algorithm>
#include <cmath>

// Application includes
#include "custom_utilities/free_field_motion.h"

namespace Kratos
{

PlaneWavesMotion::PlaneWavesMotion(
    const Matrix& rPolarizations,
    const Matrix& rSlownesses,
    const Array3& rOrigin,
    const double TimeStep,
    const Vector& rAcceleration,
    const double StartTime)
    : mOrigin(rOrigin),
      mTimeStep(TimeStep),
      mStartTime(StartTime),
      mAcceleration(rAcceleration),
      mVelocity(ZeroVector(rAcceleration.size())),
      mDisplacement(ZeroVector(rAcceleration.size()))
{
    KRATOS_ERROR_IF(rPolarizations.size1() != rSlownesses.size1() || rPolarizations.size2() != 3 || rSlownesses.size2() != 3) << "Each wave needs the three components of its polarisation and of its slowness." << std::endl;
    KRATOS_ERROR_IF(TimeStep <= 0.0 || rAcceleration.size() < 2) << "The signal needs a positive time step and two values at least." << std::endl;
    for (std::size_t k = 0; k < rPolarizations.size1(); ++k) {
        mPolarizations.push_back(row(rPolarizations, k));
        mSlownesses.push_back(row(rSlownesses, k));
    }
    for (std::size_t i = 1; i < mAcceleration.size(); ++i) {
        mVelocity[i] = mVelocity[i - 1] + 0.5 * mTimeStep * (mAcceleration[i - 1] + mAcceleration[i]);
        mDisplacement[i] = mDisplacement[i - 1] + mTimeStep * mVelocity[i - 1] + mTimeStep * mTimeStep * (2.0 * mAcceleration[i - 1] + mAcceleration[i]) / 6.0;
    }
}

/***********************************************************************************/
/***********************************************************************************/

FreeFieldMotion::Values PlaneWavesMotion::Calculate(const Array3& rPoint, const double Time) const
{
    Values values;
    const Array3 position = rPoint - mOrigin;
    const std::size_t last = mAcceleration.size() - 1;
    for (std::size_t k = 0; k < mPolarizations.size(); ++k) {
        const double t = Time - mStartTime - inner_prod(mSlownesses[k], position);
        if (t <= 0.0) continue;
        double acceleration = 0.0, velocity = mVelocity[last], displacement;
        if (t >= last * mTimeStep) {
            displacement = mDisplacement[last] + velocity * (t - last * mTimeStep);
        } else {
            const std::size_t i = std::min(static_cast<std::size_t>(t / mTimeStep), last - 1);
            const double s = t - i * mTimeStep, slope = (mAcceleration[i + 1] - mAcceleration[i]) / mTimeStep;
            acceleration = mAcceleration[i] + slope * s;
            velocity = mVelocity[i] + s * (mAcceleration[i] + 0.5 * slope * s);
            displacement = mDisplacement[i] + s * (mVelocity[i] + s * (0.5 * mAcceleration[i] + slope * s / 6.0));
        }
        noalias(values.Displacement) += displacement * mPolarizations[k];
        noalias(values.Velocity) += velocity * mPolarizations[k];
        noalias(values.Acceleration) += acceleration * mPolarizations[k];
        noalias(values.Gradient) -= velocity * outer_prod(mPolarizations[k], mSlownesses[k]);
    }
    return values;
}

/***********************************************************************************/
/***********************************************************************************/

LayeredColumnMotion::LayeredColumnMotion(
    const int Axis,
    const Vector& rLevels,
    const double TimeStep,
    const Matrix& rDisplacements,
    const Matrix& rVelocities,
    const Matrix& rAccelerations)
    : mAxis(Axis),
      mLevels(rLevels),
      mTimeStep(TimeStep),
      mDisplacements(rDisplacements),
      mVelocities(rVelocities),
      mAccelerations(rAccelerations)
{
    KRATOS_ERROR_IF(Axis < 0 || Axis > 2) << "The axis must be 0, 1 or 2, and not " << Axis << "." << std::endl;
    KRATOS_ERROR_IF(TimeStep <= 0.0) << "The time step must be positive." << std::endl;
    KRATOS_ERROR_IF(rLevels.size() < 2) << "The column needs two levels at least." << std::endl;
    for (std::size_t i = 1; i < rLevels.size(); ++i) KRATOS_ERROR_IF(rLevels[i] <= rLevels[i - 1]) << "The levels of the column must be in ascending order." << std::endl;
    for (const auto* p_matrix : {&rDisplacements, &rVelocities, &rAccelerations}) {
        KRATOS_ERROR_IF(p_matrix->size1() < 2 || p_matrix->size1() != rDisplacements.size1() || p_matrix->size2() != 3 * rLevels.size())
            << "The displacements, the velocities and the accelerations need the same number of instants (two at least), and three values for each level." << std::endl;
    }
}

/***********************************************************************************/
/***********************************************************************************/

FreeFieldMotion::Values LayeredColumnMotion::Calculate(const Array3& rPoint, const double Time) const
{
    Values values;
    if (Time <= 0.0) return values;
    const std::size_t last = mDisplacements.size1() - 1;
    const double position = Time / mTimeStep;
    KRATOS_ERROR_IF(position > last + 1.0e-6) << "The motion of the column ends at " << last * mTimeStep << ", and it has been asked for at " << Time << "." << std::endl;
    const std::size_t n = std::min(static_cast<std::size_t>(position), last - 1);
    const double s = std::min(position - n, 1.0);

    const double level = rPoint[mAxis];
    const std::size_t upper = std::clamp<std::size_t>(std::upper_bound(mLevels.begin(), mLevels.end(), level) - mLevels.begin(), 1, mLevels.size() - 1);
    const double thickness = mLevels[upper] - mLevels[upper - 1];
    const double z = std::clamp((level - mLevels[upper - 1]) / thickness, 0.0, 1.0);

    // Hermite functions
    const double h0 = (1.0 + 2.0 * s) * (1.0 - s) * (1.0 - s), h1 = s * s * (3.0 - 2.0 * s);
    const double d0 = mTimeStep * s * (1.0 - s) * (1.0 - s), d1 = -mTimeStep * s * s * (1.0 - s);
    for (std::size_t i = 0; i < 3; ++i) {
        double displacements[2];
        for (std::size_t k = 0; k < 2; ++k) {
            const std::size_t column = 3 * (upper - 1 + k) + i;
            const double weight = k == 0 ? 1.0 - z : z;
            displacements[k] = h0 * mDisplacements(n, column) + h1 * mDisplacements(n + 1, column) + d0 * mVelocities(n, column) + d1 * mVelocities(n + 1, column);
            values.Displacement[i] += weight * displacements[k];
            values.Velocity[i] += weight * (h0 * mVelocities(n, column) + h1 * mVelocities(n + 1, column) + d0 * mAccelerations(n, column) + d1 * mAccelerations(n + 1, column));
            values.Acceleration[i] += weight * ((1.0 - s) * mAccelerations(n, column) + s * mAccelerations(n + 1, column));
        }
        values.Gradient(i, mAxis) = (displacements[1] - displacements[0]) / thickness;
    }
    return values;
}

} // namespace Kratos
