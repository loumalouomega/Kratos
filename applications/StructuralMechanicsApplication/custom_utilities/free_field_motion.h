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
#include <vector>

// Project includes
#include "containers/array_1d.h"
#include "includes/define.h"
#include "includes/ublas_interface.h"

namespace Kratos
{

/**
 * @class FreeFieldMotion
 * @ingroup StructuralMechanicsApplication
 * @brief Motion of the ground without the structure, in any point and instant. It is the input of the absorbing boundaries and of the reduction of the domain
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) FreeFieldMotion
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(FreeFieldMotion);

    using Array3 = array_1d<double, 3>;

    struct Values
    {
        Array3 Displacement = ZeroVector(3);
        Array3 Velocity = ZeroVector(3);
        Array3 Acceleration = ZeroVector(3);
        BoundedMatrix<double, 3, 3> Gradient = ZeroMatrix(3, 3); /// (i, j): derivative of the component i of the displacement along the axis j
    };

    virtual ~FreeFieldMotion() = default;

    virtual Values Calculate(const Array3& rPoint, const double Time) const = 0;
};

/**
 * @class PlaneWavesMotion
 * @ingroup StructuralMechanicsApplication
 * @brief Sum of plane waves with the same signal, u = sum p_k f(t - t_0 - s_k . (x - x_0)), with the polarisations p_k and the slownesses s_k (direction divided by the velocity)
 * @details f comes from its second derivative in regular instants, which is linear between them. Before the first one it is zero, and after the last one the velocity is constant.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) PlaneWavesMotion
    : public FreeFieldMotion
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(PlaneWavesMotion);

    /// The waves are the rows of the matrices
    PlaneWavesMotion(
        const Matrix& rPolarizations,
        const Matrix& rSlownesses,
        const Array3& rOrigin,
        const double TimeStep,
        const Vector& rAcceleration,
        const double StartTime = 0.0);

    Values Calculate(const Array3& rPoint, const double Time) const override;

private:
    std::vector<Array3> mPolarizations, mSlownesses;
    Array3 mOrigin;
    double mTimeStep, mStartTime;
    Vector mAcceleration, mVelocity, mDisplacement;
};

/**
 * @class LayeredColumnMotion
 * @ingroup StructuralMechanicsApplication
 * @brief Motion that only depends on one coordinate, given in some levels and in regular instants
 * @details The displacement is linear between the levels, like in the elements with two nodes. In time, the displacement and the velocity are cubic between two instants, and the acceleration is linear. Out of the levels
 * the motion is the one of the last one. Before the first instant there is no motion, and it is an error to ask for it after the last one.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) LayeredColumnMotion
    : public FreeFieldMotion
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(LayeredColumnMotion);

    /**
     * @param Axis The coordinate of the levels, which are in ascending order
     * @param rDisplacements Each row is an instant, with the three components of the first level, the ones of the second...
     */
    LayeredColumnMotion(
        const int Axis,
        const Vector& rLevels,
        const double TimeStep,
        const Matrix& rDisplacements,
        const Matrix& rVelocities,
        const Matrix& rAccelerations);

    Values Calculate(const Array3& rPoint, const double Time) const override;

private:
    int mAxis;
    Vector mLevels;
    double mTimeStep;
    Matrix mDisplacements, mVelocities, mAccelerations;
};

} // namespace Kratos
