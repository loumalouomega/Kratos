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


#pragma once

// System includes
#include <array>
#include <functional>
#include <memory>
#include <vector>

// Project includes
#include "includes/define.h"
#include "includes/kratos_parameters.h"
#include "includes/ublas_interface.h"

namespace Kratos
{

/**
 * @class ModalTransientAnalysis
 * @ingroup StructuralMechanicsApplication
 * @brief Transient response in generalised coordinates, with local nonlinear forces between points of the structure or between one point and an obstacle
 * @details For each mode, m q'' + c q' + k q = sum_j p_j g_j(t) + sum_l L_l^T F_l, where the loads p_j have functions of time g_j that are linear between the values of a table, and L_l gives the relative displacement
 * of the connection l, in its local axes, from the generalised coordinates. The integrators are:
 *  - "exact" (without connections): the matrix exponential of each mode, which is exact for loads that are linear between two times.
 *  - "runge_kutta": the explicit pair 5(4) of Dormand and Prince, with a size of the step that depends on the error.
 *  - "implicit": the method of Alexander of second order, which is L-stable, with a given size of the step. For connections so stiff that the explicit steps are too small.
 *
 * The connections, whose first local axis is the normal of the plane or the axis of the spring, or the third one the axis of the circle, have the force
 *  - "shock": normal force <k_n d + c_n d'>+ with the penetration d in a plane or a circular hole, and friction with a spring and a damper that stick until mu_s F_n. During the sliding the force is mu_d F_n.
 *  - "damper": C |v|^a sign(v). With a < 1 the slope is infinite for v = 0, so the explicit steps need "linear_velocity", under which the force is linear
 *  - "zener": a spring, in parallel with a spring and a damper in series
 *
 * J.R. Dormand, P.J. Prince, A family of embedded Runge-Kutta formulae, J. Comput. Appl. Math. 6, 1980.
 * R. Alexander, Diagonally implicit Runge-Kutta methods for stiff O.D.E.'s, SIAM J. Numer. Anal. 14, 1977.
 * P.A. Cundall, O.D.L. Strack, A discrete numerical model for granular assemblies, Geotechnique 29, 1979 (friction).
 * J.F. Archard, Contact and rubbing of flat surfaces, J. Appl. Phys. 24, 1953 (wear).
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) ModalTransientAnalysis
{
public:
    ///@name Type Definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION(ModalTransientAnalysis);

    using LocalVector = std::array<double, 3>;

    /// The force of a connection. It is the one on the structure, with the direction of the relative displacement
    class Connection
    {
    public:
        virtual ~Connection() = default;

        /// Number of internal variables with an effect on the force
        virtual std::size_t NumberOfStates() const = 0;

        /// The force, the rates of the states, and the normal force and the power of the friction for the results
        virtual void Calculate(const LocalVector& rDisplacement, const LocalVector& rVelocity, const double* pStates, LocalVector& rForce, double* pRates, double& rNormalForce, double& rFrictionPower) const = 0;

        /// After each step, for the changes of the states that are not in their rates
        virtual void FinishStep(const LocalVector& rDisplacement, const LocalVector& rVelocity, double* pStates) {}

        /// A value of the states that is not small, for the tolerance, from the size of the relative displacement
        virtual double GetStateScale(const double Displacement) const { return 0.0; }

        /// For the explicit steps: the sliding finishes inside of the step, and the force did not change. The estimation of the error does not see it
        virtual bool IsStepTooLarge(const LocalVector& rDisplacement, const LocalVector& rVelocity, const double* pStates) const { return false; }

        virtual void Reset(const bool IsExplicit) {}
    };

    ///@}
    ///@name Life Cycle
    ///@{

    /// The masses, the stiffnesses and the dampings c of the modes
    ModalTransientAnalysis(const Vector& rMasses, const Vector& rStiffnesses, const Vector& rDampings);

    ///@}
    ///@name Operations
    ///@{

    /// A load with the shape of its generalised forces and the table of its values, which are constant outside of it
    void AddLoad(const Vector& rGeneralisedForces, const Vector& rTimes, const Vector& rValues);

    /**
     * @brief Adds a connection
     * @param rRelativeModes A row for each local axis with the relative displacement of each mode
     * @return Its index
     */
    std::size_t AddConnection(const Matrix& rRelativeModes, Parameters Settings);

    void SetInitialConditions(const Vector& rDisplacements, const Vector& rVelocities);

    /// Calculates the results in the given times, which start with the initial one
    void Solve(const Vector& rTimes, Parameters Settings);

    ///@}
    ///@name Access
    ///@{

    /// The results have a row for each time
    const Matrix& GetDisplacements() const { return mDisplacements; }

    const Matrix& GetVelocities() const { return mVelocities; }

    const Matrix& GetAccelerations() const { return mAccelerations; }

    const Matrix& GetConnectionForces(const std::size_t Index) const { return mConnections.at(Index).Forces; }

    const Matrix& GetConnectionDisplacements(const std::size_t Index) const { return mConnections.at(Index).Displacements; }

    /// The impulse of the normal force and the work of the friction, from the start
    const Matrix& GetConnectionIntegrals(const std::size_t Index) const { return mConnections.at(Index).Integrals; }

    /// The contacts of a shock: start, duration, impulse, largest normal force and work of the friction
    Matrix GetConnectionEvents(const std::size_t Index) const;

    std::size_t GetNumberOfSteps() const { return mNumberOfSteps; }

    std::size_t GetNumberOfRejectedSteps() const { return mNumberOfRejectedSteps; }

    ///@}

private:
    struct Load
    {
        Vector GeneralisedForces;
        std::vector<double> Times, Values;

        double GetValue(const double Time) const;
    };

    struct ConnectionData
    {
        std::shared_ptr<Connection> pConnection;
        Matrix RelativeModes;
        std::size_t FirstState, Group = 0;
        double RestTime;
        Matrix Forces, Displacements, Integrals;
        std::vector<std::array<double, 5>> Events; /// Start, end, impulse, largest force and work
        double ImpulseAtStart, WorkAtStart;
        bool IsInContact;
    };

    std::size_t mSize;
    Vector mMasses, mStiffnesses, mDampings, mInitialDisplacements, mInitialVelocities;
    std::vector<Load> mLoads;
    std::vector<ConnectionData> mConnections;
    std::size_t mNumberOfStates = 0; /// Of all the connections, with the impulse and the work of each one
    Matrix mDisplacements, mVelocities, mAccelerations;
    std::size_t mNumberOfSteps = 0, mNumberOfRejectedSteps = 0;

    /// The unknowns are the displacements, the velocities and the states
    void GetRelativeMotion(const ConnectionData& rConnection, const Vector& rY, LocalVector& rDisplacement, LocalVector& rVelocity) const;

    void CalculateRates(const double Time, const Vector& rY, Vector& rRates) const;

    void CalculateJacobian(const Vector& rY, Matrix& rJacobian) const;

    /// Solves Y = base + Factor f(Time, Y)
    bool SolveImplicitStage(const double Time, const double Factor, const Vector& rBase, const Vector& rScales, Vector& rY, Vector& rRates) const;

    void FinishStep(const double Time, Vector& rY);

    void SaveResults(const std::size_t Index, const double Time, const Vector& rY);

    void SolveExactly(const Vector& rTimes);

    void SolveWithRungeKutta(const Vector& rTimes, Parameters Settings);

    void SolveImplicitly(const Vector& rTimes, Parameters Settings);

    /// The times of the results and the ones of the tables of the loads
    std::vector<double> GetStops(const Vector& rTimes) const;

}; // Class ModalTransientAnalysis

} // namespace Kratos
