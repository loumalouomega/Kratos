// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ /
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Antigravity
//

#pragma once

// System includes
#include <array>

// External includes

// Project includes
#include "includes/condition.h"
#include "includes/serializer.h"
#include "custom_utilities/beam_contact/beam_contact_kinematics.h"

namespace Kratos
{

/**
 * @class BeamToBeamFrictionalContactCondition
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Frictional penalty-regularised Coulomb point-to-point contact condition between two 3D 2-node beam segments (AB and CD).
 *
 * Implements Zavarise & Wriggers (2000) penalty-regularised Coulomb friction with radial return mapping
 * and surface-offset contact moments m_1 = (-R_1 n) x t_T, m_2 = (+R_2 n) x (-t_T) = (-R_2 n) x t_T
 * acting on nodal ROTATION DOFs.
 *
 * Uses a flat 4-node geometry [A, B, C, D] with 24 DOFs: [u_A, theta_A, u_B, theta_B, u_C, theta_C, u_D, theta_D].
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) BeamToBeamFrictionalContactCondition
    : public Condition
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(BeamToBeamFrictionalContactCondition);

    using BaseType = Condition;
    using IndexType = std::size_t;
    using SizeType = std::size_t;
    using NodeType = Node;
    using GeometryType = Geometry<NodeType>;
    using NodesArrayType = GeometryType::PointsArrayType;
    using PropertiesType = Properties;
    using VectorType = Vector;
    using MatrixType = Matrix;
    using EquationIdVectorType = Condition::EquationIdVectorType;
    using DofsVectorType = Condition::DofsVectorType;

    static constexpr SizeType kNumNodes = 4;
    static constexpr SizeType kDofsPerNode = 6; // DISPLACEMENT (3) + ROTATION (3)
    static constexpr SizeType kMatrixSize = kNumNodes * kDofsPerNode; // 24

    BeamToBeamFrictionalContactCondition() = default;

    BeamToBeamFrictionalContactCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry);

    BeamToBeamFrictionalContactCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties);

    BeamToBeamFrictionalContactCondition(const BeamToBeamFrictionalContactCondition& rOther) = default;

    ~BeamToBeamFrictionalContactCondition() override = default;

    Condition::Pointer Create(
        IndexType NewId,
        NodesArrayType const& rThisNodes,
        PropertiesType::Pointer pProperties) const override;

    Condition::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeom,
        PropertiesType::Pointer pProperties) const override;

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(
        DofsVectorType& rElementalDofList,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLocalSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(
        MatrixType& rLeftHandSideMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRightHandSide(
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    // Configuration setters/getters
    void SetRadii(const double Radius1, const double Radius2)
    {
        mRadius1 = Radius1;
        mRadius2 = Radius2;
        mHasExplicitRadii = true;
    }

    void SetPenaltyNormal(const double PenaltyNormal)
    {
        mPenaltyNormal = PenaltyNormal;
        mHasExplicitPenaltyNormal = true;
    }

    void SetPenaltyTangent(const double PenaltyTangent)
    {
        mPenaltyTangent = PenaltyTangent;
        mHasExplicitPenaltyTangent = true;
    }

    void SetFrictionCoefficient(const double Mu)
    {
        mFrictionCoefficient = Mu;
    }

    void SetRegularizationGap(const double RegularizationGap)
    {
        mRegularizationGap = RegularizationGap;
        mHasExplicitRegularizationGap = true;
    }

    void SetParallelTolerance(const double ParallelTol)
    {
        mParallelTol = ParallelTol;
    }

    /// Explicitly sets the reference (converged previous-step) kinematics and tangential traction (for unit tests).
    void SetPreviousState(
        const std::array<BeamContactKinematics::Vec3, kNumNodes>& rOldX,
        const std::array<BeamContactKinematics::Vec3, kNumNodes>& rOldRot,
        const BeamContactKinematics::Vec3& rOldTangentialForce)
    {
        mOldX = rOldX;
        mOldRot = rOldRot;
        mOldTangentialForce = rOldTangentialForce;
        mHasPreviousState = true;
    }

    bool IsSlipping() const { return mLastIsSlipping; }
    const BeamContactKinematics::Vec3& GetLastTangentialForce() const { return mLastTangentialForce; }

    std::string Info() const override
    {
        return "BeamToBeamFrictionalContactCondition";
    }

    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info() << " #" << Id();
    }

private:
    double mRadius1 = 0.0;
    double mRadius2 = 0.0;
    bool mHasExplicitRadii = false;

    double mPenaltyNormal = 0.0;
    bool mHasExplicitPenaltyNormal = false;

    double mPenaltyTangent = 0.0;
    bool mHasExplicitPenaltyTangent = false;

    double mFrictionCoefficient = 0.0;

    double mRegularizationGap = 0.0;
    bool mHasExplicitRegularizationGap = false;

    double mParallelTol = 1.0e-12;

    // Converged previous-step state for incremental Coulomb return mapping
    std::array<BeamContactKinematics::Vec3, kNumNodes> mOldX = {};
    std::array<BeamContactKinematics::Vec3, kNumNodes> mOldRot = {};
    BeamContactKinematics::Vec3 mOldTangentialForce = ZeroVector(3);
    bool mHasPreviousState = false;

    mutable bool mLastIsSlipping = false;
    mutable BeamContactKinematics::Vec3 mLastTangentialForce = ZeroVector(3);

    void ResolveRadii(double& rR1, double& rR2) const;
    double ResolvePenaltyNormal() const;
    double ResolveRegularizationGap(const double R1, const double R2) const;

    void GetCurrentState(
        std::array<BeamContactKinematics::Vec3, kNumNodes>& rX,
        std::array<BeamContactKinematics::Vec3, kNumNodes>& rRot) const;

    void GetPreviousStateOrDefault(
        std::array<BeamContactKinematics::Vec3, kNumNodes>& rOldX,
        std::array<BeamContactKinematics::Vec3, kNumNodes>& rOldRot,
        BeamContactKinematics::Vec3& rOldT) const;

    void CalculateConditionSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        const bool ComputeLHS,
        const bool ComputeRHS) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
