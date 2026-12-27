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
 * @class BeamToBeamHermiteContactCondition
 * @ingroup ContactStructuralMechanicsApplication
 * @brief C1 Hermite centreline beam-to-beam frictionless penalty contact condition (Meier et al. 2016/2017).
 *
 * Reconstructs each beam segment's C1 centreline from nodal positions and nodal ROTATION vectors
 * (rotating the reference segment tangent t_0 via Rodrigues' formula R(theta)*t_0), solves the
 * nonlinear bilateral closest-point problem via 2x2 Newton, and assembles the exact 24-DOF residual
 * and tangent on [u_A, theta_A, u_B, theta_B, u_C, theta_C, u_D, theta_D].
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) BeamToBeamHermiteContactCondition
    : public Condition
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(BeamToBeamHermiteContactCondition);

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
    static constexpr SizeType kDofsPerNode = 6;
    static constexpr SizeType kMatrixSize = kNumNodes * kDofsPerNode; // 24

    BeamToBeamHermiteContactCondition() = default;

    BeamToBeamHermiteContactCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry);

    BeamToBeamHermiteContactCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties);

    BeamToBeamHermiteContactCondition(const BeamToBeamHermiteContactCondition& rOther) = default;

    ~BeamToBeamHermiteContactCondition() override = default;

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

    double CalculateContactPotential(const ProcessInfo& rCurrentProcessInfo) const;

    /// Evaluates the C1 Hermite curve r(xi) and tangent r'(xi) for a segment with nodal positions, rotations, and reference tangent.
    static void EvaluateHermiteCurve(
        const BeamContactKinematics::Vec3& rXA,
        const BeamContactKinematics::Vec3& rXB,
        const BeamContactKinematics::Vec3& rRotA,
        const BeamContactKinematics::Vec3& rRotB,
        const BeamContactKinematics::Vec3& rT0,
        const double L0,
        const double Xi,
        BeamContactKinematics::Vec3& rPos,
        BeamContactKinematics::Vec3& rDeriv1,
        BeamContactKinematics::Vec3& rDeriv2);

    /// Rodrigues rotation matrix R(theta) and left Jacobian T_L(theta) such that d(R*v) = (T_L*dtheta) x (R*v).
    static void ComputeRodriguesAndLeftJacobian(
        const BeamContactKinematics::Vec3& rTheta,
        BoundedMatrix<double, 3, 3>& rR,
        BoundedMatrix<double, 3, 3>& rTL);

    void SetRadii(const double Radius1, const double Radius2)
    {
        mRadius1 = Radius1;
        mRadius2 = Radius2;
        mHasExplicitRadii = true;
    }

    void SetPenaltyPoint(const double PenaltyPoint)
    {
        mPenaltyPoint = PenaltyPoint;
        mHasExplicitPenaltyPoint = true;
    }

    void SetRegularizationGap(const double RegularizationGap)
    {
        mRegularizationGap = RegularizationGap;
        mHasExplicitRegularizationGap = true;
    }

    std::string Info() const override
    {
        return "BeamToBeamHermiteContactCondition";
    }

    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info() << " #" << Id();
    }

private:
    double mRadius1 = 0.0;
    double mRadius2 = 0.0;
    bool mHasExplicitRadii = false;

    double mPenaltyPoint = 0.0;
    bool mHasExplicitPenaltyPoint = false;

    double mRegularizationGap = 0.0;
    bool mHasExplicitRegularizationGap = false;

    void ResolveRadii(double& rR1, double& rR2) const;
    double ResolvePenaltyPoint() const;
    double ResolveRegularizationGap(const double R1, const double R2) const;

    bool SolveHermiteClosestPoint(
        const std::array<BeamContactKinematics::Vec3, kNumNodes>& rX,
        const std::array<BeamContactKinematics::Vec3, kNumNodes>& rRot,
        const BeamContactKinematics::Vec3& rT01,
        const double L01,
        const BeamContactKinematics::Vec3& rT02,
        const double L02,
        double& rXi,
        double& rEta) const;

    bool EvaluateResidualVector(
        const std::array<BeamContactKinematics::Vec3, kNumNodes>& rX,
        const std::array<BeamContactKinematics::Vec3, kNumNodes>& rRot,
        const BeamContactKinematics::Vec3& rT01,
        const double L01,
        const BeamContactKinematics::Vec3& rT02,
        const double L02,
        const double R1,
        const double R2,
        const double PenaltyPoint,
        const double RegularizationGap,
        array_1d<double, kMatrixSize>& rRHS,
        double& rPotential) const;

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
