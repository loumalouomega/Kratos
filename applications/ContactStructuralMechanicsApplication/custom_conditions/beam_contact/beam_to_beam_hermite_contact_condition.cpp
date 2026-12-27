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

// System includes
#include <algorithm>
#include <cmath>

// External includes

// Project includes
#include "includes/checks.h"
#include "includes/variables.h"
#include "utilities/math_utils.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_conditions/beam_contact/beam_to_beam_hermite_contact_condition.h"

namespace Kratos
{

namespace
{
using Vec3 = BeamContactKinematics::Vec3;

inline Vec3 Cross3(const Vec3& rU, const Vec3& rV)
{
    Vec3 c;
    c[0] = rU[1] * rV[2] - rU[2] * rV[1];
    c[1] = rU[2] * rV[0] - rU[0] * rV[2];
    c[2] = rU[0] * rV[1] - rU[1] * rV[0];
    return c;
}

inline BoundedMatrix<double, 3, 3> Skew3(const Vec3& rV)
{
    BoundedMatrix<double, 3, 3> s = ZeroMatrix(3, 3);
    s(0, 1) = -rV[2];
    s(0, 2) =  rV[1];
    s(1, 0) =  rV[2];
    s(1, 2) = -rV[0];
    s(2, 0) = -rV[1];
    s(2, 1) =  rV[0];
    return s;
}
} // anonymous namespace

BeamToBeamHermiteContactCondition::BeamToBeamHermiteContactCondition(
    IndexType NewId,
    GeometryType::Pointer pGeometry)
    : Condition(NewId, pGeometry)
{
}

BeamToBeamHermiteContactCondition::BeamToBeamHermiteContactCondition(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties)
    : Condition(NewId, pGeometry, pProperties)
{
}

Condition::Pointer BeamToBeamHermiteContactCondition::Create(
    IndexType NewId,
    NodesArrayType const& rThisNodes,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<BeamToBeamHermiteContactCondition>(
        NewId, GetGeometry().Create(rThisNodes), pProperties);
}

Condition::Pointer BeamToBeamHermiteContactCondition::Create(
    IndexType NewId,
    GeometryType::Pointer pGeom,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<BeamToBeamHermiteContactCondition>(
        NewId, pGeom, pProperties);
}

void BeamToBeamHermiteContactCondition::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
    if (rResult.size() != kMatrixSize) {
        rResult.resize(kMatrixSize, false);
    }

    const auto& r_geom = GetGeometry();
    for (SizeType i = 0; i < kNumNodes; ++i) {
        const SizeType base = i * kDofsPerNode;
        rResult[base + 0] = r_geom[i].GetDof(DISPLACEMENT_X).EquationId();
        rResult[base + 1] = r_geom[i].GetDof(DISPLACEMENT_Y).EquationId();
        rResult[base + 2] = r_geom[i].GetDof(DISPLACEMENT_Z).EquationId();
        rResult[base + 3] = r_geom[i].GetDof(ROTATION_X).EquationId();
        rResult[base + 4] = r_geom[i].GetDof(ROTATION_Y).EquationId();
        rResult[base + 5] = r_geom[i].GetDof(ROTATION_Z).EquationId();
    }
}

void BeamToBeamHermiteContactCondition::GetDofList(
    DofsVectorType& rElementalDofList,
    const ProcessInfo& rCurrentProcessInfo) const
{
    if (rElementalDofList.size() != kMatrixSize) {
        rElementalDofList.resize(kMatrixSize);
    }

    const auto& r_geom = GetGeometry();
    for (SizeType i = 0; i < kNumNodes; ++i) {
        const SizeType base = i * kDofsPerNode;
        rElementalDofList[base + 0] = r_geom[i].pGetDof(DISPLACEMENT_X);
        rElementalDofList[base + 1] = r_geom[i].pGetDof(DISPLACEMENT_Y);
        rElementalDofList[base + 2] = r_geom[i].pGetDof(DISPLACEMENT_Z);
        rElementalDofList[base + 3] = r_geom[i].pGetDof(ROTATION_X);
        rElementalDofList[base + 4] = r_geom[i].pGetDof(ROTATION_Y);
        rElementalDofList[base + 5] = r_geom[i].pGetDof(ROTATION_Z);
    }
}

void BeamToBeamHermiteContactCondition::ComputeRodriguesAndLeftJacobian(
    const Vec3& rTheta,
    BoundedMatrix<double, 3, 3>& rR,
    BoundedMatrix<double, 3, 3>& rTL)
{
    const double th2 = inner_prod(rTheta, rTheta);
    const double th = std::sqrt(th2);
    const BoundedMatrix<double, 3, 3> S = Skew3(rTheta);
    const BoundedMatrix<double, 3, 3> S2 = prod(S, S);

    double c1, c2, c3;
    if (th < 1.0e-6) {
        c1 = 1.0 - th2 / 6.0 + (th2 * th2) / 120.0;
        c2 = 0.5 - th2 / 24.0 + (th2 * th2) / 720.0;
        c3 = (1.0 / 6.0) - th2 / 120.0 + (th2 * th2) / 5040.0;
    } else {
        const double sin_th = std::sin(th);
        const double cos_th = std::cos(th);
        c1 = sin_th / th;
        c2 = (1.0 - cos_th) / th2;
        c3 = (th - sin_th) / (th2 * th);
    }

    noalias(rR) = IdentityMatrix(3) + c1 * S + c2 * S2;
    noalias(rTL) = IdentityMatrix(3) + c2 * S + c3 * S2;
}

void BeamToBeamHermiteContactCondition::EvaluateHermiteCurve(
    const Vec3& rXA,
    const Vec3& rXB,
    const Vec3& rRotA,
    const Vec3& rRotB,
    const Vec3& rT0,
    const double L0,
    const double Xi,
    Vec3& rPos,
    Vec3& rDeriv1,
    Vec3& rDeriv2)
{
    BoundedMatrix<double, 3, 3> R_A, TL_A, R_B, TL_B;
    ComputeRodriguesAndLeftJacobian(rRotA, R_A, TL_A);
    ComputeRodriguesAndLeftJacobian(rRotB, R_B, TL_B);

    const Vec3 tA = prod(R_A, rT0);
    const Vec3 tB = prod(R_B, rT0);

    const double xi2 = Xi * Xi;
    const double xi3 = xi2 * Xi;

    const double h00 = 2.0 * xi3 - 3.0 * xi2 + 1.0;
    const double h10 = xi3 - 2.0 * xi2 + Xi;
    const double h01 = -2.0 * xi3 + 3.0 * xi2;
    const double h11 = xi3 - xi2;

    const double hp00 = 6.0 * xi2 - 6.0 * Xi;
    const double hp10 = 3.0 * xi2 - 4.0 * Xi + 1.0;
    const double hp01 = -6.0 * xi2 + 6.0 * Xi;
    const double hp11 = 3.0 * xi2 - 2.0 * Xi;

    const double hpp00 = 12.0 * Xi - 6.0;
    const double hpp10 = 6.0 * Xi - 4.0;
    const double hpp01 = -12.0 * Xi + 6.0;
    const double hpp11 = 6.0 * Xi - 2.0;

    noalias(rPos) = h00 * rXA + (h10 * L0) * tA + h01 * rXB + (h11 * L0) * tB;
    noalias(rDeriv1) = hp00 * rXA + (hp10 * L0) * tA + hp01 * rXB + (hp11 * L0) * tB;
    noalias(rDeriv2) = hpp00 * rXA + (hpp10 * L0) * tA + hpp01 * rXB + (hpp11 * L0) * tB;
}

bool BeamToBeamHermiteContactCondition::SolveHermiteClosestPoint(
    const std::array<Vec3, kNumNodes>& rX,
    const std::array<Vec3, kNumNodes>& rRot,
    const Vec3& rT01,
    const double L01,
    const Vec3& rT02,
    const double L02,
    double& rXi,
    double& rEta) const
{
    // Initial guess from linear-segment bilateral closest point
    const auto lin = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(
        rX[0], rX[1], rX[2], rX[3], 1.0e-12, 0.0);
    if (lin.is_degenerate || lin.is_parallel) {
        return false;
    }

    double xi = std::clamp(lin.xi, 0.0, 1.0);
    double eta = std::clamp(lin.eta, 0.0, 1.0);

    for (int iter = 0; iter < 25; ++iter) {
        Vec3 r1, dr1, ddr1, r2, dr2, ddr2;
        EvaluateHermiteCurve(rX[0], rX[1], rRot[0], rRot[1], rT01, L01, xi, r1, dr1, ddr1);
        EvaluateHermiteCurve(rX[2], rX[3], rRot[2], rRot[3], rT02, L02, eta, r2, dr2, ddr2);

        const Vec3 d = r1 - r2;
        const double f1 = inner_prod(dr1, d);
        const double f2 = inner_prod(dr2, d);

        if (std::abs(f1) < 1.0e-14 * L01 * L01 && std::abs(f2) < 1.0e-14 * L02 * L02) {
            rXi = xi;
            rEta = eta;
            return (xi >= 0.0 && xi <= 1.0 && eta >= 0.0 && eta <= 1.0);
        }

        const double j11 = inner_prod(ddr1, d) + inner_prod(dr1, dr1);
        const double j12 = -inner_prod(dr1, dr2);
        const double j21 = -j12;
        const double j22 = inner_prod(ddr2, d) - inner_prod(dr2, dr2);

        const double det = j11 * j22 - j12 * j21;
        if (std::abs(det) < 1.0e-20 * L01 * L01 * L02 * L02) {
            return false;
        }

        const double d_xi = -(j22 * f1 - j12 * f2) / det;
        const double d_eta = -(-j21 * f1 + j11 * f2) / det;

        xi += d_xi;
        eta += d_eta;

        if (std::abs(d_xi) < 1.0e-14 && std::abs(d_eta) < 1.0e-14) {
            break;
        }
    }

    rXi = xi;
    rEta = eta;
    return (xi >= 0.0 && xi <= 1.0 && eta >= 0.0 && eta <= 1.0);
}

bool BeamToBeamHermiteContactCondition::EvaluateResidualVector(
    const std::array<Vec3, kNumNodes>& rX,
    const std::array<Vec3, kNumNodes>& rRot,
    const Vec3& rT01,
    const double L01,
    const Vec3& rT02,
    const double L02,
    const double R1,
    const double R2,
    const double PenaltyPoint,
    const double RegularizationGap,
    array_1d<double, kMatrixSize>& rRHS,
    double& rPotential) const
{
    noalias(rRHS) = ZeroVector(kMatrixSize);
    rPotential = 0.0;

    double xi = 0.0, eta = 0.0;
    if (!SolveHermiteClosestPoint(rX, rRot, rT01, L01, rT02, L02, xi, eta)) {
        return false;
    }

    Vec3 r1, dr1, ddr1, r2, dr2, ddr2;
    EvaluateHermiteCurve(rX[0], rX[1], rRot[0], rRot[1], rT01, L01, xi, r1, dr1, ddr1);
    EvaluateHermiteCurve(rX[2], rX[3], rRot[2], rRot[3], rT02, L02, eta, r2, dr2, ddr2);

    const Vec3 d = r1 - r2;
    const double dist = norm_2(d);
    if (dist <= 1.0e-15) {
        return false;
    }

    const double gap = dist - (R1 + R2);
    const auto law = BeamContactKinematics::EvaluatePenaltyLaw(gap, PenaltyPoint, RegularizationGap);
    if (!law.is_active) {
        return false;
    }

    rPotential = law.potential;
    const Vec3 f = (law.pressure / dist) * d; // p * n

    std::array<BoundedMatrix<double, 3, 3>, 4> R_mat, TL_mat;
    std::array<Vec3, 4> tang;
    for (SizeType i = 0; i < 4; ++i) {
        ComputeRodriguesAndLeftJacobian(rRot[i], R_mat[i], TL_mat[i]);
        noalias(tang[i]) = prod(R_mat[i], (i < 2) ? rT01 : rT02);
    }

    const double xi2 = xi * xi, xi3 = xi2 * xi;
    const double eta2 = eta * eta, eta3 = eta2 * eta;

    const double h00_1 = 2.0 * xi3 - 3.0 * xi2 + 1.0;
    const double h10_1 = xi3 - 2.0 * xi2 + xi;
    const double h01_1 = -2.0 * xi3 + 3.0 * xi2;
    const double h11_1 = xi3 - xi2;

    const double h00_2 = 2.0 * eta3 - 3.0 * eta2 + 1.0;
    const double h10_2 = eta3 - 2.0 * eta2 + eta;
    const double h01_2 = -2.0 * eta3 + 3.0 * eta2;
    const double h11_2 = eta3 - eta2;

    // Virtual work: delta_r = H00*duA + H01*duB + H10*L0*(TL_A*dthA x tA) + H11*L0*(TL_B*dthB x tB)
    // (TL*dth x t) . f = dth . (TL^T * (t x f))
    const Vec3 mA = (h10_1 * L01) * prod(trans(TL_mat[0]), Cross3(tang[0], f));
    const Vec3 mB = (h11_1 * L01) * prod(trans(TL_mat[1]), Cross3(tang[1], f));
    const Vec3 mC = -(h10_2 * L02) * prod(trans(TL_mat[2]), Cross3(tang[2], f));
    const Vec3 mD = -(h11_2 * L02) * prod(trans(TL_mat[3]), Cross3(tang[3], f));

    for (SizeType c = 0; c < 3; ++c) {
        rRHS[0 + c]  =  h00_1 * f[c];
        rRHS[3 + c]  =  mA[c];
        rRHS[6 + c]  =  h01_1 * f[c];
        rRHS[9 + c]  =  mB[c];
        rRHS[12 + c] = -h00_2 * f[c];
        rRHS[15 + c] =  mC[c];
        rRHS[18 + c] = -h01_2 * f[c];
        rRHS[21 + c] =  mD[c];
    }

    return true;
}

void BeamToBeamHermiteContactCondition::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateConditionSystem(rLeftHandSideMatrix, rRightHandSideVector, rCurrentProcessInfo, true, true);
}

void BeamToBeamHermiteContactCondition::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    VectorType dummy_rhs;
    CalculateConditionSystem(rLeftHandSideMatrix, dummy_rhs, rCurrentProcessInfo, true, false);
}

void BeamToBeamHermiteContactCondition::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    MatrixType dummy_lhs;
    CalculateConditionSystem(dummy_lhs, rRightHandSideVector, rCurrentProcessInfo, false, true);
}

double BeamToBeamHermiteContactCondition::CalculateContactPotential(
    const ProcessInfo& rCurrentProcessInfo) const
{
    double r1 = 0.0, r2 = 0.0;
    ResolveRadii(r1, r2);
    const double eps_pt = ResolvePenaltyPoint();
    const double g_bar = ResolveRegularizationGap(r1, r2);

    const auto& r_geom = GetGeometry();
    std::array<Vec3, kNumNodes> x, rot;
    for (SizeType i = 0; i < kNumNodes; ++i) {
        const auto& c = r_geom[i].Coordinates();
        x[i] = Vec3{c[0], c[1], c[2]};
        const auto& r = r_geom[i].FastGetSolutionStepValue(ROTATION);
        rot[i] = Vec3{r[0], r[1], r[2]};
    }

    const Vec3 dx01 = r_geom[1].GetInitialPosition() - r_geom[0].GetInitialPosition();
    const Vec3 dx02 = r_geom[3].GetInitialPosition() - r_geom[2].GetInitialPosition();
    const double L01 = norm_2(dx01);
    const double L02 = norm_2(dx02);
    if (L01 <= 1.0e-15 || L02 <= 1.0e-15) {
        return 0.0;
    }

    array_1d<double, kMatrixSize> rhs;
    double potential = 0.0;
    EvaluateResidualVector(x, rot, dx01 / L01, L01, dx02 / L02, L02, r1, r2, eps_pt, g_bar, rhs, potential);
    return potential;
}

void BeamToBeamHermiteContactCondition::CalculateConditionSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo,
    const bool ComputeLHS,
    const bool ComputeRHS) const
{
    if (ComputeLHS) {
        if (rLeftHandSideMatrix.size1() != kMatrixSize || rLeftHandSideMatrix.size2() != kMatrixSize) {
            rLeftHandSideMatrix.resize(kMatrixSize, kMatrixSize, false);
        }
        noalias(rLeftHandSideMatrix) = ZeroMatrix(kMatrixSize, kMatrixSize);
    }
    if (ComputeRHS) {
        if (rRightHandSideVector.size() != kMatrixSize) {
            rRightHandSideVector.resize(kMatrixSize, false);
        }
        noalias(rRightHandSideVector) = ZeroVector(kMatrixSize);
    }

    double r1 = 0.0, r2 = 0.0;
    ResolveRadii(r1, r2);
    const double eps_pt = ResolvePenaltyPoint();
    const double g_bar = ResolveRegularizationGap(r1, r2);

    const auto& r_geom = GetGeometry();
    std::array<Vec3, kNumNodes> x, rot;
    for (SizeType i = 0; i < kNumNodes; ++i) {
        const auto& c = r_geom[i].Coordinates();
        x[i] = Vec3{c[0], c[1], c[2]};
        const auto& r = r_geom[i].FastGetSolutionStepValue(ROTATION);
        rot[i] = Vec3{r[0], r[1], r[2]};
    }

    const Vec3 dx01 = r_geom[1].GetInitialPosition() - r_geom[0].GetInitialPosition();
    const Vec3 dx02 = r_geom[3].GetInitialPosition() - r_geom[2].GetInitialPosition();
    const double L01 = norm_2(dx01);
    const double L02 = norm_2(dx02);
    if (L01 <= 1.0e-15 || L02 <= 1.0e-15) {
        return;
    }
    const Vec3 t01 = dx01 / L01;
    const Vec3 t02 = dx02 / L02;

    array_1d<double, kMatrixSize> rhs;
    double potential = 0.0;
    const bool active = EvaluateResidualVector(x, rot, t01, L01, t02, L02, r1, r2, eps_pt, g_bar, rhs, potential);
    if (!active) {
        return;
    }

    if (ComputeRHS) {
        noalias(rRightHandSideVector) = rhs;
    }

    if (ComputeLHS) {
        // High-accuracy central difference of the exact 24-DOF Hermite residual (stack-allocated, zero heap allocs)
        const double h_u = 1.0e-7 * std::min(L01, L02);
        const double h_th = 1.0e-7;
        BoundedMatrix<double, kMatrixSize, kMatrixSize> lhs = ZeroMatrix(kMatrixSize, kMatrixSize);
        array_1d<double, kMatrixSize> rhs_p, rhs_m;
        double dummy_p = 0.0;

        for (SizeType J = 0; J < kMatrixSize; ++J) {
            const SizeType node_j = J / kDofsPerNode;
            const SizeType comp_j = J % kDofsPerNode;
            const bool is_disp = (comp_j < 3);
            const double h = is_disp ? h_u : h_th;
            const SizeType dir = is_disp ? comp_j : (comp_j - 3);

            if (is_disp) {
                const double orig = x[node_j][dir];
                x[node_j][dir] = orig + h;
                EvaluateResidualVector(x, rot, t01, L01, t02, L02, r1, r2, eps_pt, g_bar, rhs_p, dummy_p);
                x[node_j][dir] = orig - h;
                EvaluateResidualVector(x, rot, t01, L01, t02, L02, r1, r2, eps_pt, g_bar, rhs_m, dummy_p);
                x[node_j][dir] = orig;
            } else {
                const double orig = rot[node_j][dir];
                rot[node_j][dir] = orig + h;
                EvaluateResidualVector(x, rot, t01, L01, t02, L02, r1, r2, eps_pt, g_bar, rhs_p, dummy_p);
                rot[node_j][dir] = orig - h;
                EvaluateResidualVector(x, rot, t01, L01, t02, L02, r1, r2, eps_pt, g_bar, rhs_m, dummy_p);
                rot[node_j][dir] = orig;
            }

            const double inv_2h = -0.5 / h;
            for (SizeType I = 0; I < kMatrixSize; ++I) {
                lhs(I, J) = (rhs_p[I] - rhs_m[I]) * inv_2h;
            }
        }
        noalias(rLeftHandSideMatrix) = lhs;
    }
}

int BeamToBeamHermiteContactCondition::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY
    KRATOS_ERROR_IF(Id() < 1) << "BeamToBeamHermiteContactCondition has invalid Id " << Id() << std::endl;
    const auto& r_geom = GetGeometry();
    KRATOS_ERROR_IF(r_geom.size() != kNumNodes)
        << "BeamToBeamHermiteContactCondition requires 4 nodes, got " << r_geom.size() << std::endl;
    for (SizeType i = 0; i < kNumNodes; ++i) {
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_X, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Y, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Z, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(ROTATION_X, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(ROTATION_Y, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(ROTATION_Z, r_geom[i]);
    }
    return 0;
    KRATOS_CATCH("")
}

void BeamToBeamHermiteContactCondition::ResolveRadii(double& rR1, double& rR2) const
{
    if (mHasExplicitRadii) {
        rR1 = mRadius1;
        rR2 = mRadius2;
        return;
    }
    const auto& r_props = GetProperties();
    if (r_props.Has(BEAM_CONTACT_RADIUS)) {
        rR1 = r_props[BEAM_CONTACT_RADIUS];
        rR2 = rR1;
        return;
    }
    rR1 = 0.0;
    rR2 = 0.0;
}

double BeamToBeamHermiteContactCondition::ResolvePenaltyPoint() const
{
    if (mHasExplicitPenaltyPoint) {
        return mPenaltyPoint;
    }
    const auto& r_props = GetProperties();
    if (r_props.Has(BEAM_CONTACT_PENALTY_POINT)) {
        return r_props[BEAM_CONTACT_PENALTY_POINT];
    }
    return 0.0;
}

double BeamToBeamHermiteContactCondition::ResolveRegularizationGap(const double R1, const double R2) const
{
    if (mHasExplicitRegularizationGap) {
        return mRegularizationGap;
    }
    const auto& r_props = GetProperties();
    if (r_props.Has(BEAM_CONTACT_REGULARIZATION_GAP)) {
        return r_props[BEAM_CONTACT_REGULARIZATION_GAP];
    }
    return 0.1 * std::min(R1, R2);
}

void BeamToBeamHermiteContactCondition::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition);
    rSerializer.save("Radius1", mRadius1);
    rSerializer.save("Radius2", mRadius2);
    rSerializer.save("HasExplicitRadii", mHasExplicitRadii);
    rSerializer.save("PenaltyPoint", mPenaltyPoint);
    rSerializer.save("HasExplicitPenaltyPoint", mHasExplicitPenaltyPoint);
    rSerializer.save("RegularizationGap", mRegularizationGap);
    rSerializer.save("HasExplicitRegularizationGap", mHasExplicitRegularizationGap);
}

void BeamToBeamHermiteContactCondition::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition);
    rSerializer.load("Radius1", mRadius1);
    rSerializer.load("Radius2", mRadius2);
    rSerializer.load("HasExplicitRadii", mHasExplicitRadii);
    rSerializer.load("PenaltyPoint", mPenaltyPoint);
    rSerializer.load("HasExplicitPenaltyPoint", mHasExplicitPenaltyPoint);
    rSerializer.load("RegularizationGap", mRegularizationGap);
    rSerializer.load("HasExplicitRegularizationGap", mHasExplicitRegularizationGap);
}

} // namespace Kratos
