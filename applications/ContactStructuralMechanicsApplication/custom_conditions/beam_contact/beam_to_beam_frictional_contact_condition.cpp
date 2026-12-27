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
#include "custom_conditions/beam_contact/beam_to_beam_frictional_contact_condition.h"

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
} // anonymous namespace

BeamToBeamFrictionalContactCondition::BeamToBeamFrictionalContactCondition(
    IndexType NewId,
    GeometryType::Pointer pGeometry)
    : Condition(NewId, pGeometry)
{
}

BeamToBeamFrictionalContactCondition::BeamToBeamFrictionalContactCondition(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties)
    : Condition(NewId, pGeometry, pProperties)
{
}

Condition::Pointer BeamToBeamFrictionalContactCondition::Create(
    IndexType NewId,
    NodesArrayType const& rThisNodes,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<BeamToBeamFrictionalContactCondition>(
        NewId, GetGeometry().Create(rThisNodes), pProperties);
}

Condition::Pointer BeamToBeamFrictionalContactCondition::Create(
    IndexType NewId,
    GeometryType::Pointer pGeom,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<BeamToBeamFrictionalContactCondition>(
        NewId, pGeom, pProperties);
}

void BeamToBeamFrictionalContactCondition::EquationIdVector(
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

void BeamToBeamFrictionalContactCondition::GetDofList(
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

void BeamToBeamFrictionalContactCondition::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    if (!mHasPreviousState) {
        GetCurrentState(mOldX, mOldRot);
        noalias(mOldTangentialForce) = ZeroVector(3);
        mHasPreviousState = true;
    }
}

void BeamToBeamFrictionalContactCondition::FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    // Re-evaluate tangential force at converged state and commit history
    MatrixType dummy_lhs;
    VectorType dummy_rhs;
    CalculateConditionSystem(dummy_lhs, dummy_rhs, rCurrentProcessInfo, false, true);

    GetCurrentState(mOldX, mOldRot);
    noalias(mOldTangentialForce) = mLastTangentialForce;
    mHasPreviousState = true;
}

void BeamToBeamFrictionalContactCondition::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateConditionSystem(rLeftHandSideMatrix, rRightHandSideVector, rCurrentProcessInfo, true, true);
}

void BeamToBeamFrictionalContactCondition::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    VectorType dummy_rhs;
    CalculateConditionSystem(rLeftHandSideMatrix, dummy_rhs, rCurrentProcessInfo, true, false);
}

void BeamToBeamFrictionalContactCondition::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    MatrixType dummy_lhs;
    CalculateConditionSystem(dummy_lhs, rRightHandSideVector, rCurrentProcessInfo, false, true);
}

int BeamToBeamFrictionalContactCondition::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(Id() < 1) << "BeamToBeamFrictionalContactCondition has invalid Id " << Id() << std::endl;

    const auto& r_geom = GetGeometry();
    KRATOS_ERROR_IF(r_geom.size() != kNumNodes)
        << "BeamToBeamFrictionalContactCondition requires 4 nodes, got " << r_geom.size() << std::endl;

    for (SizeType i = 0; i < kNumNodes; ++i) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, r_geom[i]);
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(ROTATION, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_X, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Y, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Z, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(ROTATION_X, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(ROTATION_Y, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(ROTATION_Z, r_geom[i]);
    }

    double r1 = 0.0, r2 = 0.0;
    ResolveRadii(r1, r2);
    KRATOS_ERROR_IF(r1 <= 0.0 || r2 <= 0.0)
        << "BeamToBeamFrictionalContactCondition requires positive beam radii, got R1=" << r1 << ", R2=" << r2 << std::endl;

    const double eps_n = ResolvePenaltyNormal();
    KRATOS_ERROR_IF(eps_n <= 0.0)
        << "BeamToBeamFrictionalContactCondition requires positive normal penalty, got " << eps_n << std::endl;

    KRATOS_ERROR_IF(mFrictionCoefficient < 0.0)
        << "BeamToBeamFrictionalContactCondition requires non-negative friction coefficient, got "
        << mFrictionCoefficient << std::endl;

    KRATOS_ERROR_IF(mFrictionCoefficient > 0.0 && mPenaltyTangent <= 0.0)
        << "BeamToBeamFrictionalContactCondition requires positive tangential penalty when mu > 0." << std::endl;

    return 0;

    KRATOS_CATCH("")
}

void BeamToBeamFrictionalContactCondition::ResolveRadii(double& rR1, double& rR2) const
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

double BeamToBeamFrictionalContactCondition::ResolvePenaltyNormal() const
{
    if (mHasExplicitPenaltyNormal) {
        return mPenaltyNormal;
    }
    const auto& r_props = GetProperties();
    if (r_props.Has(BEAM_CONTACT_PENALTY_POINT)) {
        return r_props[BEAM_CONTACT_PENALTY_POINT];
    }
    return 0.0;
}

double BeamToBeamFrictionalContactCondition::ResolveRegularizationGap(const double R1, const double R2) const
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

void BeamToBeamFrictionalContactCondition::GetCurrentState(
    std::array<Vec3, kNumNodes>& rX,
    std::array<Vec3, kNumNodes>& rRot) const
{
    const auto& r_geom = GetGeometry();
    for (SizeType i = 0; i < kNumNodes; ++i) {
        const auto& r_coords = r_geom[i].Coordinates();
        rX[i][0] = r_coords[0];
        rX[i][1] = r_coords[1];
        rX[i][2] = r_coords[2];
        const auto& r_rot = r_geom[i].FastGetSolutionStepValue(ROTATION);
        rRot[i][0] = r_rot[0];
        rRot[i][1] = r_rot[1];
        rRot[i][2] = r_rot[2];
    }
}

void BeamToBeamFrictionalContactCondition::GetPreviousStateOrDefault(
    std::array<Vec3, kNumNodes>& rOldX,
    std::array<Vec3, kNumNodes>& rOldRot,
    Vec3& rOldT) const
{
    if (mHasPreviousState) {
        rOldX = mOldX;
        rOldRot = mOldRot;
        noalias(rOldT) = mOldTangentialForce;
        return;
    }
    // Fallback to initial coordinates & step-1 rotation if Initialize() was not called
    const auto& r_geom = GetGeometry();
    for (SizeType i = 0; i < kNumNodes; ++i) {
        const auto& r_x0 = r_geom[i].GetInitialPosition();
        rOldX[i][0] = r_x0[0];
        rOldX[i][1] = r_x0[1];
        rOldX[i][2] = r_x0[2];
        noalias(rOldRot[i]) = ZeroVector(3);
    }
    noalias(rOldT) = ZeroVector(3);
}

void BeamToBeamFrictionalContactCondition::CalculateConditionSystem(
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

    mLastIsSlipping = false;
    noalias(mLastTangentialForce) = ZeroVector(3);

    double r1 = 0.0, r2 = 0.0;
    ResolveRadii(r1, r2);
    const double eps_n = ResolvePenaltyNormal();
    const double g_bar = ResolveRegularizationGap(r1, r2);

    std::array<Vec3, kNumNodes> x, rot;
    GetCurrentState(x, rot);

    const auto proj = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(
        x[0], x[1], x[2], x[3], mParallelTol, 0.0);

    if (proj.is_degenerate || proj.is_parallel || !proj.is_inside_segments || proj.distance <= 1.0e-15) {
        return;
    }

    const double gap = proj.distance - (r1 + r2);
    const auto law = BeamContactKinematics::EvaluatePenaltyLaw(gap, eps_n, g_bar);
    if (!law.is_active) {
        return;
    }

    const double xi = proj.xi;
    const double eta = proj.eta;
    const double inv_dist = 1.0 / proj.distance;
    const Vec3& d = proj.d;
    const Vec3& n = proj.normal;
    const double p_n = law.pressure;
    const double k_n = law.stiffness;

    std::array<Vec3, kNumNodes> old_x, old_rot;
    Vec3 old_t = ZeroVector(3);
    GetPreviousStateOrDefault(old_x, old_rot, old_t);

    // Incremental displacements and rotations relative to previous converged step
    std::array<Vec3, kNumNodes> du, dtheta;
    for (SizeType i = 0; i < kNumNodes; ++i) {
        noalias(du[i]) = x[i] - old_x[i];
        noalias(dtheta[i]) = rot[i] - old_rot[i];
    }

    const Vec3 du1 = (1.0 - xi) * du[0] + xi * du[1];
    const Vec3 du2 = (1.0 - eta) * du[2] + eta * du[3];
    const Vec3 dth1 = (1.0 - xi) * dtheta[0] + xi * dtheta[1];
    const Vec3 dth2 = (1.0 - eta) * dtheta[2] + eta * dtheta[3];

    // Relative surface slip vector at the contact points (offsets -R1*n on beam 1, +R2*n on beam 2)
    // Delta s = (du1 + dth1 x (-R1*n)) - (du2 + dth2 x (+R2*n))
    const Vec3 delta_s = du1 - du2 - r1 * Cross3(dth1, n) - r2 * Cross3(dth2, n);

    const bool has_friction = (mFrictionCoefficient > 0.0 && mPenaltyTangent > 0.0);
    const double eps_t = has_friction ? mPenaltyTangent : 0.0;
    const Vec3 w = has_friction ? (old_t - eps_t * delta_s) : Vec3(ZeroVector(3));
    const double w_dot_n = inner_prod(w, n);
    const Vec3 t_trial = w - w_dot_n * n;
    const double t_trial_norm = norm_2(t_trial);

    const double slip_limit = mFrictionCoefficient * p_n;
    const bool is_slip = has_friction && (t_trial_norm > slip_limit) && (t_trial_norm > 1.0e-15);

    Vec3 t_T = ZeroVector(3);
    Vec3 e_T = ZeroVector(3);
    if (has_friction) {
        if (is_slip) {
            noalias(e_T) = t_trial / t_trial_norm;
            noalias(t_T) = slip_limit * e_T;
        } else {
            noalias(t_T) = t_trial;
        }
    }

    mLastIsSlipping = is_slip;
    noalias(mLastTangentialForce) = t_T;

    const Vec3 f = p_n * n + t_T;
    const Vec3 m1 = Cross3(-r1 * n, t_T);
    const Vec3 m2 = Cross3(-r2 * n, t_T); // (+r2*n) x (-t_T) = (-r2*n) x t_T

    if (ComputeRHS) {
        const std::array<double, 4> s_force = {1.0 - xi, xi, -(1.0 - eta), -eta};
        const std::array<double, 4> s_mom = {1.0 - xi, xi, 1.0 - eta, eta};
        for (SizeType i = 0; i < kNumNodes; ++i) {
            const SizeType base = i * kDofsPerNode;
            const Vec3& m_i = (i < 2) ? m1 : m2;
            for (SizeType c = 0; c < 3; ++c) {
                rRightHandSideVector[base + c] = s_force[i] * f[c];
                rRightHandSideVector[base + 3 + c] = s_mom[i] * m_i[c];
            }
        }
    }

    if (!ComputeLHS) {
        return;
    }

    // Exact analytical 24x24 linearization via directional derivatives along each basis DOF J
    const Vec3 a = x[1] - x[0];
    const Vec3 b = x[3] - x[2];
    const double aa = inner_prod(a, a);
    const double ab = inner_prod(a, b);
    const double bb = inner_prod(b, b);
    const double det = -aa * bb + ab * ab; // -||a x b||^2
    const double inv_det = 1.0 / det;

    const Vec3 du_ba = du[1] - du[0];
    const Vec3 du_dc = du[3] - du[2];
    const Vec3 dth_ba = dtheta[1] - dtheta[0];
    const Vec3 dth_dc = dtheta[3] - dtheta[2];

    BoundedMatrix<double, kMatrixSize, kMatrixSize> lhs = ZeroMatrix(kMatrixSize, kMatrixSize);

    for (SizeType J = 0; J < kMatrixSize; ++J) {
        const SizeType node_j = J / kDofsPerNode;
        const SizeType comp_j = J % kDofsPerNode;
        const bool is_disp = (comp_j < 3);
        const SizeType dir = is_disp ? comp_j : (comp_j - 3);

        Vec3 dx_j = ZeroVector(3);
        Vec3 dth_j = ZeroVector(3);
        if (is_disp) {
            dx_j[dir] = 1.0;
        } else {
            dth_j[dir] = 1.0;
        }

        // 1. Closest-point kinematics derivatives (only nonzero for displacement DOFs)
        double d_xi = 0.0;
        double d_eta = 0.0;
        Vec3 d_n = ZeroVector(3);
        double d_pn = 0.0;

        if (is_disp) {
            Vec3 d_a = ZeroVector(3);
            Vec3 d_b = ZeroVector(3);
            if (node_j == 0) {
                noalias(d_a) = -dx_j;
            } else if (node_j == 1) {
                noalias(d_a) = dx_j;
            } else if (node_j == 2) {
                noalias(d_b) = -dx_j;
            } else {
                noalias(d_b) = dx_j;
            }

            const std::array<double, 4> s_df = {1.0 - xi, xi, -(1.0 - eta), -eta};
            const Vec3 d_df = s_df[node_j] * dx_j;

            const double r_a = -(inner_prod(d_a, d) + inner_prod(a, d_df));
            const double r_b = -(inner_prod(d_b, d) + inner_prod(b, d_df));

            d_xi = (-bb * r_a + ab * r_b) * inv_det;
            d_eta = (-ab * r_a + aa * r_b) * inv_det;

            const Vec3 d_d = d_df + d_xi * a - d_eta * b;
            const double dd_dot_n = inner_prod(d_d, n);
            noalias(d_n) = (d_d - dd_dot_n * n) * inv_dist;
            const double d_g = inner_prod(n, d_df);
            d_pn = -k_n * d_g;
        }

        // 2. Tangential traction derivative
        Vec3 d_tT = ZeroVector(3);
        if (has_friction) {
            Vec3 d_du1 = d_xi * du_ba;
            Vec3 d_du2 = d_eta * du_dc;
            if (is_disp) {
                if (node_j == 0) {
                    noalias(d_du1) += (1.0 - xi) * dx_j;
                } else if (node_j == 1) {
                    noalias(d_du1) += xi * dx_j;
                } else if (node_j == 2) {
                    noalias(d_du2) += (1.0 - eta) * dx_j;
                } else {
                    noalias(d_du2) += eta * dx_j;
                }
            }

            Vec3 d_dth1 = d_xi * dth_ba;
            Vec3 d_dth2 = d_eta * dth_dc;
            if (!is_disp) {
                if (node_j == 0) {
                    noalias(d_dth1) += (1.0 - xi) * dth_j;
                } else if (node_j == 1) {
                    noalias(d_dth1) += xi * dth_j;
                } else if (node_j == 2) {
                    noalias(d_dth2) += (1.0 - eta) * dth_j;
                } else {
                    noalias(d_dth2) += eta * dth_j;
                }
            }

            const Vec3 d_delta_s = d_du1 - d_du2
                                   - r1 * (Cross3(d_dth1, n) + Cross3(dth1, d_n))
                                   - r2 * (Cross3(d_dth2, n) + Cross3(dth2, d_n));

            const Vec3 d_w = -eps_t * d_delta_s;
            const Vec3 d_t_trial = d_w
                                   - (inner_prod(d_w, n) + inner_prod(w, d_n)) * n
                                   - w_dot_n * d_n;

            if (is_slip) {
                const double dt_dot_e = inner_prod(d_t_trial, e_T);
                noalias(d_tT) = (mFrictionCoefficient * d_pn) * e_T
                                + (slip_limit / t_trial_norm) * (d_t_trial - dt_dot_e * e_T);
            } else {
                noalias(d_tT) = d_t_trial;
            }
        }

        // 3. Force and moment derivatives
        const Vec3 d_f = d_pn * n + p_n * d_n + d_tT;
        const Vec3 d_m1 = Cross3(-r1 * d_n, t_T) + Cross3(-r1 * n, d_tT);
        const Vec3 d_m2 = Cross3(-r2 * d_n, t_T) + Cross3(-r2 * n, d_tT);

        // 4. Assemble column J of K = -d(RHS)/dq_J
        // Node A (0): RHS_u = (1-xi)*f, RHS_th = (1-xi)*m1
        const Vec3 kA_u = -((1.0 - xi) * d_f - d_xi * f);
        const Vec3 kA_t = -((1.0 - xi) * d_m1 - d_xi * m1);
        // Node B (1): RHS_u = xi*f, RHS_th = xi*m1
        const Vec3 kB_u = -(xi * d_f + d_xi * f);
        const Vec3 kB_t = -(xi * d_m1 + d_xi * m1);
        // Node C (2): RHS_u = -(1-eta)*f, RHS_th = (1-eta)*m2
        const Vec3 kC_u = ((1.0 - eta) * d_f - d_eta * f);
        const Vec3 kC_t = -((1.0 - eta) * d_m2 - d_eta * m2);
        // Node D (3): RHS_u = -eta*f, RHS_th = eta*m2
        const Vec3 kD_u = (eta * d_f + d_eta * f);
        const Vec3 kD_t = -(eta * d_m2 + d_eta * m2);

        for (SizeType c = 0; c < 3; ++c) {
            lhs(0 + c, J) = kA_u[c];
            lhs(3 + c, J) = kA_t[c];
            lhs(6 + c, J) = kB_u[c];
            lhs(9 + c, J) = kB_t[c];
            lhs(12 + c, J) = kC_u[c];
            lhs(15 + c, J) = kC_t[c];
            lhs(18 + c, J) = kD_u[c];
            lhs(21 + c, J) = kD_t[c];
        }
    }

    noalias(rLeftHandSideMatrix) = lhs;
}

void BeamToBeamFrictionalContactCondition::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition);
    rSerializer.save("Radius1", mRadius1);
    rSerializer.save("Radius2", mRadius2);
    rSerializer.save("HasExplicitRadii", mHasExplicitRadii);
    rSerializer.save("PenaltyNormal", mPenaltyNormal);
    rSerializer.save("HasExplicitPenaltyNormal", mHasExplicitPenaltyNormal);
    rSerializer.save("PenaltyTangent", mPenaltyTangent);
    rSerializer.save("HasExplicitPenaltyTangent", mHasExplicitPenaltyTangent);
    rSerializer.save("FrictionCoefficient", mFrictionCoefficient);
    rSerializer.save("RegularizationGap", mRegularizationGap);
    rSerializer.save("HasExplicitRegularizationGap", mHasExplicitRegularizationGap);
    rSerializer.save("ParallelTol", mParallelTol);
    rSerializer.save("OldTangentialForce", mOldTangentialForce);
    rSerializer.save("HasPreviousState", mHasPreviousState);
}

void BeamToBeamFrictionalContactCondition::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition);
    rSerializer.load("Radius1", mRadius1);
    rSerializer.load("Radius2", mRadius2);
    rSerializer.load("HasExplicitRadii", mHasExplicitRadii);
    rSerializer.load("PenaltyNormal", mPenaltyNormal);
    rSerializer.load("HasExplicitPenaltyNormal", mHasExplicitPenaltyNormal);
    rSerializer.load("PenaltyTangent", mPenaltyTangent);
    rSerializer.load("HasExplicitPenaltyTangent", mHasExplicitPenaltyTangent);
    rSerializer.load("FrictionCoefficient", mFrictionCoefficient);
    rSerializer.load("RegularizationGap", mRegularizationGap);
    rSerializer.load("HasExplicitRegularizationGap", mHasExplicitRegularizationGap);
    rSerializer.load("ParallelTol", mParallelTol);
    rSerializer.load("OldTangentialForce", mOldTangentialForce);
    rSerializer.load("HasPreviousState", mHasPreviousState);
}

} // namespace Kratos
