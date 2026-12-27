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
#include "contact_structural_mechanics_application_variables.h"
#include "custom_conditions/beam_contact/beam_to_beam_contact_condition.h"

namespace Kratos
{

namespace
{

using Vec3 = BeamContactKinematics::Vec3;

inline double Dot3(const Vec3& rU, const Vec3& rV)
{
    return rU[0] * rV[0] + rU[1] * rV[1] + rU[2] * rV[2];
}

inline Vec3 Cross3(const Vec3& rU, const Vec3& rV)
{
    Vec3 c;
    c[0] = rU[1] * rV[2] - rU[2] * rV[1];
    c[1] = rU[2] * rV[0] - rU[0] * rV[2];
    c[2] = rU[0] * rV[1] - rU[1] * rV[0];
    return c;
}

} // anonymous namespace

BeamToBeamContactCondition::BeamToBeamContactCondition(
    IndexType NewId,
    GeometryType::Pointer pGeometry)
    : Condition(NewId, pGeometry)
{
}

BeamToBeamContactCondition::BeamToBeamContactCondition(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties)
    : Condition(NewId, pGeometry, pProperties)
{
}

Condition::Pointer BeamToBeamContactCondition::Create(
    IndexType NewId,
    NodesArrayType const& rThisNodes,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<BeamToBeamContactCondition>(
        NewId, GetGeometry().Create(rThisNodes), pProperties);
}

Condition::Pointer BeamToBeamContactCondition::Create(
    IndexType NewId,
    GeometryType::Pointer pGeom,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<BeamToBeamContactCondition>(NewId, pGeom, pProperties);
}

void BeamToBeamContactCondition::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    if (rResult.size() != kMatrixSize) {
        rResult.resize(kMatrixSize, false);
    }

    const auto& r_geom = GetGeometry();
    for (SizeType i = 0; i < kNumNodes; ++i) {
        const SizeType base = i * kDim;
        rResult[base + 0] = r_geom[i].GetDof(DISPLACEMENT_X).EquationId();
        rResult[base + 1] = r_geom[i].GetDof(DISPLACEMENT_Y).EquationId();
        rResult[base + 2] = r_geom[i].GetDof(DISPLACEMENT_Z).EquationId();
    }

    KRATOS_CATCH("")
}

void BeamToBeamContactCondition::GetDofList(
    DofsVectorType& rElementalDofList,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    if (rElementalDofList.size() != kMatrixSize) {
        rElementalDofList.resize(kMatrixSize);
    }

    const auto& r_geom = GetGeometry();
    for (SizeType i = 0; i < kNumNodes; ++i) {
        const SizeType base = i * kDim;
        rElementalDofList[base + 0] = r_geom[i].pGetDof(DISPLACEMENT_X);
        rElementalDofList[base + 1] = r_geom[i].pGetDof(DISPLACEMENT_Y);
        rElementalDofList[base + 2] = r_geom[i].pGetDof(DISPLACEMENT_Z);
    }

    KRATOS_CATCH("")
}

void BeamToBeamContactCondition::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateConditionSystem(
        rLeftHandSideMatrix, rRightHandSideVector, rCurrentProcessInfo, true, true);
}

void BeamToBeamContactCondition::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    VectorType dummy_rhs;
    CalculateConditionSystem(
        rLeftHandSideMatrix, dummy_rhs, rCurrentProcessInfo, true, false);
}

void BeamToBeamContactCondition::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    MatrixType dummy_lhs;
    CalculateConditionSystem(
        dummy_lhs, rRightHandSideVector, rCurrentProcessInfo, false, true);
}

void BeamToBeamContactCondition::ResolveRadii(double& rR1, double& rR2) const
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

    if (r_props.Has(CROSS_AREA) && r_props[CROSS_AREA] > 0.0) {
        KRATOS_WARNING_FIRST_N("BeamToBeamContactCondition", 1)
            << "BEAM_CONTACT_RADIUS not found on Properties; falling back to sqrt(CROSS_AREA / pi)."
            << std::endl;
        rR1 = std::sqrt(r_props[CROSS_AREA] / Globals::Pi);
        rR2 = rR1;
        return;
    }

    rR1 = 0.0;
    rR2 = 0.0;
}

double BeamToBeamContactCondition::ResolvePenaltyPoint() const
{
    if (mHasExplicitPenaltyPoint) {
        return mPenaltyPoint;
    }
    const auto& r_props = GetProperties();
    return r_props.Has(BEAM_CONTACT_PENALTY_POINT) ? r_props[BEAM_CONTACT_PENALTY_POINT] : 0.0;
}

double BeamToBeamContactCondition::ResolveRegularizationGap(const double R1, const double R2) const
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

void BeamToBeamContactCondition::GetCurrentNodalPositions(
    std::array<Vec3, kNumNodes>& rX) const
{
    const auto& r_geom = GetGeometry();
    for (SizeType i = 0; i < kNumNodes; ++i) {
        const auto& r_node = r_geom[i];
        const auto& r_x0 = r_node.GetInitialPosition();
        if (r_node.SolutionStepsDataHas(DISPLACEMENT)) {
            const auto& r_u = r_node.FastGetSolutionStepValue(DISPLACEMENT);
            rX[i][0] = r_x0[0] + r_u[0];
            rX[i][1] = r_x0[1] + r_u[1];
            rX[i][2] = r_x0[2] + r_u[2];
        } else {
            rX[i][0] = r_node.X();
            rX[i][1] = r_node.Y();
            rX[i][2] = r_node.Z();
        }
    }
}

void BeamToBeamContactCondition::CalculateConditionSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo,
    const bool ComputeLHS,
    const bool ComputeRHS) const
{
    KRATOS_TRY

    BoundedMatrix<double, kMatrixSize, kMatrixSize> lhs = ZeroMatrix(kMatrixSize, kMatrixSize);
    array_1d<double, kMatrixSize> rhs = ZeroVector(kMatrixSize);

    std::array<Vec3, kNumNodes> x;
    GetCurrentNodalPositions(x);

    double r1 = 0.0;
    double r2 = 0.0;
    ResolveRadii(r1, r2);
    const double g_bar = ResolveRegularizationGap(r1, r2);

    if (mFormulation == Formulation::PointOnly) {
        const double eps_point = ResolvePenaltyPoint();
        AddPointContactContribution(
            x, r1, r2, eps_point, g_bar, 1.0, lhs, rhs, ComputeLHS, ComputeRHS);
    } else {
        KRATOS_ERROR << "BeamToBeamContactCondition: formulation "
                     << static_cast<int>(mFormulation)
                     << " is not yet implemented (planned for M3)." << std::endl;
    }

    if (ComputeLHS) {
        if (rLeftHandSideMatrix.size1() != kMatrixSize || rLeftHandSideMatrix.size2() != kMatrixSize) {
            rLeftHandSideMatrix.resize(kMatrixSize, kMatrixSize, false);
        }
        noalias(rLeftHandSideMatrix) = lhs;
    }
    if (ComputeRHS) {
        if (rRightHandSideVector.size() != kMatrixSize) {
            rRightHandSideVector.resize(kMatrixSize, false);
        }
        noalias(rRightHandSideVector) = rhs;
    }

    KRATOS_CATCH("")
}

void BeamToBeamContactCondition::AddPointContactContribution(
    const std::array<Vec3, kNumNodes>& rX,
    const double R1,
    const double R2,
    const double PenaltyPoint,
    const double RegularizationGap,
    const double Weight,
    BoundedMatrix<double, kMatrixSize, kMatrixSize>& rLHS,
    array_1d<double, kMatrixSize>& rRHS,
    const bool ComputeLHS,
    const bool ComputeRHS) const
{
    if (Weight <= 0.0 || PenaltyPoint <= 0.0) {
        return;
    }

    const auto proj = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(
        rX[0], rX[1], rX[2], rX[3], mParallelTol, 0.0);

    if (proj.is_degenerate || proj.is_parallel || !proj.is_inside_segments) {
        return;
    }

    const double dist = proj.distance;
    KRATOS_ERROR_IF(dist <= 1.0e-15)
        << "BeamToBeamContactCondition #" << Id()
        << ": zero centreline distance encountered in point contact; normal is undefined."
        << std::endl;

    const double gap = dist - R1 - R2;
    const auto law = BeamContactKinematics::EvaluatePenaltyLaw(gap, PenaltyPoint, RegularizationGap);
    if (!law.is_active) {
        return;
    }

    const double p = Weight * law.pressure;
    const double k = Weight * law.stiffness;
    const double xi = proj.xi;
    const double eta = proj.eta;
    const Vec3& n = proj.normal;
    const Vec3& d = proj.d;

    // Nodal shape-function signs: c = [1-xi, xi, -(1-eta), -eta]
    const std::array<double, kNumNodes> c = {1.0 - xi, xi, -(1.0 - eta), -eta};

    if (ComputeRHS) {
        for (SizeType i = 0; i < kNumNodes; ++i) {
            const SizeType base = i * kDim;
            const double scale = c[i] * p;
            rRHS[base + 0] += scale * n[0];
            rRHS[base + 1] += scale * n[1];
            rRHS[base + 2] += scale * n[2];
        }
    }

    if (!ComputeLHS) {
        return;
    }

    // Exact linearization (Section 5.3)
    const Vec3 a = rX[1] - rX[0];
    const Vec3 b = rX[3] - rX[2];
    const double aa = Dot3(a, a);
    const double bb = Dot3(b, b);
    const double ab = Dot3(a, b);
    const Vec3 axb = Cross3(a, b);
    const double inv_det = 1.0 / Dot3(axb, axb);
    const double inv_dist = 1.0 / dist;

    // Gradients g_xi[J] = d(xi)/d(x_J) and g_eta[J] = d(eta)/d(x_J)
    constexpr double s_a[kNumNodes] = {-1.0, 1.0, 0.0, 0.0};
    constexpr double s_b[kNumNodes] = {0.0, 0.0, -1.0, 1.0};

    std::array<Vec3, kNumNodes> g_xi;
    std::array<Vec3, kNumNodes> g_eta;
    for (SizeType j = 0; j < kNumNodes; ++j) {
        const Vec3 r1_j = -(s_a[j] * d + c[j] * a);
        const Vec3 r2_j = -(s_b[j] * d + c[j] * b);
        noalias(g_xi[j]) = (bb * r1_j - ab * r2_j) * inv_det;
        noalias(g_eta[j]) = (ab * r1_j - aa * r2_j) * inv_det;
    }

    // Precompute (I - n x n) / ||d||
    BoundedMatrix<double, kDim, kDim> Pn;
    for (SizeType r = 0; r < kDim; ++r) {
        for (SizeType s = 0; s < kDim; ++s) {
            Pn(r, s) = ((r == s ? 1.0 : 0.0) - n[r] * n[s]) * inv_dist;
        }
    }

    // Precompute dn/dx_J = Pn * (c_J I + a x g_xi[J] - b x g_eta[J]) for each node J
    std::array<BoundedMatrix<double, kDim, kDim>, kNumNodes> dn_dx;
    for (SizeType j = 0; j < kNumNodes; ++j) {
        // Since a.n = 0 and b.n = 0 at the closest point, Pn*a = a/dist and Pn*b = b/dist,
        // but we apply Pn explicitly for full generality.
        Vec3 Pn_a = ZeroVector(3);
        Vec3 Pn_b = ZeroVector(3);
        for (SizeType r = 0; r < kDim; ++r) {
            for (SizeType s = 0; s < kDim; ++s) {
                Pn_a[r] += Pn(r, s) * a[s];
                Pn_b[r] += Pn(r, s) * b[s];
            }
        }
        for (SizeType r = 0; r < kDim; ++r) {
            for (SizeType s = 0; s < kDim; ++s) {
                dn_dx[j](r, s) = c[j] * Pn(r, s) + Pn_a[r] * g_xi[j][s] - Pn_b[r] * g_eta[j][s];
            }
        }
    }

    // Assemble LHS_{IJ} = -d(RHS_I)/d(x_J)
    // = c_I c_J k (n x n) - c_I p (dn/dx_J) - p (n x dc_I/dx_J)
    // where dc_0 = -g_xi, dc_1 = +g_xi, dc_2 = +g_eta, dc_3 = -g_eta
    for (SizeType i = 0; i < kNumNodes; ++i) {
        const SizeType row_base = i * kDim;
        for (SizeType j = 0; j < kNumNodes; ++j) {
            const SizeType col_base = j * kDim;
            const double k_coeff = c[i] * c[j] * k;
            const double p_ci = c[i] * p;

            Vec3 dc_i_dx_j;
            if (i == 0) {
                noalias(dc_i_dx_j) = -g_xi[j];
            } else if (i == 1) {
                noalias(dc_i_dx_j) = g_xi[j];
            } else if (i == 2) {
                noalias(dc_i_dx_j) = g_eta[j];
            } else {
                noalias(dc_i_dx_j) = -g_eta[j];
            }

            for (SizeType r = 0; r < kDim; ++r) {
                for (SizeType s = 0; s < kDim; ++s) {
                    rLHS(row_base + r, col_base + s) +=
                        k_coeff * n[r] * n[s]
                        - p_ci * dn_dx[j](r, s)
                        - p * n[r] * dc_i_dx_j[s];
                }
            }
        }
    }
}

double BeamToBeamContactCondition::CalculateContactPotential(
    const ProcessInfo& rCurrentProcessInfo) const
{
    std::array<Vec3, kNumNodes> x;
    GetCurrentNodalPositions(x);

    double r1 = 0.0;
    double r2 = 0.0;
    ResolveRadii(r1, r2);
    const double g_bar = ResolveRegularizationGap(r1, r2);

    if (mFormulation == Formulation::PointOnly) {
        const double eps_point = ResolvePenaltyPoint();
        if (eps_point <= 0.0) {
            return 0.0;
        }
        const auto proj = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(
            x[0], x[1], x[2], x[3], mParallelTol, 0.0);
        if (proj.is_degenerate || proj.is_parallel || !proj.is_inside_segments) {
            return 0.0;
        }
        const double gap = proj.distance - r1 - r2;
        return BeamContactKinematics::EvaluatePenaltyLaw(gap, eps_point, g_bar).potential;
    }
    return 0.0;
}

int BeamToBeamContactCondition::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(Id() < 1)
        << "BeamToBeamContactCondition found with Id " << Id() << " (must be >= 1)." << std::endl;

    const auto& r_geom = GetGeometry();
    KRATOS_ERROR_IF(r_geom.size() != kNumNodes)
        << "BeamToBeamContactCondition #" << Id()
        << " requires exactly 4 nodes, got " << r_geom.size() << "." << std::endl;

    const double len1 = norm_2(r_geom[1].GetInitialPosition() - r_geom[0].GetInitialPosition());
    const double len2 = norm_2(r_geom[3].GetInitialPosition() - r_geom[2].GetInitialPosition());
    KRATOS_ERROR_IF(len1 <= 1.0e-15 || len2 <= 1.0e-15)
        << "BeamToBeamContactCondition #" << Id()
        << " has zero-length beam segment (L1=" << len1 << ", L2=" << len2 << ")." << std::endl;

    const int base_check = 0;

    for (SizeType i = 0; i < kNumNodes; ++i) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_X, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Y, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Z, r_geom[i]);
    }

    double r1 = 0.0;
    double r2 = 0.0;
    ResolveRadii(r1, r2);
    KRATOS_ERROR_IF(r1 <= 0.0 || r2 <= 0.0)
        << "BeamToBeamContactCondition #" << Id()
        << ": positive beam contact radii are required (set BEAM_CONTACT_RADIUS or CROSS_AREA on Properties)."
        << std::endl;

    const double g_bar = ResolveRegularizationGap(r1, r2);
    KRATOS_ERROR_IF(g_bar < 0.0)
        << "BeamToBeamContactCondition #" << Id()
        << ": BEAM_CONTACT_REGULARIZATION_GAP must be non-negative, got " << g_bar << "."
        << std::endl;

    if (mFormulation == Formulation::PointOnly || mFormulation == Formulation::ABC) {
        const double eps_point = ResolvePenaltyPoint();
        KRATOS_ERROR_IF(eps_point <= 0.0)
            << "BeamToBeamContactCondition #" << Id()
            << ": BEAM_CONTACT_PENALTY_POINT must be strictly positive (got " << eps_point << ")."
            << std::endl;
    }

    return base_check;

    KRATOS_CATCH("")
}

void BeamToBeamContactCondition::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition);
    const int formulation_int = static_cast<int>(mFormulation);
    rSerializer.save("Formulation", formulation_int);
    rSerializer.save("Radius1", mRadius1);
    rSerializer.save("Radius2", mRadius2);
    rSerializer.save("HasExplicitRadii", mHasExplicitRadii);
    rSerializer.save("PenaltyPoint", mPenaltyPoint);
    rSerializer.save("HasExplicitPenaltyPoint", mHasExplicitPenaltyPoint);
    rSerializer.save("PenaltyLine", mPenaltyLine);
    rSerializer.save("HasExplicitPenaltyLine", mHasExplicitPenaltyLine);
    rSerializer.save("RegularizationGap", mRegularizationGap);
    rSerializer.save("HasExplicitRegularizationGap", mHasExplicitRegularizationGap);
    rSerializer.save("ParallelTol", mParallelTol);
}

void BeamToBeamContactCondition::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition);
    int formulation_int = 0;
    rSerializer.load("Formulation", formulation_int);
    mFormulation = static_cast<Formulation>(formulation_int);
    rSerializer.load("Radius1", mRadius1);
    rSerializer.load("Radius2", mRadius2);
    rSerializer.load("HasExplicitRadii", mHasExplicitRadii);
    rSerializer.load("PenaltyPoint", mPenaltyPoint);
    rSerializer.load("HasExplicitPenaltyPoint", mHasExplicitPenaltyPoint);
    rSerializer.load("PenaltyLine", mPenaltyLine);
    rSerializer.load("HasExplicitPenaltyLine", mHasExplicitPenaltyLine);
    rSerializer.load("RegularizationGap", mRegularizationGap);
    rSerializer.load("HasExplicitRegularizationGap", mHasExplicitRegularizationGap);
    rSerializer.load("ParallelTol", mParallelTol);
}

} // namespace Kratos
