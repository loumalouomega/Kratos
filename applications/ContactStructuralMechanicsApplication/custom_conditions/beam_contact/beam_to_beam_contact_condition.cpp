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

// Gauss-Legendre points and weights on [-1, 1] (zero heap allocations)
struct GaussRule {
    int n = 0;
    const double* xi = nullptr;
    const double* w = nullptr;
};

GaussRule GetGaussLegendreRule(const int NumPoints)
{
    static constexpr double kXi1[1] = {0.0};
    static constexpr double kW1[1] = {2.0};

    static constexpr double kXi2[2] = {-0.57735026918962576451, 0.57735026918962576451};
    static constexpr double kW2[2] = {1.0, 1.0};

    static constexpr double kXi3[3] = {-0.77459666924148337704, 0.0, 0.77459666924148337704};
    static constexpr double kW3[3] = {0.55555555555555555556, 0.88888888888888888889, 0.55555555555555555556};

    static constexpr double kXi4[4] = {
        -0.86113631159405257522, -0.33998104358485626480,
         0.33998104358485626480,  0.86113631159405257522
    };
    static constexpr double kW4[4] = {
        0.34785484513745385737, 0.65214515486254614263,
        0.65214515486254614263, 0.34785484513745385737
    };

    static constexpr double kXi5[5] = {
        -0.90617984593866399280, -0.53846931010568309104, 0.0,
         0.53846931010568309104,  0.90617984593866399280
    };
    static constexpr double kW5[5] = {
        0.23692688505618908751, 0.47862867049936646804, 0.56888888888888888889,
        0.47862867049936646804, 0.23692688505618908751
    };

    switch (NumPoints) {
        case 1: return {1, kXi1, kW1};
        case 2: return {2, kXi2, kW2};
        case 3: return {3, kXi3, kW3};
        case 4: return {4, kXi4, kW4};
        case 5: return {5, kXi5, kW5};
        default:
            KRATOS_ERROR << "BeamToBeamContactCondition: unsupported gauss_points_per_segment = "
                         << NumPoints << " (supported: 1..5)." << std::endl;
    }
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

double BeamToBeamContactCondition::ResolvePenaltyLine() const
{
    if (mHasExplicitPenaltyLine) {
        return mPenaltyLine;
    }
    const auto& r_props = GetProperties();
    return r_props.Has(BEAM_CONTACT_PENALTY_LINE) ? r_props[BEAM_CONTACT_PENALTY_LINE] : 0.0;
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

double BeamToBeamContactCondition::GetReferenceLengthSlave() const
{
    const auto& r_geom = GetGeometry();
    return norm_2(r_geom[1].GetInitialPosition() - r_geom[0].GetInitialPosition());
}

void BeamToBeamContactCondition::ComputeCosAlphaGradient(
    const std::array<Vec3, kNumNodes>& rX,
    std::array<Vec3, kNumNodes>& rDZDX)
{
    const Vec3 a = rX[1] - rX[0];
    const Vec3 b = rX[3] - rX[2];
    const double la = std::sqrt(Dot3(a, a));
    const double lb = std::sqrt(Dot3(b, b));
    if (la <= 1.0e-15 || lb <= 1.0e-15) {
        for (auto& g : rDZDX) {
            g = ZeroVector(3);
        }
        return;
    }

    const Vec3 a_hat = a / la;
    const Vec3 b_hat = b / lb;
    const double raw_dot = Dot3(a_hat, b_hat);
    const double sgn = (raw_dot >= 0.0) ? 1.0 : -1.0;
    const double z = std::abs(raw_dot);

    const Vec3 dz_da = (sgn * b_hat - z * a_hat) / la;
    const Vec3 dz_db = (sgn * a_hat - z * b_hat) / lb;

    noalias(rDZDX[0]) = -dz_da;
    noalias(rDZDX[1]) =  dz_da;
    noalias(rDZDX[2]) = -dz_db;
    noalias(rDZDX[3]) =  dz_db;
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
            x, r1, r2, eps_point, g_bar, mPointForceScale, lhs, rhs, ComputeLHS, ComputeRHS);
    } else if (mFormulation == Formulation::LineOnly) {
        const double eps_line = ResolvePenaltyLine();
        const double L0 = GetReferenceLengthSlave();
        AddLineContactContribution(
            x, L0, r1, r2, eps_line, g_bar, mLineForceScale, lhs, rhs, ComputeLHS, ComputeRHS);
    } else if (mFormulation == Formulation::Endpoint) {
        const double eps_point = ResolvePenaltyPoint();
        const double xi_ep = (mEndpointNodeIndex == 0) ? 0.0 : 1.0;
        AddUnilateralPointContribution(
            x, xi_ep, r1, r2, eps_point, g_bar, 1.0, lhs, rhs, ComputeLHS, ComputeRHS);
    } else if (mFormulation == Formulation::ABC) {
        const Vec3 a = x[1] - x[0];
        const Vec3 b = x[3] - x[2];
        const auto abc = BeamContactKinematics::ComputeABCWeight(a, b, mAlpha1Rad, mAlpha2Rad);

        const double eps_line = ResolvePenaltyLine();
        const double eps_point = ResolvePenaltyPoint();
        const double L0 = GetReferenceLengthSlave();

        const bool has_dkt = ComputeLHS && (std::abs(abc.dkt_dz) > 0.0);

        if (!has_dkt) {
            if (abc.weight_line > 0.0) {
                AddLineContactContribution(
                    x, L0, r1, r2, eps_line, g_bar, mLineForceScale * abc.weight_line,
                    lhs, rhs, ComputeLHS, ComputeRHS);
            }
            if (abc.weight_point > 0.0) {
                AddPointContactContribution(
                    x, r1, r2, eps_point, g_bar, mPointForceScale * abc.weight_point,
                    lhs, rhs, ComputeLHS, ComputeRHS);
            }
        } else {
            // Inside the blend interval [alpha_1, alpha_2]: evaluate unweighted RHS to linearize k_t(z)
            array_1d<double, kMatrixSize> rhs_line_unw = ZeroVector(kMatrixSize);
            array_1d<double, kMatrixSize> rhs_point_unw = ZeroVector(kMatrixSize);

            if (abc.weight_line > 0.0) {
                BoundedMatrix<double, kMatrixSize, kMatrixSize> lhs_line = ZeroMatrix(kMatrixSize, kMatrixSize);
                AddLineContactContribution(
                    x, L0, r1, r2, eps_line, g_bar, mLineForceScale,
                    lhs_line, rhs_line_unw, true, true);
                noalias(lhs) += abc.weight_line * lhs_line;
                if (ComputeRHS) {
                    noalias(rhs) += abc.weight_line * rhs_line_unw;
                }
            }
            if (abc.weight_point > 0.0) {
                BoundedMatrix<double, kMatrixSize, kMatrixSize> lhs_point = ZeroMatrix(kMatrixSize, kMatrixSize);
                AddPointContactContribution(
                    x, r1, r2, eps_point, g_bar, mPointForceScale,
                    lhs_point, rhs_point_unw, true, true);
                noalias(lhs) += abc.weight_point * lhs_point;
                if (ComputeRHS) {
                    noalias(rhs) += abc.weight_point * rhs_point_unw;
                }
            }

            // Add -d(k_t * RHS_line_unw + (1 - k_t) * RHS_point_unw) / dx
            //   = -(RHS_line_unw - RHS_point_unw) \otimes (dk_t/dz * dz/dx)
            std::array<Vec3, kNumNodes> dz_dx;
            ComputeCosAlphaGradient(x, dz_dx);

            for (SizeType row = 0; row < kMatrixSize; ++row) {
                const double diff_rhs = rhs_line_unw[row] - rhs_point_unw[row];
                if (diff_rhs == 0.0) {
                    continue;
                }
                const double factor = -diff_rhs * abc.dkt_dz;
                for (SizeType j = 0; j < kNumNodes; ++j) {
                    const SizeType col_base = j * kDim;
                    lhs(row, col_base + 0) += factor * dz_dx[j][0];
                    lhs(row, col_base + 1) += factor * dz_dx[j][1];
                    lhs(row, col_base + 2) += factor * dz_dx[j][2];
                }
            }
        }
    } else if (mFormulation == Formulation::ABCPotential) {
        const Vec3 a = x[1] - x[0];
        const Vec3 b = x[3] - x[2];
        const auto abc = BeamContactKinematics::ComputeABCWeight(a, b, mAlpha1Rad, mAlpha2Rad);

        const double eps_line = ResolvePenaltyLine();
        const double eps_point = ResolvePenaltyPoint();
        const double L0 = GetReferenceLengthSlave();

        if (std::abs(abc.dkt_dz) == 0.0) {
            if (abc.weight_line > 0.0) {
                AddLineContactContribution(
                    x, L0, r1, r2, eps_line, g_bar, mLineForceScale * abc.weight_line,
                    lhs, rhs, ComputeLHS, ComputeRHS);
            }
            if (abc.weight_point > 0.0) {
                AddPointContactContribution(
                    x, r1, r2, eps_point, g_bar, mPointForceScale * abc.weight_point,
                    lhs, rhs, ComputeLHS, ComputeRHS);
            }
        } else {
            // Potential-level ABC: Pi = k_t(z) * Pi_line + (1 - k_t(z)) * Pi_point
            // RHS = -dPi/dx = k_t * RHS_line + (1 - k_t) * RHS_point - (Pi_line - Pi_point) * (dk_t/dz) * (dz/dx)
            array_1d<double, kMatrixSize> rhs_line_unw = ZeroVector(kMatrixSize);
            array_1d<double, kMatrixSize> rhs_point_unw = ZeroVector(kMatrixSize);

            if (abc.weight_line > 0.0) {
                BoundedMatrix<double, kMatrixSize, kMatrixSize> lhs_line = ZeroMatrix(kMatrixSize, kMatrixSize);
                AddLineContactContribution(
                    x, L0, r1, r2, eps_line, g_bar, mLineForceScale,
                    lhs_line, rhs_line_unw, ComputeLHS, true);
                if (ComputeLHS) {
                    noalias(lhs) += abc.weight_line * lhs_line;
                }
                if (ComputeRHS) {
                    noalias(rhs) += abc.weight_line * rhs_line_unw;
                }
            }
            if (abc.weight_point > 0.0) {
                BoundedMatrix<double, kMatrixSize, kMatrixSize> lhs_point = ZeroMatrix(kMatrixSize, kMatrixSize);
                AddPointContactContribution(
                    x, r1, r2, eps_point, g_bar, mPointForceScale,
                    lhs_point, rhs_point_unw, ComputeLHS, true);
                if (ComputeLHS) {
                    noalias(lhs) += abc.weight_point * lhs_point;
                }
                if (ComputeRHS) {
                    noalias(rhs) += abc.weight_point * rhs_point_unw;
                }
            }

            // Evaluate unweighted potentials Pi_line and Pi_point
            double pi_point = 0.0;
            {
                const auto proj = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(
                    x[0], x[1], x[2], x[3], mParallelTol, 0.0);
                if (!proj.is_degenerate && !proj.is_parallel && proj.is_inside_segments) {
                    pi_point = mPointForceScale
                               * BeamContactKinematics::EvaluatePenaltyLaw(proj.distance - r1 - r2, eps_point, g_bar).potential;
                }
            }
            double pi_line = 0.0;
            if (L0 > 0.0 && eps_line > 0.0) {
                const GaussRule rule = GetGaussLegendreRule(mGaussPoints);
                const double inv_nseg = 1.0 / static_cast<double>(mNumSubsegments);
                const double half_ds = 0.5 * inv_nseg * L0;
                for (int seg = 0; seg < mNumSubsegments; ++seg) {
                    const double seg_start = static_cast<double>(seg) * inv_nseg;
                    for (int gp = 0; gp < rule.n; ++gp) {
                        const double xi_g = seg_start + 0.5 * (rule.xi[gp] + 1.0) * inv_nseg;
                        const Vec3 r1_pt = (1.0 - xi_g) * x[0] + xi_g * x[1];
                        const auto proj = BeamContactKinematics::ComputePointToSegmentClosestPoint(
                            r1_pt, x[2], x[3], 0.0);
                        if (!proj.is_degenerate && proj.is_inside_segment) {
                            pi_line += mLineForceScale * rule.w[gp] * half_ds
                                       * BeamContactKinematics::EvaluatePenaltyLaw(proj.distance - r1 - r2, eps_line, g_bar).potential;
                        }
                    }
                }
            }

            const double diff_pi = pi_line - pi_point;
            std::array<Vec3, kNumNodes> dz_dx;
            ComputeCosAlphaGradient(x, dz_dx);

            if (ComputeRHS) {
                const double scale_grad = -diff_pi * abc.dkt_dz;
                for (SizeType i = 0; i < kNumNodes; ++i) {
                    const SizeType base = i * kDim;
                    rhs[base + 0] += scale_grad * dz_dx[i][0];
                    rhs[base + 1] += scale_grad * dz_dx[i][1];
                    rhs[base + 2] += scale_grad * dz_dx[i][2];
                }
            }

            if (ComputeLHS) {
                // d^2 k_t / dz^2 for cosine blend
                const double z1 = std::cos(mAlpha1Rad);
                const double z2 = std::cos(mAlpha2Rad);
                const double denom_z = z1 - z2;
                const double arg = Globals::Pi * (abc.cos_alpha - z2) / denom_z;
                const double d2kt_dz2 = 0.5 * (Globals::Pi / denom_z) * (Globals::Pi / denom_z) * std::cos(arg);

                // Central-difference Hessian of z = cos(alpha) (purely geometric, 12x12)
                BoundedMatrix<double, kMatrixSize, kMatrixSize> hess_z = ZeroMatrix(kMatrixSize, kMatrixSize);
                const double h_z = 1.0e-6 * std::max(1.0e-3, std::min(norm_2(a), norm_2(b)));
                std::array<Vec3, kNumNodes> x_tmp = x;
                std::array<Vec3, kNumNodes> dz_p, dz_m;
                for (SizeType J = 0; J < kMatrixSize; ++J) {
                    const SizeType nj = J / kDim;
                    const SizeType cj = J % kDim;
                    const double orig = x_tmp[nj][cj];
                    x_tmp[nj][cj] = orig + h_z;
                    ComputeCosAlphaGradient(x_tmp, dz_p);
                    x_tmp[nj][cj] = orig - h_z;
                    ComputeCosAlphaGradient(x_tmp, dz_m);
                    x_tmp[nj][cj] = orig;
                    const double inv_2h = 0.5 / h_z;
                    for (SizeType ni = 0; ni < kNumNodes; ++ni) {
                        for (SizeType ci = 0; ci < kDim; ++ci) {
                            hess_z(ni * kDim + ci, J) = (dz_p[ni][ci] - dz_m[ni][ci]) * inv_2h;
                        }
                    }
                }

                // Assemble:
                // - (diff_rhs) \otimes (dkt_dz * dz_dx)
                // - (dkt_dz * dz_dx) \otimes (diff_rhs)
                // + diff_pi * (d2kt_dz2 * dz_dx \otimes dz_dx + dkt_dz * hess_z)
                for (SizeType I = 0; I < kMatrixSize; ++I) {
                    const double dz_i = dz_dx[I / kDim][I % kDim];
                    const double diff_rhs_i = rhs_line_unw[I] - rhs_point_unw[I];
                    for (SizeType J = 0; J < kMatrixSize; ++J) {
                        const double dz_j = dz_dx[J / kDim][J % kDim];
                        const double diff_rhs_j = rhs_line_unw[J] - rhs_point_unw[J];
                        lhs(I, J) += -abc.dkt_dz * (diff_rhs_i * dz_j + dz_i * diff_rhs_j)
                                     + diff_pi * (d2kt_dz2 * dz_i * dz_j + abc.dkt_dz * hess_z(I, J));
                    }
                }
            }
        }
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

    const Vec3 a = rX[1] - rX[0];
    const Vec3 b = rX[3] - rX[2];
    const double aa = Dot3(a, a);
    const double bb = Dot3(b, b);
    const double ab = Dot3(a, b);
    const Vec3 axb = Cross3(a, b);
    const double inv_det = 1.0 / Dot3(axb, axb);
    const double inv_dist = 1.0 / dist;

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

    BoundedMatrix<double, kDim, kDim> Pn;
    for (SizeType r = 0; r < kDim; ++r) {
        for (SizeType s = 0; s < kDim; ++s) {
            Pn(r, s) = ((r == s ? 1.0 : 0.0) - n[r] * n[s]) * inv_dist;
        }
    }

    Vec3 Pn_a = ZeroVector(3);
    Vec3 Pn_b = ZeroVector(3);
    for (SizeType r = 0; r < kDim; ++r) {
        for (SizeType s = 0; s < kDim; ++s) {
            Pn_a[r] += Pn(r, s) * a[s];
            Pn_b[r] += Pn(r, s) * b[s];
        }
    }

    std::array<BoundedMatrix<double, kDim, kDim>, kNumNodes> dn_dx;
    for (SizeType j = 0; j < kNumNodes; ++j) {
        for (SizeType r = 0; r < kDim; ++r) {
            for (SizeType s = 0; s < kDim; ++s) {
                dn_dx[j](r, s) = c[j] * Pn(r, s) + Pn_a[r] * g_xi[j][s] - Pn_b[r] * g_eta[j][s];
            }
        }
    }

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

void BeamToBeamContactCondition::AddUnilateralPointContribution(
    const std::array<Vec3, kNumNodes>& rX,
    const double Xi,
    const double R1,
    const double R2,
    const double Penalty,
    const double RegularizationGap,
    const double Weight,
    BoundedMatrix<double, kMatrixSize, kMatrixSize>& rLHS,
    array_1d<double, kMatrixSize>& rRHS,
    const bool ComputeLHS,
    const bool ComputeRHS) const
{
    if (Weight <= 0.0 || Penalty <= 0.0) {
        return;
    }

    const Vec3 r1 = (1.0 - Xi) * rX[0] + Xi * rX[1];
    const auto proj = BeamContactKinematics::ComputePointToSegmentClosestPoint(
        r1, rX[2], rX[3], 0.0);

    if (proj.is_degenerate || !proj.is_inside_segment) {
        return;
    }

    const double dist = proj.distance;
    KRATOS_ERROR_IF(dist <= 1.0e-15)
        << "BeamToBeamContactCondition #" << Id()
        << ": zero centreline distance encountered in unilateral contact; normal is undefined."
        << std::endl;

    const double gap = dist - R1 - R2;
    const auto law = BeamContactKinematics::EvaluatePenaltyLaw(gap, Penalty, RegularizationGap);
    if (!law.is_active) {
        return;
    }

    const double p = Weight * law.pressure;
    const double k = Weight * law.stiffness;
    const double eta = proj.eta;
    const Vec3& n = proj.normal;
    const Vec3& d = proj.d;

    const std::array<double, kNumNodes> c = {1.0 - Xi, Xi, -(1.0 - eta), -eta};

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

    // Exact unilateral linearization (Section 5.4):
    // d(eta)/d(x_J) = (s_b[J]*d + c[J]*b) / (b.b)
    const Vec3 b = rX[3] - rX[2];
    const double inv_bb = 1.0 / Dot3(b, b);
    const double inv_dist = 1.0 / dist;
    constexpr double s_b[kNumNodes] = {0.0, 0.0, -1.0, 1.0};

    std::array<Vec3, kNumNodes> g_eta;
    for (SizeType j = 0; j < kNumNodes; ++j) {
        noalias(g_eta[j]) = (s_b[j] * d + c[j] * b) * inv_bb;
    }

    BoundedMatrix<double, kDim, kDim> Pn;
    for (SizeType r = 0; r < kDim; ++r) {
        for (SizeType s = 0; s < kDim; ++s) {
            Pn(r, s) = ((r == s ? 1.0 : 0.0) - n[r] * n[s]) * inv_dist;
        }
    }

    Vec3 Pn_b = ZeroVector(3);
    for (SizeType r = 0; r < kDim; ++r) {
        for (SizeType s = 0; s < kDim; ++s) {
            Pn_b[r] += Pn(r, s) * b[s];
        }
    }

    std::array<BoundedMatrix<double, kDim, kDim>, kNumNodes> dn_dx;
    for (SizeType j = 0; j < kNumNodes; ++j) {
        for (SizeType r = 0; r < kDim; ++r) {
            for (SizeType s = 0; s < kDim; ++s) {
                dn_dx[j](r, s) = c[j] * Pn(r, s) - Pn_b[r] * g_eta[j][s];
            }
        }
    }

    for (SizeType i = 0; i < kNumNodes; ++i) {
        const SizeType row_base = i * kDim;
        for (SizeType j = 0; j < kNumNodes; ++j) {
            const SizeType col_base = j * kDim;
            const double k_coeff = c[i] * c[j] * k;
            const double p_ci = c[i] * p;

            for (SizeType r = 0; r < kDim; ++r) {
                for (SizeType s = 0; s < kDim; ++s) {
                    double entry = k_coeff * n[r] * n[s] - p_ci * dn_dx[j](r, s);
                    if (i == 2) {
                        entry -= p * n[r] * g_eta[j][s];
                    } else if (i == 3) {
                        entry += p * n[r] * g_eta[j][s];
                    }
                    rLHS(row_base + r, col_base + s) += entry;
                }
            }
        }
    }
}

void BeamToBeamContactCondition::AddLineContactContribution(
    const std::array<Vec3, kNumNodes>& rX,
    const double ReferenceLength,
    const double R1,
    const double R2,
    const double PenaltyLine,
    const double RegularizationGap,
    const double Weight,
    BoundedMatrix<double, kMatrixSize, kMatrixSize>& rLHS,
    array_1d<double, kMatrixSize>& rRHS,
    const bool ComputeLHS,
    const bool ComputeRHS) const
{
    if (Weight <= 0.0 || PenaltyLine <= 0.0 || ReferenceLength <= 0.0) {
        return;
    }

    const GaussRule rule = GetGaussLegendreRule(mGaussPoints);
    const double inv_nseg = 1.0 / static_cast<double>(mNumSubsegments);
    const double half_ds = 0.5 * inv_nseg * ReferenceLength;

    for (int seg = 0; seg < mNumSubsegments; ++seg) {
        const double seg_start = static_cast<double>(seg) * inv_nseg;
        for (int gp = 0; gp < rule.n; ++gp) {
            const double xi_g = seg_start + 0.5 * (rule.xi[gp] + 1.0) * inv_nseg;
            const double w_gp = Weight * rule.w[gp] * half_ds;
            AddUnilateralPointContribution(
                rX, xi_g, R1, R2, PenaltyLine, RegularizationGap, w_gp,
                rLHS, rRHS, ComputeLHS, ComputeRHS);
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

    auto eval_point_potential = [&](const double Scale) -> double {
        const double eps_point = ResolvePenaltyPoint();
        if (Scale <= 0.0 || eps_point <= 0.0) return 0.0;
        const auto proj = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(
            x[0], x[1], x[2], x[3], mParallelTol, 0.0);
        if (proj.is_degenerate || proj.is_parallel || !proj.is_inside_segments) return 0.0;
        const double gap = proj.distance - r1 - r2;
        return Scale * BeamContactKinematics::EvaluatePenaltyLaw(gap, eps_point, g_bar).potential;
    };

    auto eval_line_potential = [&](const double Scale) -> double {
        const double eps_line = ResolvePenaltyLine();
        const double L0 = GetReferenceLengthSlave();
        if (Scale <= 0.0 || eps_line <= 0.0 || L0 <= 0.0) return 0.0;
        const GaussRule rule = GetGaussLegendreRule(mGaussPoints);
        const double inv_nseg = 1.0 / static_cast<double>(mNumSubsegments);
        const double half_ds = 0.5 * inv_nseg * L0;
        double pot = 0.0;
        for (int seg = 0; seg < mNumSubsegments; ++seg) {
            const double seg_start = static_cast<double>(seg) * inv_nseg;
            for (int gp = 0; gp < rule.n; ++gp) {
                const double xi_g = seg_start + 0.5 * (rule.xi[gp] + 1.0) * inv_nseg;
                const Vec3 r1_pt = (1.0 - xi_g) * x[0] + xi_g * x[1];
                const auto proj = BeamContactKinematics::ComputePointToSegmentClosestPoint(
                    r1_pt, x[2], x[3], 0.0);
                if (!proj.is_degenerate && proj.is_inside_segment) {
                    const double gap = proj.distance - r1 - r2;
                    pot += Scale * rule.w[gp] * half_ds
                           * BeamContactKinematics::EvaluatePenaltyLaw(gap, eps_line, g_bar).potential;
                }
            }
        }
        return pot;
    };

    if (mFormulation == Formulation::PointOnly) {
        return eval_point_potential(mPointForceScale);
    } else if (mFormulation == Formulation::LineOnly) {
        return eval_line_potential(mLineForceScale);
    } else if (mFormulation == Formulation::Endpoint) {
        const double eps_point = ResolvePenaltyPoint();
        if (eps_point <= 0.0) return 0.0;
        const double xi_ep = (mEndpointNodeIndex == 0) ? 0.0 : 1.0;
        const Vec3 r1_pt = (1.0 - xi_ep) * x[0] + xi_ep * x[1];
        const auto proj = BeamContactKinematics::ComputePointToSegmentClosestPoint(
            r1_pt, x[2], x[3], 0.0);
        if (proj.is_degenerate || !proj.is_inside_segment) return 0.0;
        return BeamContactKinematics::EvaluatePenaltyLaw(proj.distance - r1 - r2, eps_point, g_bar).potential;
    } else if (mFormulation == Formulation::ABC || mFormulation == Formulation::ABCPotential) {
        const auto abc = BeamContactKinematics::ComputeABCWeight(
            x[1] - x[0], x[3] - x[2], mAlpha1Rad, mAlpha2Rad);
        return eval_line_potential(mLineForceScale * abc.weight_line)
               + eval_point_potential(mPointForceScale * abc.weight_point);
    }
    return 0.0;
}

double BeamToBeamContactCondition::CalculateMaxPenetrationRatio(
    const ProcessInfo& rCurrentProcessInfo) const
{
    std::array<Vec3, kNumNodes> x;
    GetCurrentNodalPositions(x);

    double r1 = 0.0;
    double r2 = 0.0;
    ResolveRadii(r1, r2);
    const double r_min = std::min(r1, r2);
    if (r_min <= 0.0) {
        return 0.0;
    }

    double max_pen = 0.0;
    auto record_gap = [&](const double Gap) {
        if (Gap < 0.0) {
            max_pen = std::max(max_pen, -Gap / r_min);
        }
    };

    if (mFormulation == Formulation::PointOnly || mFormulation == Formulation::ABC ||
        mFormulation == Formulation::ABCPotential) {
        const auto proj = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(
            x[0], x[1], x[2], x[3], mParallelTol, 0.0);
        if (!proj.is_degenerate && !proj.is_parallel && proj.is_inside_segments) {
            record_gap(proj.distance - r1 - r2);
        }
    }
    if (mFormulation == Formulation::LineOnly || mFormulation == Formulation::ABC ||
        mFormulation == Formulation::ABCPotential) {
        const GaussRule rule = GetGaussLegendreRule(mGaussPoints);
        const double inv_nseg = 1.0 / static_cast<double>(mNumSubsegments);
        for (int seg = 0; seg < mNumSubsegments; ++seg) {
            const double seg_start = static_cast<double>(seg) * inv_nseg;
            for (int gp = 0; gp < rule.n; ++gp) {
                const double xi_g = seg_start + 0.5 * (rule.xi[gp] + 1.0) * inv_nseg;
                const Vec3 r1_pt = (1.0 - xi_g) * x[0] + xi_g * x[1];
                const auto proj = BeamContactKinematics::ComputePointToSegmentClosestPoint(
                    r1_pt, x[2], x[3], 0.0);
                if (!proj.is_degenerate && proj.is_inside_segment) {
                    record_gap(proj.distance - r1 - r2);
                }
            }
        }
    } else if (mFormulation == Formulation::Endpoint) {
        const double xi_ep = (mEndpointNodeIndex == 0) ? 0.0 : 1.0;
        const Vec3 r1_pt = (1.0 - xi_ep) * x[0] + xi_ep * x[1];
        const auto proj = BeamContactKinematics::ComputePointToSegmentClosestPoint(
            r1_pt, x[2], x[3], 0.0);
        if (!proj.is_degenerate && proj.is_inside_segment) {
            record_gap(proj.distance - r1 - r2);
        }
    }
    return max_pen;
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

    if (mFormulation == Formulation::PointOnly ||
        mFormulation == Formulation::Endpoint ||
        mFormulation == Formulation::ABC ||
        mFormulation == Formulation::ABCPotential) {
        const double eps_point = ResolvePenaltyPoint();
        KRATOS_ERROR_IF(eps_point <= 0.0)
            << "BeamToBeamContactCondition #" << Id()
            << ": BEAM_CONTACT_PENALTY_POINT must be strictly positive (got " << eps_point << ")."
            << std::endl;
    }

    if (mFormulation == Formulation::LineOnly || mFormulation == Formulation::ABC ||
        mFormulation == Formulation::ABCPotential) {
        const double eps_line = ResolvePenaltyLine();
        KRATOS_ERROR_IF(eps_line <= 0.0)
            << "BeamToBeamContactCondition #" << Id()
            << ": BEAM_CONTACT_PENALTY_LINE must be strictly positive (got " << eps_line << ")."
            << std::endl;
        KRATOS_ERROR_IF(mGaussPoints < 1 || mGaussPoints > 5)
            << "BeamToBeamContactCondition #" << Id()
            << ": gauss_points_per_segment must be in [1, 5], got " << mGaussPoints << "." << std::endl;
        KRATOS_ERROR_IF(mNumSubsegments < 1)
            << "BeamToBeamContactCondition #" << Id()
            << ": integration_subsegments must be >= 1, got " << mNumSubsegments << "." << std::endl;
    }

    if (mFormulation == Formulation::ABC || mFormulation == Formulation::ABCPotential) {
        KRATOS_ERROR_IF(mAlpha1Rad <= 0.0 || mAlpha2Rad <= mAlpha1Rad || mAlpha2Rad >= 0.5 * Globals::Pi)
            << "BeamToBeamContactCondition #" << Id()
            << ": ABC angles must satisfy 0 < alpha_1 < alpha_2 < 90 deg." << std::endl;
    }

    if (mFormulation == Formulation::Endpoint) {
        KRATOS_ERROR_IF(mEndpointNodeIndex != 0 && mEndpointNodeIndex != 1)
            << "BeamToBeamContactCondition #" << Id()
            << ": endpoint node index must be 0 or 1, got " << mEndpointNodeIndex << "." << std::endl;
    }

    return 0;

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
    rSerializer.save("Alpha1Rad", mAlpha1Rad);
    rSerializer.save("Alpha2Rad", mAlpha2Rad);
    rSerializer.save("GaussPoints", mGaussPoints);
    rSerializer.save("NumSubsegments", mNumSubsegments);
    rSerializer.save("EndpointNodeIndex", mEndpointNodeIndex);
    rSerializer.save("LineForceScale", mLineForceScale);
    rSerializer.save("PointForceScale", mPointForceScale);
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
    rSerializer.load("Alpha1Rad", mAlpha1Rad);
    rSerializer.load("Alpha2Rad", mAlpha2Rad);
    rSerializer.load("GaussPoints", mGaussPoints);
    rSerializer.load("NumSubsegments", mNumSubsegments);
    rSerializer.load("EndpointNodeIndex", mEndpointNodeIndex);
    rSerializer.load("LineForceScale", mLineForceScale);
    rSerializer.load("PointForceScale", mPointForceScale);
    rSerializer.load("ParallelTol", mParallelTol);
}

} // namespace Kratos
