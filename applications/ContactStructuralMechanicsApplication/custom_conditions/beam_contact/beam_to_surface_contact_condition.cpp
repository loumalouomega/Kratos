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
#include "custom_conditions/beam_contact/beam_to_surface_contact_condition.h"

namespace Kratos
{

namespace
{

using Vec3 = BeamContactKinematics::Vec3;

inline double Dot3(const Vec3& rU, const Vec3& rV)
{
    return rU[0] * rV[0] + rU[1] * rV[1] + rU[2] * rV[2];
}

struct GaussRule1D {
    int n = 0;
    const double* xi = nullptr;
    const double* w = nullptr;
};

GaussRule1D GetGaussRule(const int NumPoints)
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
            KRATOS_ERROR << "BeamToSurfaceContactCondition: unsupported gauss_points_per_segment = "
                         << NumPoints << " (supported: 1..5)." << std::endl;
    }
}

} // anonymous namespace

template<std::size_t TNumFacetNodes>
BeamToSurfaceContactCondition<TNumFacetNodes>::BeamToSurfaceContactCondition(
    IndexType NewId,
    GeometryType::Pointer pGeometry)
    : Condition(NewId, pGeometry)
{
}

template<std::size_t TNumFacetNodes>
BeamToSurfaceContactCondition<TNumFacetNodes>::BeamToSurfaceContactCondition(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties)
    : Condition(NewId, pGeometry, pProperties)
{
}

template<std::size_t TNumFacetNodes>
Condition::Pointer BeamToSurfaceContactCondition<TNumFacetNodes>::Create(
    IndexType NewId,
    NodesArrayType const& rThisNodes,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<BeamToSurfaceContactCondition<TNumFacetNodes>>(
        NewId, GetGeometry().Create(rThisNodes), pProperties);
}

template<std::size_t TNumFacetNodes>
Condition::Pointer BeamToSurfaceContactCondition<TNumFacetNodes>::Create(
    IndexType NewId,
    GeometryType::Pointer pGeom,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<BeamToSurfaceContactCondition<TNumFacetNodes>>(
        NewId, pGeom, pProperties);
}

template<std::size_t TNumFacetNodes>
void BeamToSurfaceContactCondition<TNumFacetNodes>::EquationIdVector(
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

template<std::size_t TNumFacetNodes>
void BeamToSurfaceContactCondition<TNumFacetNodes>::GetDofList(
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

template<std::size_t TNumFacetNodes>
void BeamToSurfaceContactCondition<TNumFacetNodes>::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateConditionSystem(
        rLeftHandSideMatrix, rRightHandSideVector, rCurrentProcessInfo, true, true);
}

template<std::size_t TNumFacetNodes>
void BeamToSurfaceContactCondition<TNumFacetNodes>::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    VectorType dummy_rhs;
    CalculateConditionSystem(
        rLeftHandSideMatrix, dummy_rhs, rCurrentProcessInfo, true, false);
}

template<std::size_t TNumFacetNodes>
void BeamToSurfaceContactCondition<TNumFacetNodes>::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    MatrixType dummy_lhs;
    CalculateConditionSystem(
        dummy_lhs, rRightHandSideVector, rCurrentProcessInfo, false, true);
}

template<std::size_t TNumFacetNodes>
double BeamToSurfaceContactCondition<TNumFacetNodes>::ResolveRadius() const
{
    if (mHasExplicitRadius) {
        return mRadius;
    }
    const auto& r_props = GetProperties();
    if (r_props.Has(BEAM_CONTACT_RADIUS)) {
        return r_props[BEAM_CONTACT_RADIUS];
    }
    if (r_props.Has(CROSS_AREA) && r_props[CROSS_AREA] > 0.0) {
        KRATOS_WARNING_FIRST_N("BeamToSurfaceContactCondition", 1)
            << "BEAM_CONTACT_RADIUS not found on Properties; falling back to sqrt(CROSS_AREA / pi)."
            << std::endl;
        return std::sqrt(r_props[CROSS_AREA] / Globals::Pi);
    }
    return 0.0;
}

template<std::size_t TNumFacetNodes>
double BeamToSurfaceContactCondition<TNumFacetNodes>::ResolvePenaltySurface() const
{
    if (mHasExplicitPenaltySurface) {
        return mPenaltySurface;
    }
    const auto& r_props = GetProperties();
    return r_props.Has(BEAM_CONTACT_PENALTY_SURFACE) ? r_props[BEAM_CONTACT_PENALTY_SURFACE] : 0.0;
}

template<std::size_t TNumFacetNodes>
double BeamToSurfaceContactCondition<TNumFacetNodes>::ResolveRegularizationGap(const double Radius) const
{
    if (mHasExplicitRegularizationGap) {
        return mRegularizationGap;
    }
    const auto& r_props = GetProperties();
    if (r_props.Has(BEAM_CONTACT_REGULARIZATION_GAP)) {
        return r_props[BEAM_CONTACT_REGULARIZATION_GAP];
    }
    return 0.1 * Radius;
}

template<std::size_t TNumFacetNodes>
void BeamToSurfaceContactCondition<TNumFacetNodes>::GetCurrentNodalPositions(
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

template<std::size_t TNumFacetNodes>
double BeamToSurfaceContactCondition<TNumFacetNodes>::GetReferenceLengthBeam() const
{
    const auto& r_geom = GetGeometry();
    return norm_2(r_geom[1].GetInitialPosition() - r_geom[0].GetInitialPosition());
}

template<std::size_t TNumFacetNodes>
BeamContactKinematics::PointToFacetResult
BeamToSurfaceContactCondition<TNumFacetNodes>::ProjectPointToFacet(
    const Vec3& rPoint,
    const std::array<Vec3, kNumNodes>& rX) const
{
    if constexpr (TNumFacetNodes == 3) {
        return BeamContactKinematics::ComputePointToTriangleClosestPoint(
            rPoint, rX[2], rX[3], rX[4]);
    } else {
        return BeamContactKinematics::ComputePointToQuadClosestPoint(
            rPoint, rX[2], rX[3], rX[4], rX[5]);
    }
}

template<std::size_t TNumFacetNodes>
void BeamToSurfaceContactCondition<TNumFacetNodes>::CalculateConditionSystem(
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

    const double R = ResolveRadius();
    const double eps_surf = ResolvePenaltySurface();
    const double g_bar = ResolveRegularizationGap(R);
    const double L0 = GetReferenceLengthBeam();

    if (eps_surf > 0.0 && R > 0.0 && L0 > 0.0) {
        const GaussRule1D rule = GetGaussRule(mGaussPoints);
        const double half_ds = 0.5 * L0;
        for (int gp = 0; gp < rule.n; ++gp) {
            if ((mActiveGaussPointMask & (1u << gp)) == 0u) {
                continue;
            }
            const double xi_beam = 0.5 * (rule.xi[gp] + 1.0);
            const double w_gp = rule.w[gp] * half_ds;
            if (mUseAveragedNormals) {
                AddAveragedNormalGaussPointContribution(
                    x, xi_beam, R, eps_surf, g_bar, w_gp, lhs, rhs, ComputeLHS, ComputeRHS);
            } else {
                AddGaussPointContribution(
                    x, xi_beam, R, eps_surf, g_bar, w_gp, lhs, rhs, ComputeLHS, ComputeRHS);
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

template<std::size_t TNumFacetNodes>
void BeamToSurfaceContactCondition<TNumFacetNodes>::AddGaussPointContribution(
    const std::array<Vec3, kNumNodes>& rX,
    const double XiBeam,
    const double Radius,
    const double PenaltySurface,
    const double RegularizationGap,
    const double Weight,
    BoundedMatrix<double, kMatrixSize, kMatrixSize>& rLHS,
    array_1d<double, kMatrixSize>& rRHS,
    const bool ComputeLHS,
    const bool ComputeRHS) const
{
    const Vec3 r_beam = (1.0 - XiBeam) * rX[0] + XiBeam * rX[1];
    const auto proj = ProjectPointToFacet(r_beam, rX);
    if (proj.is_degenerate) {
        return;
    }

    // Robustness limit (Section 5.7): centreline must not cross the solid surface (|g| < R)
    KRATOS_ERROR_IF(proj.sign < 0.0 || proj.distance <= 1.0e-15)
        << Info() << " #" << Id()
        << ": beam centreline crossed or lies on solid surface (sign=" << proj.sign
        << ", dist=" << proj.distance << ", R=" << Radius
        << "). Reduce step size or tighten max_increment_ratio." << std::endl;

    const double gap = proj.signed_distance - Radius;
    const auto law = BeamContactKinematics::EvaluatePenaltyLaw(gap, PenaltySurface, RegularizationGap);
    if (!law.is_active) {
        return;
    }

    const double p = Weight * law.pressure;
    const double k = Weight * law.stiffness;
    const double dist = proj.distance;
    const double inv_dist = 1.0 / dist;
    const Vec3& n = proj.normal;
    const Vec3& d = proj.d;

    // Shape functions and nodal coefficients c = [1-xi_b, xi_b, -N_0, ..., -N_{m-1}]
    std::array<double, kNumNodes> c;
    c[0] = 1.0 - XiBeam;
    c[1] = XiBeam;
    if constexpr (TNumFacetNodes == 3) {
        const auto N = BeamContactKinematics::TriangleShapeFunctions(proj.xi, proj.eta);
        c[2] = -N[0];
        c[3] = -N[1];
        c[4] = -N[2];
    } else {
        const auto N = BeamContactKinematics::QuadShapeFunctions(proj.xi, proj.eta);
        c[2] = -N[0];
        c[3] = -N[1];
        c[4] = -N[2];
        c[5] = -N[3];
    }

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

    // Projection operator Pn = (I - n x n) / ||r - x_s||
    BoundedMatrix<double, kDim, kDim> Pn;
    for (SizeType r = 0; r < kDim; ++r) {
        for (SizeType s = 0; s < kDim; ++s) {
            Pn(r, s) = ((r == s ? 1.0 : 0.0) - n[r] * n[s]) * inv_dist;
        }
    }

    std::array<BoundedMatrix<double, kDim, kDim>, kNumNodes> dn_dx;
    std::array<std::array<Vec3, kNumNodes>, kNumNodes> dc_dx;
    for (SizeType i = 0; i < kNumNodes; ++i) {
        for (SizeType j = 0; j < kNumNodes; ++j) {
            dc_dx[i][j] = ZeroVector(3);
        }
    }

    if (proj.projection_type == BeamContactKinematics::FacetProjectionType::Vertex) {
        // Vertex case: zeta is fixed -> dc/dx = 0, dn/dx_J = c_J * Pn
        for (SizeType j = 0; j < kNumNodes; ++j) {
            noalias(dn_dx[j]) = c[j] * Pn;
        }
    } else if (proj.projection_type == BeamContactKinematics::FacetProjectionType::Edge) {
        // Edge case: 1D projection along straight edge (v0 -> v1)
        const int e = proj.local_entity_index;
        const int v0 = e;
        const int v1 = (e + 1) % static_cast<int>(kNumFacetNodes);
        const SizeType node0 = kNumBeamNodes + static_cast<SizeType>(v0);
        const SizeType node1 = kNumBeamNodes + static_cast<SizeType>(v1);

        const Vec3 b = rX[node1] - rX[node0];
        const double inv_bb = 1.0 / Dot3(b, b);

        Vec3 Pn_b = ZeroVector(3);
        for (SizeType r = 0; r < kDim; ++r) {
            for (SizeType s = 0; s < kDim; ++s) {
                Pn_b[r] += Pn(r, s) * b[s];
            }
        }

        for (SizeType j = 0; j < kNumNodes; ++j) {
            const double s_e = (j == node0) ? -1.0 : ((j == node1) ? 1.0 : 0.0);
            const Vec3 g_t = (s_e * d + c[j] * b) * inv_bb;

            for (SizeType r = 0; r < kDim; ++r) {
                for (SizeType s = 0; s < kDim; ++s) {
                    dn_dx[j](r, s) = c[j] * Pn(r, s) - Pn_b[r] * g_t[s];
                }
            }
            // c[node0] = -(1 - t) => dc/dx = +g_t; c[node1] = -t => dc/dx = -g_t
            noalias(dc_dx[node0][j]) =  g_t;
            noalias(dc_dx[node1][j]) = -g_t;
        }
    } else {
        // Face case: 2D surface projection solving A_{ab} d(zeta_b) = x_{s,a}.d(df) + d(x_{s,a}).d
        Vec3 xs_xi = ZeroVector(3);
        Vec3 xs_eta = ZeroVector(3);
        Vec3 xs_xieta = ZeroVector(3);
        std::array<double, kNumFacetNodes> dN_dxi;
        std::array<double, kNumFacetNodes> dN_deta;

        if constexpr (TNumFacetNodes == 3) {
            xs_xi = rX[3] - rX[2];
            xs_eta = rX[4] - rX[2];
            dN_dxi = {-1.0, 1.0, 0.0};
            dN_deta = {-1.0, 0.0, 1.0};
        } else {
            Vec3 dummy_xs = ZeroVector(3);
            BeamContactKinematics::EvaluateQuadKinematics(
                rX[2], rX[3], rX[4], rX[5], proj.xi, proj.eta,
                dummy_xs, xs_xi, xs_eta, xs_xieta);
            dN_dxi = {
                -0.25 * (1.0 - proj.eta),  0.25 * (1.0 - proj.eta),
                 0.25 * (1.0 + proj.eta), -0.25 * (1.0 + proj.eta)
            };
            dN_deta = {
                -0.25 * (1.0 - proj.xi), -0.25 * (1.0 + proj.xi),
                 0.25 * (1.0 + proj.xi),  0.25 * (1.0 - proj.xi)
            };
        }

        const double a00 = Dot3(xs_xi, xs_xi);
        const double a11 = Dot3(xs_eta, xs_eta);
        const double a01 = Dot3(xs_xi, xs_eta) - Dot3(xs_xieta, d);
        const double inv_det = 1.0 / (a00 * a11 - a01 * a01);

        Vec3 Pn_xi = ZeroVector(3);
        Vec3 Pn_eta = ZeroVector(3);
        for (SizeType r = 0; r < kDim; ++r) {
            for (SizeType s = 0; s < kDim; ++s) {
                Pn_xi[r] += Pn(r, s) * xs_xi[s];
                Pn_eta[r] += Pn(r, s) * xs_eta[s];
            }
        }

        for (SizeType j = 0; j < kNumNodes; ++j) {
            Vec3 rhs0 = c[j] * xs_xi;
            Vec3 rhs1 = c[j] * xs_eta;
            if (j >= kNumBeamNodes) {
                const SizeType fk = j - kNumBeamNodes;
                noalias(rhs0) += dN_dxi[fk] * d;
                noalias(rhs1) += dN_deta[fk] * d;
            }

            const Vec3 g_xi = (a11 * rhs0 - a01 * rhs1) * inv_det;
            const Vec3 g_eta = (-a01 * rhs0 + a00 * rhs1) * inv_det;

            for (SizeType r = 0; r < kDim; ++r) {
                for (SizeType s = 0; s < kDim; ++s) {
                    dn_dx[j](r, s) = c[j] * Pn(r, s) - Pn_xi[r] * g_xi[s] - Pn_eta[r] * g_eta[s];
                }
            }

            for (SizeType fk = 0; fk < kNumFacetNodes; ++fk) {
                noalias(dc_dx[kNumBeamNodes + fk][j]) = -(dN_dxi[fk] * g_xi + dN_deta[fk] * g_eta);
            }
        }
    }

    // Assemble LHS_{IJ} = c_I c_J k (n x n) - c_I p (dn/dx_J) - p (n x dc_I/dx_J)
    for (SizeType i = 0; i < kNumNodes; ++i) {
        const SizeType row_base = i * kDim;
        for (SizeType j = 0; j < kNumNodes; ++j) {
            const SizeType col_base = j * kDim;
            const double k_coeff = c[i] * c[j] * k;
            const double p_ci = c[i] * p;
            const Vec3& r_dc = dc_dx[i][j];

            for (SizeType r = 0; r < kDim; ++r) {
                for (SizeType s = 0; s < kDim; ++s) {
                    rLHS(row_base + r, col_base + s) +=
                        k_coeff * n[r] * n[s]
                        - p_ci * dn_dx[j](r, s)
                        - p * n[r] * r_dc[s];
                }
            }
        }
    }
}

template<std::size_t TNumFacetNodes>
double BeamToSurfaceContactCondition<TNumFacetNodes>::CalculateContactPotential(
    const ProcessInfo& rCurrentProcessInfo) const
{
    std::array<Vec3, kNumNodes> x;
    GetCurrentNodalPositions(x);

    const double R = ResolveRadius();
    const double eps_surf = ResolvePenaltySurface();
    const double g_bar = ResolveRegularizationGap(R);
    const double L0 = GetReferenceLengthBeam();
    if (eps_surf <= 0.0 || R <= 0.0 || L0 <= 0.0) {
        return 0.0;
    }

    const GaussRule1D rule = GetGaussRule(mGaussPoints);
    const double half_ds = 0.5 * L0;
    double pot = 0.0;
    for (int gp = 0; gp < rule.n; ++gp) {
        if ((mActiveGaussPointMask & (1u << gp)) == 0u) {
            continue;
        }
        const double xi_beam = 0.5 * (rule.xi[gp] + 1.0);
        const Vec3 r_beam = (1.0 - xi_beam) * x[0] + xi_beam * x[1];
        const auto proj = ProjectPointToFacet(r_beam, x);
        if (!proj.is_degenerate && proj.sign > 0.0) {
            const double gap = proj.signed_distance - R;
            pot += rule.w[gp] * half_ds
                   * BeamContactKinematics::EvaluatePenaltyLaw(gap, eps_surf, g_bar).potential;
        }
    }
    return pot;
}

template<std::size_t TNumFacetNodes>
double BeamToSurfaceContactCondition<TNumFacetNodes>::CalculateMaxPenetrationRatio(
    const ProcessInfo& rCurrentProcessInfo) const
{
    std::array<Vec3, kNumNodes> x;
    GetCurrentNodalPositions(x);

    const double R = ResolveRadius();
    if (R <= 0.0) {
        return 0.0;
    }

    const GaussRule1D rule = GetGaussRule(mGaussPoints);
    double max_pen = 0.0;
    for (int gp = 0; gp < rule.n; ++gp) {
        if ((mActiveGaussPointMask & (1u << gp)) == 0u) {
            continue;
        }
        const double xi_beam = 0.5 * (rule.xi[gp] + 1.0);
        const Vec3 r_beam = (1.0 - xi_beam) * x[0] + xi_beam * x[1];
        const auto proj = ProjectPointToFacet(r_beam, x);
        if (!proj.is_degenerate) {
            const double gap = proj.signed_distance - R;
            if (gap < 0.0) {
                max_pen = std::max(max_pen, -gap / R);
            }
        }
    }
    return max_pen;
}

template<std::size_t TNumFacetNodes>
int BeamToSurfaceContactCondition<TNumFacetNodes>::Check(
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(Id() < 1)
        << Info() << " found with Id " << Id() << " (must be >= 1)." << std::endl;

    const auto& r_geom = GetGeometry();
    KRATOS_ERROR_IF(r_geom.size() != kNumNodes)
        << Info() << " #" << Id() << " requires exactly " << kNumNodes
        << " nodes, got " << r_geom.size() << "." << std::endl;

    const double len = GetReferenceLengthBeam();
    KRATOS_ERROR_IF(len <= 1.0e-15)
        << Info() << " #" << Id() << " has zero-length beam segment." << std::endl;

    for (SizeType i = 0; i < kNumNodes; ++i) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_X, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Y, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Z, r_geom[i]);
    }

    const double R = ResolveRadius();
    KRATOS_ERROR_IF(R <= 0.0)
        << Info() << " #" << Id()
        << ": positive beam contact radius is required (set BEAM_CONTACT_RADIUS or CROSS_AREA)."
        << std::endl;

    const double g_bar = ResolveRegularizationGap(R);
    KRATOS_ERROR_IF(g_bar < 0.0)
        << Info() << " #" << Id()
        << ": BEAM_CONTACT_REGULARIZATION_GAP must be non-negative, got " << g_bar << "."
        << std::endl;

    const double eps_surf = ResolvePenaltySurface();
    KRATOS_ERROR_IF(eps_surf <= 0.0)
        << Info() << " #" << Id()
        << ": BEAM_CONTACT_PENALTY_SURFACE must be strictly positive (got " << eps_surf << ")."
        << std::endl;

    KRATOS_ERROR_IF(mGaussPoints < 1 || mGaussPoints > 5)
        << Info() << " #" << Id()
        << ": gauss_points_per_segment must be in [1, 5], got " << mGaussPoints << "." << std::endl;

    return 0;

    KRATOS_CATCH("")
}

template<std::size_t TNumFacetNodes>
void BeamToSurfaceContactCondition<TNumFacetNodes>::AddAveragedNormalGaussPointContribution(
    const std::array<Vec3, kNumNodes>& rX,
    const double XiBeam,
    const double Radius,
    const double PenaltySurface,
    const double RegularizationGap,
    const double Weight,
    BoundedMatrix<double, kMatrixSize, kMatrixSize>& rLHS,
    array_1d<double, kMatrixSize>& rRHS,
    const bool ComputeLHS,
    const bool ComputeRHS) const
{
    if (Weight <= 0.0 || PenaltySurface <= 0.0) {
        return;
    }

    // Resolve nodal averaged normals (explicit or from Node::GetValue(NORMAL))
    std::array<Vec3, TNumFacetNodes> nodal_n;
    const auto& r_geom = GetGeometry();
    for (SizeType k = 0; k < TNumFacetNodes; ++k) {
        if (mHasExplicitAveragedNormals) {
            nodal_n[k] = mAveragedNodalNormals[k];
        } else if (r_geom[2 + k].Has(NORMAL)) {
            const auto& r_n = r_geom[2 + k].GetValue(NORMAL);
            nodal_n[k] = Vec3{r_n[0], r_n[1], r_n[2]};
        } else {
            // Fallback to facet normal at center
            const auto proj0 = ProjectPointToFacet(rX[0], rX);
            nodal_n[k] = proj0.facet_normal;
        }
    }

    auto eval_gp_rhs = [&](const std::array<Vec3, kNumNodes>& rXEval,
                           array_1d<double, kMatrixSize>& rLocalRHS) -> bool {
        noalias(rLocalRHS) = ZeroVector(kMatrixSize);
        const Vec3 r_pt = (1.0 - XiBeam) * rXEval[0] + XiBeam * rXEval[1];
        const auto proj = ProjectPointToFacet(r_pt, rXEval);
        if (proj.is_degenerate) {
            return false;
        }

        std::array<double, TNumFacetNodes> Ns;
        if constexpr (TNumFacetNodes == 3) {
            const auto ns3 = BeamContactKinematics::TriangleShapeFunctions(proj.xi, proj.eta);
            for (SizeType k = 0; k < 3; ++k) Ns[k] = ns3[k];
        } else {
            const auto ns4 = BeamContactKinematics::QuadShapeFunctions(proj.xi, proj.eta);
            for (SizeType k = 0; k < 4; ++k) Ns[k] = ns4[k];
        }

        Vec3 n_tilde = ZeroVector(3);
        for (SizeType k = 0; k < TNumFacetNodes; ++k) {
            noalias(n_tilde) += Ns[k] * nodal_n[k];
        }
        const double n_norm = norm_2(n_tilde);
        if (n_norm <= 1.0e-15) {
            return false;
        }
        const Vec3 n_avg = n_tilde / n_norm;

        const double signed_dist = inner_prod(r_pt - proj.x_s, n_avg);
        KRATOS_ERROR_IF(signed_dist < -Radius)
            << Info() << " #" << Id()
            << ": beam centreline crossed to the negative side of the averaged-normal surface (signed_dist="
            << signed_dist << ")." << std::endl;

        const double gap = signed_dist - Radius;
        const auto law = BeamContactKinematics::EvaluatePenaltyLaw(gap, PenaltySurface, RegularizationGap);
        if (!law.is_active) {
            return false;
        }

        const Vec3 f = (Weight * law.pressure) * n_avg;
        for (SizeType c = 0; c < kDim; ++c) {
            rLocalRHS[0 + c] = (1.0 - XiBeam) * f[c];
            rLocalRHS[3 + c] = XiBeam * f[c];
            for (SizeType k = 0; k < TNumFacetNodes; ++k) {
                rLocalRHS[(2 + k) * kDim + c] = -Ns[k] * f[c];
            }
        }
        return true;
    };

    array_1d<double, kMatrixSize> gp_rhs;
    if (!eval_gp_rhs(rX, gp_rhs)) {
        return;
    }

    if (ComputeRHS) {
        noalias(rRHS) += gp_rhs;
    }

    if (ComputeLHS) {
        const double L_ref = std::max(1.0e-3, GetReferenceLengthBeam());
        const double h = 1.0e-7 * L_ref;
        std::array<Vec3, kNumNodes> x_tmp = rX;
        array_1d<double, kMatrixSize> rhs_p, rhs_m;
        for (SizeType J = 0; J < kMatrixSize; ++J) {
            const SizeType nj = J / kDim;
            const SizeType cj = J % kDim;
            const double orig = x_tmp[nj][cj];
            x_tmp[nj][cj] = orig + h;
            eval_gp_rhs(x_tmp, rhs_p);
            x_tmp[nj][cj] = orig - h;
            eval_gp_rhs(x_tmp, rhs_m);
            x_tmp[nj][cj] = orig;
            const double inv_2h = -0.5 / h;
            for (SizeType I = 0; I < kMatrixSize; ++I) {
                rLHS(I, J) += (rhs_p[I] - rhs_m[I]) * inv_2h;
            }
        }
    }
}

template<std::size_t TNumFacetNodes>
void BeamToSurfaceContactCondition<TNumFacetNodes>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition);
    rSerializer.save("Radius", mRadius);
    rSerializer.save("HasExplicitRadius", mHasExplicitRadius);
    rSerializer.save("PenaltySurface", mPenaltySurface);
    rSerializer.save("HasExplicitPenaltySurface", mHasExplicitPenaltySurface);
    rSerializer.save("RegularizationGap", mRegularizationGap);
    rSerializer.save("HasExplicitRegularizationGap", mHasExplicitRegularizationGap);
    rSerializer.save("GaussPoints", mGaussPoints);
    rSerializer.save("UseAveragedNormals", mUseAveragedNormals);
    rSerializer.save("HasExplicitAveragedNormals", mHasExplicitAveragedNormals);
}

template<std::size_t TNumFacetNodes>
void BeamToSurfaceContactCondition<TNumFacetNodes>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition);
    rSerializer.load("Radius", mRadius);
    rSerializer.load("HasExplicitRadius", mHasExplicitRadius);
    rSerializer.load("PenaltySurface", mPenaltySurface);
    rSerializer.load("HasExplicitPenaltySurface", mHasExplicitPenaltySurface);
    rSerializer.load("RegularizationGap", mRegularizationGap);
    rSerializer.load("HasExplicitRegularizationGap", mHasExplicitRegularizationGap);
    rSerializer.load("GaussPoints", mGaussPoints);
    rSerializer.load("UseAveragedNormals", mUseAveragedNormals);
    rSerializer.load("HasExplicitAveragedNormals", mHasExplicitAveragedNormals);
}

// Explicit template instantiations
template class BeamToSurfaceContactCondition<3>;
template class BeamToSurfaceContactCondition<4>;

} // namespace Kratos
