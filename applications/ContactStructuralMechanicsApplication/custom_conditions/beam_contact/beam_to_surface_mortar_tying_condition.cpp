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
#include "custom_conditions/beam_contact/beam_to_surface_mortar_tying_condition.h"

namespace Kratos
{

namespace
{
using Vec3 = BeamContactKinematics::Vec3;

struct MortarGaussRule {
    int n;
    double xi[5];
    double w[5];
};

MortarGaussRule GetMortarGaussRule(const int NumPoints)
{
    switch (NumPoints) {
        case 1: return {1, {0.0}, {2.0}};
        case 2: return {2, {-0.57735026918962576, 0.57735026918962576}, {1.0, 1.0}};
        case 3: return {3, {-0.77459666924148340, 0.0, 0.77459666924148340},
                        {0.55555555555555556, 0.88888888888888889, 0.55555555555555556}};
        case 4: return {4, {-0.86113631159405257, -0.33998104358485626,
                             0.33998104358485626,  0.86113631159405257},
                        {0.34785484513745386, 0.65214515486254614,
                         0.65214515486254614, 0.34785484513745386}};
        case 5:
        default:
            return {5, {-0.90617984593866399, -0.53846931010568309, 0.0,
                         0.53846931010568309,  0.90617984593866399},
                    {0.23692688505618909, 0.47862867049936647, 0.56888888888888889,
                     0.47862867049936647, 0.23692688505618909}};
    }
}
} // anonymous namespace

template <std::size_t TNumFacetNodes>
BeamToSurfaceMortarTyingCondition<TNumFacetNodes>::BeamToSurfaceMortarTyingCondition(
    IndexType NewId,
    GeometryType::Pointer pGeometry)
    : Condition(NewId, pGeometry)
{
}

template <std::size_t TNumFacetNodes>
BeamToSurfaceMortarTyingCondition<TNumFacetNodes>::BeamToSurfaceMortarTyingCondition(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties)
    : Condition(NewId, pGeometry, pProperties)
{
}

template <std::size_t TNumFacetNodes>
Condition::Pointer BeamToSurfaceMortarTyingCondition<TNumFacetNodes>::Create(
    IndexType NewId,
    NodesArrayType const& rThisNodes,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<BeamToSurfaceMortarTyingCondition<TNumFacetNodes>>(
        NewId, GetGeometry().Create(rThisNodes), pProperties);
}

template <std::size_t TNumFacetNodes>
Condition::Pointer BeamToSurfaceMortarTyingCondition<TNumFacetNodes>::Create(
    IndexType NewId,
    GeometryType::Pointer pGeom,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<BeamToSurfaceMortarTyingCondition<TNumFacetNodes>>(
        NewId, pGeom, pProperties);
}

template <std::size_t TNumFacetNodes>
void BeamToSurfaceMortarTyingCondition<TNumFacetNodes>::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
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
}

template <std::size_t TNumFacetNodes>
void BeamToSurfaceMortarTyingCondition<TNumFacetNodes>::GetDofList(
    DofsVectorType& rElementalDofList,
    const ProcessInfo& rCurrentProcessInfo) const
{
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
}

template <std::size_t TNumFacetNodes>
void BeamToSurfaceMortarTyingCondition<TNumFacetNodes>::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateConditionSystem(rLeftHandSideMatrix, rRightHandSideVector, rCurrentProcessInfo, true, true);
}

template <std::size_t TNumFacetNodes>
void BeamToSurfaceMortarTyingCondition<TNumFacetNodes>::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    VectorType dummy_rhs;
    CalculateConditionSystem(rLeftHandSideMatrix, dummy_rhs, rCurrentProcessInfo, true, false);
}

template <std::size_t TNumFacetNodes>
void BeamToSurfaceMortarTyingCondition<TNumFacetNodes>::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    MatrixType dummy_lhs;
    CalculateConditionSystem(dummy_lhs, rRightHandSideVector, rCurrentProcessInfo, false, true);
}

template <std::size_t TNumFacetNodes>
int BeamToSurfaceMortarTyingCondition<TNumFacetNodes>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY
    KRATOS_ERROR_IF(Id() < 1) << Info() << " has invalid Id " << Id() << std::endl;
    const auto& r_geom = GetGeometry();
    KRATOS_ERROR_IF(r_geom.size() != kNumNodes)
        << Info() << " requires " << kNumNodes << " nodes, got " << r_geom.size() << std::endl;
    for (SizeType i = 0; i < kNumNodes; ++i) {
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_X, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Y, r_geom[i]);
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Z, r_geom[i]);
    }
    const double eps = ResolvePenalty();
    KRATOS_ERROR_IF(eps <= 0.0)
        << Info() << " requires positive translational penalty, got " << eps << std::endl;
    return 0;
    KRATOS_CATCH("")
}

template <std::size_t TNumFacetNodes>
double BeamToSurfaceMortarTyingCondition<TNumFacetNodes>::ResolvePenalty() const
{
    if (mHasExplicitPenalty) {
        return mPenaltyTranslational;
    }
    const auto& r_props = GetProperties();
    if (r_props.Has(BEAM_CONTACT_PENALTY_SURFACE)) {
        return r_props[BEAM_CONTACT_PENALTY_SURFACE];
    }
    return 0.0;
}

template <std::size_t TNumFacetNodes>
void BeamToSurfaceMortarTyingCondition<TNumFacetNodes>::CalculateConditionSystem(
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

    const double eps_r = ResolvePenalty();
    if (eps_r <= 0.0 || mXiEnd <= mXiStart) {
        return;
    }

    const auto& r_geom = GetGeometry();
    std::array<Vec3, kNumNodes> X0, u;
    for (SizeType i = 0; i < kNumNodes; ++i) {
        const auto& p0 = r_geom[i].GetInitialPosition();
        X0[i] = Vec3{p0[0], p0[1], p0[2]};
        const auto& disp = r_geom[i].FastGetSolutionStepValue(DISPLACEMENT);
        u[i] = Vec3{disp[0], disp[1], disp[2]};
    }

    const double L0 = norm_2(X0[1] - X0[0]);
    if (L0 <= 1.0e-15) {
        return;
    }

    // Build scalar mortar coupling matrices D (2 x 2) and M (2 x kNumFacetNodes)
    // using dual linear mortar basis Phi_0(xi) = 2 - 3*xi, Phi_1(xi) = 3*xi - 1
    // so D is diagonal on [0, 1] and row sums satisfy sum_i D_ji = sum_k M_jk = int Phi_j ds.
    BoundedMatrix<double, 2, 2> D = ZeroMatrix(2, 2);
    BoundedMatrix<double, 2, kNumFacetNodes> M = ZeroMatrix(2, kNumFacetNodes);
    std::array<double, 2> row_sum = {0.0, 0.0};

    const MortarGaussRule rule = GetMortarGaussRule(mGaussPoints);
    const double d_xi = mXiEnd - mXiStart;
    const double half_ds = 0.5 * d_xi * L0;

    for (int gp = 0; gp < rule.n; ++gp) {
        const double xi = mXiStart + 0.5 * (rule.xi[gp] + 1.0) * d_xi;
        const double w_ds = rule.w[gp] * half_ds;

        const std::array<double, 2> N_b = {1.0 - xi, xi};
        const std::array<double, 2> Phi = {2.0 - 3.0 * xi, 3.0 * xi - 1.0};

        // Project reference beam point onto reference solid facet (material tying)
        const Vec3 r0 = N_b[0] * X0[0] + N_b[1] * X0[1];
        std::array<double, kNumFacetNodes> N_s;
        if constexpr (TNumFacetNodes == 3) {
            const auto proj = BeamContactKinematics::ComputePointToTriangleClosestPoint(
                r0, X0[2], X0[3], X0[4]);
            const auto ns = BeamContactKinematics::TriangleShapeFunctions(proj.xi, proj.eta);
            for (SizeType k = 0; k < 3; ++k) N_s[k] = ns[k];
        } else {
            const auto proj = BeamContactKinematics::ComputePointToQuadClosestPoint(
                r0, X0[2], X0[3], X0[4], X0[5]);
            const auto ns = BeamContactKinematics::QuadShapeFunctions(proj.xi, proj.eta);
            for (SizeType k = 0; k < 4; ++k) N_s[k] = ns[k];
        }

        for (SizeType j = 0; j < 2; ++j) {
            row_sum[j] += w_ds * Phi[j];
            for (SizeType i = 0; i < 2; ++i) {
                D(j, i) += w_ds * Phi[j] * N_b[i];
            }
            for (SizeType k = 0; k < kNumFacetNodes; ++k) {
                M(j, k) += w_ds * Phi[j] * N_s[k];
            }
        }
    }

    // Scaling kappa_j = 1 / (L0 / 2) = 2 / L0 (Steinbrecher et al. 2025)
    const double kappa = 2.0 / L0;

    // Combined scalar operator B (2 x kNumNodes): B_j = [D_j0, D_j1, -M_j0, ..., -M_j{m-1}]
    BoundedMatrix<double, 2, kNumNodes> B = ZeroMatrix(2, kNumNodes);
    for (SizeType j = 0; j < 2; ++j) {
        B(j, 0) = D(j, 0);
        B(j, 1) = D(j, 1);
        for (SizeType k = 0; k < kNumFacetNodes; ++k) {
            B(j, 2 + k) = -M(j, k);
        }
    }

    // Discrete mortar gap g_j = sum_a B(j, a) * u_a, multiplier lambda_j = eps_r * kappa * g_j
    // Energy Pi = 0.5 * eps_r * kappa * sum_j ||g_j||^2
    // RHS_a = -dPi/du_a = -sum_j B(j, a) * lambda_j
    // LHS_{a,b} = d^2Pi/(du_a du_b) = eps_r * kappa * sum_j B(j, a) * B(j, b) * I_3
    if (ComputeRHS) {
        std::array<Vec3, 2> lambda;
        for (SizeType j = 0; j < 2; ++j) {
            Vec3 g_j = ZeroVector(3);
            for (SizeType a = 0; a < kNumNodes; ++a) {
                noalias(g_j) += B(j, a) * u[a];
            }
            noalias(lambda[j]) = (eps_r * kappa) * g_j;
        }
        for (SizeType a = 0; a < kNumNodes; ++a) {
            const SizeType base = a * kDim;
            for (SizeType c = 0; c < kDim; ++c) {
                rRightHandSideVector[base + c] = -(B(0, a) * lambda[0][c] + B(1, a) * lambda[1][c]);
            }
        }
    }

    if (ComputeLHS) {
        const double scale = eps_r * kappa;
        for (SizeType a = 0; a < kNumNodes; ++a) {
            for (SizeType b = 0; b < kNumNodes; ++b) {
                const double coeff = scale * (B(0, a) * B(0, b) + B(1, a) * B(1, b));
                for (SizeType c = 0; c < kDim; ++c) {
                    rLeftHandSideMatrix(a * kDim + c, b * kDim + c) = coeff;
                }
            }
        }
    }
}

template <std::size_t TNumFacetNodes>
void BeamToSurfaceMortarTyingCondition<TNumFacetNodes>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition);
    rSerializer.save("PenaltyTranslational", mPenaltyTranslational);
    rSerializer.save("HasExplicitPenalty", mHasExplicitPenalty);
    rSerializer.save("GaussPoints", mGaussPoints);
    rSerializer.save("XiStart", mXiStart);
    rSerializer.save("XiEnd", mXiEnd);
}

template <std::size_t TNumFacetNodes>
void BeamToSurfaceMortarTyingCondition<TNumFacetNodes>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition);
    rSerializer.load("PenaltyTranslational", mPenaltyTranslational);
    rSerializer.load("HasExplicitPenalty", mHasExplicitPenalty);
    rSerializer.load("GaussPoints", mGaussPoints);
    rSerializer.load("XiStart", mXiStart);
    rSerializer.load("XiEnd", mXiEnd);
}

template class BeamToSurfaceMortarTyingCondition<3>;
template class BeamToSurfaceMortarTyingCondition<4>;

} // namespace Kratos
