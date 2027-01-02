//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    SandboxApplication contributors
//

// System includes
#include <algorithm>
#include <array>
#include <sstream>
#include <vector>

// Project includes
#include "includes/checks.h"
#include "includes/serializer.h"
#include "includes/variables.h"

// Application includes
#include "custom_elements/sandbox_element.h"
#include "custom_utilities/kernel_registry.h"
#include "sandbox_application_variables.h"

namespace Kratos {

namespace {

constexpr std::size_t kStackCoords = 81;   // up to 27 nodes * 3
constexpr std::size_t kStackDofs = 81;     // up to 27 nodes * 3 dofs
constexpr std::size_t kStackW = 256;
constexpr std::size_t kStackC = 64;

ConstitutiveLaw::StressMeasure DecodeStressMeasure(int StressMeasureCode)
{
    switch (StressMeasureCode) {
        case 1:
            return ConstitutiveLaw::StressMeasure_PK2;
        case 2:
            return ConstitutiveLaw::StressMeasure_PK1;
        case 3:
            return ConstitutiveLaw::StressMeasure_Kirchhoff;
        case 0:
        default:
            return ConstitutiveLaw::StressMeasure_Cauchy;
    }
}

struct SandboxClEvalContext {
    const Element::GeometryType* p_geom = nullptr;
    const Properties* p_props = nullptr;
    const ProcessInfo* p_process_info = nullptr;
    std::vector<ConstitutiveLaw::Pointer>* p_cl_vec = nullptr;
    std::vector<SandboxElement::ClGpCache>* p_cache = nullptr;
    bool cache_for_commit = false;
};

extern "C" void SandboxEvalConstitutiveLawCallback(
    void* pContext,
    std::size_t GpIndex,
    int StressMeasure,
    std::size_t StrainSize,
    const double* pStrainVoigt,
    const double* pDefGradF,
    std::size_t Dim,
    double DetF,
    int ComputeTangent,
    double* pStressVoigtOut,
    double* pTangentOut)
{
    auto* p_ctx = static_cast<SandboxClEvalContext*>(pContext);
    KRATOS_ERROR_IF(p_ctx == nullptr || p_ctx->p_cl_vec == nullptr)
        << "SandboxEvalConstitutiveLawCallback invoked with null context." << std::endl;
    KRATOS_ERROR_IF(GpIndex >= p_ctx->p_cl_vec->size())
        << "SandboxEvalConstitutiveLawCallback Gauss-point index " << GpIndex
        << " out of range (size=" << p_ctx->p_cl_vec->size() << ")." << std::endl;
    auto& rp_cl = (*p_ctx->p_cl_vec)[GpIndex];
    KRATOS_ERROR_IF(rp_cl == nullptr)
        << "SandboxEvalConstitutiveLawCallback null ConstitutiveLaw at gp " << GpIndex << "." << std::endl;

    ConstitutiveLaw::Parameters values(*p_ctx->p_geom, *p_ctx->p_props, *p_ctx->p_process_info);
    Flags& r_opts = values.GetOptions();
    r_opts.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
    r_opts.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    r_opts.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, ComputeTangent != 0);

    Vector strain(StrainSize);
    for (std::size_t i = 0; i < StrainSize; ++i) {
        strain[i] = pStrainVoigt[i];
    }
    values.SetStrainVector(strain);

    Matrix def_grad;
    if (pDefGradF != nullptr && Dim > 0) {
        def_grad.resize(Dim, Dim, false);
        for (std::size_t i = 0; i < Dim; ++i) {
            for (std::size_t j = 0; j < Dim; ++j) {
                def_grad(i, j) = pDefGradF[i * Dim + j];
            }
        }
        values.SetDeformationGradientF(def_grad);
        values.SetDeterminantF(DetF);
    }

    Vector stress(StrainSize, 0.0);
    values.SetStressVector(stress);

    Matrix tangent;
    if (ComputeTangent != 0) {
        tangent.resize(StrainSize, StrainSize, false);
        noalias(tangent) = ZeroMatrix(StrainSize, StrainSize);
    }
    values.SetConstitutiveMatrix(tangent);

    rp_cl->CalculateMaterialResponse(values, DecodeStressMeasure(StressMeasure));

    if (pStressVoigtOut != nullptr) {
        for (std::size_t i = 0; i < StrainSize; ++i) {
            pStressVoigtOut[i] = stress[i];
        }
    }
    if (ComputeTangent != 0 && pTangentOut != nullptr) {
        for (std::size_t i = 0; i < StrainSize; ++i) {
            for (std::size_t j = 0; j < StrainSize; ++j) {
                pTangentOut[i * StrainSize + j] = tangent(i, j);
            }
        }
    }

    if (p_ctx->cache_for_commit && p_ctx->p_cache != nullptr) {
        if (p_ctx->p_cache->size() < p_ctx->p_cl_vec->size()) {
            p_ctx->p_cache->resize(p_ctx->p_cl_vec->size());
        }
        auto& r_slot = (*p_ctx->p_cache)[GpIndex];
        r_slot.stress_measure = StressMeasure;
        r_slot.dim = Dim;
        r_slot.det_f = DetF;
        r_slot.strain = strain;
        if (pDefGradF != nullptr && Dim > 0) {
            r_slot.def_grad = def_grad;
        } else {
            r_slot.def_grad.resize(0, 0, false);
        }
        r_slot.valid = true;
    }
}

} // anonymous namespace

SandboxElement::SandboxElement(IndexType NewId)
    : BaseType(NewId)
{
}

SandboxElement::SandboxElement(IndexType NewId, GeometryType::Pointer pGeometry)
    : BaseType(NewId, pGeometry)
{
}

SandboxElement::SandboxElement(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties)
    : BaseType(NewId, pGeometry, pProperties)
{
}

SandboxElement::SandboxElement(const SandboxElement& rOther)
    : BaseType(rOther),
      mpBundle(rOther.mpBundle),
      mCachedKernelId(rOther.mCachedKernelId),
      mSavedKernelKey(rOther.mSavedKernelKey),
      mDofSigns(rOther.mDofSigns),
      mDofPerm(rOther.mDofPerm),
      mCellPermutation(rOther.mCellPermutation),
      mTrialState(rOther.mTrialState),
      mCommittedState(rOther.mCommittedState)
{
}

SandboxElement& SandboxElement::operator=(const SandboxElement& rOther)
{
    BaseType::operator=(rOther);
    mpBundle = rOther.mpBundle;
    mCachedKernelId = rOther.mCachedKernelId;
    mSavedKernelKey = rOther.mSavedKernelKey;
    mDofSigns = rOther.mDofSigns;
    mDofPerm = rOther.mDofPerm;
    mCellPermutation = rOther.mCellPermutation;
    mTrialState = rOther.mTrialState;
    mCommittedState = rOther.mCommittedState;
    return *this;
}

Element::Pointer SandboxElement::Create(
    IndexType NewId,
    NodesArrayType const& ThisNodes,
    PropertiesType::Pointer pProperties) const
{
    KRATOS_TRY
    return Kratos::make_intrusive<SandboxElement>(
        NewId, GetGeometry().Create(ThisNodes), pProperties);
    KRATOS_CATCH("")
}

Element::Pointer SandboxElement::Create(
    IndexType NewId,
    GeometryType::Pointer pGeom,
    PropertiesType::Pointer pProperties) const
{
    KRATOS_TRY
    return Kratos::make_intrusive<SandboxElement>(NewId, pGeom, pProperties);
    KRATOS_CATCH("")
}

Element::Pointer SandboxElement::Clone(
    IndexType NewId,
    NodesArrayType const& ThisNodes) const
{
    KRATOS_TRY
    auto p_new = Kratos::make_intrusive<SandboxElement>(
        NewId, GetGeometry().Create(ThisNodes), pGetProperties());
    p_new->SetData(this->GetData());
    p_new->Set(Flags(*this));
    p_new->mpBundle = mpBundle;
    p_new->mCachedKernelId = mCachedKernelId;
    p_new->mSavedKernelKey = mSavedKernelKey;
    p_new->mDofSigns = mDofSigns;
    p_new->mDofPerm = mDofPerm;
    p_new->mCellPermutation = mCellPermutation;
    p_new->mTrialState = mTrialState;
    p_new->mCommittedState = mCommittedState;
    return p_new;
    KRATOS_CATCH("")
}

void SandboxElement::SetDofTransform(
    const std::vector<double>& rDofSigns,
    const std::vector<std::size_t>& rDofPerm,
    std::uint8_t CellPermutation)
{
    mDofSigns = rDofSigns;
    mDofPerm = rDofPerm;
    mCellPermutation = CellPermutation;
}

void SandboxElement::SetCommittedState(const std::vector<double>& rState)
{
    mCommittedState = rState;
    mTrialState = rState;
}

void SandboxElement::SetCustomQuadrature(
    const std::vector<double>& rQpts3D,
    const std::vector<double>& rQwts)
{
    KRATOS_ERROR_IF(rQpts3D.size() != 3 * rQwts.size())
        << "SandboxElement #" << this->Id()
        << " SetCustomQuadrature size mismatch: qpts must have 3 * qwts.size() entries." << std::endl;
    mUseCustomQuadrature = true;
    mCustomQpts = rQpts3D;
    mCustomQwts = rQwts;
}

void SandboxElement::ClearCustomQuadrature()
{
    mUseCustomQuadrature = false;
    mCustomQpts.clear();
    mCustomQwts.clear();
}

void SandboxElement::EnsureConstitutiveLawsInitialized(const SandboxKernelBundle& rBundle) const
{
    if (!rBundle.use_constitutive_law || rBundle.num_gauss_points == 0) {
        return;
    }
    if (mConstitutiveLawVector.size() == rBundle.num_gauss_points) {
        return;
    }
    KRATOS_ERROR_IF_NOT(this->HasProperties() && this->GetProperties().Has(CONSTITUTIVE_LAW))
        << "SandboxElement #" << this->Id()
        << " requires CONSTITUTIVE_LAW on Properties because kernel bundle '"
        << rBundle.key << "' uses a Kratos ConstitutiveLaw." << std::endl;
    const auto& r_proto_cl = this->GetProperties().GetValue(CONSTITUTIVE_LAW);
    KRATOS_ERROR_IF(r_proto_cl == nullptr)
        << "SandboxElement #" << this->Id()
        << " has a null CONSTITUTIVE_LAW pointer on Properties." << std::endl;

    mConstitutiveLawVector.resize(rBundle.num_gauss_points);
    const auto& r_geom = GetGeometry();
    const Matrix& r_N = r_geom.ShapeFunctionsValues();
    for (std::size_t gp = 0; gp < rBundle.num_gauss_points; ++gp) {
        mConstitutiveLawVector[gp] = r_proto_cl->Clone();
        Vector n_gp = (gp < r_N.size1())
                          ? Vector(row(r_N, gp))
                          : Vector(r_geom.size(), 1.0 / static_cast<double>(r_geom.size()));
        mConstitutiveLawVector[gp]->InitializeMaterial(
            this->GetProperties(), r_geom, n_gp);
    }
    mLastClCache.assign(rBundle.num_gauss_points, ClGpCache{});
}

void SandboxElement::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    const auto& r_bundle = ResolveBundle();

    const std::size_t total_state = r_bundle.num_gauss_points * r_bundle.state_stride;
    if (total_state > 0) {
        if (mCommittedState.size() != total_state) {
            mCommittedState.assign(total_state, 0.0);
        }
        mTrialState = mCommittedState;
    }

    if (r_bundle.use_constitutive_law && r_bundle.num_gauss_points > 0 &&
        this->HasProperties() && this->GetProperties().Has(CONSTITUTIVE_LAW)) {
        EnsureConstitutiveLawsInitialized(r_bundle);
    }
    (void)rCurrentProcessInfo;
    KRATOS_CATCH("")
}

void SandboxElement::InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    if (!mCommittedState.empty()) {
        mTrialState = mCommittedState;
    }
    if (!mConstitutiveLawVector.empty() && this->HasProperties()) {
        const auto& r_geom = GetGeometry();
        const auto& r_props = GetProperties();
        for (std::size_t gp = 0; gp < mConstitutiveLawVector.size(); ++gp) {
            auto& rp_cl = mConstitutiveLawVector[gp];
            if (rp_cl == nullptr || !rp_cl->RequiresInitializeMaterialResponse()) {
                continue;
            }
            ConstitutiveLaw::Parameters values(r_geom, r_props, rCurrentProcessInfo);
            const int measure = (gp < mLastClCache.size() && mLastClCache[gp].valid)
                                    ? mLastClCache[gp].stress_measure
                                    : 0;
            rp_cl->InitializeMaterialResponse(values, DecodeStressMeasure(measure));
        }
    }
    KRATOS_CATCH("")
}

void SandboxElement::FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    if (!mTrialState.empty()) {
        mCommittedState = mTrialState;
    }
    if (!mConstitutiveLawVector.empty() && this->HasProperties()) {
        const auto& r_geom = GetGeometry();
        const auto& r_props = GetProperties();
        for (std::size_t gp = 0; gp < mConstitutiveLawVector.size(); ++gp) {
            auto& rp_cl = mConstitutiveLawVector[gp];
            if (rp_cl == nullptr || !rp_cl->RequiresFinalizeMaterialResponse()) {
                continue;
            }
            if (gp >= mLastClCache.size() || !mLastClCache[gp].valid) {
                continue;
            }
            const auto& r_slot = mLastClCache[gp];
            ConstitutiveLaw::Parameters values(r_geom, r_props, rCurrentProcessInfo);
            Flags& r_opts = values.GetOptions();
            r_opts.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
            r_opts.Set(ConstitutiveLaw::COMPUTE_STRESS, false);
            r_opts.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, false);
            Vector strain = r_slot.strain;
            values.SetStrainVector(strain);
            if (r_slot.def_grad.size1() > 0 && r_slot.def_grad.size2() > 0) {
                Matrix F = r_slot.def_grad;
                values.SetDeformationGradientF(F);
                values.SetDeterminantF(r_slot.det_f);
            }
            Vector dummy_stress(strain.size(), 0.0);
            values.SetStressVector(dummy_stress);
            rp_cl->FinalizeMaterialResponse(values, DecodeStressMeasure(r_slot.stress_measure));
        }
    }
    KRATOS_CATCH("")
}

const SandboxKernelBundle& SandboxElement::ResolveBundle() const
{
    int kernel_id = -1;
    std::string kernel_key = mSavedKernelKey;

    if (this->Has(SANDBOX_KERNEL_ID)) {
        kernel_id = this->GetValue(SANDBOX_KERNEL_ID);
    } else if (this->HasProperties() && this->GetProperties().Has(SANDBOX_KERNEL_ID)) {
        kernel_id = this->GetProperties().GetValue(SANDBOX_KERNEL_ID);
    }

    if (mpBundle != nullptr && kernel_id >= 0 && mCachedKernelId == kernel_id) {
        return *mpBundle;
    }

    const auto& r_reg = KernelRegistry::Instance();
    if (kernel_id >= 0 && r_reg.Has(kernel_id)) {
        mpBundle = r_reg.Get(kernel_id);
        mCachedKernelId = kernel_id;
        return *mpBundle;
    }

    // Fallback to SANDBOX_KERNEL_KEY (e.g., after restart in a new process).
    if (kernel_key.empty()) {
        if (this->Has(SANDBOX_KERNEL_KEY)) {
            kernel_key = this->GetValue(SANDBOX_KERNEL_KEY);
        } else if (this->HasProperties() && this->GetProperties().Has(SANDBOX_KERNEL_KEY)) {
            kernel_key = this->GetProperties().GetValue(SANDBOX_KERNEL_KEY);
        }
    }

    if (!kernel_key.empty()) {
        auto p_by_key = r_reg.FindByKey(kernel_key);
        if (p_by_key != nullptr) {
            mpBundle = p_by_key;
            mCachedKernelId = p_by_key->id;
            return *mpBundle;
        }
    }

    KRATOS_ERROR << "SandboxElement #" << this->Id()
                 << " could not resolve a registered SandboxKernelBundle "
                 << "(SANDBOX_KERNEL_ID=" << kernel_id
                 << ", SANDBOX_KERNEL_KEY='" << kernel_key << "')." << std::endl;
}

void SandboxElement::CalculateAll(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo,
    bool ComputeLHS,
    bool ComputeRHS) const
{
    KRATOS_TRY

    const auto& r_bundle = ResolveBundle();
    const auto& r_geom = GetGeometry();
    const auto& r_props = GetProperties();
    const SizeType n_dofs = r_bundle.num_dofs;
    const SizeType n_nodes = r_bundle.num_nodes;

    KRATOS_DEBUG_ERROR_IF(r_geom.size() != n_nodes)
        << "SandboxElement #" << this->Id() << " has " << r_geom.size()
        << " nodes, but kernel bundle expects " << n_nodes << "." << std::endl;

    // 1. Pack 3D-padded coordinates in Basix node order.
    std::array<double, kStackCoords> coord_stack{};
    std::vector<double> coord_heap;
    double* p_coords = coord_stack.data();
    if (3 * n_nodes > kStackCoords) {
        coord_heap.resize(3 * n_nodes, 0.0);
        p_coords = coord_heap.data();
    }
    r_bundle.PackCoordinates(r_geom, p_coords);

    // Optional per-element Gauss-point state / ConstitutiveLaw / custom quadrature custom_data
    SandboxElementState state_view{};
    SandboxClEvalContext cl_ctx{};
    void* p_custom_data = nullptr;
    if (r_bundle.state_stride > 0 || r_bundle.use_constitutive_law || mUseCustomQuadrature) {
        const std::size_t total_state = r_bundle.num_gauss_points * r_bundle.state_stride;
        if (total_state > 0 && mTrialState.size() != total_state) {
            mTrialState.assign(total_state, 0.0);
        }
        if (r_bundle.use_constitutive_law) {
            EnsureConstitutiveLawsInitialized(r_bundle);
            cl_ctx.p_geom = &r_geom;
            cl_ctx.p_props = &r_props;
            cl_ctx.p_process_info = &rCurrentProcessInfo;
            cl_ctx.p_cl_vec = &mConstitutiveLawVector;
            cl_ctx.p_cache = &mLastClCache;
            cl_ctx.cache_for_commit = (ComputeRHS || ComputeLHS);
        }
        state_view.num_gauss_points = r_bundle.num_gauss_points;
        state_view.state_stride = r_bundle.state_stride;
        state_view.trial_state = mTrialState.empty() ? nullptr : mTrialState.data();
        state_view.committed_state = mCommittedState.empty() ? nullptr : mCommittedState.data();
        state_view.constitutive_laws =
            mConstitutiveLawVector.empty() ? nullptr : static_cast<void*>(&mConstitutiveLawVector);
        state_view.eval_constitutive_law =
            r_bundle.use_constitutive_law ? &SandboxEvalConstitutiveLawCallback : nullptr;
        state_view.constitutive_law_context =
            r_bundle.use_constitutive_law ? static_cast<void*>(&cl_ctx) : nullptr;
        state_view.use_custom_quadrature = mUseCustomQuadrature ? 1 : 0;
        state_view.custom_num_qpts = mCustomQwts.size();
        state_view.custom_qpts_plus = mCustomQpts.empty() ? nullptr : mCustomQpts.data();
        state_view.custom_qpts_minus = nullptr;
        state_view.custom_qwts = mCustomQwts.empty() ? nullptr : mCustomQwts.data();
        state_view.custom_normals = nullptr;
        p_custom_data = &state_view;
    }

    const std::uint8_t* p_quad_perm =
        r_bundle.needs_facet_permutations ? &mCellPermutation : nullptr;
    const bool has_signs = !mDofSigns.empty();
    const bool has_perm = !mDofPerm.empty();

    auto apply_w_transform = [&](double* pW, const SandboxKernelInputSpec& rSpec) {
        if ((!has_signs && !has_perm) || rSpec.num_w == 0) {
            return;
        }
        const std::size_t n_u = r_bundle.ufc_to_kratos_dof.size();
        for (const auto& r_coeff : rSpec.coeffs) {
            if (!r_coeff.apply_dof_transform) {
                continue;
            }
            if (r_coeff.w_offset + n_u > rSpec.num_w) {
                continue;
            }
            double* p_sub = pW + r_coeff.w_offset;
            if (has_perm) {
                std::vector<double> tmp(n_u);
                for (std::size_t u = 0; u < n_u; ++u) {
                    const double s = has_signs ? mDofSigns[u] : 1.0;
                    tmp[u] = s * p_sub[mDofPerm[u]];
                }
                for (std::size_t u = 0; u < n_u; ++u) {
                    p_sub[u] = tmp[u];
                }
            } else if (has_signs) {
                for (std::size_t u = 0; u < n_u; ++u) {
                    p_sub[u] *= mDofSigns[u];
                }
            }
        }
    };

    // --- Complex128 path (maps complex linear/nonlinear system to real 2x2 block Kratos system) ---
    if (r_bundle.is_complex) {
        const SizeType n_cdofs = r_bundle.ufc_to_kratos_dof.size();
        if (ComputeRHS) {
            if (rRightHandSideVector.size() != n_dofs) {
                rRightHandSideVector.resize(n_dofs, false);
            }
            if (r_bundle.cell_residual_complex_fn != nullptr) {
                const auto& r_spec = r_bundle.cell_residual_inputs;
                std::vector<double> w_buf(std::max<std::size_t>(1, r_spec.num_w), 0.0);
                std::vector<double> c_buf(std::max<std::size_t>(1, r_spec.num_c), 0.0);
                if (r_spec.num_w > 0) {
                    SandboxKernelBundle::PackCoefficients(r_geom, r_spec, w_buf.data());
                }
                if (r_spec.num_c > 0) {
                    SandboxKernelBundle::PackConstants(r_props, rCurrentProcessInfo, r_spec, c_buf.data());
                }
                std::vector<double> b_cplx(2 * n_cdofs, 0.0);
                r_bundle.cell_residual_complex_fn(
                    b_cplx.data(), w_buf.data(), c_buf.data(), p_coords, nullptr, p_quad_perm, p_custom_data);
                for (SizeType i = 0; i < n_cdofs; ++i) {
                    const SizeType kp = r_bundle.ufc_to_kratos_dof[i];
                    rRightHandSideVector[2 * kp + 0] = -b_cplx[2 * i + 0];
                    rRightHandSideVector[2 * kp + 1] = -b_cplx[2 * i + 1];
                }
            } else {
                noalias(rRightHandSideVector) = ZeroVector(n_dofs);
            }
        }
        if (ComputeLHS) {
            if (rLeftHandSideMatrix.size1() != n_dofs || rLeftHandSideMatrix.size2() != n_dofs) {
                rLeftHandSideMatrix.resize(n_dofs, n_dofs, false);
            }
            if (r_bundle.cell_jacobian_complex_fn != nullptr) {
                const auto& r_spec = r_bundle.cell_jacobian_inputs;
                std::vector<double> w_buf(std::max<std::size_t>(1, r_spec.num_w), 0.0);
                std::vector<double> c_buf(std::max<std::size_t>(1, r_spec.num_c), 0.0);
                if (r_spec.num_w > 0) {
                    SandboxKernelBundle::PackCoefficients(r_geom, r_spec, w_buf.data());
                }
                if (r_spec.num_c > 0) {
                    SandboxKernelBundle::PackConstants(r_props, rCurrentProcessInfo, r_spec, c_buf.data());
                }
                std::vector<double> a_cplx(2 * n_cdofs * n_cdofs, 0.0);
                r_bundle.cell_jacobian_complex_fn(
                    a_cplx.data(), w_buf.data(), c_buf.data(), p_coords, nullptr, p_quad_perm, p_custom_data);
                for (SizeType i = 0; i < n_cdofs; ++i) {
                    const SizeType ki = r_bundle.ufc_to_kratos_dof[i];
                    for (SizeType j = 0; j < n_cdofs; ++j) {
                        const SizeType kj = r_bundle.ufc_to_kratos_dof[j];
                        const double jr = a_cplx[2 * (i * n_cdofs + j) + 0];
                        const double ji = a_cplx[2 * (i * n_cdofs + j) + 1];
                        rLeftHandSideMatrix(2 * ki + 0, 2 * kj + 0) = jr;
                        rLeftHandSideMatrix(2 * ki + 0, 2 * kj + 1) = -ji;
                        rLeftHandSideMatrix(2 * ki + 1, 2 * kj + 0) = ji;
                        rLeftHandSideMatrix(2 * ki + 1, 2 * kj + 1) = jr;
                    }
                }
            } else {
                noalias(rLeftHandSideMatrix) = ZeroMatrix(n_dofs, n_dofs);
            }
        }
        return;
    }

    // --- Standard float64 path ---
    // 2. Residual (RHS = -F).
    if (ComputeRHS) {
        if (rRightHandSideVector.size() != n_dofs) {
            rRightHandSideVector.resize(n_dofs, false);
        }
        if (r_bundle.cell_residual_fn != nullptr) {
            const auto& r_spec = r_bundle.cell_residual_inputs;

            std::array<double, kStackW> w_stack{};
            std::vector<double> w_heap;
            double* p_w = w_stack.data();
            if (r_spec.num_w > kStackW) {
                w_heap.resize(r_spec.num_w, 0.0);
                p_w = w_heap.data();
            }
            if (r_spec.num_w > 0) {
                SandboxKernelBundle::PackCoefficients(r_geom, r_spec, p_w);
                apply_w_transform(p_w, r_spec);
            }

            std::array<double, kStackC> c_stack{};
            std::vector<double> c_heap;
            double* p_c = c_stack.data();
            if (r_spec.num_c > kStackC) {
                c_heap.resize(r_spec.num_c, 0.0);
                p_c = c_heap.data();
            }
            if (r_spec.num_c > 0) {
                SandboxKernelBundle::PackConstants(r_props, rCurrentProcessInfo, r_spec, p_c);
            }

            std::array<double, kStackDofs> b_stack{};
            std::vector<double> b_heap;
            double* p_b = b_stack.data();
            if (n_dofs > kStackDofs) {
                b_heap.assign(n_dofs, 0.0);
                p_b = b_heap.data();
            } else {
                std::fill_n(p_b, n_dofs, 0.0);
            }

            r_bundle.cell_residual_fn(p_b, p_w, p_c, p_coords, nullptr, p_quad_perm, p_custom_data);

            // Kratos residual-based convention: RHS = -F(u)
            for (SizeType i = 0; i < n_dofs; ++i) {
                const SizeType src_i = has_perm ? mDofPerm[i] : i;
                const double s_i = has_signs ? mDofSigns[i] : 1.0;
                rRightHandSideVector[r_bundle.ufc_to_kratos_dof[src_i]] = -s_i * p_b[i];
            }
        } else {
            noalias(rRightHandSideVector) = ZeroVector(n_dofs);
        }
    }

    // 3. Jacobian (LHS = +dF/du).
    if (ComputeLHS) {
        if (rLeftHandSideMatrix.size1() != n_dofs || rLeftHandSideMatrix.size2() != n_dofs) {
            rLeftHandSideMatrix.resize(n_dofs, n_dofs, false);
        }
        if (r_bundle.cell_jacobian_fn != nullptr) {
            const auto& r_spec = r_bundle.cell_jacobian_inputs;

            std::array<double, kStackW> w_stack{};
            std::vector<double> w_heap;
            double* p_w = w_stack.data();
            if (r_spec.num_w > kStackW) {
                w_heap.resize(r_spec.num_w, 0.0);
                p_w = w_heap.data();
            }
            if (r_spec.num_w > 0) {
                SandboxKernelBundle::PackCoefficients(r_geom, r_spec, p_w);
                apply_w_transform(p_w, r_spec);
            }

            std::array<double, kStackC> c_stack{};
            std::vector<double> c_heap;
            double* p_c = c_stack.data();
            if (r_spec.num_c > kStackC) {
                c_heap.resize(r_spec.num_c, 0.0);
                p_c = c_heap.data();
            }
            if (r_spec.num_c > 0) {
                SandboxKernelBundle::PackConstants(r_props, rCurrentProcessInfo, r_spec, p_c);
            }

            const SizeType mat_entries = n_dofs * n_dofs;
            std::vector<double> a_buf(mat_entries, 0.0);

            r_bundle.cell_jacobian_fn(a_buf.data(), p_w, p_c, p_coords, nullptr, p_quad_perm, p_custom_data);

            // Row-major A[i * n_dofs + j] = dF_i / du_j (or transposed for adjoint assembly).
            const bool transpose_lhs = r_bundle.assemble_transposed_lhs;
            for (SizeType i = 0; i < n_dofs; ++i) {
                const SizeType src_i = has_perm ? mDofPerm[i] : i;
                const SizeType ki = r_bundle.ufc_to_kratos_dof[src_i];
                const double s_i = has_signs ? mDofSigns[i] : 1.0;
                const double* p_row = a_buf.data() + i * n_dofs;
                for (SizeType j = 0; j < n_dofs; ++j) {
                    const SizeType src_j = has_perm ? mDofPerm[j] : j;
                    const SizeType kj = r_bundle.ufc_to_kratos_dof[src_j];
                    const double s_j = has_signs ? mDofSigns[j] : 1.0;
                    if (transpose_lhs) {
                        rLeftHandSideMatrix(kj, ki) = s_i * s_j * p_row[j];
                    } else {
                        rLeftHandSideMatrix(ki, kj) = s_i * s_j * p_row[j];
                    }
                }
            }
        } else {
            noalias(rLeftHandSideMatrix) = ZeroMatrix(n_dofs, n_dofs);
        }
    }

    KRATOS_CATCH("")
}

void SandboxElement::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(rLeftHandSideMatrix, rRightHandSideVector, rCurrentProcessInfo, true, true);
}

void SandboxElement::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    VectorType dummy_rhs(0);
    CalculateAll(rLeftHandSideMatrix, dummy_rhs, rCurrentProcessInfo, true, false);
}

void SandboxElement::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    MatrixType dummy_lhs(0, 0);
    CalculateAll(dummy_lhs, rRightHandSideVector, rCurrentProcessInfo, false, true);
}

void SandboxElement::CalculateCellMatrixKernel(
    const SandboxKernelBundle& rBundle,
    SandboxTabulateTensorFloat64 pKernel,
    const SandboxKernelInputSpec& rSpec,
    MatrixType& rOutMatrix,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const auto& r_geom = GetGeometry();
    const auto& r_props = GetProperties();
    const SizeType n_dofs = rBundle.num_dofs;
    const SizeType n_nodes = rBundle.num_nodes;

    if (rOutMatrix.size1() != n_dofs || rOutMatrix.size2() != n_dofs) {
        rOutMatrix.resize(n_dofs, n_dofs, false);
    }

    std::array<double, kStackCoords> coord_stack{};
    std::vector<double> coord_heap;
    double* p_coords = coord_stack.data();
    if (3 * n_nodes > kStackCoords) {
        coord_heap.resize(3 * n_nodes, 0.0);
        p_coords = coord_heap.data();
    }
    rBundle.PackCoordinates(r_geom, p_coords);

    std::array<double, kStackW> w_stack{};
    std::vector<double> w_heap;
    double* p_w = w_stack.data();
    if (rSpec.num_w > kStackW) {
        w_heap.resize(rSpec.num_w, 0.0);
        p_w = w_heap.data();
    }
    if (rSpec.num_w > 0) {
        SandboxKernelBundle::PackCoefficients(r_geom, rSpec, p_w);
    }

    std::array<double, kStackC> c_stack{};
    std::vector<double> c_heap;
    double* p_c = c_stack.data();
    if (rSpec.num_c > kStackC) {
        c_heap.resize(rSpec.num_c, 0.0);
        p_c = c_heap.data();
    }
    if (rSpec.num_c > 0) {
        SandboxKernelBundle::PackConstants(r_props, rCurrentProcessInfo, rSpec, p_c);
    }

    const std::uint8_t* p_quad_perm =
        rBundle.needs_facet_permutations ? &mCellPermutation : nullptr;
    const bool has_signs = !mDofSigns.empty();
    const bool has_perm = !mDofPerm.empty();

    std::vector<double> a_buf(n_dofs * n_dofs, 0.0);
    pKernel(a_buf.data(), p_w, p_c, p_coords, nullptr, p_quad_perm, nullptr);

    for (SizeType i = 0; i < n_dofs; ++i) {
        const SizeType src_i = has_perm ? mDofPerm[i] : i;
        const SizeType ki = rBundle.ufc_to_kratos_dof[src_i];
        const double s_i = has_signs ? mDofSigns[i] : 1.0;
        const double* p_row = a_buf.data() + i * n_dofs;
        for (SizeType j = 0; j < n_dofs; ++j) {
            const SizeType src_j = has_perm ? mDofPerm[j] : j;
            const double s_j = has_signs ? mDofSigns[j] : 1.0;
            rOutMatrix(ki, rBundle.ufc_to_kratos_dof[src_j]) = s_i * s_j * p_row[j];
        }
    }
}

void SandboxElement::CalculateMassMatrix(
    MatrixType& rMassMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    const auto& r_bundle = ResolveBundle();
    if (r_bundle.cell_mass_fn == nullptr) {
        if (rMassMatrix.size1() != 0 || rMassMatrix.size2() != 0) {
            rMassMatrix.resize(0, 0, false);
        }
        return;
    }
    CalculateCellMatrixKernel(
        r_bundle, r_bundle.cell_mass_fn, r_bundle.cell_mass_inputs,
        rMassMatrix, rCurrentProcessInfo);
    KRATOS_CATCH("")
}

void SandboxElement::CalculateDampingMatrix(
    MatrixType& rDampingMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    const auto& r_bundle = ResolveBundle();
    if (r_bundle.cell_damping_fn == nullptr) {
        if (rDampingMatrix.size1() != 0 || rDampingMatrix.size2() != 0) {
            rDampingMatrix.resize(0, 0, false);
        }
        return;
    }
    CalculateCellMatrixKernel(
        r_bundle, r_bundle.cell_damping_fn, r_bundle.cell_damping_inputs,
        rDampingMatrix, rCurrentProcessInfo);
    KRATOS_CATCH("")
}

void SandboxElement::CalculateLumpedMassVector(
    VectorType& rLumpedMassVector,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY
    const auto& r_bundle = ResolveBundle();
    const SizeType n_dofs = r_bundle.num_dofs;
    if (rLumpedMassVector.size() != n_dofs) {
        rLumpedMassVector.resize(n_dofs, false);
    }
    if (r_bundle.cell_mass_fn == nullptr) {
        noalias(rLumpedMassVector) = ZeroVector(n_dofs);
        return;
    }
    MatrixType mass_mat(n_dofs, n_dofs);
    CalculateCellMatrixKernel(
        r_bundle, r_bundle.cell_mass_fn, r_bundle.cell_mass_inputs,
        mass_mat, rCurrentProcessInfo);
    for (SizeType i = 0; i < n_dofs; ++i) {
        double row_sum = 0.0;
        for (SizeType j = 0; j < n_dofs; ++j) {
            row_sum += mass_mat(i, j);
        }
        rLumpedMassVector[i] = row_sum;
    }
    KRATOS_CATCH("")
}

void SandboxElement::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY
    (void)rCurrentProcessInfo;
    const auto& r_bundle = ResolveBundle();
    const auto& r_geom = GetGeometry();

    if (!r_bundle.dof_entries.empty()) {
        const SizeType total_dofs = r_bundle.dof_entries.size();
        if (rResult.size() != total_dofs) {
            rResult.resize(total_dofs);
        }
        for (SizeType idx = 0; idx < total_dofs; ++idx) {
            const auto& r_entry = r_bundle.dof_entries[idx];
            rResult[idx] = r_geom[r_entry.kratos_node].GetDof(*r_entry.p_var).EquationId();
        }
        return;
    }

    const SizeType n_nodes = r_geom.size();
    const SizeType n_dofs_per_node = r_bundle.dof_vars.size();
    const SizeType total_dofs = n_nodes * n_dofs_per_node;

    if (rResult.size() != total_dofs) {
        rResult.resize(total_dofs);
    }

    SizeType idx = 0;
    for (SizeType i = 0; i < n_nodes; ++i) {
        const auto& r_node = r_geom[i];
        for (SizeType d = 0; d < n_dofs_per_node; ++d) {
            rResult[idx++] = r_node.GetDof(*r_bundle.dof_vars[d]).EquationId();
        }
    }
    KRATOS_CATCH("")
}

void SandboxElement::GetDofList(
    DofsVectorType& rElementalDofList,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY
    (void)rCurrentProcessInfo;
    const auto& r_bundle = ResolveBundle();
    const auto& r_geom = GetGeometry();

    if (!r_bundle.dof_entries.empty()) {
        const SizeType total_dofs = r_bundle.dof_entries.size();
        if (rElementalDofList.size() != total_dofs) {
            rElementalDofList.resize(total_dofs);
        }
        for (SizeType idx = 0; idx < total_dofs; ++idx) {
            const auto& r_entry = r_bundle.dof_entries[idx];
            rElementalDofList[idx] = r_geom[r_entry.kratos_node].pGetDof(*r_entry.p_var);
        }
        return;
    }

    const SizeType n_nodes = r_geom.size();
    const SizeType n_dofs_per_node = r_bundle.dof_vars.size();
    const SizeType total_dofs = n_nodes * n_dofs_per_node;

    if (rElementalDofList.size() != total_dofs) {
        rElementalDofList.resize(total_dofs);
    }

    SizeType idx = 0;
    for (SizeType i = 0; i < n_nodes; ++i) {
        const auto& r_node = r_geom[i];
        for (SizeType d = 0; d < n_dofs_per_node; ++d) {
            rElementalDofList[idx++] = r_node.pGetDof(*r_bundle.dof_vars[d]);
        }
    }
    KRATOS_CATCH("")
}

void SandboxElement::GetValuesVector(Vector& rValues, int Step) const
{
    KRATOS_TRY
    const auto& r_bundle = ResolveBundle();
    const auto& r_geom = GetGeometry();

    if (!r_bundle.dof_entries.empty()) {
        const SizeType total_dofs = r_bundle.dof_entries.size();
        if (rValues.size() != total_dofs) {
            rValues.resize(total_dofs, false);
        }
        for (SizeType idx = 0; idx < total_dofs; ++idx) {
            const auto& r_entry = r_bundle.dof_entries[idx];
            rValues[idx] = r_geom[r_entry.kratos_node].FastGetSolutionStepValue(*r_entry.p_var, Step);
        }
        return;
    }

    const SizeType n_nodes = r_geom.size();
    const SizeType n_dofs_per_node = r_bundle.dof_vars.size();
    const SizeType total_dofs = n_nodes * n_dofs_per_node;

    if (rValues.size() != total_dofs) {
        rValues.resize(total_dofs, false);
    }

    SizeType idx = 0;
    for (SizeType i = 0; i < n_nodes; ++i) {
        const auto& r_node = r_geom[i];
        for (SizeType d = 0; d < n_dofs_per_node; ++d) {
            rValues[idx++] = r_node.FastGetSolutionStepValue(*r_bundle.dof_vars[d], Step);
        }
    }
    KRATOS_CATCH("")
}

void SandboxElement::FillDerivativeVector(Vector& rValues, int Step, int Order) const
{
    KRATOS_TRY
    const auto& r_bundle = ResolveBundle();
    const auto& r_geom = GetGeometry();

    if (!r_bundle.dof_entries.empty()) {
        const SizeType total_dofs = r_bundle.dof_entries.size();
        if (rValues.size() != total_dofs) {
            rValues.resize(total_dofs, false);
        }
        for (SizeType idx = 0; idx < total_dofs; ++idx) {
            const auto& r_entry = r_bundle.dof_entries[idx];
            const Variable<double>* p_dvar =
                (Order == 1) ? r_entry.p_first_deriv_var : r_entry.p_second_deriv_var;
            const auto& r_node = r_geom[r_entry.kratos_node];
            if (p_dvar != nullptr && r_node.SolutionStepsDataHas(*p_dvar)) {
                rValues[idx] = r_node.FastGetSolutionStepValue(*p_dvar, Step);
            } else {
                rValues[idx] = 0.0;
            }
        }
        return;
    }

    const SizeType n_nodes = r_geom.size();
    const SizeType n_dofs_per_node = r_bundle.dof_vars.size();
    const SizeType total_dofs = n_nodes * n_dofs_per_node;
    const auto& r_dvars =
        (Order == 1) ? r_bundle.dof_first_deriv_vars : r_bundle.dof_second_deriv_vars;

    if (rValues.size() != total_dofs) {
        rValues.resize(total_dofs, false);
    }

    SizeType idx = 0;
    for (SizeType i = 0; i < n_nodes; ++i) {
        const auto& r_node = r_geom[i];
        for (SizeType d = 0; d < n_dofs_per_node; ++d) {
            const Variable<double>* p_dvar = (d < r_dvars.size()) ? r_dvars[d] : nullptr;
            if (p_dvar != nullptr && r_node.SolutionStepsDataHas(*p_dvar)) {
                rValues[idx++] = r_node.FastGetSolutionStepValue(*p_dvar, Step);
            } else {
                rValues[idx++] = 0.0;
            }
        }
    }
    KRATOS_CATCH("")
}

void SandboxElement::GetFirstDerivativesVector(Vector& rValues, int Step) const
{
    FillDerivativeVector(rValues, Step, 1);
}

void SandboxElement::GetSecondDerivativesVector(Vector& rValues, int Step) const
{
    FillDerivativeVector(rValues, Step, 2);
}

Element::IntegrationMethod SandboxElement::GetIntegrationMethod() const
{
    if (mpBundle != nullptr && mpBundle->integration_method >= 0) {
        return static_cast<IntegrationMethod>(mpBundle->integration_method);
    }
    if (this->HasProperties() &&
        (this->GetProperties().Has(SANDBOX_KERNEL_ID) || this->GetProperties().Has(SANDBOX_KERNEL_KEY))) {
        const auto& r_bundle = ResolveBundle();
        if (r_bundle.integration_method >= 0) {
            return static_cast<IntegrationMethod>(r_bundle.integration_method);
        }
    }
    return GetGeometry().GetDefaultIntegrationMethod();
}

bool SandboxElement::EvaluatePostprocessKernel(
    const std::string& rVarName,
    const ProcessInfo& rCurrentProcessInfo,
    std::vector<double>& rFlatOut,
    const SandboxPostprocessEntry*& rpEntry) const
{
    const auto& r_bundle = ResolveBundle();
    const auto it = r_bundle.postprocess_kernels.find(rVarName);
    if (it == r_bundle.postprocess_kernels.end() || it->second.fn == nullptr) {
        rpEntry = nullptr;
        return false;
    }

    const auto& r_entry = it->second;
    rpEntry = &r_entry;

    const auto& r_geom = GetGeometry();
    const auto& r_props = GetProperties();
    const SizeType n_nodes = r_bundle.num_nodes;

    std::array<double, kStackCoords> coord_stack{};
    std::vector<double> coord_heap;
    double* p_coords = coord_stack.data();
    if (3 * n_nodes > kStackCoords) {
        coord_heap.resize(3 * n_nodes, 0.0);
        p_coords = coord_heap.data();
    }
    r_bundle.PackCoordinates(r_geom, p_coords);

    const auto& r_spec = r_entry.inputs;
    std::array<double, kStackW> w_stack{};
    std::vector<double> w_heap;
    double* p_w = nullptr;
    if (r_spec.num_w > 0) {
        if (r_spec.num_w <= kStackW) {
            p_w = w_stack.data();
        } else {
            w_heap.resize(r_spec.num_w, 0.0);
            p_w = w_heap.data();
        }
        SandboxKernelBundle::PackCoefficients(r_geom, r_spec, p_w);
        if (!mDofSigns.empty() || !mDofPerm.empty()) {
            const bool has_signs = !mDofSigns.empty();
            const bool has_perm = !mDofPerm.empty();
            const std::size_t n_u = r_bundle.ufc_to_kratos_dof.size();
            for (const auto& r_coeff : r_spec.coeffs) {
                if (!r_coeff.apply_dof_transform || r_coeff.w_offset + n_u > r_spec.num_w) {
                    continue;
                }
                double* p_sub = p_w + r_coeff.w_offset;
                if (has_perm) {
                    std::vector<double> tmp(n_u);
                    for (std::size_t u = 0; u < n_u; ++u) {
                        const double s = has_signs ? mDofSigns[u] : 1.0;
                        tmp[u] = s * p_sub[mDofPerm[u]];
                    }
                    for (std::size_t u = 0; u < n_u; ++u) {
                        p_sub[u] = tmp[u];
                    }
                } else if (has_signs) {
                    for (std::size_t u = 0; u < n_u; ++u) {
                        p_sub[u] *= mDofSigns[u];
                    }
                }
            }
        }
    }

    std::array<double, kStackC> c_stack{};
    std::vector<double> c_heap;
    double* p_c = nullptr;
    if (r_spec.num_c > 0) {
        if (r_spec.num_c <= kStackC) {
            p_c = c_stack.data();
        } else {
            c_heap.resize(r_spec.num_c, 0.0);
            p_c = c_heap.data();
        }
        SandboxKernelBundle::PackConstants(r_props, rCurrentProcessInfo, r_spec, p_c);
    }

    SandboxElementState state_view{};
    SandboxClEvalContext cl_ctx{};
    void* p_custom_data = nullptr;
    if (r_bundle.state_stride > 0 || r_bundle.use_constitutive_law) {
        const std::size_t total_state = r_bundle.num_gauss_points * r_bundle.state_stride;
        if (total_state > 0 && mTrialState.size() != total_state) {
            mTrialState.assign(total_state, 0.0);
        }
        if (r_bundle.use_constitutive_law) {
            EnsureConstitutiveLawsInitialized(r_bundle);
            cl_ctx.p_geom = &r_geom;
            cl_ctx.p_props = &r_props;
            cl_ctx.p_process_info = &rCurrentProcessInfo;
            cl_ctx.p_cl_vec = &mConstitutiveLawVector;
            cl_ctx.p_cache = &mLastClCache;
            cl_ctx.cache_for_commit = false;
        }
        state_view.num_gauss_points = r_bundle.num_gauss_points;
        state_view.state_stride = r_bundle.state_stride;
        state_view.trial_state = mTrialState.empty() ? nullptr : mTrialState.data();
        state_view.committed_state = mCommittedState.empty() ? nullptr : mCommittedState.data();
        state_view.constitutive_laws =
            mConstitutiveLawVector.empty() ? nullptr : static_cast<void*>(&mConstitutiveLawVector);
        state_view.eval_constitutive_law =
            r_bundle.use_constitutive_law ? &SandboxEvalConstitutiveLawCallback : nullptr;
        state_view.constitutive_law_context =
            r_bundle.use_constitutive_law ? static_cast<void*>(&cl_ctx) : nullptr;
        p_custom_data = &state_view;
    }

    const std::uint8_t* p_quad_perm =
        r_bundle.needs_facet_permutations ? &mCellPermutation : nullptr;
    const std::size_t n_pts =
        (r_entry.kind == SandboxPostprocessKind::GaussPoints) ? r_entry.num_points : 1;
    const std::size_t total_out = n_pts * r_entry.rows * r_entry.cols;
    rFlatOut.assign(total_out, 0.0);

    r_entry.fn(rFlatOut.data(), p_w, p_c, p_coords, nullptr, p_quad_perm, p_custom_data);
    return true;
}

template <std::size_t TSize>
void SandboxElement::CalculateArrayOnIntegrationPoints(
    const Variable<array_1d<double, TSize>>& rVariable,
    std::vector<array_1d<double, TSize>>& rOutput,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY
    std::vector<double> flat;
    const SandboxPostprocessEntry* p_entry = nullptr;
    if (EvaluatePostprocessKernel(rVariable.Name(), rCurrentProcessInfo, flat, p_entry) &&
        p_entry->kind == SandboxPostprocessKind::GaussPoints) {
        const std::size_t n_pts = p_entry->num_points;
        const std::size_t val_size = p_entry->rows * p_entry->cols;
        const std::size_t n_copy = std::min<std::size_t>(TSize, val_size);
        rOutput.resize(n_pts);
        for (std::size_t q = 0; q < n_pts; ++q) {
            array_1d<double, TSize> item = ZeroVector(TSize);
            for (std::size_t k = 0; k < n_copy; ++k) {
                item[k] = flat[q * val_size + k];
            }
            rOutput[q] = item;
        }
        return;
    }
    rOutput.clear();
    KRATOS_CATCH("")
}

template <std::size_t TSize>
void SandboxElement::CalculateArrayElemental(
    const Variable<array_1d<double, TSize>>& rVariable,
    array_1d<double, TSize>& rOutput,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY
    rOutput = ZeroVector(TSize);
    std::vector<double> flat;
    const SandboxPostprocessEntry* p_entry = nullptr;
    if (!EvaluatePostprocessKernel(rVariable.Name(), rCurrentProcessInfo, flat, p_entry)) {
        return;
    }
    const std::size_t val_size = p_entry->rows * p_entry->cols;
    const std::size_t n_copy = std::min<std::size_t>(TSize, val_size);
    if (p_entry->kind == SandboxPostprocessKind::ElementalIntegral) {
        for (std::size_t k = 0; k < n_copy; ++k) {
            rOutput[k] = flat[k];
        }
    } else if (p_entry->num_points > 0) {
        const double inv_n = 1.0 / static_cast<double>(p_entry->num_points);
        for (std::size_t q = 0; q < p_entry->num_points; ++q) {
            for (std::size_t k = 0; k < n_copy; ++k) {
                rOutput[k] += flat[q * val_size + k] * inv_n;
            }
        }
    }
    KRATOS_CATCH("")
}

void SandboxElement::Calculate(
    const Variable<double>& rVariable,
    double& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    rOutput = 0.0;
    std::vector<double> flat;
    const SandboxPostprocessEntry* p_entry = nullptr;
    if (!EvaluatePostprocessKernel(rVariable.Name(), rCurrentProcessInfo, flat, p_entry) || flat.empty()) {
        return;
    }
    if (p_entry->kind == SandboxPostprocessKind::ElementalIntegral) {
        rOutput = flat[0];
    } else if (p_entry->num_points > 0) {
        const std::size_t val_size = p_entry->rows * p_entry->cols;
        double sum = 0.0;
        for (std::size_t q = 0; q < p_entry->num_points; ++q) {
            sum += flat[q * val_size];
        }
        rOutput = sum / static_cast<double>(p_entry->num_points);
    }
    KRATOS_CATCH("")
}

void SandboxElement::Calculate(
    const Variable<array_1d<double, 3>>& rVariable,
    array_1d<double, 3>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateArrayElemental<3>(rVariable, rOutput, rCurrentProcessInfo);
}

void SandboxElement::Calculate(
    const Variable<array_1d<double, 6>>& rVariable,
    array_1d<double, 6>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateArrayElemental<6>(rVariable, rOutput, rCurrentProcessInfo);
}

void SandboxElement::Calculate(
    const Variable<Vector>& rVariable,
    Vector& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    std::vector<double> flat;
    const SandboxPostprocessEntry* p_entry = nullptr;
    if (!EvaluatePostprocessKernel(rVariable.Name(), rCurrentProcessInfo, flat, p_entry)) {
        rOutput.resize(0, false);
        return;
    }
    const std::size_t val_size = p_entry->rows * p_entry->cols;
    rOutput = ZeroVector(val_size);
    if (p_entry->kind == SandboxPostprocessKind::ElementalIntegral) {
        for (std::size_t k = 0; k < val_size; ++k) {
            rOutput[k] = flat[k];
        }
    } else if (p_entry->num_points > 0) {
        const double inv_n = 1.0 / static_cast<double>(p_entry->num_points);
        for (std::size_t q = 0; q < p_entry->num_points; ++q) {
            for (std::size_t k = 0; k < val_size; ++k) {
                rOutput[k] += flat[q * val_size + k] * inv_n;
            }
        }
    }
    KRATOS_CATCH("")
}

void SandboxElement::Calculate(
    const Variable<Matrix>& rVariable,
    Matrix& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    std::vector<double> flat;
    const SandboxPostprocessEntry* p_entry = nullptr;
    if (!EvaluatePostprocessKernel(rVariable.Name(), rCurrentProcessInfo, flat, p_entry)) {
        rOutput.resize(0, 0, false);
        return;
    }
    const std::size_t rows = p_entry->rows;
    const std::size_t cols = p_entry->cols;
    const std::size_t val_size = rows * cols;
    rOutput = ZeroMatrix(rows, cols);
    if (p_entry->kind == SandboxPostprocessKind::ElementalIntegral) {
        for (std::size_t r = 0; r < rows; ++r) {
            for (std::size_t c = 0; c < cols; ++c) {
                rOutput(r, c) = flat[r * cols + c];
            }
        }
    } else if (p_entry->num_points > 0) {
        const double inv_n = 1.0 / static_cast<double>(p_entry->num_points);
        for (std::size_t q = 0; q < p_entry->num_points; ++q) {
            for (std::size_t r = 0; r < rows; ++r) {
                for (std::size_t c = 0; c < cols; ++c) {
                    rOutput(r, c) += flat[q * val_size + r * cols + c] * inv_n;
                }
            }
        }
    }
    KRATOS_CATCH("")
}

void SandboxElement::CalculateOnIntegrationPoints(
    const Variable<double>& rVariable,
    std::vector<double>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    std::vector<double> flat;
    const SandboxPostprocessEntry* p_entry = nullptr;
    if (EvaluatePostprocessKernel(rVariable.Name(), rCurrentProcessInfo, flat, p_entry) &&
        p_entry->kind == SandboxPostprocessKind::GaussPoints) {
        const std::size_t n_pts = p_entry->num_points;
        const std::size_t val_size = p_entry->rows * p_entry->cols;
        rOutput.resize(n_pts);
        for (std::size_t q = 0; q < n_pts; ++q) {
            rOutput[q] = flat[q * val_size];
        }
        return;
    }
    if (rVariable == INTEGRATION_WEIGHT) {
        const auto method = GetIntegrationMethod();
        const auto& r_geom = GetGeometry();
        const auto& r_pts = r_geom.IntegrationPoints(method);
        rOutput.resize(r_pts.size());
        for (std::size_t q = 0; q < r_pts.size(); ++q) {
            rOutput[q] = r_geom.DeterminantOfJacobian(q, method) * r_pts[q].Weight();
        }
        return;
    }
    if (!mConstitutiveLawVector.empty() && mConstitutiveLawVector[0]->Has(rVariable)) {
        rOutput.resize(mConstitutiveLawVector.size());
        for (std::size_t q = 0; q < mConstitutiveLawVector.size(); ++q) {
            mConstitutiveLawVector[q]->GetValue(rVariable, rOutput[q]);
        }
        return;
    }
    rOutput.clear();
    KRATOS_CATCH("")
}

void SandboxElement::CalculateOnIntegrationPoints(
    const Variable<array_1d<double, 3>>& rVariable,
    std::vector<array_1d<double, 3>>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateArrayOnIntegrationPoints<3>(rVariable, rOutput, rCurrentProcessInfo);
}

void SandboxElement::CalculateOnIntegrationPoints(
    const Variable<array_1d<double, 4>>& rVariable,
    std::vector<array_1d<double, 4>>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateArrayOnIntegrationPoints<4>(rVariable, rOutput, rCurrentProcessInfo);
}

void SandboxElement::CalculateOnIntegrationPoints(
    const Variable<array_1d<double, 6>>& rVariable,
    std::vector<array_1d<double, 6>>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateArrayOnIntegrationPoints<6>(rVariable, rOutput, rCurrentProcessInfo);
}

void SandboxElement::CalculateOnIntegrationPoints(
    const Variable<array_1d<double, 9>>& rVariable,
    std::vector<array_1d<double, 9>>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateArrayOnIntegrationPoints<9>(rVariable, rOutput, rCurrentProcessInfo);
}

void SandboxElement::CalculateOnIntegrationPoints(
    const Variable<Vector>& rVariable,
    std::vector<Vector>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    std::vector<double> flat;
    const SandboxPostprocessEntry* p_entry = nullptr;
    if (EvaluatePostprocessKernel(rVariable.Name(), rCurrentProcessInfo, flat, p_entry) &&
        p_entry->kind == SandboxPostprocessKind::GaussPoints) {
        const std::size_t n_pts = p_entry->num_points;
        const std::size_t val_size = p_entry->rows * p_entry->cols;
        rOutput.resize(n_pts);
        for (std::size_t q = 0; q < n_pts; ++q) {
            Vector vec(val_size);
            for (std::size_t k = 0; k < val_size; ++k) {
                vec[k] = flat[q * val_size + k];
            }
            rOutput[q] = std::move(vec);
        }
        return;
    }
    if (!mConstitutiveLawVector.empty() && mConstitutiveLawVector[0]->Has(rVariable)) {
        rOutput.resize(mConstitutiveLawVector.size());
        for (std::size_t q = 0; q < mConstitutiveLawVector.size(); ++q) {
            mConstitutiveLawVector[q]->GetValue(rVariable, rOutput[q]);
        }
        return;
    }
    rOutput.clear();
    KRATOS_CATCH("")
}

void SandboxElement::CalculateOnIntegrationPoints(
    const Variable<Matrix>& rVariable,
    std::vector<Matrix>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    std::vector<double> flat;
    const SandboxPostprocessEntry* p_entry = nullptr;
    if (EvaluatePostprocessKernel(rVariable.Name(), rCurrentProcessInfo, flat, p_entry) &&
        p_entry->kind == SandboxPostprocessKind::GaussPoints) {
        const std::size_t n_pts = p_entry->num_points;
        const std::size_t rows = p_entry->rows;
        const std::size_t cols = p_entry->cols;
        const std::size_t val_size = rows * cols;
        rOutput.resize(n_pts);
        for (std::size_t q = 0; q < n_pts; ++q) {
            Matrix mat(rows, cols);
            for (std::size_t r = 0; r < rows; ++r) {
                for (std::size_t c = 0; c < cols; ++c) {
                    mat(r, c) = flat[q * val_size + r * cols + c];
                }
            }
            rOutput[q] = std::move(mat);
        }
        return;
    }
    if (!mConstitutiveLawVector.empty() && mConstitutiveLawVector[0]->Has(rVariable)) {
        rOutput.resize(mConstitutiveLawVector.size());
        for (std::size_t q = 0; q < mConstitutiveLawVector.size(); ++q) {
            mConstitutiveLawVector[q]->GetValue(rVariable, rOutput[q]);
        }
        return;
    }
    rOutput.clear();
    KRATOS_CATCH("")
}

void SandboxElement::CalculateOnIntegrationPoints(
    const Variable<ConstitutiveLaw::Pointer>& /*rVariable*/,
    std::vector<ConstitutiveLaw::Pointer>& rOutput,
    const ProcessInfo& /*rCurrentProcessInfo*/)
{
    rOutput = mConstitutiveLawVector;
}

void SandboxElement::CalculateFirstDerivativesLHS(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    const auto& r_bundle = ResolveBundle();
    MatrixType primal_lhs;
    CalculateLeftHandSide(primal_lhs, rCurrentProcessInfo);
    if (r_bundle.assemble_transposed_lhs) {
        rLeftHandSideMatrix = -primal_lhs;
    } else {
        rLeftHandSideMatrix = -trans(primal_lhs);
    }
    KRATOS_CATCH("")
}

void SandboxElement::EvaluateSensitivityKernel(
    const std::string& rDesignVarName,
    Matrix& rOutput,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const auto& r_bundle = ResolveBundle();
    const auto it = r_bundle.sensitivity_kernels.find(rDesignVarName);
    if (it == r_bundle.sensitivity_kernels.end() || it->second.fn == nullptr) {
        rOutput.resize(0, 0, false);
        return;
    }

    const auto& r_entry = it->second;
    const auto& r_geom = GetGeometry();
    const auto& r_props = GetProperties();
    const SizeType n_nodes = r_bundle.num_nodes;
    const SizeType n_rows = r_entry.num_rows;
    const SizeType n_cols = (r_entry.num_cols > 0) ? r_entry.num_cols : r_bundle.num_dofs;

    std::array<double, kStackCoords> coord_stack{};
    std::vector<double> coord_heap;
    double* p_coords = coord_stack.data();
    if (3 * n_nodes > kStackCoords) {
        coord_heap.resize(3 * n_nodes, 0.0);
        p_coords = coord_heap.data();
    }
    r_bundle.PackCoordinates(r_geom, p_coords);

    const auto& r_spec = r_entry.inputs;
    std::array<double, kStackW> w_stack{};
    std::vector<double> w_heap;
    double* p_w = nullptr;
    if (r_spec.num_w > 0) {
        if (r_spec.num_w <= kStackW) {
            p_w = w_stack.data();
        } else {
            w_heap.resize(r_spec.num_w, 0.0);
            p_w = w_heap.data();
        }
        SandboxKernelBundle::PackCoefficients(r_geom, r_spec, p_w);
        if (!mDofSigns.empty() || !mDofPerm.empty()) {
            const bool has_signs = !mDofSigns.empty();
            const bool has_perm = !mDofPerm.empty();
            const std::size_t n_u = r_bundle.ufc_to_kratos_dof.size();
            for (const auto& r_coeff : r_spec.coeffs) {
                if (!r_coeff.apply_dof_transform || r_coeff.w_offset + n_u > r_spec.num_w) {
                    continue;
                }
                double* p_sub = p_w + r_coeff.w_offset;
                if (has_perm) {
                    std::vector<double> tmp(n_u);
                    for (std::size_t u = 0; u < n_u; ++u) {
                        const double s = has_signs ? mDofSigns[u] : 1.0;
                        tmp[u] = s * p_sub[mDofPerm[u]];
                    }
                    for (std::size_t u = 0; u < n_u; ++u) {
                        p_sub[u] = tmp[u];
                    }
                } else if (has_signs) {
                    for (std::size_t u = 0; u < n_u; ++u) {
                        p_sub[u] *= mDofSigns[u];
                    }
                }
            }
        }
    }

    std::array<double, kStackC> c_stack{};
    std::vector<double> c_heap;
    double* p_c = nullptr;
    if (r_spec.num_c > 0) {
        if (r_spec.num_c <= kStackC) {
            p_c = c_stack.data();
        } else {
            c_heap.resize(r_spec.num_c, 0.0);
            p_c = c_heap.data();
        }
        SandboxKernelBundle::PackConstants(r_props, rCurrentProcessInfo, r_spec, p_c);
    }

    SandboxElementState state_view{};
    SandboxClEvalContext cl_ctx{};
    void* p_custom_data = nullptr;
    if (r_bundle.state_stride > 0 || r_bundle.use_constitutive_law) {
        const std::size_t total_state = r_bundle.num_gauss_points * r_bundle.state_stride;
        if (total_state > 0 && mTrialState.size() != total_state) {
            mTrialState.assign(total_state, 0.0);
        }
        if (r_bundle.use_constitutive_law) {
            EnsureConstitutiveLawsInitialized(r_bundle);
            cl_ctx.p_geom = &r_geom;
            cl_ctx.p_props = &r_props;
            cl_ctx.p_process_info = &rCurrentProcessInfo;
            cl_ctx.p_cl_vec = &mConstitutiveLawVector;
            cl_ctx.p_cache = &mLastClCache;
            cl_ctx.cache_for_commit = false;
        }
        state_view.num_gauss_points = r_bundle.num_gauss_points;
        state_view.state_stride = r_bundle.state_stride;
        state_view.trial_state = mTrialState.empty() ? nullptr : mTrialState.data();
        state_view.committed_state = mCommittedState.empty() ? nullptr : mCommittedState.data();
        state_view.constitutive_laws =
            mConstitutiveLawVector.empty() ? nullptr : static_cast<void*>(&mConstitutiveLawVector);
        state_view.eval_constitutive_law =
            r_bundle.use_constitutive_law ? &SandboxEvalConstitutiveLawCallback : nullptr;
        state_view.constitutive_law_context =
            r_bundle.use_constitutive_law ? static_cast<void*>(&cl_ctx) : nullptr;
        p_custom_data = &state_view;
    }

    const std::uint8_t* p_quad_perm =
        r_bundle.needs_facet_permutations ? &mCellPermutation : nullptr;
    std::vector<double> flat(n_rows * n_cols, 0.0);
    r_entry.fn(flat.data(), p_w, p_c, p_coords, nullptr, p_quad_perm, p_custom_data);

    if (rOutput.size1() != n_rows || rOutput.size2() != n_cols) {
        rOutput.resize(n_rows, n_cols, false);
    }

    const bool has_signs = !mDofSigns.empty();
    const bool has_perm = !mDofPerm.empty();
    const bool permute_shape_rows =
        (rDesignVarName == SHAPE_SENSITIVITY.Name()) &&
        n_nodes > 0 && (n_rows % n_nodes == 0) &&
        r_bundle.geom_basix_to_kratos.size() == n_nodes;
    const SizeType shape_dim = permute_shape_rows ? (n_rows / n_nodes) : 1;

    // Kratos sensitivity convention: CalculateSensitivityMatrix returns (dr/ds)^T = -(dF/ds)^T.
    for (SizeType r = 0; r < n_rows; ++r) {
        const SizeType k_row = permute_shape_rows
            ? (r_bundle.geom_basix_to_kratos[r / shape_dim] * shape_dim + (r % shape_dim))
            : r;
        const double* p_row = flat.data() + r * n_cols;
        for (SizeType j = 0; j < n_cols; ++j) {
            const SizeType src_j = has_perm ? mDofPerm[j] : j;
            const double s_j = has_signs ? mDofSigns[j] : 1.0;
            rOutput(k_row, r_bundle.ufc_to_kratos_dof[src_j]) = -s_j * p_row[j];
        }
    }
}

void SandboxElement::CalculateSensitivityMatrix(
    const Variable<double>& rDesignVariable,
    Matrix& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    EvaluateSensitivityKernel(rDesignVariable.Name(), rOutput, rCurrentProcessInfo);
    KRATOS_CATCH("")
}

void SandboxElement::CalculateSensitivityMatrix(
    const Variable<array_1d<double, 3>>& rDesignVariable,
    Matrix& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    EvaluateSensitivityKernel(rDesignVariable.Name(), rOutput, rCurrentProcessInfo);
    KRATOS_CATCH("")
}

int SandboxElement::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const int base_check = Element::Check(rCurrentProcessInfo);
    if (base_check != 0) {
        return base_check;
    }

    const auto& r_bundle = ResolveBundle();
    const auto& r_geom = GetGeometry();

    KRATOS_ERROR_IF(r_geom.size() != r_bundle.num_nodes)
        << "SandboxElement #" << this->Id() << " geometry has " << r_geom.size()
        << " nodes, expected " << r_bundle.num_nodes << " for kernel bundle '"
        << r_bundle.key << "'." << std::endl;

    const SizeType expected_map_size = r_bundle.is_complex ? (r_bundle.num_dofs / 2) : r_bundle.num_dofs;
    KRATOS_ERROR_IF(r_bundle.ufc_to_kratos_dof.size() != expected_map_size)
        << "SandboxElement #" << this->Id() << " ufc_to_kratos_dof size mismatch." << std::endl;

    // Verify all DOF variables exist on their respective nodes.
    if (!r_bundle.dof_entries.empty()) {
        for (const auto& r_entry : r_bundle.dof_entries) {
            const auto& r_node = r_geom[r_entry.kratos_node];
            const auto& r_var = *r_entry.p_var;
            KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(r_var, r_node);
            KRATOS_CHECK_DOF_IN_NODE(r_var, r_node);
        }
    } else {
        for (SizeType i = 0; i < r_geom.size(); ++i) {
            const auto& r_node = r_geom[i];
            for (const auto* p_var : r_bundle.dof_vars) {
                const auto& r_var = *p_var;
                KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(r_var, r_node);
                KRATOS_CHECK_DOF_IN_NODE(r_var, r_node);
            }
        }
    }

    // Verify coefficient variables and buffer sizes on the nodes actually referenced by each block.
    auto check_spec = [&](const SandboxKernelInputSpec& rSpec) {
        for (const auto& r_coeff : rSpec.coeffs) {
            if (r_coeff.source == SandboxCoeffSource::NodalHistorical) {
                for (const auto& r_block : r_coeff.blocks) {
                    for (std::size_t k_node : r_block.basix_to_kratos) {
                        const auto& r_node = r_geom[k_node];
                        KRATOS_ERROR_IF(r_coeff.buffer_step >= r_node.GetBufferSize())
                            << "SandboxElement #" << this->Id() << " requires buffer step "
                            << r_coeff.buffer_step << " but node #" << r_node.Id()
                            << " has buffer size " << r_node.GetBufferSize() << "." << std::endl;
                        for (const auto* p_var : r_block.scalar_vars) {
                            const auto& r_var = *p_var;
                            KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(r_var, r_node);
                        }
                    }
                }
            }
        }
        const auto& r_props = GetProperties();
        for (const auto& r_const : rSpec.constants) {
            if (r_const.source == SandboxConstSource::Literal) {
                continue;
            }
            const bool from_props = (r_const.source == SandboxConstSource::Properties);
            bool has_var = false;
            if (r_const.value_type == SandboxConstValueType::Double) {
                has_var = from_props ? r_props.Has(*r_const.p_double_var)
                                     : rCurrentProcessInfo.Has(*r_const.p_double_var);
            } else if (r_const.value_type == SandboxConstValueType::Array3) {
                has_var = from_props ? r_props.Has(*r_const.p_array3_var)
                                     : rCurrentProcessInfo.Has(*r_const.p_array3_var);
            } else {
                has_var = from_props ? r_props.Has(*r_const.p_vector_var)
                                     : rCurrentProcessInfo.Has(*r_const.p_vector_var);
            }
            KRATOS_ERROR_IF_NOT(has_var)
                << "SandboxElement #" << this->Id() << " missing constant variable '"
                << r_const.var_name << "' in "
                << (from_props ? "Properties" : "ProcessInfo") << "." << std::endl;
        }
    };

    if (r_bundle.cell_residual_fn != nullptr || r_bundle.cell_residual_complex_fn != nullptr) {
        check_spec(r_bundle.cell_residual_inputs);
    }
    if (r_bundle.cell_jacobian_fn != nullptr || r_bundle.cell_jacobian_complex_fn != nullptr) {
        check_spec(r_bundle.cell_jacobian_inputs);
    }
    if (r_bundle.cell_mass_fn != nullptr) {
        check_spec(r_bundle.cell_mass_inputs);
    }
    if (r_bundle.cell_damping_fn != nullptr) {
        check_spec(r_bundle.cell_damping_inputs);
    }
    for (const auto& r_pp : r_bundle.postprocess_kernels) {
        if (r_pp.second.fn != nullptr) {
            check_spec(r_pp.second.inputs);
        }
    }
    for (const auto& r_sens : r_bundle.sensitivity_kernels) {
        if (r_sens.second.fn != nullptr) {
            check_spec(r_sens.second.inputs);
        }
    }

    if (r_bundle.use_constitutive_law) {
        KRATOS_ERROR_IF_NOT(this->HasProperties() && this->GetProperties().Has(CONSTITUTIVE_LAW))
            << "SandboxElement #" << this->Id()
            << " requires CONSTITUTIVE_LAW on Properties for kernel bundle '"
            << r_bundle.key << "'." << std::endl;
        const auto& r_proto_cl = this->GetProperties().GetValue(CONSTITUTIVE_LAW);
        KRATOS_ERROR_IF(r_proto_cl == nullptr)
            << "SandboxElement #" << this->Id()
            << " has a null CONSTITUTIVE_LAW pointer on Properties." << std::endl;
        r_proto_cl->Check(this->GetProperties(), r_geom, rCurrentProcessInfo);
    }

    return 0;

    KRATOS_CATCH("")
}

const Parameters SandboxElement::GetSpecifications() const
{
    Parameters specifications = Parameters(R"json({
        "time_integration"           : ["static", "implicit", "explicit"],
        "framework"                  : "lagrangian",
        "symmetric_lhs"              : false,
        "positive_definite_lhs"      : false,
        "output"                     : {
            "gauss_point"            : [],
            "nodal_historical"       : [],
            "nodal_non_historical"   : [],
            "entity"                 : []
        },
        "required_variables"         : [],
        "required_dofs"              : [],
        "flags_used"                 : [],
        "compatible_geometries"      : [
            "Triangle2D3", "Triangle2D6",
            "Tetrahedra3D4", "Tetrahedra3D10",
            "Quadrilateral2D4", "Quadrilateral2D9",
            "Hexahedra3D8", "Hexahedra3D27"
        ],
        "element_integrates_in_time" : true,
        "compatible_constitutive_laws": {
            "type"        : [],
            "dimension"   : [],
            "strain_size" : []
        },
        "required_polynomial_degree_of_geometry" : -1,
        "documentation"   : "Runtime-compiled variational-form element (SandboxApplication)"
    })json");
    if (mpBundle != nullptr && !mpBundle->postprocess_kernels.empty()) {
        for (const auto& r_kv : mpBundle->postprocess_kernels) {
            if (r_kv.second.kind == SandboxPostprocessKind::GaussPoints) {
                specifications["output"]["gauss_point"].Append(r_kv.first);
            } else {
                specifications["output"]["entity"].Append(r_kv.first);
            }
        }
    }
    return specifications;
}

std::string SandboxElement::Info() const
{
    std::stringstream buffer;
    buffer << "SandboxElement #" << Id();
    return buffer.str();
}

void SandboxElement::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element);
    std::string key_to_save = mSavedKernelKey;
    if (key_to_save.empty() && mpBundle != nullptr) {
        key_to_save = mpBundle->key;
    } else if (key_to_save.empty() && this->HasProperties() && this->GetProperties().Has(SANDBOX_KERNEL_KEY)) {
        key_to_save = this->GetProperties().GetValue(SANDBOX_KERNEL_KEY);
    }
    rSerializer.save("SavedKernelKey", key_to_save);
    rSerializer.save("DofSigns", mDofSigns);
    rSerializer.save("DofPerm", mDofPerm);
    int cell_perm_int = static_cast<int>(mCellPermutation);
    rSerializer.save("CellPermutation", cell_perm_int);
    rSerializer.save("CommittedState", mCommittedState);
}

void SandboxElement::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element);
    rSerializer.load("SavedKernelKey", mSavedKernelKey);
    rSerializer.load("DofSigns", mDofSigns);
    rSerializer.load("DofPerm", mDofPerm);
    int cell_perm_int = 0;
    rSerializer.load("CellPermutation", cell_perm_int);
    mCellPermutation = static_cast<std::uint8_t>(cell_perm_int);
    rSerializer.load("CommittedState", mCommittedState);
    mTrialState = mCommittedState;
    mpBundle.reset();
    mCachedKernelId = -1;
}

} // namespace Kratos
