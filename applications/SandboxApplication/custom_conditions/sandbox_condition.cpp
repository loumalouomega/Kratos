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

// Application includes
#include "custom_conditions/sandbox_condition.h"
#include "custom_utilities/kernel_registry.h"
#include "sandbox_application_variables.h"

namespace Kratos {

namespace {

constexpr std::size_t kStackCoords = 81;
constexpr std::size_t kStackDofs = 81;
constexpr std::size_t kStackW = 256;
constexpr std::size_t kStackC = 64;

} // anonymous namespace

SandboxCondition::SandboxCondition(IndexType NewId)
    : BaseType(NewId)
{
}

SandboxCondition::SandboxCondition(IndexType NewId, GeometryType::Pointer pGeometry)
    : BaseType(NewId, pGeometry)
{
}

SandboxCondition::SandboxCondition(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties)
    : BaseType(NewId, pGeometry, pProperties)
{
}

SandboxCondition::SandboxCondition(const SandboxCondition& rOther)
    : BaseType(rOther),
      mpParentElement(rOther.mpParentElement),
      mLocalFacetIndex(rOther.mLocalFacetIndex),
      mpParentElementMinus(rOther.mpParentElementMinus),
      mLocalFacetIndexMinus(rOther.mLocalFacetIndexMinus),
      mQuadPermPlus(rOther.mQuadPermPlus),
      mQuadPermMinus(rOther.mQuadPermMinus),
      mSubdomainId(rOther.mSubdomainId),
      mpBundle(rOther.mpBundle),
      mCachedKernelId(rOther.mCachedKernelId),
      mSavedKernelKey(rOther.mSavedKernelKey)
{
}

SandboxCondition& SandboxCondition::operator=(const SandboxCondition& rOther)
{
    BaseType::operator=(rOther);
    mpParentElement = rOther.mpParentElement;
    mLocalFacetIndex = rOther.mLocalFacetIndex;
    mpParentElementMinus = rOther.mpParentElementMinus;
    mLocalFacetIndexMinus = rOther.mLocalFacetIndexMinus;
    mQuadPermPlus = rOther.mQuadPermPlus;
    mQuadPermMinus = rOther.mQuadPermMinus;
    mSubdomainId = rOther.mSubdomainId;
    mpBundle = rOther.mpBundle;
    mCachedKernelId = rOther.mCachedKernelId;
    mSavedKernelKey = rOther.mSavedKernelKey;
    return *this;
}

Condition::Pointer SandboxCondition::Create(
    IndexType NewId,
    NodesArrayType const& ThisNodes,
    PropertiesType::Pointer pProperties) const
{
    KRATOS_TRY
    return Kratos::make_intrusive<SandboxCondition>(
        NewId, GetGeometry().Create(ThisNodes), pProperties);
    KRATOS_CATCH("")
}

Condition::Pointer SandboxCondition::Create(
    IndexType NewId,
    GeometryType::Pointer pGeom,
    PropertiesType::Pointer pProperties) const
{
    KRATOS_TRY
    return Kratos::make_intrusive<SandboxCondition>(NewId, pGeom, pProperties);
    KRATOS_CATCH("")
}

Condition::Pointer SandboxCondition::Clone(
    IndexType NewId,
    NodesArrayType const& ThisNodes) const
{
    KRATOS_TRY
    auto p_new = Kratos::make_intrusive<SandboxCondition>(
        NewId, GetGeometry().Create(ThisNodes), pGetProperties());
    p_new->SetData(this->GetData());
    p_new->Set(Flags(*this));
    p_new->mpParentElement = mpParentElement;
    p_new->mLocalFacetIndex = mLocalFacetIndex;
    p_new->mpParentElementMinus = mpParentElementMinus;
    p_new->mLocalFacetIndexMinus = mLocalFacetIndexMinus;
    p_new->mQuadPermPlus = mQuadPermPlus;
    p_new->mQuadPermMinus = mQuadPermMinus;
    p_new->mSubdomainId = mSubdomainId;
    p_new->mpBundle = mpBundle;
    p_new->mCachedKernelId = mCachedKernelId;
    p_new->mSavedKernelKey = mSavedKernelKey;
    return p_new;
    KRATOS_CATCH("")
}

void SandboxCondition::SetParentElement(
    Element::Pointer pParentElement,
    int LocalFacetIndex,
    int SubdomainId)
{
    KRATOS_TRY
    KRATOS_ERROR_IF(pParentElement == nullptr)
        << "SandboxCondition #" << this->Id() << " received null parent Element." << std::endl;
    KRATOS_ERROR_IF(LocalFacetIndex < 0)
        << "SandboxCondition #" << this->Id() << " received negative LocalFacetIndex." << std::endl;
    mpParentElement = pParentElement;
    mLocalFacetIndex = LocalFacetIndex;
    mpParentElementMinus = nullptr;
    mLocalFacetIndexMinus = -1;
    mQuadPermPlus = 0;
    mQuadPermMinus = 0;
    mSubdomainId = SubdomainId;
    KRATOS_CATCH("")
}

void SandboxCondition::SetInteriorFacetParents(
    Element::Pointer pParentPlus,
    int LocalFacetPlus,
    Element::Pointer pParentMinus,
    int LocalFacetMinus,
    std::uint8_t QuadPermPlus,
    std::uint8_t QuadPermMinus,
    int SubdomainId)
{
    KRATOS_TRY
    KRATOS_ERROR_IF(pParentPlus == nullptr || pParentMinus == nullptr)
        << "SandboxCondition #" << this->Id() << " interior facet received null parent Element." << std::endl;
    KRATOS_ERROR_IF(LocalFacetPlus < 0 || LocalFacetMinus < 0)
        << "SandboxCondition #" << this->Id() << " interior facet received negative local facet index." << std::endl;
    mpParentElement = pParentPlus;
    mLocalFacetIndex = LocalFacetPlus;
    mpParentElementMinus = pParentMinus;
    mLocalFacetIndexMinus = LocalFacetMinus;
    mQuadPermPlus = QuadPermPlus;
    mQuadPermMinus = QuadPermMinus;
    mSubdomainId = SubdomainId;
    mUseCustomQuadrature = false;
    KRATOS_CATCH("")
}

void SandboxCondition::SetImmersedBoundaryQuadrature(
    Element::Pointer pParentElement,
    const std::vector<double>& rQptsRef3D,
    const std::vector<double>& rPhysicalQwts,
    const std::vector<double>& rNormals3D,
    int SubdomainId)
{
    KRATOS_TRY
    KRATOS_ERROR_IF(pParentElement == nullptr)
        << "SandboxCondition #" << this->Id() << " immersed boundary received null parent Element." << std::endl;
    KRATOS_ERROR_IF(rQptsRef3D.size() != 3 * rPhysicalQwts.size() ||
                    rNormals3D.size() != 3 * rPhysicalQwts.size())
        << "SandboxCondition #" << this->Id()
        << " immersed quadrature size mismatch (qpts/normals must have 3 * num_qpts entries)." << std::endl;
    mpParentElement = pParentElement;
    mLocalFacetIndex = 0;
    mpParentElementMinus = nullptr;
    mLocalFacetIndexMinus = -1;
    mQuadPermPlus = 0;
    mQuadPermMinus = 0;
    mSubdomainId = SubdomainId;
    mUseCustomQuadrature = true;
    mCustomQptsPlus = rQptsRef3D;
    mCustomQptsMinus.clear();
    mCustomQwts = rPhysicalQwts;
    mCustomNormals = rNormals3D;
    KRATOS_CATCH("")
}

void SandboxCondition::SetNonMatchingInterfaceParents(
    Element::Pointer pParentPlus,
    Element::Pointer pParentMinus,
    const std::vector<double>& rQptsPlusRef3D,
    const std::vector<double>& rQptsMinusRef3D,
    const std::vector<double>& rPhysicalQwts,
    const std::vector<double>& rNormals3D,
    int SubdomainId)
{
    KRATOS_TRY
    KRATOS_ERROR_IF(pParentPlus == nullptr || pParentMinus == nullptr)
        << "SandboxCondition #" << this->Id() << " non-matching interface received null parent Element." << std::endl;
    KRATOS_ERROR_IF(rQptsPlusRef3D.size() != 3 * rPhysicalQwts.size() ||
                    rQptsMinusRef3D.size() != 3 * rPhysicalQwts.size() ||
                    rNormals3D.size() != 3 * rPhysicalQwts.size())
        << "SandboxCondition #" << this->Id()
        << " non-matching quadrature size mismatch (qpts/normals must have 3 * num_qpts entries)." << std::endl;
    mpParentElement = pParentPlus;
    mLocalFacetIndex = 0;
    mpParentElementMinus = pParentMinus;
    mLocalFacetIndexMinus = 0;
    mQuadPermPlus = 0;
    mQuadPermMinus = 0;
    mSubdomainId = SubdomainId;
    mUseCustomQuadrature = true;
    mCustomQptsPlus = rQptsPlusRef3D;
    mCustomQptsMinus = rQptsMinusRef3D;
    mCustomQwts = rPhysicalQwts;
    mCustomNormals = rNormals3D;
    KRATOS_CATCH("")
}

Element::Pointer SandboxCondition::pGetParentElement() const
{
    return mpParentElement;
}

void SandboxCondition::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    (void)rCurrentProcessInfo;
    (void)ResolveBundle();
    KRATOS_CATCH("")
}

const SandboxKernelBundle& SandboxCondition::ResolveBundle() const
{
    int kernel_id = -1;
    std::string kernel_key = mSavedKernelKey;

    if (this->Has(SANDBOX_KERNEL_ID)) {
        kernel_id = this->GetValue(SANDBOX_KERNEL_ID);
    } else if (this->HasProperties() && this->GetProperties().Has(SANDBOX_KERNEL_ID)) {
        kernel_id = this->GetProperties().GetValue(SANDBOX_KERNEL_ID);
    } else if (mpParentElement != nullptr && mpParentElement->HasProperties() &&
               mpParentElement->GetProperties().Has(SANDBOX_KERNEL_ID)) {
        kernel_id = mpParentElement->GetProperties().GetValue(SANDBOX_KERNEL_ID);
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

    if (kernel_key.empty()) {
        if (this->Has(SANDBOX_KERNEL_KEY)) {
            kernel_key = this->GetValue(SANDBOX_KERNEL_KEY);
        } else if (this->HasProperties() && this->GetProperties().Has(SANDBOX_KERNEL_KEY)) {
            kernel_key = this->GetProperties().GetValue(SANDBOX_KERNEL_KEY);
        } else if (mpParentElement != nullptr && mpParentElement->HasProperties() &&
                   mpParentElement->GetProperties().Has(SANDBOX_KERNEL_KEY)) {
            kernel_key = mpParentElement->GetProperties().GetValue(SANDBOX_KERNEL_KEY);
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

    KRATOS_ERROR << "SandboxCondition #" << this->Id()
                 << " could not resolve a registered SandboxKernelBundle "
                 << "(SANDBOX_KERNEL_ID=" << kernel_id
                 << ", SANDBOX_KERNEL_KEY='" << kernel_key << "')." << std::endl;
}

const SandboxFacetKernelPair* SandboxCondition::FindFacetKernels(
    const SandboxKernelBundle& rBundle) const
{
    const auto& r_map = IsInteriorFacet() ? rBundle.interior_facet_kernels : rBundle.facet_kernels;
    auto it = r_map.find(mSubdomainId);
    if (it != r_map.end()) {
        return &(it->second);
    }
    if (mSubdomainId != -1) {
        auto it_def = r_map.find(-1);
        if (it_def != r_map.end()) {
            return &(it_def->second);
        }
    }
    return nullptr;
}

void SandboxCondition::CalculateInteriorFacetAll(
    const SandboxKernelBundle& rBundle,
    const SandboxFacetKernelPair& rPair,
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo,
    bool ComputeLHS,
    bool ComputeRHS) const
{
    KRATOS_TRY

    const SizeType n_dofs = rBundle.num_dofs;
    const SizeType total_dofs = 2 * n_dofs;
    const SizeType n_nodes = rBundle.num_nodes;

    const auto& r_geom_p = mpParentElement->GetGeometry();
    const auto& r_geom_m = mpParentElementMinus->GetGeometry();
    const auto& r_props = this->HasProperties() ? GetProperties() : mpParentElement->GetProperties();

    std::vector<double> coords(2 * 3 * n_nodes, 0.0);
    rBundle.PackCoordinates(r_geom_p, coords.data());
    rBundle.PackCoordinates(r_geom_m, coords.data() + 3 * n_nodes);

    const int entity_idx[2] = {mLocalFacetIndex, mLocalFacetIndexMinus};
    const std::uint8_t quad_perm[2] = {mQuadPermPlus, mQuadPermMinus};

    SandboxElementState state_view{};
    void* p_custom_data = nullptr;
    if (mUseCustomQuadrature) {
        state_view.use_custom_quadrature = 1;
        state_view.custom_num_qpts = mCustomQwts.size();
        state_view.custom_qpts_plus = mCustomQptsPlus.empty() ? nullptr : mCustomQptsPlus.data();
        state_view.custom_qpts_minus = mCustomQptsMinus.empty() ? nullptr : mCustomQptsMinus.data();
        state_view.custom_qwts = mCustomQwts.empty() ? nullptr : mCustomQwts.data();
        state_view.custom_normals = mCustomNormals.empty() ? nullptr : mCustomNormals.data();
        p_custom_data = &state_view;
    }

    // Map UFCx index u in [0, 2*n_dofs) -> Kratos paired DOF index in [0, 2*n_dofs)
    auto map_dof = [&](SizeType u) -> SizeType {
        return (u < n_dofs) ? rBundle.ufc_to_kratos_dof[u]
                            : (n_dofs + rBundle.ufc_to_kratos_dof[u - n_dofs]);
    };

    if (ComputeRHS) {
        if (rRightHandSideVector.size() != total_dofs) {
            rRightHandSideVector.resize(total_dofs, false);
        }
        if (rPair.residual_fn != nullptr) {
            const auto& r_spec = rPair.residual_inputs;
            std::vector<double> w_buf(std::max<std::size_t>(1, 2 * r_spec.num_w), 0.0);
            std::vector<double> c_buf(std::max<std::size_t>(1, r_spec.num_c), 0.0);
            if (r_spec.num_w > 0) {
                SandboxKernelBundle::PackInteriorFacetCoefficients(r_geom_p, r_geom_m, r_spec, w_buf.data());
            }
            if (r_spec.num_c > 0) {
                SandboxKernelBundle::PackConstants(r_props, rCurrentProcessInfo, r_spec, c_buf.data());
            }
            std::vector<double> b_buf(total_dofs, 0.0);
            rPair.residual_fn(
                b_buf.data(), w_buf.data(), c_buf.data(), coords.data(), entity_idx, quad_perm, p_custom_data);
            for (SizeType i = 0; i < total_dofs; ++i) {
                rRightHandSideVector[map_dof(i)] = -b_buf[i];
            }
        } else {
            noalias(rRightHandSideVector) = ZeroVector(total_dofs);
        }
    }

    if (ComputeLHS) {
        if (rLeftHandSideMatrix.size1() != total_dofs || rLeftHandSideMatrix.size2() != total_dofs) {
            rLeftHandSideMatrix.resize(total_dofs, total_dofs, false);
        }
        if (rPair.jacobian_fn != nullptr) {
            const auto& r_spec = rPair.jacobian_inputs;
            std::vector<double> w_buf(std::max<std::size_t>(1, 2 * r_spec.num_w), 0.0);
            std::vector<double> c_buf(std::max<std::size_t>(1, r_spec.num_c), 0.0);
            if (r_spec.num_w > 0) {
                SandboxKernelBundle::PackInteriorFacetCoefficients(r_geom_p, r_geom_m, r_spec, w_buf.data());
            }
            if (r_spec.num_c > 0) {
                SandboxKernelBundle::PackConstants(r_props, rCurrentProcessInfo, r_spec, c_buf.data());
            }
            std::vector<double> a_buf(total_dofs * total_dofs, 0.0);
            rPair.jacobian_fn(
                a_buf.data(), w_buf.data(), c_buf.data(), coords.data(), entity_idx, quad_perm, p_custom_data);
            for (SizeType i = 0; i < total_dofs; ++i) {
                const SizeType ki = map_dof(i);
                const double* p_row = a_buf.data() + i * total_dofs;
                for (SizeType j = 0; j < total_dofs; ++j) {
                    rLeftHandSideMatrix(ki, map_dof(j)) = p_row[j];
                }
            }
        } else {
            noalias(rLeftHandSideMatrix) = ZeroMatrix(total_dofs, total_dofs);
        }
    }

    KRATOS_CATCH("")
}

void SandboxCondition::CalculateAll(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo,
    bool ComputeLHS,
    bool ComputeRHS) const
{
    KRATOS_TRY

    const auto& r_bundle = ResolveBundle();
    const SizeType n_dofs = r_bundle.num_dofs;
    const SizeType total_dofs = IsInteriorFacet() ? (2 * n_dofs) : n_dofs;
    const SizeType n_nodes = r_bundle.num_nodes;

    const auto* p_pair = FindFacetKernels(r_bundle);
    if (p_pair == nullptr) {
        if (ComputeLHS) {
            if (rLeftHandSideMatrix.size1() != total_dofs || rLeftHandSideMatrix.size2() != total_dofs) {
                rLeftHandSideMatrix.resize(total_dofs, total_dofs, false);
            }
            noalias(rLeftHandSideMatrix) = ZeroMatrix(total_dofs, total_dofs);
        }
        if (ComputeRHS) {
            if (rRightHandSideVector.size() != total_dofs) {
                rRightHandSideVector.resize(total_dofs, false);
            }
            noalias(rRightHandSideVector) = ZeroVector(total_dofs);
        }
        return;
    }

    KRATOS_ERROR_IF(mpParentElement == nullptr || mLocalFacetIndex < 0)
        << "SandboxCondition #" << this->Id()
        << " has no parent Element or invalid local facet index (" << mLocalFacetIndex << ")." << std::endl;

    if (IsInteriorFacet()) {
        CalculateInteriorFacetAll(
            r_bundle, *p_pair, rLeftHandSideMatrix, rRightHandSideVector,
            rCurrentProcessInfo, ComputeLHS, ComputeRHS);
        return;
    }

    const auto& r_parent_geom = mpParentElement->GetGeometry();
    const auto& r_props = this->HasProperties() ? GetProperties() : mpParentElement->GetProperties();
    const int facet_idx = mLocalFacetIndex;

    // 1. Pack parent cell 3D-padded coordinates in Basix order.
    std::array<double, kStackCoords> coord_stack{};
    std::vector<double> coord_heap;
    double* p_coords = coord_stack.data();
    if (3 * n_nodes > kStackCoords) {
        coord_heap.resize(3 * n_nodes, 0.0);
        p_coords = coord_heap.data();
    }
    r_bundle.PackCoordinates(r_parent_geom, p_coords);

    // --- Complex128 exterior facet path ---
    if (r_bundle.is_complex) {
        const SizeType n_cdofs = r_bundle.ufc_to_kratos_dof.size();
        if (ComputeRHS) {
            if (rRightHandSideVector.size() != n_dofs) {
                rRightHandSideVector.resize(n_dofs, false);
            }
            if (p_pair->residual_complex_fn != nullptr) {
                const auto& r_spec = p_pair->residual_inputs;
                std::vector<double> w_buf(std::max<std::size_t>(1, r_spec.num_w), 0.0);
                std::vector<double> c_buf(std::max<std::size_t>(1, r_spec.num_c), 0.0);
                if (r_spec.num_w > 0) {
                    SandboxKernelBundle::PackCoefficients(r_parent_geom, r_spec, w_buf.data());
                }
                if (r_spec.num_c > 0) {
                    SandboxKernelBundle::PackConstants(r_props, rCurrentProcessInfo, r_spec, c_buf.data());
                }
                std::vector<double> b_cplx(2 * n_cdofs, 0.0);
                p_pair->residual_complex_fn(
                    b_cplx.data(), w_buf.data(), c_buf.data(), p_coords, &facet_idx, nullptr, nullptr);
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
            if (p_pair->jacobian_complex_fn != nullptr) {
                const auto& r_spec = p_pair->jacobian_inputs;
                std::vector<double> w_buf(std::max<std::size_t>(1, r_spec.num_w), 0.0);
                std::vector<double> c_buf(std::max<std::size_t>(1, r_spec.num_c), 0.0);
                if (r_spec.num_w > 0) {
                    SandboxKernelBundle::PackCoefficients(r_parent_geom, r_spec, w_buf.data());
                }
                if (r_spec.num_c > 0) {
                    SandboxKernelBundle::PackConstants(r_props, rCurrentProcessInfo, r_spec, c_buf.data());
                }
                std::vector<double> a_cplx(2 * n_cdofs * n_cdofs, 0.0);
                p_pair->jacobian_complex_fn(
                    a_cplx.data(), w_buf.data(), c_buf.data(), p_coords, &facet_idx, nullptr, nullptr);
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

    // --- Standard float64 exterior / immersed facet path ---
    SandboxElementState state_view{};
    void* p_custom_data = nullptr;
    if (mUseCustomQuadrature) {
        state_view.use_custom_quadrature = 1;
        state_view.custom_num_qpts = mCustomQwts.size();
        state_view.custom_qpts_plus = mCustomQptsPlus.empty() ? nullptr : mCustomQptsPlus.data();
        state_view.custom_qpts_minus = nullptr;
        state_view.custom_qwts = mCustomQwts.empty() ? nullptr : mCustomQwts.data();
        state_view.custom_normals = mCustomNormals.empty() ? nullptr : mCustomNormals.data();
        p_custom_data = &state_view;
    }

    // 2. Residual (RHS = -F).
    if (ComputeRHS) {
        if (rRightHandSideVector.size() != n_dofs) {
            rRightHandSideVector.resize(n_dofs, false);
        }
        if (p_pair->residual_fn != nullptr) {
            const auto& r_spec = p_pair->residual_inputs;

            std::array<double, kStackW> w_stack{};
            std::vector<double> w_heap;
            double* p_w = w_stack.data();
            if (r_spec.num_w > kStackW) {
                w_heap.resize(r_spec.num_w, 0.0);
                p_w = w_heap.data();
            }
            if (r_spec.num_w > 0) {
                SandboxKernelBundle::PackCoefficients(r_parent_geom, r_spec, p_w);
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

            p_pair->residual_fn(p_b, p_w, p_c, p_coords, &facet_idx, nullptr, p_custom_data);

            for (SizeType i = 0; i < n_dofs; ++i) {
                rRightHandSideVector[r_bundle.ufc_to_kratos_dof[i]] = -p_b[i];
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
        if (p_pair->jacobian_fn != nullptr) {
            const auto& r_spec = p_pair->jacobian_inputs;

            std::array<double, kStackW> w_stack{};
            std::vector<double> w_heap;
            double* p_w = w_stack.data();
            if (r_spec.num_w > kStackW) {
                w_heap.resize(r_spec.num_w, 0.0);
                p_w = w_heap.data();
            }
            if (r_spec.num_w > 0) {
                SandboxKernelBundle::PackCoefficients(r_parent_geom, r_spec, p_w);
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

            std::vector<double> a_buf(n_dofs * n_dofs, 0.0);
            p_pair->jacobian_fn(a_buf.data(), p_w, p_c, p_coords, &facet_idx, nullptr, p_custom_data);

            for (SizeType i = 0; i < n_dofs; ++i) {
                const SizeType ki = r_bundle.ufc_to_kratos_dof[i];
                const double* p_row = a_buf.data() + i * n_dofs;
                for (SizeType j = 0; j < n_dofs; ++j) {
                    rLeftHandSideMatrix(ki, r_bundle.ufc_to_kratos_dof[j]) = p_row[j];
                }
            }
        } else {
            noalias(rLeftHandSideMatrix) = ZeroMatrix(n_dofs, n_dofs);
        }
    }

    KRATOS_CATCH("")
}

void SandboxCondition::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(rLeftHandSideMatrix, rRightHandSideVector, rCurrentProcessInfo, true, true);
}

void SandboxCondition::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    VectorType dummy_rhs(0);
    CalculateAll(rLeftHandSideMatrix, dummy_rhs, rCurrentProcessInfo, true, false);
}

void SandboxCondition::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    MatrixType dummy_lhs(0, 0);
    CalculateAll(dummy_lhs, rRightHandSideVector, rCurrentProcessInfo, false, true);
}

void SandboxCondition::CalculateFacetMatrixKernel(
    bool IsMass,
    MatrixType& rOutMatrix,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY
    const auto& r_bundle = ResolveBundle();
    const SandboxFacetKernelPair* p_pair = FindFacetKernels(r_bundle);
    const SandboxTabulateTensorFloat64 p_fn =
        (p_pair != nullptr) ? (IsMass ? p_pair->mass_fn : p_pair->damping_fn) : nullptr;
    if (p_fn == nullptr) {
        if (rOutMatrix.size1() != 0 || rOutMatrix.size2() != 0) {
            rOutMatrix.resize(0, 0, false);
        }
        return;
    }

    KRATOS_ERROR_IF(mpParentElement == nullptr)
        << "SandboxCondition #" << this->Id() << " has no parent Element assigned." << std::endl;

    const auto& r_spec = IsMass ? p_pair->mass_inputs : p_pair->damping_inputs;
    const auto& r_props = this->HasProperties() ? GetProperties() : mpParentElement->GetProperties();
    const SizeType n_dofs = r_bundle.num_dofs;
    const SizeType n_nodes = r_bundle.num_nodes;

    if (IsInteriorFacet()) {
        const SizeType total_dofs = 2 * n_dofs;
        if (rOutMatrix.size1() != total_dofs || rOutMatrix.size2() != total_dofs) {
            rOutMatrix.resize(total_dofs, total_dofs, false);
        }
        const auto& r_geom_p = mpParentElement->GetGeometry();
        const auto& r_geom_m = mpParentElementMinus->GetGeometry();
        std::vector<double> coords(2 * 3 * n_nodes, 0.0);
        r_bundle.PackCoordinates(r_geom_p, coords.data());
        r_bundle.PackCoordinates(r_geom_m, coords.data() + 3 * n_nodes);
        const int entity_idx[2] = {mLocalFacetIndex, mLocalFacetIndexMinus};
        const std::uint8_t quad_perm[2] = {mQuadPermPlus, mQuadPermMinus};
        std::vector<double> w_buf(std::max<std::size_t>(1, 2 * r_spec.num_w), 0.0);
        std::vector<double> c_buf(std::max<std::size_t>(1, r_spec.num_c), 0.0);
        if (r_spec.num_w > 0) {
            SandboxKernelBundle::PackInteriorFacetCoefficients(r_geom_p, r_geom_m, r_spec, w_buf.data());
        }
        if (r_spec.num_c > 0) {
            SandboxKernelBundle::PackConstants(r_props, rCurrentProcessInfo, r_spec, c_buf.data());
        }
        std::vector<double> a_buf(total_dofs * total_dofs, 0.0);
        p_fn(a_buf.data(), w_buf.data(), c_buf.data(), coords.data(), entity_idx, quad_perm, nullptr);
        auto map_dof = [&](SizeType u) -> SizeType {
            return (u < n_dofs) ? r_bundle.ufc_to_kratos_dof[u]
                                : (n_dofs + r_bundle.ufc_to_kratos_dof[u - n_dofs]);
        };
        for (SizeType i = 0; i < total_dofs; ++i) {
            const SizeType ki = map_dof(i);
            const double* p_row = a_buf.data() + i * total_dofs;
            for (SizeType j = 0; j < total_dofs; ++j) {
                rOutMatrix(ki, map_dof(j)) = p_row[j];
            }
        }
        return;
    }

    if (rOutMatrix.size1() != n_dofs || rOutMatrix.size2() != n_dofs) {
        rOutMatrix.resize(n_dofs, n_dofs, false);
    }
    const auto& r_geom = mpParentElement->GetGeometry();
    std::array<double, kStackCoords> coord_stack{};
    std::vector<double> coord_heap;
    double* p_coords = coord_stack.data();
    if (3 * n_nodes > kStackCoords) {
        coord_heap.resize(3 * n_nodes, 0.0);
        p_coords = coord_heap.data();
    }
    r_bundle.PackCoordinates(r_geom, p_coords);

    std::array<double, kStackW> w_stack{};
    std::vector<double> w_heap;
    double* p_w = w_stack.data();
    if (r_spec.num_w > kStackW) {
        w_heap.resize(r_spec.num_w, 0.0);
        p_w = w_heap.data();
    }
    if (r_spec.num_w > 0) {
        SandboxKernelBundle::PackCoefficients(r_geom, r_spec, p_w);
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

    const int facet_idx = mLocalFacetIndex;
    std::vector<double> a_buf(n_dofs * n_dofs, 0.0);
    p_fn(a_buf.data(), p_w, p_c, p_coords, &facet_idx, nullptr, nullptr);

    for (SizeType i = 0; i < n_dofs; ++i) {
        const SizeType ki = r_bundle.ufc_to_kratos_dof[i];
        const double* p_row = a_buf.data() + i * n_dofs;
        for (SizeType j = 0; j < n_dofs; ++j) {
            rOutMatrix(ki, r_bundle.ufc_to_kratos_dof[j]) = p_row[j];
        }
    }
    KRATOS_CATCH("")
}

void SandboxCondition::CalculateMassMatrix(
    MatrixType& rMassMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateFacetMatrixKernel(true, rMassMatrix, rCurrentProcessInfo);
}

void SandboxCondition::CalculateDampingMatrix(
    MatrixType& rDampingMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateFacetMatrixKernel(false, rDampingMatrix, rCurrentProcessInfo);
}

void SandboxCondition::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY
    KRATOS_ERROR_IF(mpParentElement == nullptr)
        << "SandboxCondition #" << this->Id() << " has no parent Element assigned." << std::endl;
    if (!IsInteriorFacet()) {
        mpParentElement->EquationIdVector(rResult, rCurrentProcessInfo);
        return;
    }
    EquationIdVectorType eq_p, eq_m;
    mpParentElement->EquationIdVector(eq_p, rCurrentProcessInfo);
    mpParentElementMinus->EquationIdVector(eq_m, rCurrentProcessInfo);
    rResult.resize(eq_p.size() + eq_m.size());
    std::copy(eq_p.begin(), eq_p.end(), rResult.begin());
    std::copy(eq_m.begin(), eq_m.end(), rResult.begin() + static_cast<std::ptrdiff_t>(eq_p.size()));
    KRATOS_CATCH("")
}

void SandboxCondition::GetDofList(
    DofsVectorType& rConditionDofList,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY
    KRATOS_ERROR_IF(mpParentElement == nullptr)
        << "SandboxCondition #" << this->Id() << " has no parent Element assigned." << std::endl;
    if (!IsInteriorFacet()) {
        mpParentElement->GetDofList(rConditionDofList, rCurrentProcessInfo);
        return;
    }
    DofsVectorType d_p, d_m;
    mpParentElement->GetDofList(d_p, rCurrentProcessInfo);
    mpParentElementMinus->GetDofList(d_m, rCurrentProcessInfo);
    rConditionDofList.resize(d_p.size() + d_m.size());
    std::copy(d_p.begin(), d_p.end(), rConditionDofList.begin());
    std::copy(d_m.begin(), d_m.end(), rConditionDofList.begin() + static_cast<std::ptrdiff_t>(d_p.size()));
    KRATOS_CATCH("")
}

void SandboxCondition::GetValuesVector(Vector& rValues, int Step) const
{
    KRATOS_TRY
    KRATOS_ERROR_IF(mpParentElement == nullptr)
        << "SandboxCondition #" << this->Id() << " has no parent Element assigned." << std::endl;
    if (!IsInteriorFacet()) {
        mpParentElement->GetValuesVector(rValues, Step);
        return;
    }
    Vector vp, vm;
    mpParentElement->GetValuesVector(vp, Step);
    mpParentElementMinus->GetValuesVector(vm, Step);
    rValues.resize(vp.size() + vm.size(), false);
    std::copy(vp.begin(), vp.end(), rValues.begin());
    std::copy(vm.begin(), vm.end(), rValues.begin() + static_cast<std::ptrdiff_t>(vp.size()));
    KRATOS_CATCH("")
}

void SandboxCondition::GetFirstDerivativesVector(Vector& rValues, int Step) const
{
    KRATOS_TRY
    KRATOS_ERROR_IF(mpParentElement == nullptr)
        << "SandboxCondition #" << this->Id() << " has no parent Element assigned." << std::endl;
    if (!IsInteriorFacet()) {
        mpParentElement->GetFirstDerivativesVector(rValues, Step);
        return;
    }
    Vector vp, vm;
    mpParentElement->GetFirstDerivativesVector(vp, Step);
    mpParentElementMinus->GetFirstDerivativesVector(vm, Step);
    rValues.resize(vp.size() + vm.size(), false);
    std::copy(vp.begin(), vp.end(), rValues.begin());
    std::copy(vm.begin(), vm.end(), rValues.begin() + static_cast<std::ptrdiff_t>(vp.size()));
    KRATOS_CATCH("")
}

void SandboxCondition::GetSecondDerivativesVector(Vector& rValues, int Step) const
{
    KRATOS_TRY
    KRATOS_ERROR_IF(mpParentElement == nullptr)
        << "SandboxCondition #" << this->Id() << " has no parent Element assigned." << std::endl;
    if (!IsInteriorFacet()) {
        mpParentElement->GetSecondDerivativesVector(rValues, Step);
        return;
    }
    Vector vp, vm;
    mpParentElement->GetSecondDerivativesVector(vp, Step);
    mpParentElementMinus->GetSecondDerivativesVector(vm, Step);
    rValues.resize(vp.size() + vm.size(), false);
    std::copy(vp.begin(), vp.end(), rValues.begin());
    std::copy(vm.begin(), vm.end(), rValues.begin() + static_cast<std::ptrdiff_t>(vp.size()));
    KRATOS_CATCH("")
}

int SandboxCondition::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const int base_check = Condition::Check(rCurrentProcessInfo);
    if (base_check != 0) {
        return base_check;
    }

    (void)ResolveBundle();

    KRATOS_ERROR_IF(mpParentElement == nullptr)
        << "SandboxCondition #" << this->Id() << " has no parent Element linked." << std::endl;
    KRATOS_ERROR_IF(mLocalFacetIndex < 0)
        << "SandboxCondition #" << this->Id() << " has invalid local facet index "
        << mLocalFacetIndex << "." << std::endl;
    if (IsInteriorFacet()) {
        KRATOS_ERROR_IF(mLocalFacetIndexMinus < 0)
            << "SandboxCondition #" << this->Id() << " interior facet has invalid minus facet index "
            << mLocalFacetIndexMinus << "." << std::endl;
    }

    return 0;

    KRATOS_CATCH("")
}

const Parameters SandboxCondition::GetSpecifications() const
{
    const Parameters specifications = Parameters(R"json({
        "time_integration"           : ["static", "implicit"],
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
            "Line2D2", "Line2D3",
            "Triangle3D3", "Triangle3D6",
            "Quadrilateral3D4", "Quadrilateral3D9"
        ],
        "element_integrates_in_time" : true,
        "compatible_constitutive_laws": {
            "type"        : [],
            "dimension"   : [],
            "strain_size" : []
        },
        "required_polynomial_degree_of_geometry" : -1,
        "documentation"   : "Runtime-compiled exterior/interior facet condition (SandboxApplication)"
    })json");
    return specifications;
}

std::string SandboxCondition::Info() const
{
    std::stringstream buffer;
    buffer << "SandboxCondition #" << Id();
    return buffer.str();
}

void SandboxCondition::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition);
    rSerializer.save("ParentElement", mpParentElement);
    rSerializer.save("LocalFacetIndex", mLocalFacetIndex);
    rSerializer.save("ParentElementMinus", mpParentElementMinus);
    rSerializer.save("LocalFacetIndexMinus", mLocalFacetIndexMinus);
    int qp_p = static_cast<int>(mQuadPermPlus);
    int qp_m = static_cast<int>(mQuadPermMinus);
    rSerializer.save("QuadPermPlus", qp_p);
    rSerializer.save("QuadPermMinus", qp_m);
    rSerializer.save("SubdomainId", mSubdomainId);
    std::string key_to_save = mSavedKernelKey;
    if (key_to_save.empty() && mpBundle != nullptr) {
        key_to_save = mpBundle->key;
    } else if (key_to_save.empty() && this->HasProperties() && this->GetProperties().Has(SANDBOX_KERNEL_KEY)) {
        key_to_save = this->GetProperties().GetValue(SANDBOX_KERNEL_KEY);
    }
    rSerializer.save("SavedKernelKey", key_to_save);
}

void SandboxCondition::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition);
    rSerializer.load("ParentElement", mpParentElement);
    rSerializer.load("LocalFacetIndex", mLocalFacetIndex);
    rSerializer.load("ParentElementMinus", mpParentElementMinus);
    rSerializer.load("LocalFacetIndexMinus", mLocalFacetIndexMinus);
    int qp_p = 0;
    int qp_m = 0;
    rSerializer.load("QuadPermPlus", qp_p);
    rSerializer.load("QuadPermMinus", qp_m);
    mQuadPermPlus = static_cast<std::uint8_t>(qp_p);
    mQuadPermMinus = static_cast<std::uint8_t>(qp_m);
    rSerializer.load("SubdomainId", mSubdomainId);
    rSerializer.load("SavedKernelKey", mSavedKernelKey);
    mpBundle.reset();
    mCachedKernelId = -1;
}

} // namespace Kratos
