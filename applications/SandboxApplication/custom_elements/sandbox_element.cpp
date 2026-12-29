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
#include "custom_elements/sandbox_element.h"
#include "custom_utilities/kernel_registry.h"
#include "sandbox_application_variables.h"

namespace Kratos {

namespace {

constexpr std::size_t kStackCoords = 81;   // up to 27 nodes * 3
constexpr std::size_t kStackDofs = 81;     // up to 27 nodes * 3 dofs
constexpr std::size_t kStackW = 256;
constexpr std::size_t kStackC = 64;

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
      mSavedKernelKey(rOther.mSavedKernelKey)
{
}

SandboxElement& SandboxElement::operator=(const SandboxElement& rOther)
{
    BaseType::operator=(rOther);
    mpBundle = rOther.mpBundle;
    mCachedKernelId = rOther.mCachedKernelId;
    mSavedKernelKey = rOther.mSavedKernelKey;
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
    return p_new;
    KRATOS_CATCH("")
}

void SandboxElement::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    (void)rCurrentProcessInfo;
    // Eagerly resolve and cache the kernel bundle before OpenMP assembly begins.
    (void)ResolveBundle();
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

            r_bundle.cell_residual_fn(p_b, p_w, p_c, p_coords, nullptr, nullptr, nullptr);

            // Kratos residual-based convention: RHS = -F(u)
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

            r_bundle.cell_jacobian_fn(a_buf.data(), p_w, p_c, p_coords, nullptr, nullptr, nullptr);

            // Row-major A[i * n_dofs + j] = dF_i / du_j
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

void SandboxElement::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY
    (void)rCurrentProcessInfo;
    const auto& r_bundle = ResolveBundle();
    const auto& r_geom = GetGeometry();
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

    KRATOS_ERROR_IF(r_bundle.ufc_to_kratos_dof.size() != r_bundle.num_dofs)
        << "SandboxElement #" << this->Id() << " ufc_to_kratos_dof size mismatch." << std::endl;

    // Verify all DOF variables exist on all nodes.
    for (SizeType i = 0; i < r_geom.size(); ++i) {
        const auto& r_node = r_geom[i];
        for (const auto* p_var : r_bundle.dof_vars) {
            const auto& r_var = *p_var;
            KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(r_var, r_node);
            KRATOS_CHECK_DOF_IN_NODE(r_var, r_node);
        }
    }

    // Verify coefficient variables and buffer sizes on all nodes.
    auto check_spec = [&](const SandboxKernelInputSpec& rSpec) {
        for (const auto& r_coeff : rSpec.coeffs) {
            if (r_coeff.source == SandboxCoeffSource::NodalHistorical) {
                for (SizeType i = 0; i < r_geom.size(); ++i) {
                    const auto& r_node = r_geom[i];
                    KRATOS_ERROR_IF(r_coeff.buffer_step >= r_node.GetBufferSize())
                        << "SandboxElement #" << this->Id() << " requires buffer step "
                        << r_coeff.buffer_step << " but node #" << r_node.Id()
                        << " has buffer size " << r_node.GetBufferSize() << "." << std::endl;
                    for (const auto& r_block : r_coeff.blocks) {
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

    if (r_bundle.cell_residual_fn != nullptr) {
        check_spec(r_bundle.cell_residual_inputs);
    }
    if (r_bundle.cell_jacobian_fn != nullptr) {
        check_spec(r_bundle.cell_jacobian_inputs);
    }

    return 0;

    KRATOS_CATCH("")
}

const Parameters SandboxElement::GetSpecifications() const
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
}

void SandboxElement::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element);
    rSerializer.load("SavedKernelKey", mSavedKernelKey);
    mpBundle.reset();
    mCachedKernelId = -1;
}

} // namespace Kratos
