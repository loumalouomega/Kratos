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

#pragma once

// System includes
#include <cstddef>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

// Project includes
#include "containers/array_1d.h"
#include "containers/variable.h"
#include "geometries/geometry.h"
#include "includes/define.h"
#include "includes/node.h"
#include "includes/process_info.h"
#include "includes/properties.h"
#include "custom_utilities/kernel_abi.h"

namespace Kratos {

/// Where a coefficient's nodal DOF values are read from.
enum class SandboxCoeffSource : int {
    NodalHistorical = 0,
    NodalNonHistorical = 1
};

/// Where a form constant is read from.
enum class SandboxConstSource : int {
    Properties = 0,
    ProcessInfo = 1,
    Literal = 2
};

/// Value type of a Kratos variable bound to a form constant.
enum class SandboxConstValueType : int {
    Double = 0,
    Array3 = 1,
    Vector = 2
};

/**
 * @brief One contiguous sub-element block within a coefficient.
 *
 * For a scalar coefficient: 1 block with scalar_vars.size() == 1.
 * For a vector coefficient (e.g. DISPLACEMENT in 2D): 1 block with scalar_vars = [DISPLACEMENT_X, DISPLACEMENT_Y].
 * For a mixed equal-order coefficient (e.g. (VELOCITY, PRESSURE) in 2D):
 *   block 0: scalar_vars = [VELOCITY_X, VELOCITY_Y], basix_to_kratos = cell perm
 *   block 1: scalar_vars = [PRESSURE],               basix_to_kratos = cell perm
 * Inside each block, UFCx orders DOFs node-major (interleaved components) in Basix node order.
 */
struct SandboxCoeffBlock {
    std::vector<const Variable<double>*> scalar_vars;
    std::vector<std::size_t> basix_to_kratos;
};

/**
 * @brief Binding of a single UFCx coefficient into the packed w[] array.
 */
struct SandboxCoeffBinding {
    SandboxCoeffSource source = SandboxCoeffSource::NodalHistorical;
    std::size_t buffer_step = 0;
    std::size_t w_offset = 0;
    bool apply_dof_transform = false;
    std::vector<SandboxCoeffBlock> blocks;
};

/**
 * @brief Binding of a single UFCx constant into the packed c[] array.
 */
struct SandboxConstBinding {
    SandboxConstSource source = SandboxConstSource::Properties;
    SandboxConstValueType value_type = SandboxConstValueType::Double;
    const Variable<double>* p_double_var = nullptr;
    const Variable<array_1d<double, 3>>* p_array3_var = nullptr;
    const Variable<Vector>* p_vector_var = nullptr;
    std::string var_name;
    std::size_t c_offset = 0;
    std::size_t size = 1;
    std::vector<double> literal_values;
};

/**
 * @brief Packing specification for a single kernel's w[] and c[] buffers.
 *
 * Stored separately for residual (F) and Jacobian (J) kernels because FFCx
 * may prune unused coefficients/constants upon differentiation.
 */
struct SandboxKernelInputSpec {
    std::size_t num_w = 0;
    std::size_t num_c = 0;
    std::vector<SandboxCoeffBinding> coeffs;
    std::vector<SandboxConstBinding> constants;
};

/**
 * @brief Explicit (Kratos node index, scalar DOF variable) entry for mixed-order spaces (e.g. Taylor-Hood P2-P1).
 */
struct SandboxDofEntry {
    std::size_t kratos_node = 0;
    const Variable<double>* p_var = nullptr;
    const Variable<double>* p_first_deriv_var = nullptr;
    const Variable<double>* p_second_deriv_var = nullptr;
};

/// Whether a post-processing kernel outputs per-Gauss-point values or a single elemental integral.
enum class SandboxPostprocessKind : int {
    GaussPoints = 0,
    ElementalIntegral = 1
};

/**
 * @brief Compiled C kernel specification for elemental post-processing (CalculateOnIntegrationPoints / Calculate).
 *
 * Uses the same SandboxTabulateTensorFloat64 ABI:
 * - For GaussPoints: writes `num_points * rows * cols` doubles in point-major, row-major order:
 *   `A[(q * rows + r) * cols + c]`.
 * - For ElementalIntegral: writes `rows * cols` doubles in row-major order: `A[r * cols + c]`.
 */
struct SandboxPostprocessEntry {
    std::string variable_name;
    SandboxPostprocessKind kind = SandboxPostprocessKind::GaussPoints;
    std::size_t num_points = 1;
    std::size_t rows = 1;
    std::size_t cols = 1;
    SandboxTabulateTensorFloat64 fn = nullptr;
    SandboxKernelInputSpec inputs;
};

/**
 * @brief Compiled C kernel specification for residual sensitivity matrices (CalculateSensitivityMatrix).
 *
 * Tabulates `dF / ds` row-major `[row * num_cols + ufc_col]` (`num_rows` = 1 for scalar
 * Properties parameter, `num_nodes * dim` for `SHAPE_SENSITIVITY`). SandboxElement negates
 * the result to return Kratos's `dr / ds^T = -(dF / ds)^T`.
 */
struct SandboxSensitivityEntry {
    std::string design_variable_name;
    std::size_t num_rows = 1;
    std::size_t num_cols = 0;
    SandboxTabulateTensorFloat64 fn = nullptr;
    SandboxKernelInputSpec inputs;
};

/**
 * @brief Pair of facet kernels (exterior ds or interior dS) for a subdomain tag.
 */
struct SandboxFacetKernelPair {
    int subdomain_id = -1;
    SandboxTabulateTensorFloat64 residual_fn = nullptr;
    SandboxTabulateTensorFloat64 jacobian_fn = nullptr;
    SandboxTabulateTensorFloat64 mass_fn = nullptr;
    SandboxTabulateTensorFloat64 damping_fn = nullptr;
    SandboxTabulateTensorComplex128 residual_complex_fn = nullptr;
    SandboxTabulateTensorComplex128 jacobian_complex_fn = nullptr;
    SandboxKernelInputSpec residual_inputs;
    SandboxKernelInputSpec jacobian_inputs;
    SandboxKernelInputSpec mass_inputs;
    SandboxKernelInputSpec damping_inputs;
};

/**
 * @brief Immutable, thread-safe kernel bundle shared by SandboxElement and SandboxCondition.
 *
 * Contains zero Python objects and zero mutable state, making concurrent
 * OpenMP assembly completely lock-free and GIL-free.
 */
struct SandboxKernelBundle {
    int id = -1;
    std::string key;
    std::string geometry_name;
    std::size_t num_nodes = 0;
    std::size_t num_dofs = 0;
    bool use_current_coordinates = false;
    bool is_complex = false;
    bool needs_facet_permutations = false;
    bool assemble_transposed_lhs = false;

    /// Optional Kratos GeometryData::IntegrationMethod override (-1 = geometry default).
    int integration_method = -1;

    /// Gauss-point history state / ConstitutiveLaw hook configuration (passed via custom_data).
    std::size_t num_gauss_points = 0;
    std::size_t state_stride = 0;
    bool use_constitutive_law = false;

    /// Per-node ordered scalar DOF variables (used for equal-order spaces when dof_entries is empty).
    std::vector<const Variable<double>*> dof_vars;

    /// Optional per-node first/second time derivative variables parallel to dof_vars (nullptr = none).
    std::vector<const Variable<double>*> dof_first_deriv_vars;
    std::vector<const Variable<double>*> dof_second_deriv_vars;

    /// Optional explicit per-DOF table (used for mixed-order spaces such as Taylor-Hood P2-P1 / Q2-Q1,
    /// H(div)/H(curl) edge DOFs, and complex128 split real/imag DOFs).
    /// For complex128 kernels, num_dofs = 2 * num_complex_dofs with entries paired (re_0, im_0, ...).
    std::vector<SandboxDofEntry> dof_entries;

    /// Node permutation: Basix node index b -> Kratos geometry node index k.
    std::vector<std::size_t> geom_basix_to_kratos;

    /// DOF permutation: UFCx elemental DOF index u -> Kratos elemental DOF index k_dof.
    /// For complex128, maps UFCx complex DOF index u -> Kratos complex pair index k_pair
    /// (so real DOF is 2*k_pair and imag DOF is 2*k_pair + 1).
    std::vector<std::size_t> ufc_to_kratos_dof;

    /// Cell integral (dx) kernels and input specs (float64 and optional complex128).
    SandboxTabulateTensorFloat64 cell_residual_fn = nullptr;
    SandboxTabulateTensorFloat64 cell_jacobian_fn = nullptr;
    SandboxTabulateTensorFloat64 cell_mass_fn = nullptr;
    SandboxTabulateTensorFloat64 cell_damping_fn = nullptr;
    SandboxTabulateTensorComplex128 cell_residual_complex_fn = nullptr;
    SandboxTabulateTensorComplex128 cell_jacobian_complex_fn = nullptr;
    SandboxKernelInputSpec cell_residual_inputs;
    SandboxKernelInputSpec cell_jacobian_inputs;
    SandboxKernelInputSpec cell_mass_inputs;
    SandboxKernelInputSpec cell_damping_inputs;

    /// Optional SIMD-vectorized batched cell kernels (SandboxBatchTabulateTensorFloat64).
    SandboxBatchTabulateTensorFloat64 cell_batch_residual_fn = nullptr;
    SandboxBatchTabulateTensorFloat64 cell_batch_jacobian_fn = nullptr;

    /// Exterior facet integral (ds) kernels keyed by subdomain_id (-1 = default ds).
    std::unordered_map<int, SandboxFacetKernelPair> facet_kernels;

    /// Interior facet integral (dS) kernels keyed by subdomain_id (-1 = default dS).
    std::unordered_map<int, SandboxFacetKernelPair> interior_facet_kernels;

    /// Elemental post-processing kernels keyed by Kratos variable name.
    std::unordered_map<std::string, SandboxPostprocessEntry> postprocess_kernels;

    /// Residual sensitivity kernels keyed by design variable name (e.g. "CONDUCTIVITY", "SHAPE_SENSITIVITY").
    std::unordered_map<std::string, SandboxSensitivityEntry> sensitivity_kernels;

    /// Optional RAII handle keeping a dynamically loaded .so alive.
    std::shared_ptr<SandboxDynamicLibrary> p_library;

    /// Pack 3D-padded coordinate_dofs in Basix node order.
    void PackCoordinates(
        const Geometry<Node>& rGeometry,
        double* pCoordDofs) const
    {
        for (std::size_t b = 0; b < num_nodes; ++b) {
            const auto& r_node = rGeometry[geom_basix_to_kratos[b]];
            if (use_current_coordinates) {
                pCoordDofs[3 * b + 0] = r_node.X();
                pCoordDofs[3 * b + 1] = r_node.Y();
                pCoordDofs[3 * b + 2] = r_node.Z();
            } else {
                const auto& r_x0 = r_node.GetInitialPosition();
                pCoordDofs[3 * b + 0] = r_x0[0];
                pCoordDofs[3 * b + 1] = r_x0[1];
                pCoordDofs[3 * b + 2] = r_x0[2];
            }
        }
    }

    /// Pack nodal coefficients into w[] according to rSpec.
    static void PackCoefficients(
        const Geometry<Node>& rGeometry,
        const SandboxKernelInputSpec& rSpec,
        double* pW)
    {
        for (const auto& r_coeff : rSpec.coeffs) {
            std::size_t offset = r_coeff.w_offset;
            if (r_coeff.source == SandboxCoeffSource::NodalHistorical) {
                const std::size_t step = r_coeff.buffer_step;
                for (const auto& r_block : r_coeff.blocks) {
                    const std::size_t n_comp = r_block.scalar_vars.size();
                    for (std::size_t b = 0; b < r_block.basix_to_kratos.size(); ++b) {
                        const auto& r_node = rGeometry[r_block.basix_to_kratos[b]];
                        for (std::size_t c = 0; c < n_comp; ++c) {
                            pW[offset++] = r_node.FastGetSolutionStepValue(*r_block.scalar_vars[c], step);
                        }
                    }
                }
            } else {
                for (const auto& r_block : r_coeff.blocks) {
                    const std::size_t n_comp = r_block.scalar_vars.size();
                    for (std::size_t b = 0; b < r_block.basix_to_kratos.size(); ++b) {
                        const auto& r_node = rGeometry[r_block.basix_to_kratos[b]];
                        for (std::size_t c = 0; c < n_comp; ++c) {
                            pW[offset++] = r_node.GetValue(*r_block.scalar_vars[c]);
                        }
                    }
                }
            }
        }
    }

    /// Pack nodal coefficients for an interior facet (dS) pair: per coefficient, [cell+, cell-].
    static void PackInteriorFacetCoefficients(
        const Geometry<Node>& rGeomPlus,
        const Geometry<Node>& rGeomMinus,
        const SandboxKernelInputSpec& rSpec,
        double* pW)
    {
        auto pack_one = [](const Geometry<Node>& rGeom, const SandboxCoeffBinding& rCoeff, double* pOut) -> std::size_t {
            std::size_t written = 0;
            if (rCoeff.source == SandboxCoeffSource::NodalHistorical) {
                const std::size_t step = rCoeff.buffer_step;
                for (const auto& r_block : rCoeff.blocks) {
                    const std::size_t n_comp = r_block.scalar_vars.size();
                    for (std::size_t b = 0; b < r_block.basix_to_kratos.size(); ++b) {
                        const auto& r_node = rGeom[r_block.basix_to_kratos[b]];
                        for (std::size_t c = 0; c < n_comp; ++c) {
                            pOut[written++] = r_node.FastGetSolutionStepValue(*r_block.scalar_vars[c], step);
                        }
                    }
                }
            } else {
                for (const auto& r_block : rCoeff.blocks) {
                    const std::size_t n_comp = r_block.scalar_vars.size();
                    for (std::size_t b = 0; b < r_block.basix_to_kratos.size(); ++b) {
                        const auto& r_node = rGeom[r_block.basix_to_kratos[b]];
                        for (std::size_t c = 0; c < n_comp; ++c) {
                            pOut[written++] = r_node.GetValue(*r_block.scalar_vars[c]);
                        }
                    }
                }
            }
            return written;
        };

        std::size_t cursor = 0;
        for (const auto& r_coeff : rSpec.coeffs) {
            cursor += pack_one(rGeomPlus, r_coeff, pW + cursor);
            cursor += pack_one(rGeomMinus, r_coeff, pW + cursor);
        }
    }

    /// Pack form constants into c[] according to rSpec.
    static void PackConstants(
        const Properties& rProperties,
        const ProcessInfo& rProcessInfo,
        const SandboxKernelInputSpec& rSpec,
        double* pC)
    {
        for (const auto& r_const : rSpec.constants) {
            std::size_t offset = r_const.c_offset;
            if (r_const.source == SandboxConstSource::Literal) {
                for (std::size_t i = 0; i < r_const.size; ++i) {
                    pC[offset + i] = r_const.literal_values[i];
                }
                continue;
            }

            const bool from_props = (r_const.source == SandboxConstSource::Properties);
            if (r_const.value_type == SandboxConstValueType::Double) {
                pC[offset] = from_props
                    ? rProperties.GetValue(*r_const.p_double_var)
                    : rProcessInfo.GetValue(*r_const.p_double_var);
            } else if (r_const.value_type == SandboxConstValueType::Array3) {
                const auto& r_arr = from_props
                    ? rProperties.GetValue(*r_const.p_array3_var)
                    : rProcessInfo.GetValue(*r_const.p_array3_var);
                for (std::size_t i = 0; i < r_const.size; ++i) {
                    pC[offset + i] = r_arr[i];
                }
            } else {
                const auto& r_vec = from_props
                    ? rProperties.GetValue(*r_const.p_vector_var)
                    : rProcessInfo.GetValue(*r_const.p_vector_var);
                for (std::size_t i = 0; i < r_const.size; ++i) {
                    pC[offset + i] = r_vec[i];
                }
            }
        }
    }
};

} // namespace Kratos
