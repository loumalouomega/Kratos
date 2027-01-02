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
#include <cstdint>
#include <memory>
#include <string>

// Project includes
#include "includes/define.h"

namespace Kratos {

/// ABI version bumped whenever the binary calling convention changes.
inline constexpr int SANDBOX_KERNEL_ABI_VERSION = 1;

/**
 * @brief Backend-agnostic C kernel calling convention (float64).
 *
 * Binary-compatible with UFCx's tabulate_tensor_float64 signature so that
 * kernels emitted by FFCx, SymPy, or hand-written C can all be invoked
 * through the same function pointer without linking any third-party library.
 *
 * Semantics:
 * - Kernels accumulate (+=) into A; caller must zero A before invocation.
 * - For rank-2 (Jacobian) kernels, A is row-major: A[i * n_dofs + j] = dF_i / du_j.
 * - coordinate_dofs is always 3D-padded: [num_geom_nodes][3].
 * - entity_local_index points to a single int (local facet index) for exterior
 *   facet integrals, or nullptr for cell integrals.
 */
extern "C" {
typedef void (*SandboxTabulateTensorFloat64)(
    double* /*A*/,
    const double* /*w*/,
    const double* /*c*/,
    const double* /*coordinate_dofs*/,
    const int* /*entity_local_index*/,
    const std::uint8_t* /*quadrature_permutation*/,
    void* /*custom_data*/);

/**
 * @brief Optional batched / SIMD C kernel signature for evaluating a chunk of cells.
 *
 * All arrays are contiguous across `num_cells` elements:
 * - A_batch:     [num_cells][tensor_size] (zeroed by caller)
 * - w_batch:     [num_cells][num_w]
 * - c_batch:     [num_cells][num_c]
 * - coord_batch: [num_cells][num_nodes * 3]
 */
typedef void (*SandboxBatchTabulateTensorFloat64)(
    std::size_t /*num_cells*/,
    double* /*A_batch*/,
    const double* /*w_batch*/,
    const double* /*c_batch*/,
    const double* /*coord_batch*/,
    void* /*custom_data*/);

/**
 * @brief Complex-valued (complex128) UFCx-compatible C kernel calling convention.
 *
 * `A`, `w`, and `c` store interleaved `[re, im]` double pairs, which is
 * guaranteed binary-compatible with C99 `double _Complex` and C++ `std::complex<double>`.
 */
typedef void (*SandboxTabulateTensorComplex128)(
    double* /*A_complex_interleaved*/,
    const double* /*w_complex_interleaved*/,
    const double* /*c_complex_interleaved*/,
    const double* /*coordinate_dofs*/,
    const int* /*entity_local_index*/,
    const std::uint8_t* /*quadrature_permutation*/,
    void* /*custom_data*/);

/**
 * @brief Plain-C callback invoked by JIT C99 kernels to evaluate a Kratos ConstitutiveLaw at a Gauss point.
 *
 * stress_measure: 0=Cauchy, 1=PK2, 2=PK1, 3=Kirchhoff.
 * def_grad_F: optional dim*dim row-major deformation gradient (nullptr for infinitesimal-strain laws).
 * tangent_out: row-major strain_size*strain_size constitutive tangent (filled when compute_tangent != 0).
 */
typedef void (*SandboxConstitutiveLawEvalFn)(
    void* /*context*/,
    std::size_t /*gp_index*/,
    int /*stress_measure*/,
    std::size_t /*strain_size*/,
    const double* /*strain_voigt*/,
    const double* /*def_grad_F*/,
    std::size_t /*dim*/,
    double /*detF*/,
    int /*compute_tangent*/,
    double* /*stress_voigt_out*/,
    double* /*tangent_out*/);

/**
 * @brief Per-element Gauss-point history state and ConstitutiveLaw hook passed via custom_data.
 */
struct SandboxElementState {
    std::size_t num_gauss_points;
    std::size_t state_stride;
    double* trial_state;
    const double* committed_state;
    void* constitutive_laws;
    SandboxConstitutiveLawEvalFn eval_constitutive_law;
    void* constitutive_law_context;
    int use_custom_quadrature;
    std::size_t custom_num_qpts;
    const double* custom_qpts_plus;
    const double* custom_qpts_minus;
    const double* custom_qwts;
    const double* custom_normals;
};
}

/**
 * @brief RAII owner for a dynamically loaded shared library (.so / .dll).
 *
 * Kept alive via std::shared_ptr inside KernelBundle so that function pointers
 * remain valid for the entire lifetime of the bundle.
 */
class KRATOS_API(SANDBOX_APPLICATION) SandboxDynamicLibrary {
public:
    KRATOS_CLASS_POINTER_DEFINITION(SandboxDynamicLibrary);

    explicit SandboxDynamicLibrary(const std::string& rPath);
    ~SandboxDynamicLibrary();

    SandboxDynamicLibrary(const SandboxDynamicLibrary&) = delete;
    SandboxDynamicLibrary& operator=(const SandboxDynamicLibrary&) = delete;

    /// Resolve a symbol by name; throws KRATOS_ERROR if not found.
    void* GetSymbol(const std::string& rSymbolName) const;

    /// Resolve a float64 tabulate_tensor kernel symbol.
    SandboxTabulateTensorFloat64 GetKernelSymbol(const std::string& rSymbolName) const;

    const std::string& Path() const { return mPath; }

private:
    std::string mPath;
    void* mpHandle = nullptr;
};

} // namespace Kratos
