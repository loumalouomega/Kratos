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
#include <algorithm>
#include <cstddef>
#include <memory>
#include <vector>

// Project includes
#include "solving_strategies/builder_and_solvers/residualbased_block_builder_and_solver.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "custom_elements/sandbox_element.h"
#include "custom_utilities/kernel_bundle.h"
#include "custom_utilities/kernel_registry.h"
#include "sandbox_application_variables.h"

namespace Kratos {

/**
 * @brief SIMD-batched block builder-and-solver for homogeneous SandboxElement meshes.
 *
 * Subclasses ResidualBasedBlockBuilderAndSolver and overrides `Build` and
 * `BuildRHSNoDirichlet` so that homogeneous chunks of stateless float64
 * `SandboxElement` instances are packed into contiguous buffers, evaluated in
 * parallel chunks via `SandboxKernelBundle::cell_batch_*_fn` (or contiguous
 * scalar fallback), and assembled directly into the global CSR system with
 * zero per-element heap allocations. Conditions, heterogeneous meshes, dynamic
 * (mass/damping) schemes, complex128 bundles, and stateful ConstitutiveLaw
 * bundles seamlessly fall back to standard Kratos assembly.
 */
template <class TSparseSpace, class TDenseSpace, class TLinearSolver>
class SandboxBlockBuilderAndSolver
    : public ResidualBasedBlockBuilderAndSolver<TSparseSpace, TDenseSpace, TLinearSolver>
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(SandboxBlockBuilderAndSolver);

    using BaseType = ResidualBasedBlockBuilderAndSolver<TSparseSpace, TDenseSpace, TLinearSolver>;
    using TSchemeType = typename BaseType::TSchemeType;
    using TSystemMatrixType = typename BaseType::TSystemMatrixType;
    using TSystemVectorType = typename BaseType::TSystemVectorType;
    using LocalSystemMatrixType = typename BaseType::LocalSystemMatrixType;
    using LocalSystemVectorType = typename BaseType::LocalSystemVectorType;

    explicit SandboxBlockBuilderAndSolver(
        typename TLinearSolver::Pointer pNewLinearSystemSolver,
        std::size_t ChunkSize = 64)
        : BaseType(pNewLinearSystemSolver),
          mChunkSize(std::max<std::size_t>(1, ChunkSize))
    {}

    SandboxBlockBuilderAndSolver(
        typename TLinearSolver::Pointer pNewLinearSystemSolver,
        Parameters ThisParameters)
        : BaseType(pNewLinearSystemSolver, ThisParameters)
    {
        if (ThisParameters.Has("chunk_size")) {
            mChunkSize = std::max<std::size_t>(
                1, static_cast<std::size_t>(ThisParameters["chunk_size"].GetInt()));
        }
    }

    ~SandboxBlockBuilderAndSolver() override = default;

    std::size_t GetChunkSize() const { return mChunkSize; }
    void SetChunkSize(std::size_t ChunkSize) { mChunkSize = std::max<std::size_t>(1, ChunkSize); }
    std::size_t GetLastBatchedElementsCount() const { return mLastBatchedElementsCount; }

    void Build(
        typename TSchemeType::Pointer pScheme,
        ModelPart& rModelPart,
        TSystemMatrixType& rA,
        TSystemVectorType& rb) override
    {
        KRATOS_TRY
        KRATOS_ERROR_IF(!pScheme) << "No scheme provided!" << std::endl;

        std::shared_ptr<const SandboxKernelBundle> p_bundle;
        if (!TryResolveHomogeneousBatchBundle(rModelPart, p_bundle)) {
            mLastBatchedElementsCount = 0;
            BaseType::Build(pScheme, rModelPart, rA, rb);
            return;
        }

        AssembleBatchedElements(rModelPart, *p_bundle, &rA, &rb, true, true);
        AssembleConditionsStandard(pScheme, rModelPart, &rA, &rb, true, true);
        KRATOS_CATCH("")
    }

    void BuildLHS(
        typename TSchemeType::Pointer pScheme,
        ModelPart& rModelPart,
        TSystemMatrixType& rA) override
    {
        KRATOS_TRY
        KRATOS_ERROR_IF(!pScheme) << "No scheme provided!" << std::endl;

        std::shared_ptr<const SandboxKernelBundle> p_bundle;
        if (!TryResolveHomogeneousBatchBundle(rModelPart, p_bundle)) {
            mLastBatchedElementsCount = 0;
            BaseType::BuildLHS(pScheme, rModelPart, rA);
            return;
        }

        AssembleBatchedElements(rModelPart, *p_bundle, &rA, nullptr, true, false);
        AssembleConditionsStandard(pScheme, rModelPart, &rA, nullptr, true, false);
        KRATOS_CATCH("")
    }

    void BuildRHS(
        typename TSchemeType::Pointer pScheme,
        ModelPart& rModelPart,
        TSystemVectorType& rb) override
    {
        KRATOS_TRY
        KRATOS_ERROR_IF(!pScheme) << "No scheme provided!" << std::endl;

        std::shared_ptr<const SandboxKernelBundle> p_bundle;
        if (!TryResolveHomogeneousBatchBundle(rModelPart, p_bundle)) {
            mLastBatchedElementsCount = 0;
            BaseType::BuildRHS(pScheme, rModelPart, rb);
            return;
        }

        AssembleBatchedElements(rModelPart, *p_bundle, nullptr, &rb, false, true);
        AssembleConditionsStandard(pScheme, rModelPart, nullptr, &rb, false, true);

        block_for_each(BaseType::mDofSet, [&](Dof<double>& rDof) {
            if (rDof.IsFixed()) {
                rb[rDof.EquationId()] = 0.0;
            }
        });
        KRATOS_CATCH("")
    }

private:
    std::size_t mChunkSize = 64;
    std::size_t mLastBatchedElementsCount = 0;

    bool TryResolveHomogeneousBatchBundle(
        const ModelPart& rModelPart,
        std::shared_ptr<const SandboxKernelBundle>& rpBundle) const
    {
        const std::size_t n_elems = rModelPart.NumberOfElements();
        if (n_elems == 0) {
            return false;
        }

        int shared_kernel_id = -1;
        for (const auto& r_elem : rModelPart.Elements()) {
            if (!r_elem.IsActive()) {
                return false;
            }
            const auto* p_se = dynamic_cast<const SandboxElement*>(&r_elem);
            if (p_se == nullptr || p_se->HasCustomQuadrature()) {
                return false;
            }
            int kid = -1;
            if (r_elem.Has(SANDBOX_KERNEL_ID)) {
                kid = r_elem.GetValue(SANDBOX_KERNEL_ID);
            } else if (r_elem.HasProperties() && r_elem.GetProperties().Has(SANDBOX_KERNEL_ID)) {
                kid = r_elem.GetProperties().GetValue(SANDBOX_KERNEL_ID);
            }
            if (kid < 0) {
                return false;
            }
            if (shared_kernel_id < 0) {
                shared_kernel_id = kid;
            } else if (kid != shared_kernel_id) {
                return false;
            }
        }

        if (shared_kernel_id < 0 || !KernelRegistry::Instance().Has(shared_kernel_id)) {
            return false;
        }
        auto p_b = KernelRegistry::Instance().Get(shared_kernel_id);
        // Only use stateless float64 static/incremental batched path (no dynamic M/D,
        // no complex128, no stateful GP/CL, no per-element DOF transforms).
        if (p_b->is_complex ||
            p_b->state_stride > 0 ||
            p_b->use_constitutive_law ||
            p_b->needs_facet_permutations ||
            p_b->cell_mass_fn != nullptr ||
            p_b->cell_damping_fn != nullptr) {
            return false;
        }
        rpBundle = std::move(p_b);
        return true;
    }

    void AssembleBatchedElements(
        ModelPart& rModelPart,
        const SandboxKernelBundle& rBundle,
        TSystemMatrixType* pA,
        TSystemVectorType* pb,
        bool ComputeLHS,
        bool ComputeRHS)
    {
        const std::size_t n_elems = rModelPart.NumberOfElements();
        const std::size_t ndof = rBundle.num_dofs;
        const std::size_t nnodes = rBundle.num_nodes;
        const std::size_t chunk = mChunkSize;
        const std::size_t n_chunks = (n_elems + chunk - 1) / chunk;

        const ProcessInfo& r_pi = rModelPart.GetProcessInfo();
        const auto elem_begin = rModelPart.ElementsBegin();

        const std::size_t coord_stride = nnodes * 3;
        const std::size_t w_res_stride = rBundle.cell_residual_inputs.num_w;
        const std::size_t c_res_stride = rBundle.cell_residual_inputs.num_c;
        const std::size_t w_jac_stride = rBundle.cell_jacobian_inputs.num_w;
        const std::size_t c_jac_stride = rBundle.cell_jacobian_inputs.num_c;
        const auto& r_dof_map = rBundle.ufc_to_kratos_dof;
        const bool transpose_lhs = rBundle.assemble_transposed_lhs;

        IndexPartition<std::size_t>(n_chunks).for_each([&](std::size_t chunk_idx) {
            const std::size_t e_start = chunk_idx * chunk;
            const std::size_t count = std::min(chunk, n_elems - e_start);

            std::vector<double> coords_buf(count * coord_stride, 0.0);
            std::vector<double> w_res_buf(ComputeRHS ? count * std::max<std::size_t>(1, w_res_stride) : 1, 0.0);
            std::vector<double> c_res_buf(ComputeRHS ? count * std::max<std::size_t>(1, c_res_stride) : 1, 0.0);
            std::vector<double> w_jac_buf(ComputeLHS ? count * std::max<std::size_t>(1, w_jac_stride) : 1, 0.0);
            std::vector<double> c_jac_buf(ComputeLHS ? count * std::max<std::size_t>(1, c_jac_stride) : 1, 0.0);
            std::vector<double> a_res_buf(ComputeRHS ? count * ndof : 1, 0.0);
            std::vector<double> a_jac_buf(ComputeLHS ? count * ndof * ndof : 1, 0.0);

            // 1. Pack chunk inputs contiguously
            for (std::size_t local_e = 0; local_e < count; ++local_e) {
                const auto& r_elem = *(elem_begin + static_cast<std::ptrdiff_t>(e_start + local_e));
                const auto& r_geom = r_elem.GetGeometry();
                const auto& r_props = r_elem.GetProperties();
                rBundle.PackCoordinates(r_geom, coords_buf.data() + local_e * coord_stride);

                if (ComputeRHS) {
                    if (w_res_stride > 0) {
                        SandboxKernelBundle::PackCoefficients(
                            r_geom, rBundle.cell_residual_inputs, w_res_buf.data() + local_e * w_res_stride);
                    }
                    if (c_res_stride > 0) {
                        SandboxKernelBundle::PackConstants(
                            r_props, r_pi, rBundle.cell_residual_inputs, c_res_buf.data() + local_e * c_res_stride);
                    }
                }
                if (ComputeLHS) {
                    if (w_jac_stride > 0) {
                        SandboxKernelBundle::PackCoefficients(
                            r_geom, rBundle.cell_jacobian_inputs, w_jac_buf.data() + local_e * w_jac_stride);
                    }
                    if (c_jac_stride > 0) {
                        SandboxKernelBundle::PackConstants(
                            r_props, r_pi, rBundle.cell_jacobian_inputs, c_jac_buf.data() + local_e * c_jac_stride);
                    }
                }
            }

            // 2. Evaluate vectorized batched C kernels over contiguous chunk
            if (ComputeRHS) {
                if (rBundle.cell_batch_residual_fn != nullptr) {
                    rBundle.cell_batch_residual_fn(
                        count,
                        a_res_buf.data(),
                        w_res_stride > 0 ? w_res_buf.data() : nullptr,
                        c_res_stride > 0 ? c_res_buf.data() : nullptr,
                        coords_buf.data(),
                        nullptr);
                } else if (rBundle.cell_residual_fn != nullptr) {
                    for (std::size_t local_e = 0; local_e < count; ++local_e) {
                        rBundle.cell_residual_fn(
                            a_res_buf.data() + local_e * ndof,
                            w_res_stride > 0 ? w_res_buf.data() + local_e * w_res_stride : nullptr,
                            c_res_stride > 0 ? c_res_buf.data() + local_e * c_res_stride : nullptr,
                            coords_buf.data() + local_e * coord_stride,
                            nullptr, nullptr, nullptr);
                    }
                }
            }

            if (ComputeLHS) {
                if (rBundle.cell_batch_jacobian_fn != nullptr) {
                    rBundle.cell_batch_jacobian_fn(
                        count,
                        a_jac_buf.data(),
                        w_jac_stride > 0 ? w_jac_buf.data() : nullptr,
                        c_jac_stride > 0 ? c_jac_buf.data() : nullptr,
                        coords_buf.data(),
                        nullptr);
                } else if (rBundle.cell_jacobian_fn != nullptr) {
                    for (std::size_t local_e = 0; local_e < count; ++local_e) {
                        rBundle.cell_jacobian_fn(
                            a_jac_buf.data() + local_e * ndof * ndof,
                            w_jac_stride > 0 ? w_jac_buf.data() + local_e * w_jac_stride : nullptr,
                            c_jac_stride > 0 ? c_jac_buf.data() + local_e * c_jac_stride : nullptr,
                            coords_buf.data() + local_e * coord_stride,
                            nullptr, nullptr, nullptr);
                    }
                }
            }

            // 3. Scatter into global CSR matrix & RHS vector using thread-safe Kratos Assemble
            LocalSystemMatrixType lhs_local(ComputeLHS ? ndof : 0, ComputeLHS ? ndof : 0);
            LocalSystemVectorType rhs_local(ComputeRHS ? ndof : 0);
            Element::EquationIdVectorType eq_ids;

            for (std::size_t local_e = 0; local_e < count; ++local_e) {
                auto it_elem = elem_begin + static_cast<std::ptrdiff_t>(e_start + local_e);
                it_elem->EquationIdVector(eq_ids, r_pi);

                if (ComputeRHS) {
                    const double* p_res = a_res_buf.data() + local_e * ndof;
                    for (std::size_t i = 0; i < ndof; ++i) {
                        rhs_local[r_dof_map[i]] = -p_res[i];
                    }
                }
                if (ComputeLHS) {
                    const double* p_jac = a_jac_buf.data() + local_e * ndof * ndof;
                    for (std::size_t i = 0; i < ndof; ++i) {
                        const std::size_t ki = r_dof_map[i];
                        const double* p_row = p_jac + i * ndof;
                        for (std::size_t j = 0; j < ndof; ++j) {
                            const std::size_t kj = r_dof_map[j];
                            if (transpose_lhs) {
                                lhs_local(kj, ki) = p_row[j];
                            } else {
                                lhs_local(ki, kj) = p_row[j];
                            }
                        }
                    }
                }

                if (ComputeLHS && ComputeRHS) {
                    this->Assemble(*pA, *pb, lhs_local, rhs_local, eq_ids);
                } else if (ComputeLHS) {
                    this->AssembleLHS(*pA, lhs_local, eq_ids);
                } else if (ComputeRHS) {
                    this->AssembleRHS(*pb, rhs_local, eq_ids);
                }
            }
        });

        mLastBatchedElementsCount = n_elems;
    }

    void AssembleConditionsStandard(
        typename TSchemeType::Pointer pScheme,
        ModelPart& rModelPart,
        TSystemMatrixType* pA,
        TSystemVectorType* pb,
        bool ComputeLHS,
        bool ComputeRHS)
    {
        const int nconditions = static_cast<int>(rModelPart.Conditions().size());
        if (nconditions == 0) {
            return;
        }
        const ProcessInfo& r_pi = rModelPart.GetProcessInfo();
        auto cond_begin = rModelPart.ConditionsBegin();

        LocalSystemMatrixType lhs_cond(0, 0);
        LocalSystemVectorType rhs_cond(0);
        Element::EquationIdVectorType eq_ids;

        #pragma omp parallel for firstprivate(lhs_cond, rhs_cond, eq_ids) schedule(guided, 512)
        for (int i = 0; i < nconditions; ++i) {
            auto it_cond = cond_begin + i;
            if (!it_cond->IsActive()) {
                continue;
            }
            if (ComputeLHS && ComputeRHS) {
                pScheme->CalculateSystemContributions(*it_cond, lhs_cond, rhs_cond, eq_ids, r_pi);
                this->Assemble(*pA, *pb, lhs_cond, rhs_cond, eq_ids);
            } else if (ComputeLHS) {
                pScheme->CalculateLHSContribution(*it_cond, lhs_cond, eq_ids, r_pi);
                this->AssembleLHS(*pA, lhs_cond, eq_ids);
            } else if (ComputeRHS) {
                pScheme->CalculateRHSContribution(*it_cond, rhs_cond, eq_ids, r_pi);
                this->AssembleRHS(*pb, rhs_cond, eq_ids);
            }
        }
    }
};

} // namespace Kratos
