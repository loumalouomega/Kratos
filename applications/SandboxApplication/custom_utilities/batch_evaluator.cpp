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
#include <cstring>
#include <vector>

// Project includes
#include "utilities/parallel_utilities.h"

// Application includes
#include "custom_utilities/batch_evaluator.h"

namespace Kratos {

namespace {

std::size_t EvaluateChunksImpl(
    const ModelPart& rModelPart,
    const SandboxKernelBundle& rBundle,
    SandboxBatchTabulateTensorFloat64 pBatchResidualFn,
    SandboxBatchTabulateTensorFloat64 pBatchJacobianFn,
    std::vector<double>& rLhsBatch,
    std::vector<double>& rRhsBatch,
    std::size_t ChunkSize)
{
    KRATOS_TRY

    const std::size_t n_elems = rModelPart.NumberOfElements();
    const std::size_t ndof = rBundle.num_dofs;
    const std::size_t nnodes = rBundle.num_nodes;
    const std::size_t chunk = std::max<std::size_t>(1, ChunkSize);

    rLhsBatch.assign(n_elems * ndof * ndof, 0.0);
    rRhsBatch.assign(n_elems * ndof, 0.0);
    if (n_elems == 0) {
        return 0;
    }

    const auto& r_pi = rModelPart.GetProcessInfo();
    const auto elem_begin = rModelPart.ElementsBegin();
    const std::size_t n_chunks = (n_elems + chunk - 1) / chunk;

    const std::size_t w_res_stride = rBundle.cell_residual_inputs.num_w;
    const std::size_t c_res_stride = rBundle.cell_residual_inputs.num_c;
    const std::size_t w_jac_stride = rBundle.cell_jacobian_inputs.num_w;
    const std::size_t c_jac_stride = rBundle.cell_jacobian_inputs.num_c;
    const std::size_t coord_stride = nnodes * 3;
    const auto& dof_map = rBundle.ufc_to_kratos_dof;

    IndexPartition<std::size_t>(n_chunks).for_each([&](std::size_t chunk_idx) {
        const std::size_t e_start = chunk_idx * chunk;
        const std::size_t count = std::min(chunk, n_elems - e_start);

        // Thread-local contiguous chunk buffers (allocated once per chunk, zero per-element allocs)
        std::vector<double> coords_buf(count * coord_stride, 0.0);
        std::vector<double> w_res_buf(count * std::max<std::size_t>(1, w_res_stride), 0.0);
        std::vector<double> c_res_buf(count * std::max<std::size_t>(1, c_res_stride), 0.0);
        std::vector<double> w_jac_buf(count * std::max<std::size_t>(1, w_jac_stride), 0.0);
        std::vector<double> c_jac_buf(count * std::max<std::size_t>(1, c_jac_stride), 0.0);
        std::vector<double> a_res_buf(count * ndof, 0.0);
        std::vector<double> a_jac_buf(count * ndof * ndof, 0.0);

        // 1. Pack chunk inputs contiguously
        for (std::size_t local_e = 0; local_e < count; ++local_e) {
            const auto& r_elem = *(elem_begin + static_cast<std::ptrdiff_t>(e_start + local_e));
            const auto& r_geom = r_elem.GetGeometry();
            const auto& r_props = r_elem.GetProperties();

            rBundle.PackCoordinates(r_geom, coords_buf.data() + local_e * coord_stride);
            if (w_res_stride > 0) {
                SandboxKernelBundle::PackCoefficients(
                    r_geom, rBundle.cell_residual_inputs, w_res_buf.data() + local_e * w_res_stride);
            }
            if (c_res_stride > 0) {
                SandboxKernelBundle::PackConstants(
                    r_props, r_pi, rBundle.cell_residual_inputs, c_res_buf.data() + local_e * c_res_stride);
            }
            if (w_jac_stride > 0) {
                SandboxKernelBundle::PackCoefficients(
                    r_geom, rBundle.cell_jacobian_inputs, w_jac_buf.data() + local_e * w_jac_stride);
            }
            if (c_jac_stride > 0) {
                SandboxKernelBundle::PackConstants(
                    r_props, r_pi, rBundle.cell_jacobian_inputs, c_jac_buf.data() + local_e * c_jac_stride);
            }
        }

        // 2. Evaluate kernels over contiguous chunk
        if (pBatchResidualFn != nullptr) {
            pBatchResidualFn(
                count,
                a_res_buf.data(),
                w_res_buf.data(),
                c_res_buf.data(),
                coords_buf.data(),
                nullptr);
        } else if (rBundle.cell_residual_fn != nullptr) {
            for (std::size_t local_e = 0; local_e < count; ++local_e) {
                rBundle.cell_residual_fn(
                    a_res_buf.data() + local_e * ndof,
                    w_res_stride > 0 ? w_res_buf.data() + local_e * w_res_stride : nullptr,
                    c_res_stride > 0 ? c_res_buf.data() + local_e * c_res_stride : nullptr,
                    coords_buf.data() + local_e * coord_stride,
                    nullptr,
                    nullptr,
                    nullptr);
            }
        }

        if (pBatchJacobianFn != nullptr) {
            pBatchJacobianFn(
                count,
                a_jac_buf.data(),
                w_jac_buf.data(),
                c_jac_buf.data(),
                coords_buf.data(),
                nullptr);
        } else if (rBundle.cell_jacobian_fn != nullptr) {
            for (std::size_t local_e = 0; local_e < count; ++local_e) {
                rBundle.cell_jacobian_fn(
                    a_jac_buf.data() + local_e * ndof * ndof,
                    w_jac_stride > 0 ? w_jac_buf.data() + local_e * w_jac_stride : nullptr,
                    c_jac_stride > 0 ? c_jac_buf.data() + local_e * c_jac_stride : nullptr,
                    coords_buf.data() + local_e * coord_stride,
                    nullptr,
                    nullptr,
                    nullptr);
            }
        }

        // 3. Scatter UFCx -> Kratos DOF ordering (RHS = -F, LHS = +J)
        for (std::size_t local_e = 0; local_e < count; ++local_e) {
            const std::size_t global_e = e_start + local_e;
            double* p_rhs_out = rRhsBatch.data() + global_e * ndof;
            double* p_lhs_out = rLhsBatch.data() + global_e * ndof * ndof;
            const double* p_res_in = a_res_buf.data() + local_e * ndof;
            const double* p_jac_in = a_jac_buf.data() + local_e * ndof * ndof;

            for (std::size_t i = 0; i < ndof; ++i) {
                const std::size_t ki = static_cast<std::size_t>(dof_map[i]);
                p_rhs_out[ki] = -p_res_in[i];
                for (std::size_t j = 0; j < ndof; ++j) {
                    const std::size_t kj = static_cast<std::size_t>(dof_map[j]);
                    p_lhs_out[ki * ndof + kj] = p_jac_in[i * ndof + j];
                }
            }
        }
    });

    return n_elems;

    KRATOS_CATCH("")
}

} // namespace

std::size_t SandboxBatchEvaluator::EvaluateCellBatch(
    const ModelPart& rModelPart,
    const SandboxKernelBundle& rBundle,
    std::vector<double>& rLhsBatch,
    std::vector<double>& rRhsBatch,
    std::size_t ChunkSize)
{
    return EvaluateChunksImpl(
        rModelPart, rBundle,
        rBundle.cell_batch_residual_fn,
        rBundle.cell_batch_jacobian_fn,
        rLhsBatch, rRhsBatch, ChunkSize);
}

std::size_t SandboxBatchEvaluator::EvaluateWithBatchKernel(
    const ModelPart& rModelPart,
    const SandboxKernelBundle& rBundle,
    SandboxBatchTabulateTensorFloat64 pBatchResidualFn,
    SandboxBatchTabulateTensorFloat64 pBatchJacobianFn,
    std::vector<double>& rLhsBatch,
    std::vector<double>& rRhsBatch,
    std::size_t ChunkSize)
{
    return EvaluateChunksImpl(
        rModelPart, rBundle, pBatchResidualFn, pBatchJacobianFn, rLhsBatch, rRhsBatch, ChunkSize);
}

} // namespace Kratos
