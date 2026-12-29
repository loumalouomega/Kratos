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
#include <vector>

// Project includes
#include "includes/model_part.h"

// Application includes
#include "custom_utilities/kernel_bundle.h"

namespace Kratos {

/**
 * @brief Chunked / SIMD-friendly batch evaluator for homogeneous SandboxElement sets.
 *
 * Packs contiguous coordinate, coefficient, and constant buffers for chunks of
 * elements (default chunk size 64) and evaluates elemental LHS (Jacobian) and
 * RHS (-Residual) tensors in parallel with OpenMP and zero per-element heap
 * allocations.
 */
class KRATOS_API(SANDBOX_APPLICATION) SandboxBatchEvaluator {
public:
    /**
     * @brief Evaluate LHS and RHS for all elements in rModelPart sharing rBundle.
     *
     * @param rModelPart   ModelPart containing the elements.
     * @param rBundle      Registered kernel bundle describing the formulation.
     * @param rLhsBatch    Output flat array of size num_elems * ndof * ndof (row-major per elem).
     * @param rRhsBatch    Output flat array of size num_elems * ndof (Kratos sign: -F).
     * @param ChunkSize    Number of elements packed per contiguous SIMD/cache chunk.
     * @return Number of elements evaluated.
     */
    static std::size_t EvaluateCellBatch(
        const ModelPart& rModelPart,
        const SandboxKernelBundle& rBundle,
        std::vector<double>& rLhsBatch,
        std::vector<double>& rRhsBatch,
        std::size_t ChunkSize = 64);

    /**
     * @brief Evaluate LHS and RHS using an explicit batched C kernel function pointer.
     */
    static std::size_t EvaluateWithBatchKernel(
        const ModelPart& rModelPart,
        const SandboxKernelBundle& rBundle,
        SandboxBatchTabulateTensorFloat64 pBatchResidualFn,
        SandboxBatchTabulateTensorFloat64 pBatchJacobianFn,
        std::vector<double>& rLhsBatch,
        std::vector<double>& rRhsBatch,
        std::size_t ChunkSize = 64);
};

} // namespace Kratos
