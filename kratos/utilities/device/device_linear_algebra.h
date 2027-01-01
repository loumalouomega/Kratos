//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

// System includes
#include <string>

// External includes

// Project includes
#include "includes/define.h"
#include "utilities/device/device_csr_matrix.h"
#include "utilities/device/device_vector.h"

/** Experimental support for GPUs, based on Kokkos. Available if Kratos is configured with KRATOS_ENABLE_DEVICE=ON.
 *
 * The functions run in the default execution space of Kokkos. This is the GPU only if Kokkos was compiled with
 * the corresponding support (CUDA, HIP or SYCL), otherwise it is the CPU. Use GetExecutionSpaceName() to check it.
 *
 * This only covers the solution of a linear system. The assembly is still done in the host: elements, conditions,
 * nodes and constitutive laws are accessed through pointers, use virtual functions, allocate memory, and throw exceptions.
 * For the same reasons block_for_each and IndexPartition never run in the GPU.
 *
 * In all the functions the input has to be up to date in the device, and the output is only updated in the device.
 */
namespace Kratos::DeviceLinearAlgebra
{

/// Name of the execution space of Kokkos used by these functions (e.g. "OpenMP", "Cuda"...)
KRATOS_API(KRATOS_CORE) std::string GetExecutionSpaceName();

/// rX = Factor * rX
KRATOS_API(KRATOS_CORE) void Scale(
    double Factor,
    DeviceVector<double>& rX);

/// rY = A * rX + rY
KRATOS_API(KRATOS_CORE) void Axpy(
    double A,
    const DeviceVector<double>& rX,
    DeviceVector<double>& rY);

/// rY = A * rX + B * rY
KRATOS_API(KRATOS_CORE) void Axpby(
    double A,
    const DeviceVector<double>& rX,
    double B,
    DeviceVector<double>& rY);

KRATOS_API(KRATOS_CORE) double Dot(
    const DeviceVector<double>& rX,
    const DeviceVector<double>& rY);

KRATOS_API(KRATOS_CORE) double Norm2(const DeviceVector<double>& rX);

/// rY = rA * rX
KRATOS_API(KRATOS_CORE) void SpMV(
    const DeviceCsrMatrix<double>& rA,
    const DeviceVector<double>& rX,
    DeviceVector<double>& rY);

struct SolverResult
{
    bool IsConverged = false;
    std::size_t NumIterations = 0;
    double RelativeResidual = 0.0;
};

/** Solves rA * rX = rB with the conjugate gradient method, without preconditioner. The matrix has to be symmetric positive definite.
 * @param rX The initial guess, and the solution
 * @param RelativeTolerance Of the norm of the residual with respect to the norm of rB
 */
KRATOS_API(KRATOS_CORE) SolverResult SolveConjugateGradient(
    const DeviceCsrMatrix<double>& rA,
    const DeviceVector<double>& rB,
    DeviceVector<double>& rX,
    double RelativeTolerance,
    std::size_t MaxIterations);

} // namespace Kratos::DeviceLinearAlgebra
