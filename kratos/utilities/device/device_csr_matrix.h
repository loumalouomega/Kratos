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
#include <cstddef>
#include <memory>

// External includes
#include "span/span.hpp"

// Project includes
#include "includes/define.h"
#include "utilities/device/device_vector.h"

namespace Kratos
{

/** Sparse matrix in CSR format, in the host and in the device (GPU).
 *
 * This is part of the experimental support for GPUs, see device_linear_algebra.h.
 *
 * The matrix is assembled in the host, and then copied. The sparsity pattern is constant, but the values
 * can be updated with Values().HostData() and Values().CopyToDevice(). See DeviceVector for the rules.
 * @tparam TDataType Currently only double is available
 * @tparam TIndexType Currently only std::size_t is available
 */
template<class TDataType, class TIndexType = std::size_t>
class KRATOS_API(KRATOS_CORE) DeviceCsrMatrix
{
public:
    /// Kokkos data of the sparsity pattern, only defined in device_linear_algebra.cpp
    struct Implementation;

    /// Copies the arrays of the CSR format. rRowPointers has as many items as rows + 1
    DeviceCsrMatrix(
        Kratos::span<const TIndexType> RowPointers,
        Kratos::span<const TIndexType> Columns,
        Kratos::span<const TDataType> Values,
        std::size_t NumColumns);

    /// Copies a CsrMatrix or a CompressedMatrix
    template<class TMatrixType>
    explicit DeviceCsrMatrix(const TMatrixType& rMatrix)
        : DeviceCsrMatrix(
            Kratos::span<const TIndexType>(rMatrix.index1_data().begin(), rMatrix.size1() + 1),
            Kratos::span<const TIndexType>(rMatrix.index2_data().begin(), rMatrix.index1_data()[rMatrix.size1()]),
            Kratos::span<const TDataType>(rMatrix.value_data().begin(), rMatrix.index1_data()[rMatrix.size1()]),
            rMatrix.size2())
    {
    }

    DeviceCsrMatrix(DeviceCsrMatrix&& rOther) noexcept;

    DeviceCsrMatrix& operator=(DeviceCsrMatrix&& rOther) noexcept;

    DeviceCsrMatrix(const DeviceCsrMatrix&) = delete;

    DeviceCsrMatrix& operator=(const DeviceCsrMatrix&) = delete;

    ~DeviceCsrMatrix();

    std::size_t size1() const;

    std::size_t size2() const;

    DeviceVector<TDataType>& Values() {return mValues;}

    const DeviceVector<TDataType>& Values() const {return mValues;}

    const Implementation& GetImplementation() const {return *mpImplementation;}

private:
    std::unique_ptr<Implementation> mpImplementation;

    DeviceVector<TDataType> mValues;
};

} // namespace Kratos
