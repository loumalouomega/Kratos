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

#ifdef KRATOS_ENABLE_DEVICE

// System includes
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <vector>

// External includes

// Project includes
#include "testing/testing.h"
#include "containers/csr_matrix.h"
#include "includes/ublas_interface.h"
#include "utilities/device/device_linear_algebra.h"

/* NOTE: These tests run in the default execution space of Kokkos, i.e.
 * they only test the GPU if Kokkos was compiled for it (see GetExecutionSpaceName).
 */

namespace Kratos::Testing {

namespace {

std::vector<double> CreateVector(const std::size_t Size, const double Factor)
{
    std::vector<double> values(Size);
    for (std::size_t i = 0; i < Size; ++i) {
        values[i] = std::sin(Factor * (i + 1.0));
    }
    return values;
}

DeviceVector<double> CreateDeviceVector(const std::vector<double>& rValues)
{
    return DeviceVector<double>(Kratos::span<const double>(rValues.data(), rValues.size()));
}

/// Compares after copying the result to the host
void CheckValues(DeviceVector<double>& rVector, const std::vector<double>& rReference, const double Tolerance)
{
    rVector.CopyToHost();
    const auto values = static_cast<const DeviceVector<double>&>(rVector).HostData();
    KRATOS_EXPECT_EQ(values.size(), rReference.size());
    for (std::size_t i = 0; i < rReference.size(); ++i) {
        KRATOS_EXPECT_NEAR(values[i], rReference[i], Tolerance);
    }
}

/// Finite differences for the 2D Poisson problem with NumDivisions x NumDivisions unknowns
CsrMatrix<double, std::size_t> CreatePoissonMatrix(const std::size_t NumDivisions)
{
    CsrMatrix<double, std::size_t>::MatrixMapType entries;
    for (std::size_t i = 0; i < NumDivisions; ++i) {
        for (std::size_t j = 0; j < NumDivisions; ++j) {
            const std::size_t row = i * NumDivisions + j;
            entries[{row, row}] = 4.0;
            if (i > 0) entries[{row, row - NumDivisions}] = -1.0;
            if (i < NumDivisions - 1) entries[{row, row + NumDivisions}] = -1.0;
            if (j > 0) entries[{row, row - 1}] = -1.0;
            if (j < NumDivisions - 1) entries[{row, row + 1}] = -1.0;
        }
    }
    return CsrMatrix<double, std::size_t>(entries);
}

} // anonymous namespace

KRATOS_TEST_CASE_IN_SUITE(DeviceVectorCopies, KratosCoreFastSuite)
{
    DeviceVector<double> vector(10);
    KRATOS_EXPECT_EQ(vector.size(), 10u);
    KRATOS_EXPECT_TRUE(vector.IsHostUpToDate());
    KRATOS_EXPECT_TRUE(vector.IsDeviceUpToDate());
    CheckValues(vector, std::vector<double>(10, 0.0), 0.0);

    // modified in the host
    auto host_data = vector.HostData();
    std::iota(host_data.begin(), host_data.end(), 1.0);
    KRATOS_EXPECT_FALSE(vector.IsDeviceUpToDate());
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(DeviceLinearAlgebra::Scale(2.0, vector), "The data in the device is outdated, call CopyToDevice before using it");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(vector.CopyToHost(), "The data in the device is outdated, it cannot be copied to the host");
    vector.CopyToDevice();
    KRATOS_EXPECT_TRUE(vector.IsHostUpToDate());
    KRATOS_EXPECT_TRUE(vector.IsDeviceUpToDate());

    // modified in the device
    DeviceLinearAlgebra::Scale(2.0, vector);
    KRATOS_EXPECT_FALSE(vector.IsHostUpToDate());
    KRATOS_EXPECT_TRUE(vector.IsDeviceUpToDate());
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(vector.HostData(), "The data in the host is outdated, call CopyToHost before using it");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(vector.CopyToDevice(), "The data in the host is outdated, it cannot be copied to the device");
    CheckValues(vector, {2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0}, 0.0);
}

KRATOS_TEST_CASE_IN_SUITE(DeviceVectorOperations, KratosCoreFastSuite)
{
    for (const std::size_t size : {0, 1, 1000, 100000}) {
        const auto x = CreateVector(size, 0.7);
        const auto y = CreateVector(size, 1.3);
        const auto device_x = CreateDeviceVector(x);
        std::vector<double> reference(size);

        auto device_y = CreateDeviceVector(y);
        DeviceLinearAlgebra::Axpy(2.5, device_x, device_y);
        for (std::size_t i = 0; i < size; ++i) reference[i] = 2.5 * x[i] + y[i];
        CheckValues(device_y, reference, 1e-14);

        device_y = CreateDeviceVector(y);
        DeviceLinearAlgebra::Axpby(2.5, device_x, -0.5, device_y);
        for (std::size_t i = 0; i < size; ++i) reference[i] = 2.5 * x[i] - 0.5 * y[i];
        CheckValues(device_y, reference, 1e-14);

        // the absolute values are used to avoid cancellations
        std::vector<double> absolute_x(x);
        for (auto& r_value : absolute_x) r_value = std::abs(r_value);
        const auto device_absolute_x = CreateDeviceVector(absolute_x);
        const double dot = std::inner_product(absolute_x.begin(), absolute_x.end(), absolute_x.begin(), 0.0);
        KRATOS_EXPECT_NEAR(DeviceLinearAlgebra::Dot(device_absolute_x, device_absolute_x), dot, 1e-12 * dot);
        KRATOS_EXPECT_NEAR(DeviceLinearAlgebra::Norm2(device_x), std::sqrt(dot), 1e-12 * std::sqrt(dot));
    }

    DeviceVector<double> small_vector(2);
    const DeviceVector<double> large_vector(3);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(DeviceLinearAlgebra::Axpy(1.0, large_vector, small_vector), "Size mismatch: 3 != 2");
}

KRATOS_TEST_CASE_IN_SUITE(DeviceSpMV, KratosCoreFastSuite)
{
    const auto matrix = CreatePoissonMatrix(30);
    const auto x = CreateVector(matrix.size2(), 0.7);
    DeviceCsrMatrix<double> device_matrix(matrix);
    KRATOS_EXPECT_EQ(device_matrix.size1(), 900u);
    KRATOS_EXPECT_EQ(device_matrix.size2(), 900u);

    Vector host_x(matrix.size2());
    std::copy(x.begin(), x.end(), host_x.begin());
    Vector host_y = ZeroVector(matrix.size1());
    matrix.SpMV(host_x, host_y);
    std::vector<double> reference(host_y.begin(), host_y.end());

    DeviceVector<double> device_y(matrix.size1());
    DeviceLinearAlgebra::SpMV(device_matrix, CreateDeviceVector(x), device_y);
    CheckValues(device_y, reference, 1e-14);

    // update of the values
    for (auto& r_value : device_matrix.Values().HostData()) r_value *= 2.0;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(DeviceLinearAlgebra::SpMV(device_matrix, CreateDeviceVector(x), device_y), "The data in the device is outdated, call CopyToDevice before using it");
    device_matrix.Values().CopyToDevice();
    DeviceLinearAlgebra::SpMV(device_matrix, CreateDeviceVector(x), device_y);
    for (auto& r_value : reference) r_value *= 2.0;
    CheckValues(device_y, reference, 1e-14);
}

KRATOS_TEST_CASE_IN_SUITE(DeviceSpMVCompressedMatrix, KratosCoreFastSuite)
{
    // rectangular, with an empty row, and with more memory than needed
    CompressedMatrix matrix(3, 4, 10);
    matrix.push_back(0, 1, 2.0);
    matrix.push_back(0, 3, 3.0);
    matrix.push_back(2, 0, 4.0);
    matrix.complete_index1_data();

    DeviceVector<double> y(3);
    DeviceLinearAlgebra::SpMV(DeviceCsrMatrix<double>(matrix), CreateDeviceVector({1.0, 2.0, 3.0, 4.0}), y);
    CheckValues(y, {16.0, 0.0, 4.0}, 0.0);
}

KRATOS_TEST_CASE_IN_SUITE(DeviceConjugateGradient, KratosCoreFastSuite)
{
    const auto matrix = CreatePoissonMatrix(50);
    const DeviceCsrMatrix<double> device_matrix(matrix);
    const auto solution = CreateVector(matrix.size1(), 0.7);
    DeviceVector<double> b(matrix.size1());
    DeviceLinearAlgebra::SpMV(device_matrix, CreateDeviceVector(solution), b);

    DeviceVector<double> x(matrix.size1());
    const auto result = DeviceLinearAlgebra::SolveConjugateGradient(device_matrix, b, x, 1e-12, 1000);
    KRATOS_EXPECT_TRUE(result.IsConverged);
    KRATOS_EXPECT_LE(result.RelativeResidual, 1e-12);
    KRATOS_EXPECT_GT(result.NumIterations, 10u);
    KRATOS_EXPECT_LT(result.NumIterations, 500u);
    CheckValues(x, solution, 1e-9);

    // the solution is the initial guess
    KRATOS_EXPECT_EQ(DeviceLinearAlgebra::SolveConjugateGradient(device_matrix, b, x, 1e-10, 1000).NumIterations, 0u);

    // not enough iterations
    DeviceVector<double> not_converged_x(matrix.size1());
    const auto not_converged_result = DeviceLinearAlgebra::SolveConjugateGradient(device_matrix, b, not_converged_x, 1e-12, 5);
    KRATOS_EXPECT_FALSE(not_converged_result.IsConverged);
    KRATOS_EXPECT_EQ(not_converged_result.NumIterations, 5u);

    // the right hand side is zero
    const DeviceVector<double> zero(matrix.size1());
    KRATOS_EXPECT_TRUE(DeviceLinearAlgebra::SolveConjugateGradient(device_matrix, zero, not_converged_x, 1e-12, 1000).IsConverged);
    CheckValues(not_converged_x, std::vector<double>(matrix.size1(), 0.0), 1e-9);
}

} // namespace Kratos::Testing

#endif // KRATOS_ENABLE_DEVICE
