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
#include <cmath>
#include <string>
#include <utility>

// External includes
#include <Kokkos_Core.hpp>

// Project includes
#include "includes/exception.h"
#include "utilities/device/device_linear_algebra.h"
#include "utilities/parallel_backends/kokkos_initialization.h"

/* Only this file depends on Kokkos. NOTE: "parallel_utilities.h" cannot be included here, as
 * the flags used to compile with Kokkos can be different to the ones used in the rest of the code.
 */
namespace Kratos
{

namespace
{

using ExecutionSpace = Kokkos::DefaultExecutionSpace;

using RangePolicy = Kokkos::RangePolicy<ExecutionSpace, Kokkos::IndexType<std::size_t>>;

template<class TDataType>
using DeviceView = Kokkos::View<TDataType*, ExecutionSpace>;

/// Creates a view after initializing Kokkos
template<class TDataType>
DeviceView<TDataType> CreateDeviceView(const std::size_t Size)
{
    Internals::InitializeKokkos();
    return DeviceView<TDataType>("Kratos", Size);
}

/// Copies host data, without keeping a mirror in the host
template<class TDataType>
DeviceView<TDataType> CreateDeviceView(const Kratos::span<const TDataType> Data)
{
    auto device_view = CreateDeviceView<TDataType>(Data.size());
    Kokkos::deep_copy(device_view, Kokkos::View<const TDataType*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(Data.data(), Data.size()));
    return device_view;
}

} // anonymous namespace

/***********************************************************************************/
/* DeviceVector */
/***********************************************************************************/

template<class TDataType>
struct DeviceVector<TDataType>::Implementation
{
    DeviceView<TDataType> Device;
    typename DeviceView<TDataType>::host_mirror_type Host; // the same as Device if it is accessible from the host
    bool IsHostUpToDate = true;
    bool IsDeviceUpToDate = true;

    explicit Implementation(DeviceView<TDataType> rDevice)
        : Device(rDevice), Host(Kokkos::create_mirror_view_and_copy(typename DeviceView<TDataType>::host_mirror_type::memory_space(), rDevice))
    {
    }
};

template<class TDataType>
DeviceVector<TDataType>::DeviceVector(const std::size_t Size)
    : mpImplementation(std::make_unique<Implementation>(CreateDeviceView<TDataType>(Size)))
{
}

template<class TDataType>
DeviceVector<TDataType>::DeviceVector(const Kratos::span<const TDataType> Data)
    : mpImplementation(std::make_unique<Implementation>(CreateDeviceView<TDataType>(Data)))
{
}

template<class TDataType>
DeviceVector<TDataType>::DeviceVector(DeviceVector&& rOther) noexcept = default;

template<class TDataType>
DeviceVector<TDataType>& DeviceVector<TDataType>::operator=(DeviceVector&& rOther) noexcept = default;

template<class TDataType>
DeviceVector<TDataType>::~DeviceVector() = default;

template<class TDataType>
std::size_t DeviceVector<TDataType>::size() const
{
    return mpImplementation->Device.extent(0);
}

template<class TDataType>
Kratos::span<TDataType> DeviceVector<TDataType>::HostData()
{
    KRATOS_ERROR_IF_NOT(IsHostUpToDate()) << "The data in the host is outdated, call CopyToHost before using it" << std::endl;
    mpImplementation->IsDeviceUpToDate = false;
    return Kratos::span<TDataType>(mpImplementation->Host.data(), size());
}

template<class TDataType>
Kratos::span<const TDataType> DeviceVector<TDataType>::HostData() const
{
    KRATOS_ERROR_IF_NOT(IsHostUpToDate()) << "The data in the host is outdated, call CopyToHost before using it" << std::endl;
    return Kratos::span<const TDataType>(mpImplementation->Host.data(), size());
}

template<class TDataType>
void DeviceVector<TDataType>::CopyToDevice()
{
    KRATOS_ERROR_IF_NOT(IsHostUpToDate()) << "The data in the host is outdated, it cannot be copied to the device" << std::endl;
    Kokkos::deep_copy(mpImplementation->Device, mpImplementation->Host);
    mpImplementation->IsDeviceUpToDate = true;
}

template<class TDataType>
void DeviceVector<TDataType>::CopyToHost()
{
    KRATOS_ERROR_IF_NOT(IsDeviceUpToDate()) << "The data in the device is outdated, it cannot be copied to the host" << std::endl;
    Kokkos::deep_copy(mpImplementation->Host, mpImplementation->Device);
    mpImplementation->IsHostUpToDate = true;
}

template<class TDataType>
bool DeviceVector<TDataType>::IsHostUpToDate() const
{
    return mpImplementation->IsHostUpToDate;
}

template<class TDataType>
bool DeviceVector<TDataType>::IsDeviceUpToDate() const
{
    return mpImplementation->IsDeviceUpToDate;
}

template class DeviceVector<double>;

/***********************************************************************************/
/* DeviceCsrMatrix */
/***********************************************************************************/

template<class TDataType, class TIndexType>
struct DeviceCsrMatrix<TDataType, TIndexType>::Implementation
{
    DeviceView<TIndexType> RowPointers;
    DeviceView<TIndexType> Columns;
    std::size_t NumColumns;
};

template<class TDataType, class TIndexType>
DeviceCsrMatrix<TDataType, TIndexType>::DeviceCsrMatrix(
    const Kratos::span<const TIndexType> RowPointers,
    const Kratos::span<const TIndexType> Columns,
    const Kratos::span<const TDataType> Values,
    const std::size_t NumColumns)
    : mpImplementation(new Implementation{CreateDeviceView<TIndexType>(RowPointers), CreateDeviceView<TIndexType>(Columns), NumColumns}),
      mValues(Values)
{
    KRATOS_ERROR_IF(RowPointers.size() == 0) << "The row pointers need to have as many items as rows + 1" << std::endl;
    KRATOS_ERROR_IF_NOT(Columns.size() == RowPointers[RowPointers.size() - 1] && Values.size() == Columns.size()) << "The sizes of the arrays of the matrix are not consistent" << std::endl;
}

template<class TDataType, class TIndexType>
DeviceCsrMatrix<TDataType, TIndexType>::DeviceCsrMatrix(DeviceCsrMatrix&& rOther) noexcept = default;

template<class TDataType, class TIndexType>
DeviceCsrMatrix<TDataType, TIndexType>& DeviceCsrMatrix<TDataType, TIndexType>::operator=(DeviceCsrMatrix&& rOther) noexcept = default;

template<class TDataType, class TIndexType>
DeviceCsrMatrix<TDataType, TIndexType>::~DeviceCsrMatrix() = default;

template<class TDataType, class TIndexType>
std::size_t DeviceCsrMatrix<TDataType, TIndexType>::size1() const
{
    return mpImplementation->RowPointers.extent(0) - 1;
}

template<class TDataType, class TIndexType>
std::size_t DeviceCsrMatrix<TDataType, TIndexType>::size2() const
{
    return mpImplementation->NumColumns;
}

template class DeviceCsrMatrix<double, std::size_t>;

/***********************************************************************************/
/* DeviceLinearAlgebra */
/***********************************************************************************/

namespace DeviceLinearAlgebra
{

namespace
{

/// View to read the data in the device
DeviceView<const double> Input(const DeviceVector<double>& rVector)
{
    KRATOS_ERROR_IF_NOT(rVector.IsDeviceUpToDate()) << "The data in the device is outdated, call CopyToDevice before using it" << std::endl;
    return rVector.GetImplementation().Device;
}

/// View to modify the data in the device, outdates the host
DeviceView<double> Output(DeviceVector<double>& rVector)
{
    rVector.GetImplementation().IsHostUpToDate = false;
    rVector.GetImplementation().IsDeviceUpToDate = true;
    return rVector.GetImplementation().Device;
}

/// As Output, if the current values are also used
DeviceView<double> InputOutput(DeviceVector<double>& rVector)
{
    Input(rVector);
    return Output(rVector);
}

void CheckSize(const std::size_t Size, const std::size_t ExpectedSize)
{
    KRATOS_ERROR_IF_NOT(Size == ExpectedSize) << "Size mismatch: " << Size << " != " << ExpectedSize << std::endl;
}

} // anonymous namespace

std::string GetExecutionSpaceName()
{
    return ExecutionSpace::name();
}

void Scale(
    const double Factor,
    DeviceVector<double>& rX)
{
    const auto x = InputOutput(rX);
    Kokkos::parallel_for("Kratos::Scale", RangePolicy(0, rX.size()), KOKKOS_LAMBDA(const std::size_t i) {
        x(i) *= Factor;
    });
}

void Axpy(
    const double A,
    const DeviceVector<double>& rX,
    DeviceVector<double>& rY)
{
    CheckSize(rX.size(), rY.size());
    const auto x = Input(rX);
    const auto y = InputOutput(rY);
    Kokkos::parallel_for("Kratos::Axpy", RangePolicy(0, rX.size()), KOKKOS_LAMBDA(const std::size_t i) {
        y(i) += A * x(i);
    });
}

void Axpby(
    const double A,
    const DeviceVector<double>& rX,
    const double B,
    DeviceVector<double>& rY)
{
    CheckSize(rX.size(), rY.size());
    const auto x = Input(rX);
    const auto y = InputOutput(rY);
    Kokkos::parallel_for("Kratos::Axpby", RangePolicy(0, rX.size()), KOKKOS_LAMBDA(const std::size_t i) {
        y(i) = A * x(i) + B * y(i);
    });
}

double Dot(
    const DeviceVector<double>& rX,
    const DeviceVector<double>& rY)
{
    CheckSize(rX.size(), rY.size());
    const auto x = Input(rX);
    const auto y = Input(rY);
    double result = 0.0;
    Kokkos::parallel_reduce("Kratos::Dot", RangePolicy(0, rX.size()), KOKKOS_LAMBDA(const std::size_t i, double& rSum) {
        rSum += x(i) * y(i);
    }, result);
    return result;
}

double Norm2(const DeviceVector<double>& rX)
{
    return std::sqrt(Dot(rX, rX));
}

void SpMV(
    const DeviceCsrMatrix<double>& rA,
    const DeviceVector<double>& rX,
    DeviceVector<double>& rY)
{
    CheckSize(rX.size(), rA.size2());
    CheckSize(rY.size(), rA.size1());
    KRATOS_ERROR_IF(&rX == &rY) << "The input and the output of SpMV have to be different vectors" << std::endl;
    const DeviceView<const std::size_t> row_pointers = rA.GetImplementation().RowPointers;
    const DeviceView<const std::size_t> columns = rA.GetImplementation().Columns;
    const auto values = Input(rA.Values());
    const auto x = Input(rX);
    const auto y = Output(rY);
    Kokkos::parallel_for("Kratos::SpMV", RangePolicy(0, rA.size1()), KOKKOS_LAMBDA(const std::size_t i) {
        double sum = 0.0;
        for (std::size_t j = row_pointers(i); j < row_pointers(i + 1); ++j) {
            sum += values(j) * x(columns(j));
        }
        y(i) = sum;
    });
}

SolverResult SolveConjugateGradient(
    const DeviceCsrMatrix<double>& rA,
    const DeviceVector<double>& rB,
    DeviceVector<double>& rX,
    const double RelativeTolerance,
    const std::size_t MaxIterations)
{
    const std::size_t size = rB.size();
    DeviceVector<double> residual(size);
    DeviceVector<double> direction(size);
    DeviceVector<double> a_direction(size);

    // the residual is zero if rB is zero, hence it must not be divided by its norm
    const double norm_b = Norm2(rB);
    const double reference_norm = norm_b > 0.0 ? norm_b : 1.0;

    // r = b - A x
    SpMV(rA, rX, residual);
    Axpby(1.0, rB, -1.0, residual);
    Axpy(1.0, residual, direction);
    double rho = Dot(residual, residual);

    SolverResult result;
    result.RelativeResidual = std::sqrt(rho) / reference_norm;
    while (result.RelativeResidual > RelativeTolerance && result.NumIterations < MaxIterations) {
        SpMV(rA, direction, a_direction);
        const double alpha = rho / Dot(direction, a_direction);
        Axpy(alpha, direction, rX);
        Axpy(-alpha, a_direction, residual);

        const double old_rho = rho;
        rho = Dot(residual, residual);
        Axpby(1.0, residual, rho / old_rho, direction);

        ++result.NumIterations;
        result.RelativeResidual = std::sqrt(rho) / reference_norm;
    }

    result.IsConverged = result.RelativeResidual <= RelativeTolerance;
    return result;
}

} // namespace DeviceLinearAlgebra

} // namespace Kratos

#endif // KRATOS_ENABLE_DEVICE
