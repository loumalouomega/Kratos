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

namespace Kratos
{

/** Vector with a copy in the memory of the host and another one in the memory of the device (GPU).
 *
 * This is part of the experimental support for GPUs, see device_linear_algebra.h.
 *
 * The data is never copied implicitly. The class only keeps track of which one of the copies is up to date,
 * and using an outdated one is an error:
 *  - Modifying the data in the host (HostData) outdates the device, until CopyToDevice is called
 *  - Modifying the data in the device (functions of device_linear_algebra.h) outdates the host, until CopyToHost is called
 *
 * If the "device" is the host itself then there is a single copy of the data, but the same rules apply.
 * @tparam TDataType Currently only double is available
 */
template<class TDataType>
class KRATOS_API(KRATOS_CORE) DeviceVector
{
public:
    /// Kokkos data, only defined in device_linear_algebra.cpp
    struct Implementation;

    /// Vector of zeros, up to date in the host and in the device
    explicit DeviceVector(std::size_t Size);

    /// Copies the data to the host and to the device
    explicit DeviceVector(Kratos::span<const TDataType> Data);

    DeviceVector(DeviceVector&& rOther) noexcept;

    DeviceVector& operator=(DeviceVector&& rOther) noexcept;

    DeviceVector(const DeviceVector&) = delete;

    DeviceVector& operator=(const DeviceVector&) = delete;

    ~DeviceVector();

    std::size_t size() const;

    /// Access to modify the data in the host, outdates the device
    Kratos::span<TDataType> HostData();

    Kratos::span<const TDataType> HostData() const;

    void CopyToDevice();

    void CopyToHost();

    bool IsHostUpToDate() const;

    bool IsDeviceUpToDate() const;

    Implementation& GetImplementation() {return *mpImplementation;}

    const Implementation& GetImplementation() const {return *mpImplementation;}

private:
    std::unique_ptr<Implementation> mpImplementation;
};

} // namespace Kratos
