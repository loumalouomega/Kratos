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

#if defined(KRATOS_SMP_KOKKOS) || defined(KRATOS_ENABLE_DEVICE)

// System includes
#include <algorithm>

// External includes
#include <Kokkos_Core.hpp>

// Project includes
#include "utilities/parallel_backends/kokkos_initialization.h"

namespace Kratos::Internals
{

namespace
{

int num_requested_threads = 0;

/// Finalizes Kokkos at the end of the execution
struct KokkosFinalizer
{
    ~KokkosFinalizer()
    {
        if (!Kokkos::is_finalized()) {
            Kokkos::finalize();
        }
    }
};

} // anonymous namespace

void RequestKokkosThreads(const int NumThreads)
{
    num_requested_threads = std::max(num_requested_threads, NumThreads);
}

void InitializeKokkos()
{
    if (!Kokkos::is_initialized()) {
        Kokkos::InitializationSettings settings;
        if (num_requested_threads > 0) {
            settings.set_num_threads(num_requested_threads);
        }
        Kokkos::initialize(settings);
        // only finalized if it was initialized here
        static const KokkosFinalizer finalizer;
    }
}

} // namespace Kratos::Internals

#endif // defined(KRATOS_SMP_KOKKOS) || defined(KRATOS_ENABLE_DEVICE)
