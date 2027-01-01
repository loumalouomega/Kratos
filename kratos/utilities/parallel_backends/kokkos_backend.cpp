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

#ifdef KRATOS_SMP_KOKKOS

// System includes
#include <algorithm>

// External includes
#include <Kokkos_Core.hpp>

// Project includes
#include "input_output/logger.h"
#include "utilities/parallel_backends/threaded_backend.h"

/** Shared memory parallelization with the default host execution space of Kokkos. It never uses the GPU.
 *
 * Kokkos is initialized in the first parallel loop, unless it was done before by someone else. Its number of threads cannot
 * be changed afterwards, hence from then on it is the maximum number of threads.
 */
namespace Kratos::Internals::ParallelBackend
{

namespace
{

using ExecutionSpace = Kokkos::DefaultHostExecutionSpace;

/// Kokkos is initialized with the largest number of threads requested so far, which includes the default one of ParallelUtilities
int max_requested_threads = 1;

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

int SetMaxThreads(const int NumThreads)
{
    if (!Kokkos::is_initialized()) {
        max_requested_threads = std::max(max_requested_threads, NumThreads);
        return NumThreads;
    }

    const int concurrency = ExecutionSpace().concurrency();
    if (NumThreads > concurrency) {
        KRATOS_WARNING_ONCE("ParallelUtilities") << "Kokkos was already initialized with " << concurrency << " threads, the number of threads is limited to this value" << std::endl;
    }
    return std::min(NumThreads, concurrency);
}

void RunParticipants(
    const int NumParticipants,
    const ParticipantFunction Function)
{
    if (!Kokkos::is_initialized()) {
        Kokkos::initialize(Kokkos::InitializationSettings().set_num_threads(max_requested_threads));
        // only finalized if it was initialized here
        static const KokkosFinalizer finalizer;
    }

    const ExecutionSpace execution_space;
    Kokkos::parallel_for(
        "Kratos::ParallelUtilities",
        Kokkos::RangePolicy<ExecutionSpace, Kokkos::Schedule<Kokkos::Static>>(execution_space, 0, NumParticipants, Kokkos::ChunkSize(1)),
        [Function](const int Participant) {
            Function(Participant);
        });
    execution_space.fence();
}

} // namespace Kratos::Internals::ParallelBackend

#endif // KRATOS_SMP_KOKKOS
