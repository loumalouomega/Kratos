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

#ifdef KRATOS_SMP_TBB

// System includes
#include <memory>

// External includes
#include <tbb/blocked_range.h>
#include <tbb/global_control.h>
#include <tbb/parallel_for.h>
#include <tbb/task_arena.h>

// Project includes
#include "utilities/parallel_backends/threaded_backend.h"

/// Shared memory parallelization with oneAPI Threading Building Blocks (oneTBB)
namespace Kratos::Internals::ParallelBackend
{

namespace
{

/// Limits the number of threads of TBB, also if it is used by other libraries
std::unique_ptr<tbb::global_control> p_global_control;

/// The default arena has one slot per processor. If not all of them have a thread then the static_partitioner does not use all the threads
std::unique_ptr<tbb::task_arena> p_task_arena;

} // anonymous namespace

int SetMaxThreads(const int NumThreads)
{
    // the limit is the smallest one of the existing objects, hence the previous one has to be destroyed first
    p_global_control.reset();
    p_global_control = std::make_unique<tbb::global_control>(tbb::global_control::max_allowed_parallelism, NumThreads);
    p_task_arena = std::make_unique<tbb::task_arena>(NumThreads);
    return NumThreads;
}

void RunParticipants(
    const int NumParticipants,
    const ParticipantFunction Function)
{
    p_task_arena->execute([NumParticipants, Function]() {
        tbb::parallel_for(
            tbb::blocked_range<int>(0, NumParticipants, 1),
            [Function](const tbb::blocked_range<int>& rRange) {
                for (int i=rRange.begin(); i<rRange.end(); ++i) {
                    Function(i);
                }
            },
            tbb::static_partitioner());
    });
}

} // namespace Kratos::Internals::ParallelBackend

#endif // KRATOS_SMP_TBB
