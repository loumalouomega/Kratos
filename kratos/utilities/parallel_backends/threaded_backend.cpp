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

#if !defined(KRATOS_SMP_OPENMP) && !defined(KRATOS_SMP_NONE)

// System includes
#include <algorithm>
#include <exception>
#include <mutex>
#include <thread>

// External includes

// Project includes
#include "input_output/logger.h"
#include "utilities/parallel_utilities.h"

namespace Kratos::Internals::ParallelBackend
{

namespace
{

thread_local bool in_parallel_region = false;

thread_local int thread_index = 0;

/** Marks the calling thread as running a participant. The previous state is restored at the end, because while a thread waits
 * it can run other participants, if the function uses the library of the backend directly (e.g. std::execution::par with TBB)
 */
class ParallelRegionScope
{
public:
    explicit ParallelRegionScope(const int Participant)
        : mPreviousInParallelRegion(in_parallel_region),
          mPreviousThreadIndex(thread_index)
    {
        in_parallel_region = true;
        thread_index = Participant;
    }

    ~ParallelRegionScope()
    {
        in_parallel_region = mPreviousInParallelRegion;
        thread_index = mPreviousThreadIndex;
    }

    ParallelRegionScope(const ParallelRegionScope&) = delete;
    ParallelRegionScope& operator=(const ParallelRegionScope&) = delete;

private:
    const bool mPreviousInParallelRegion;
    const int mPreviousThreadIndex;
};

} // anonymous namespace

int GetMaxThreads()
{
    return ParallelUtilities::GetNumThreads();
}

int GetNumProcs()
{
    // NOTE: std::thread::hardware_concurrency() can return 0 in some systems!
    const int num_procs = std::thread::hardware_concurrency();

    KRATOS_WARNING_IF("ParallelUtilities", num_procs == 0) << "The number of processors cannot be determined correctly on this machine. Please check your setup carefully!" << std::endl;

    return std::max(1, num_procs);
}

bool InParallelRegion()
{
    return in_parallel_region;
}

int GetThreadIndex()
{
    return thread_index;
}

void ExecuteParticipants(
    const int NumParticipants,
    const ParticipantFunction Function)
{
    const ParallelRegionScope calling_thread_scope(0); // also while it waits for the other threads

    std::mutex exception_mutex;
    std::exception_ptr p_exception = nullptr;

    // the exceptions must not escape from the threads of the backend
    auto safe_function = [&](const int Participant) {
        const ParallelRegionScope parallel_region_scope(Participant);
        try {
            Function(Participant);
        } catch (...) {
            const std::lock_guard<std::mutex> scope_lock(exception_mutex);
            p_exception = std::current_exception();
        }
    };

    static std::mutex backend_mutex;
    if (const std::unique_lock<std::mutex> backend_lock(backend_mutex, std::try_to_lock); backend_lock.owns_lock()) {
        RunParticipants(NumParticipants, ParticipantFunction(safe_function));
    } else {
        for (int i=0; i<NumParticipants; ++i) {
            safe_function(i);
        }
    }

    if (p_exception) {
        std::rethrow_exception(p_exception);
    }
}

} // namespace Kratos::Internals::ParallelBackend

#endif // !defined(KRATOS_SMP_OPENMP) && !defined(KRATOS_SMP_NONE)
