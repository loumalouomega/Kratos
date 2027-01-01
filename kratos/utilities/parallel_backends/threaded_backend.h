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
#include <algorithm>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

// External includes

// Project includes
#include "includes/define.h"

#ifdef _OPENMP
    // The thread index would not be unique if both are used
    #error "Kratos was configured with a shared memory parallelization other than OpenMP, please remove the OpenMP flag of the compiler"
#endif

/** Common part of the backends that are not based on compiler support, see parallel_backend.h for the description of the functions.
 *
 * The chunks are statically distributed among "participants": with P participants, participant p runs the chunks p, p+P, p+2P...
 * Each participant is run by a single thread, and has its own thread local storage.
 *
 * Hence the backends only have to implement RunParticipants and SetMaxThreads, in a source file. This way the headers
 * of the underlying library are not included in the rest of the code. The cost is one indirect call per participant.
 *
 * Loops nested inside of another parallel loop are executed serially by the calling thread.
 */
namespace Kratos::Internals::ParallelBackend
{

/// Non-owning reference to a function taking the index of the participant
class ParticipantFunction
{
public:
    template<class TFunction, std::enable_if_t<!std::is_same_v<std::remove_cv_t<TFunction>, ParticipantFunction>, bool> = true>
    explicit ParticipantFunction(TFunction& rFunction)
        : mpFunction(std::addressof(rFunction)),
          mpCall([](void* pFunction, const int Participant) {(*static_cast<TFunction*>(pFunction))(Participant);})
    {
    }

    void operator()(const int Participant) const
    {
        mpCall(mpFunction, Participant);
    }

private:
    void* mpFunction;
    void (*mpCall)(void*, int);
};

/** Implemented by each backend. Calls Function(p) exactly once for every p in [0, NumParticipants), and returns when all the calls finished.
 * NumParticipants is larger than one and at most GetMaxThreads(), and Function does not throw.
 * It is never called from within a participant nor concurrently.
 */
void RunParticipants(int NumParticipants, ParticipantFunction Function);

/// Implemented by each backend. Called by ParallelUtilities when the number of threads changes
void SetMaxThreads(int NumThreads);

KRATOS_API(KRATOS_CORE) int GetMaxThreads();

KRATOS_API(KRATOS_CORE) int GetNumProcs();

KRATOS_API(KRATOS_CORE) bool InParallelRegion();

KRATOS_API(KRATOS_CORE) int GetThreadIndex();

/** Runs all the participants concurrently, and returns when all of them finished.
 * They run in the calling thread if the backend is being used by an unrelated thread (i.e. not created by it).
 * If some of them throw, one of the exceptions is rethrown in the calling thread.
 */
KRATOS_API(KRATOS_CORE) void ExecuteParticipants(int NumParticipants, ParticipantFunction Function);

template<class TChunkFunction>
inline void ExecuteChunks(
    const int NumChunks,
    TChunkFunction&& rChunkFunction)
{
    const int num_participants = InParallelRegion() ? 1 : std::min(NumChunks, GetMaxThreads());

    auto participant_function = [&](const int Participant) {
        for (int i=Participant; i<NumChunks; i+=num_participants) {
            rChunkFunction(i);
        }
    };

    if (num_participants == 1) {
        participant_function(0);
    } else {
        ExecuteParticipants(num_participants, ParticipantFunction(participant_function));
    }
}

template<class TThreadLocalStorage, class TChunkFunction>
inline void ExecuteChunks(
    const int NumChunks,
    const TThreadLocalStorage& rThreadLocalStoragePrototype,
    TChunkFunction&& rChunkFunction)
{
    const int num_participants = InParallelRegion() ? 1 : std::min(NumChunks, GetMaxThreads());

    auto participant_function = [&](const int Participant) {
        // copy the prototype to create the thread local storage
        TThreadLocalStorage thread_local_storage(rThreadLocalStoragePrototype);

        for (int i=Participant; i<NumChunks; i+=num_participants) {
            rChunkFunction(i, thread_local_storage);
        }
    };

    if (num_participants == 1) {
        participant_function(0);
    } else {
        ExecuteParticipants(num_participants, ParticipantFunction(participant_function));
    }
}

/// Combines the chunks in order in the calling thread. Hence the result is reproducible, and the reducers do not have to be thread safe
template<class TReducer>
class ChunkReducer
{
public:
    explicit ChunkReducer(const int NumChunks) : mLocalReducers(NumChunks) {}

    void Reduce(const int Chunk, TReducer& rLocalReducer)
    {
        mLocalReducers[Chunk] = std::move(rLocalReducer);
    }

    typename TReducer::return_type GetValue()
    {
        TReducer global_reducer;
        for (auto& r_local_reducer : mLocalReducers) {
            global_reducer.ThreadSafeReduce(r_local_reducer);
        }
        return global_reducer.GetValue();
    }

private:
    std::vector<TReducer> mLocalReducers;
};

} // namespace Kratos::Internals::ParallelBackend
