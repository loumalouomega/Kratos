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

// External includes
#include <omp.h>

// Project includes

/// Shared memory parallelization with OpenMP. See parallel_backend.h for the description of the functions
namespace Kratos::Internals::ParallelBackend
{

inline int GetMaxThreads()
{
    return omp_get_max_threads();
}

inline int SetMaxThreads(const int NumThreads)
{
    omp_set_num_threads(NumThreads);
    return NumThreads;
}

inline int GetNumProcs()
{
    return omp_get_num_procs();
}

inline bool InParallelRegion()
{
    return omp_in_parallel();
}

inline int GetThreadIndex()
{
    return omp_get_thread_num();
}

template<class TChunkFunction>
inline void ExecuteChunks(
    const int NumChunks,
    TChunkFunction&& rChunkFunction)
{
    #pragma omp parallel for
    for (int i=0; i<NumChunks; ++i) {
        rChunkFunction(i);
    }
}

template<class TThreadLocalStorage, class TChunkFunction>
inline void ExecuteChunks(
    const int NumChunks,
    const TThreadLocalStorage& rThreadLocalStoragePrototype,
    TChunkFunction&& rChunkFunction)
{
    #pragma omp parallel
    {
        // copy the prototype to create the thread local storage
        TThreadLocalStorage thread_local_storage(rThreadLocalStoragePrototype);

        #pragma omp for
        for (int i=0; i<NumChunks; ++i) {
            rChunkFunction(i, thread_local_storage);
        }
    }
}

/// Combines the result of each chunk as soon as it finishes, in any order, hence ThreadSafeReduce has to be thread safe
template<class TReducer>
class ChunkReducer
{
public:
    explicit ChunkReducer(const int NumChunks) {}

    void Reduce(const int Chunk, TReducer& rLocalReducer)
    {
        mReducer.ThreadSafeReduce(rLocalReducer);
    }

    typename TReducer::return_type GetValue()
    {
        return mReducer.GetValue();
    }

private:
    TReducer mReducer;
};

} // namespace Kratos::Internals::ParallelBackend
