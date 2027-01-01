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

// Project includes

/// Serial execution. See parallel_backend.h for the description of the functions
namespace Kratos::Internals::ParallelBackend
{

inline int GetMaxThreads()
{
    return 1;
}

inline void SetMaxThreads(const int NumThreads)
{
    // do nothing if shared memory parallelization is disabled
}

inline int GetNumProcs()
{
    return 1;
}

inline bool InParallelRegion()
{
    return false;
}

inline int GetThreadIndex()
{
    return 0;
}

template<class TChunkFunction>
inline void ExecuteChunks(
    const int NumChunks,
    TChunkFunction&& rChunkFunction)
{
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
    // copy the prototype to create the thread local storage
    TThreadLocalStorage thread_local_storage(rThreadLocalStoragePrototype);

    for (int i=0; i<NumChunks; ++i) {
        rChunkFunction(i, thread_local_storage);
    }
}

/// Combines the result of each chunk as soon as it finishes, in order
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
