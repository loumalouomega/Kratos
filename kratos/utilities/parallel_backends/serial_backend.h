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

} // namespace Kratos::Internals::ParallelBackend
