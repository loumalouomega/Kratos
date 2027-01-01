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

#if defined(_OPENMP) && !defined(KRATOS_SMP_OPENMP) && !defined(KRATOS_SMP_NONE)
    // The thread index would not be unique if both are used
    #error "Kratos was configured with a shared memory parallelization other than OpenMP, please remove the OpenMP flag of the compiler"
#endif

/** Selection of the shared memory parallelization backend.
 * This is an internal header, use "utilities/parallel_utilities.h" instead.
 *
 * Exactly one backend is included, depending on the CMake option KRATOS_SHARED_MEMORY_PARALLELIZATION.
 * A backend only runs chunks. Everything else (partitioning, reductions, exceptions...) is implemented
 * once, in BlockPartition and IndexPartition. It has to provide the following functions
 * in the namespace Kratos::Internals::ParallelBackend:
 *
 *  - ExecuteChunks(NumChunks, rChunkFunction)
 *      Calls rChunkFunction(i) exactly once for every i in [0, NumChunks), and returns when all the calls finished.
 *      The calls can be concurrent and in any order. rChunkFunction must not throw.
 *  - ExecuteChunks(NumChunks, rThreadLocalStoragePrototype, rChunkFunction)
 *      As above, but calls rChunkFunction(i, rThreadLocalStorage). The storage is copy constructed from the prototype,
 *      at most once per participating thread. Two concurrent calls never share it.
 *  - ChunkReducer<TReducer>
 *      Combines the reducers of the chunks. Reduce(i, rLocalReducer) is called from within chunk i,
 *      and GetValue() after ExecuteChunks.
 *  - GetMaxThreads()       Maximum number of threads used by ExecuteChunks
 *  - SetMaxThreads(int)    Sets the maximum number of threads used by ExecuteChunks. Returns the value used, which can be smaller
 *  - GetNumProcs()         Number of processors available
 *  - InParallelRegion()    Whether the calling thread is executing a chunk in parallel
 *  - GetThreadIndex()      Index of the calling thread in [0, GetMaxThreads()), different for each thread of a parallel loop
 *
 * The backend also defines KRATOS_SMP_BACKEND_NAME, which is a valid value for KRATOS_SHARED_MEMORY_PARALLELIZATION.
 */
#if defined(KRATOS_SMP_OPENMP)
    #define KRATOS_SMP_BACKEND_NAME "OpenMP"
    #include "utilities/parallel_backends/openmp_backend.h"
#elif defined(KRATOS_SMP_CXX11)
    #define KRATOS_SMP_BACKEND_NAME "C++11"
    #include "utilities/parallel_backends/threaded_backend.h"
#elif defined(KRATOS_SMP_TBB)
    #define KRATOS_SMP_BACKEND_NAME "TBB"
    #include "utilities/parallel_backends/threaded_backend.h"
#elif defined(KRATOS_SMP_KOKKOS)
    #define KRATOS_SMP_BACKEND_NAME "Kokkos"
    #include "utilities/parallel_backends/threaded_backend.h"
#else
    #define KRATOS_SMP_BACKEND_NAME "None"
    #include "utilities/parallel_backends/serial_backend.h"
#endif
