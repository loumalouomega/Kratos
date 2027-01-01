---
title: Shared Memory Parallelization Backends
keywords: OpenMP, TBB, Kokkos, std::thread, GPU
tags: [Shared_Memory_Backends.md]
sidebar: kratos_for_developers
summary: Backends of the parallel utilities, how they work, and how to add a new one
---

# Shared Memory Parallelization Backends

`block_for_each`, `IndexPartition` and the rest of the [parallel utilities](Parallel_Utilities) can use different libraries to create the threads. This is selected during the compilation, and does not require any change in the code that uses them:

```cmake
-DKRATOS_SHARED_MEMORY_PARALLELIZATION="OpenMP"  # default. Also "C++11" (or "StdThreads"), "TBB", "Kokkos" and "None"
```

The backend is shown when *Kratos* starts, and it is also available in C++ (`ParallelUtilities::GetBackendName()`) and in Python:

```python
KratosMultiphysics.ParallelUtilities.GetBackendName()
```

## Which one should be used

Use **`OpenMP`** unless there is a specific reason not to, as it is the only one that parallelizes everything. With the others:

* The loops that use `#pragma omp` directly are **serial**. Their number is printed during the configuration for the core and for each application.
* `#pragma omp critical` and `#pragma omp atomic` have **no effect**. If they protect code called from a `block_for_each` then there is a **race condition**. Use `KRATOS_CRITICAL_SECTION`, `LockObject` or the functions in `atomic_utilities.h` instead, which work with all the backends. An exception are the ones in the `ThreadSafeReduce` of the custom reductions, where they are not needed (see below).
* The external libraries that use *OpenMP*, such as *AMGCL* or *Eigen*, are serial.

| Backend | Reasons to use it |
|---------|-------------------|
| `OpenMP` | Default, everything is parallel |
| `C++11` | There are no dependencies. The code can be checked with [*ThreadSanitizer*](https://clang.llvm.org/docs/ThreadSanitizer.html), which reports false positives with the usual implementations of *OpenMP* |
| `TBB` | *Kratos* is used together with other code based on *TBB*, as they share the threads |
| `Kokkos` | *Kratos* is used together with other code based on *Kokkos*. It only uses the CPU |
| `None` | Debugging, or if the parallelization is only based on MPI |

## Number of threads

`ParallelUtilities::SetNumThreads` works with all the backends, and affects the next loops. The initial value is taken from `OMP_NUM_THREADS`, or the number of processors if it is not defined. If the backend is not *OpenMP* then `KRATOS_NUM_THREADS` can be used too, and it has priority.

* `OpenMP`: it also changes the number of threads of the external libraries that use *OpenMP*, like *AMGCL*.
* `TBB`: it also limits the number of threads of the other users of *TBB* in the same process, for example the parallel algorithms of the standard library (`std::execution::par`) with *GCC*.
* `Kokkos`: the number of threads cannot be increased after the first parallel loop. In this case a warning is shown, and the maximum is used.

The number of threads of other libraries (*MKL*, *Trilinos*, etc.) has to be set independently. If MPI is used together with threads, the processes have to be pinned to different processors, otherwise the threads of all of them can end in the same ones. This is usually done with the options of `mpirun`, e.g. `mpirun -n 2 --map-by socket:PE=8 --bind-to core` with *Open MPI*.

## Common behaviour

This is what can be assumed in the code that uses the parallel utilities. It is checked for all the backends in `test_parallel_backend_semantics.cpp`.

* The range is divided in contiguous chunks of similar size, by default one per thread. The chunks are statically distributed among the threads. The order in which they run is not specified.
* The **thread local storage** is copied from the prototype, at most once per thread and loop, and destroyed before the loop returns.
* The **reductions** with integers do not depend on the number of threads. With floating point numbers, the backends other than *OpenMP* always combine the chunks in the same order, hence the result is the same if the number of threads is the same. With *OpenMP* it can change in each execution due to the round-off.
* `ThreadSafeReduce` is called once per chunk. Except with *OpenMP* it is never called concurrently.
* The **exceptions** of all the chunks are collected, and thrown as a single one after the loop.
* **Nested loops** are allowed. Except with *OpenMP* (which depends on its configuration, by default they are also serial) the inner loop is always serial.
* `OpenMPUtils::ThisThread()` is a valid index for an array with `ParallelUtilities::GetNumThreads()` items inside of a `block_for_each`. Nevertheless, prefer the thread local storage.

## Implementation

The backends are in `kratos/utilities/parallel_backends`. `parallel_backend.h` describes the functions that a backend has to implement, and includes the selected one. It only has to know how to **run chunks**: the partitioning, the reductions and the exceptions are implemented once, in `parallel_utilities.h`.

The backends based on threads share most of the implementation, in `threaded_backend.h`. They only have to implement two functions:

```cpp
/// Calls Function(p) exactly once for every p in [0, NumParticipants), and returns when all the calls finished
void RunParticipants(int NumParticipants, ParticipantFunction Function);

/// Called when the number of threads changes, returns the number of threads to be used
int SetMaxThreads(int NumThreads);
```

Each participant runs the chunks that correspond to one thread. `ParticipantFunction` is a reference to the function that hides its type. This way these functions are in a source file, and the headers of *TBB* or *Kokkos* are never included in the rest of *Kratos*.

To add a new backend:

1. Create `<name>_backend.cpp` with these two functions, within `#ifdef KRATOS_SMP_<NAME>`. `tbb_backend.cpp` is the simplest example.
2. Define `KRATOS_SMP_BACKEND_NAME` and include `threaded_backend.h` in `parallel_backend.h`.
3. Add the option to the main `CMakeLists.txt`: find the library (it must be a `FATAL_ERROR` if it is not found), define `KRATOS_SMP_<NAME>` and add the library to `KRATOS_SMP_LIBRARIES`.
4. Run the tests `ParallelBackend*`, also with *ThreadSanitizer*, and the benchmark `parallel_utilities_benchmark`.
5. Update this page and `INSTALL.md`.

Some limitations of the `C++11` backend:

* It uses a pool of threads, which is created in the first parallel loop. The threads wait actively for a short time after each loop, to start the next one faster.
* As with the *OpenMP* of *GCC*, the threads do not exist in a process created with `fork` after the first parallel loop, hence the next loops never finish. With the `multiprocessing` module of Python use the `spawn` method.

## GPUs

None of the backends use the GPU, and the functions passed to `block_for_each` cannot run on it: they access nodes, elements and constitutive laws through pointers and virtual functions, allocate memory, and throw exceptions.

There is an **experimental** set of functions to solve linear systems in the GPU, enabled with `-DKRATOS_ENABLE_DEVICE=ON`. It is based on *Kokkos* and independent of the backend of the parallel utilities. The system is assembled in the CPU as usual, and then copied explicitly:

```cpp
#include "utilities/device/device_linear_algebra.h"

DeviceCsrMatrix<double> A(rA); // CsrMatrix or CompressedMatrix
DeviceVector<double> b(Kratos::span<const double>(&rb[0], rb.size()));
DeviceVector<double> x(rb.size()); // zeros

const auto result = DeviceLinearAlgebra::SolveConjugateGradient(A, b, x, 1e-9, 1000);

x.CopyToHost();
const auto solution = x.HostData();
```

The available operations are `Scale`, `Axpy`, `Axpby`, `Dot`, `Norm2`, `SpMV` and a conjugate gradient without preconditioner. Each vector knows if the data is up to date in the CPU and in the GPU, and it is an error to use outdated data. If *Kokkos* was compiled without support for GPUs then the functions run in the CPU, see `DeviceLinearAlgebra::GetExecutionSpaceName()`.

This is a base for future developments, not a replacement of the existing solvers. To solve a problem in the GPU today, the solvers of *AMGCL* with *VexCL* (`AMGCL_GPGPU`) are a better option: they have preconditioners, hence they need much less iterations in real problems.
