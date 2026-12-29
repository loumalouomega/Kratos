---
title: Architecture, Cache, and Restart
keywords: architecture, kernel registry, kernel bundle, compile cache, mpi, openmp, serializer, restart
tags: [sandbox, implementation, architecture, cache, restart, SandboxApplication]
sidebar: sandbox_application
summary: C++ architecture of SandboxElement, SandboxCondition, SandboxKernelBundle, and KernelRegistry; zero-Python OpenMP assembly; content-addressed compile cache with MPI safety; and Serializer restart.
---

## 1. C++ Core Components

### `SandboxKernelBundle` (`custom_utilities/kernel_bundle.h`)
An immutable runtime descriptor (once registered) storing:
- `key` (content hash), `geometry_name`, `num_nodes`, `num_dofs`, `use_current_coordinates`
- `dof_variables` (ordered `const Variable<double>*` list per node)
- `geom_basix_to_kratos` and `ufc_to_kratos_dof` permutation vectors
- Cell residual & Jacobian function pointers (`SandboxTabulateTensorFloat64`) + independent `SandboxKernelInputSpec` tables (handling coefficient pruning by `ufl.derivative`)
- Exterior facet kernel map (`subdomain_id -> SandboxFacetKernelPair`)
- `std::shared_ptr<SandboxDynamicLibrary>` keeping the `.so` mapped for the lifetime of the bundle

### `KernelRegistry` (`custom_utilities/kernel_registry.h/.cpp`)
Process-wide singleton guarded by `std::shared_mutex`:
- `Register(bundle)` deduplicates by `bundle->key` and returns an integer `SANDBOX_KERNEL_ID`.
- `GetById(id)` and `GetByKey(key)` resolve bundles for elements and restart.
- `RegisterElementAlias(name, geometry)` and `RegisterConditionAlias(name, boundary_geometry)` register user-chosen prototype names into `KratosComponents<Element>` / `KratosComponents<Condition>`.

### `SandboxElement` (`custom_elements/sandbox_element.h/.cpp`)
Single non-templated `Element` class instantiated for all 8 geometries:
- `Initialize()` resolves and caches `mpBundle` so assembly never touches `KernelRegistry` or any mutex.
- `CalculateLocalSystem` uses stack-allocated buffers (`constexpr std::size_t` fast path up to 27 nodes / 81 DOFs, heap fallback for larger mixed spaces) for zero-allocation OpenMP assembly.
- `Check()` validates that all required DOF variables, historical/non-historical coefficient variables, buffer sizes, and `Properties`/`ProcessInfo` constants exist on the `ModelPart`.

### `SandboxCondition` (`custom_conditions/sandbox_condition.h/.cpp`)
Single non-templated `Condition` class for exterior facets (`ds` / `ds(tag)`):
- Holds `Element::WeakPointer` / `Element::Pointer mpParentElement`, `int mLocalFacetIndex`, and `int mSubdomainId`.
- Delegates `EquationIdVector`, `GetDofList`, and `GetValuesVector` to `mpParentElement` so facet residual and Jacobian contributions scatter directly into the parent cell's DOFs.

## 2. Hardened Compile Cache & MPI Protocol

`python_scripts/compile_cache.py` and `python_scripts/ffcx_backend.py` implement a two-level content-addressed cache:

1. **Pre-FFCx form-signature cache**: hashes `(ABI version, F.signature(), J.signature(), metadata, ufl/ffcx/basix versions)` into `ffcx_meta_<hash>.json`. On a warm hit, both FFCx code generation and C compilation are bypassed (~1–3 ms).
2. **C source compile cache**: hashes `(ABI version, backend, compiler, flags, platform, package versions, C source SHA-256)` into `<key>.so` + `<key>.sha256`.
3. **Security & concurrency**:
   - Cache directory permissions are enforced to `0700` on POSIX.
   - Cross-process `fcntl.flock` lock prevents concurrent write races.
   - Before every `dlopen`, the `.so` file's SHA-256 is recomputed and checked against `<key>.sha256`; any mismatch raises `SandboxCompileError`.
   - In distributed MPI runs (`data_communicator.IsDistributed()`), only **rank 0** compiles and atomically renames the `.so`; all other ranks wait at `data_communicator.Barrier()` and then verify and `dlopen` the shared artifact.
   - Compilation errors raise `SandboxCompileError` quoting the form description, generated `.c` path, and compiler `stderr`.

## 3. Serialization and Restart

`SandboxElement::save/load` and `SandboxCondition::save/load` persist Kratos `Properties` (which carry `SANDBOX_KERNEL_ID` and `SANDBOX_KERNEL_KEY`) plus `mpParentElement`, `mLocalFacetIndex`, and `mSubdomainId` for conditions.

On restart in a new process:
1. Re-compile/register the `SandboxForm` (hitting the disk cache in milliseconds).
2. Load the `ModelPart` with `KM.FileSerializer` or `KM.StreamSerializer`.
3. Even if `KernelRegistry` assigns a different integer `SANDBOX_KERNEL_ID` in the new process, `ResolveBundle()` falls back to `SANDBOX_KERNEL_KEY` and reconnects the exact kernel bundle automatically.
