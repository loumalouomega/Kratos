# Custom Utilities

Backend-agnostic C++ kernel ABI, bundle metadata, batched OpenMP evaluator, dynamic library lifetime management, and thread-safe kernel registry.

| File | Class / Type | Purpose | Exposed to Python |
| :--- | :--- | :--- | :---: |
| `kernel_abi.h` | `SandboxTabulateTensorFloat64`, `SandboxTabulateTensorComplex128`, `SandboxTabulateBatchFloat64`, `SandboxConstitutiveLawEvalFn`, `SandboxElementState`, `SANDBOX_KERNEL_ABI_VERSION`, `SandboxDynamicLibrary` | BSD-clean UFCx-compatible `float64` / `complex128` / batched function pointer typedefs, plain-C `ConstitutiveLaw` callback & Gauss-point state `custom_data` struct, and RAII `dlopen`/`dlsym`/`dlclose` (POSIX) / `LoadLibrary` (Windows) wrapper. | `SandboxDynamicLibrary`, `SANDBOX_KERNEL_ABI_VERSION` |
| `kernel_bundle.h` | `SandboxKernelBundle`, `SandboxKernelInputSpec`, `SandboxCoeffBinding`, `SandboxCoeffBlock`, `SandboxConstBinding`, `SandboxFacetKernelPair` | Self-contained descriptor holding geometry metadata, node & DOF permutations (including mixed-order `dof_node_indices`/`dof_var_indices` and `is_complex` real/imag pairing), coefficient/constant packing rules, exterior & interior facet kernel pairs, Gauss-point state/CL prototype, function pointers, and `shared_ptr<SandboxDynamicLibrary>`. | yes |
| `batch_evaluator.h/.cpp` | `SandboxBatchEvaluator` | OpenMP-parallel chunked element evaluator assembling contiguous blocks of homogeneous `SandboxElement`s with zero per-element heap allocations (supports optional `SandboxTabulateBatchFloat64` SIMD kernels). | yes |
| `kernel_registry.h/.cpp` | `KernelRegistry` | Process-wide thread-safe (`std::shared_mutex`) singleton mapping integer `SANDBOX_KERNEL_ID` and string `SANDBOX_KERNEL_KEY` to `shared_ptr<SandboxKernelBundle>`, plus runtime `RegisterElementAlias` / `RegisterConditionAlias`. | yes |

## Full Documentation

- [Variational Formulation and ABI](../../../docs/pages/Applications/Sandbox_Application/Theory/Variational_Formulation_And_ABI.md)
- [Architecture, Cache, and Restart](../../../docs/pages/Applications/Sandbox_Application/Implementation/Architecture.md)
