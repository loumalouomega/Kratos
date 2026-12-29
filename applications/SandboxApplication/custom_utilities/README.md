# Custom Utilities

Backend-agnostic C++ kernel ABI, bundle metadata, dynamic library lifetime management, and thread-safe kernel registry.

| File | Class / Type | Purpose | Exposed to Python |
| :--- | :--- | :--- | :---: |
| `kernel_abi.h` | `SandboxTabulateTensorFloat64`, `SANDBOX_KERNEL_ABI_VERSION`, `SandboxDynamicLibrary` | BSD-clean UFCx-compatible `float64` function pointer typedef and RAII `dlopen`/`dlsym`/`dlclose` (POSIX) / `LoadLibrary` (Windows) wrapper. | `SandboxDynamicLibrary`, `SANDBOX_KERNEL_ABI_VERSION` |
| `kernel_bundle.h` | `SandboxKernelBundle`, `SandboxKernelInputSpec`, `SandboxCoeffBinding`, `SandboxCoeffBlock`, `SandboxConstBinding`, `SandboxFacetKernelPair` | Self-contained descriptor holding geometry metadata, Basix↔Kratos node & DOF permutations, coefficient/constant packing rules, facet kernel pairs, function pointers, and `shared_ptr<SandboxDynamicLibrary>`. | yes |
| `kernel_registry.h/.cpp` | `KernelRegistry` | Process-wide thread-safe (`std::shared_mutex`) singleton mapping integer `SANDBOX_KERNEL_ID` and string `SANDBOX_KERNEL_KEY` to `shared_ptr<SandboxKernelBundle>`, plus runtime `RegisterElementAlias` / `RegisterConditionAlias`. | yes |

## Full Documentation

- [Variational Formulation and ABI](../../../docs/pages/Applications/Sandbox_Application/Theory/Variational_Formulation_And_ABI.md)
- [Architecture, Cache, and Restart](../../../docs/pages/Applications/Sandbox_Application/Implementation/Architecture.md)
