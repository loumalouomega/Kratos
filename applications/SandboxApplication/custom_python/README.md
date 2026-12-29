# Custom Python

pybind11 bindings exposing `SandboxApplication`'s C++ core to `KratosMultiphysics.SandboxApplication`.

| File | Purpose |
| :--- | :--- |
| `sandbox_python_application.cpp` | `PYBIND11_MODULE(KratosSandboxApplication, m)` entry point; binds `KratosSandboxApplication`, `SANDBOX_KERNEL_ID`, and `SANDBOX_KERNEL_KEY`. |
| `add_custom_utilities_to_python.h/.cpp` | Binds `SANDBOX_KERNEL_ABI_VERSION`, `SandboxDynamicLibrary`, `SandboxCoeffSource`, `SandboxConstSource`, `SandboxCoeffBlock`, `SandboxCoeffBinding`, `SandboxConstBinding`, `SandboxKernelInputSpec`, `SandboxFacetKernelPair`, `SandboxKernelBundle`, `KernelRegistry`, `set_condition_parent_element`, and built-in C P1 Poisson test kernel pointers (for FEniCS-free verification). |

## Design Note

No Python objects are retained inside `SandboxKernelBundle`, `SandboxElement`, or `SandboxCondition`; Python is used strictly during setup/registration, never during finite-element assembly.
