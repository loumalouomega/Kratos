# Custom Python

pybind11 bindings exposing `SandboxApplication`'s C++ core to `KratosMultiphysics.SandboxApplication`.

| File | Purpose |
| :--- | :--- |
| `sandbox_python_application.cpp` | `PYBIND11_MODULE(KratosSandboxApplication, m)` entry point; binds `KratosSandboxApplication`, `SANDBOX_KERNEL_ID`, and `SANDBOX_KERNEL_KEY`. |
| `add_custom_utilities_to_python.h/.cpp` | Binds `SANDBOX_KERNEL_ABI_VERSION`, `SandboxDynamicLibrary`, `SandboxCoeffSource`, `SandboxConstSource`, `SandboxCoeffBlock`, `SandboxCoeffBinding`, `SandboxConstBinding`, `SandboxKernelInputSpec`, `SandboxFacetKernelPair`, `SandboxKernelBundle`, `KernelRegistry`, `SandboxBatchEvaluator`, `set_condition_parent_element`, `set_condition_interior_facet_parents`, `set_element_dof_transform`, Gauss-point state accessors (`get/set_element_gp_state`), and built-in C P1 Poisson & GP-state test kernel pointers (for FEniCS-free verification). |

## Design Note

No Python objects are retained inside `SandboxKernelBundle`, `SandboxElement`, `SandboxCondition`, or `SandboxBatchEvaluator`; Python is used strictly during setup/registration, never during finite-element assembly.
