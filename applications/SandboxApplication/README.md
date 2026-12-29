# SandboxApplication

Runtime PDE form compilation for **Kratos Multiphysics**: write variational forms in Python using UFL syntax and obtain native Kratos `Element` and `Condition` instances that assemble residuals and tangents with standard Kratos `ModelPart`, strategies, schemes, and linear solvers — without rebuilding Kratos.

## Architecture & Licensing

- **BSD-clean C++ core**: `SandboxApplication` has zero build-time or link-time dependencies on FEniCSx. Elements and conditions call backend-agnostic C kernels (UFCx float64 ABI) via function pointers held in a process-wide thread-safe `KernelRegistry`. No Python is executed during OpenMP assembly.
- **Optional runtime Python dependencies** (imported lazily only when compiling UFL forms):
  ```bash
  pip install fenics-ufl fenics-ffcx fenics-basix
  ```
  Verified consistent versions:
  - `fenics-ufl == 2026.3.0`
  - `fenics-ffcx == 0.12.0`
  - `fenics-basix == 0.12.0`
  - `numpy == 2.6.0`

## Building

Add `SandboxApplication` to your personalized `build/configure.sh` (copied from `scripts/standard_configure.sh`):

```bash
add_app ${KRATOS_APP_DIR}/SandboxApplication
```

Then configure, build, and install:

```bash
sh build/configure.sh
```

## Running Tests

```bash
export PYTHONPATH="${KRATOS_SOURCE}/bin/Release:${PYTHONPATH}"
export LD_LIBRARY_PATH="${KRATOS_SOURCE}/bin/Release/libs:${LD_LIBRARY_PATH}"

# Python suite
python3 applications/SandboxApplication/tests/test_SandboxApplication.py
python3 bin/Release/KratosMultiphysics/testing/run_python_tests.py -a SandboxApplication -l small

# C++ GTest suite (requires -DKRATOS_BUILD_TESTING=ON)
bin/Release/test/KratosSandboxCoreTest
```

See [PLAN.md](PLAN.md) for the verified architecture, Kratos ↔ Basix permutation tables, and phase roadmap.
