---
title: Getting Started
keywords: sandbox, build, configure, install, dsl, native, ufl, ffcx, basix, sympy, Kratos
tags: [sandbox, installation, getting_started, SandboxApplication]
sidebar: sandbox_application
summary: How to build Kratos with SandboxApplication, install the primary BSD-3-Clause Python dependencies (and optional FEniCSx fallback), and verify the installation.
---

## 1. Building Kratos with `SandboxApplication`

Add `SandboxApplication` to your Kratos configure script (`scripts/standard_configure.sh` copy) alongside `LinearSolversApplication` (and optionally `ConvectionDiffusionApplication`, `StructuralMechanicsApplication`, and `FluidDynamicsApplication` for the native comparison tests):

```sh
add_app ${KRATOS_APP_DIR}/LinearSolversApplication
add_app ${KRATOS_APP_DIR}/SandboxApplication
```

Build and install Kratos normally (e.g. `sh build/configure.sh` or `cmake --build build/Release --target install -j4`). `SandboxApplication` has **no extra C++ build-time dependencies** beyond Kratos Core.

## 2. Installing Python Backends

### Primary pure BSD-3-Clause backend (`native` / `dsl` & `sympy`)

No FEniCSx packages are required for the primary workflow:

```sh
pip install sympy numpy
```

A C99 compiler must be available on `PATH`: `gcc` / `clang` / `cc` on Linux and macOS, or `cl.exe` (MSVC) on Windows (overridable via `KRATOS_SANDBOX_CC` or `CC`).

### Optional FEniCSx fallback backend (`ffcx` / `ufl`)

To compile existing `ufl.Form` expressions or use DG interior facets (`dS`), $H(\mathrm{div})$ `RT1`, $H(\mathrm{curl})$ `N1curl`, or `complex128` frequency-domain forms, install a consistent FEniCSx package series into the same Python environment (tested with):

```sh
pip install fenics-ufl==2026.3.0 fenics-ffcx==0.12.0 fenics-basix==0.12.0
```

## 3. Verifying the Installation

```sh
# 1. Import check
python3 -c "import KratosMultiphysics.SandboxApplication as S; print(S.SANDBOX_KERNEL_ABI_VERSION)"

# 2. C++ GTests (11 tests; requires no Python backends)
LD_LIBRARY_PATH=bin/Release/libs bin/Release/test/KratosSandboxCoreTest

# 3. Pure BSD native DSL, stabilization, dynamics, post-processing & CL bridge tests (31 tests; blocks ufl/ffcx/basix imports)
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs \
  python3 applications/SandboxApplication/tests/test_native_dsl.py
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs \
  python3 applications/SandboxApplication/tests/test_stabilization.py
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs \
  python3 applications/SandboxApplication/tests/test_dynamics_future.py
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs \
  python3 applications/SandboxApplication/tests/test_postprocessing.py
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs \
  python3 applications/SandboxApplication/tests/test_constitutive_law_bridge.py

# 4. Full Python test suite (67 tests across 20 modules)
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs \
  python3 applications/SandboxApplication/tests/test_SandboxApplication.py
```

## 4. Environment Variables

| Variable | Default | Purpose |
| :--- | :--- | :--- |
| `KRATOS_SANDBOX_CACHE_DIR` | `$XDG_CACHE_HOME/kratos_sandbox` or `~/.cache/kratos_sandbox` | Directory where compiled `.c`, `.so`/`.dylib`/`.dll`, `.sha256`, `native_meta_*.json`, and `ffcx_meta_*.json` cache files are stored (enforced `0700` on POSIX). |
| `KRATOS_SANDBOX_CC` | `$CC`, then `gcc` / `clang` / `cc` / `cl.exe` | C99 compiler invoked to compile generated kernels into shared libraries. |
