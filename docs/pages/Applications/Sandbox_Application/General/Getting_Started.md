---
title: Getting Started
keywords: sandbox, build, configure, install, ufl, ffcx, basix, sympy, Kratos
tags: [sandbox, installation, getting_started, SandboxApplication]
sidebar: sandbox_application
summary: How to build Kratos with SandboxApplication, install optional FEniCSx or SymPy backends, and run your first PDE simulation.
---

## 1. Building Kratos with `SandboxApplication`

Add `SandboxApplication` to your Kratos configure script (`scripts/standard_configure.sh` copy) alongside `LinearSolversApplication` (and optionally `ConvectionDiffusionApplication`, `StructuralMechanicsApplication`, and `FluidDynamicsApplication` for the native comparison tests):

```sh
add_app ${KRATOS_APP_DIR}/LinearSolversApplication
add_app ${KRATOS_APP_DIR}/SandboxApplication
```

Build and install Kratos normally (e.g. `sh build/configure.sh` or `cmake --build build/Release --target install -j4`). `SandboxApplication` has **no extra C++ build-time dependencies** beyond Kratos Core.

## 2. Installing Optional Python Backends

### Primary backend (UFL / FFCx / Basix)

Install a consistent FEniCSx package series into the same Python environment used by Kratos (tested with):

```sh
pip install fenics-ufl==2026.3.0 fenics-ffcx==0.12.0 fenics-basix==0.12.0
```

A C99 compiler (`gcc`, `clang`, or `cc`) must be available on `PATH` (overridable via `KRATOS_SANDBOX_CC` or `CC`).

### BSD-only fallback backend (SymPy)

If you do not want to install FEniCSx packages:

```sh
pip install sympy
```

## 3. Verifying the Installation

```sh
# 1. Import check
python3 -c "import KratosMultiphysics.SandboxApplication as S; print(S.SANDBOX_KERNEL_ABI_VERSION)"

# 2. C++ GTests (requires no FEniCSx or SymPy)
LD_LIBRARY_PATH=bin/Release/libs bin/Release/test/KratosSandboxCoreTest

# 3. Full Python test suite
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs \
  python3 applications/SandboxApplication/tests/test_SandboxApplication.py
```

## 4. Environment Variables

| Variable | Default | Purpose |
| :--- | :--- | :--- |
| `KRATOS_SANDBOX_CACHE_DIR` | `$XDG_CACHE_HOME/kratos_sandbox` or `~/.cache/kratos_sandbox` | Directory where compiled `.c`, `.so`, `.sha256`, and `.ffcx_meta_*.json` cache files are stored (enforced `0700` on POSIX). |
| `KRATOS_SANDBOX_CC` | `$CC`, then `gcc` / `clang` / `cc` | C compiler invoked to compile generated kernels into shared libraries. |
