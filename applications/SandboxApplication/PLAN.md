# SandboxApplication — Phase 0 Architectural Plan

> [!NOTE]
> `applications/SandboxApplication/` has **not** been created yet because `ApplicationGenerator.Generate()` (`kratos/python_scripts/application_generator/applicationGenerator.py:141`) uses `shutil.copytree`, which fails if the target directory already exists. This plan will be copied into `applications/SandboxApplication/PLAN.md` in Phase 1 immediately after scaffolding.

---

## 1. Environment & Repository Snapshot (Verified)

| Check | Result |
|---|---|
| Git branch / status | `mfront/application` (`bdf68ae01`), working tree clean |
| Host hardware | 4 CPUs, 15 GiB RAM + 8 GiB swap |
| Compilers & build tools | `gcc`/`g++` 13.3.0, `clang` 18.1.3, `ninja` 1.11.1, `ccache` 4.9.1, `cmake` |
| Missing system C++ deps | `libboost-all-dev`, `libeigen3-dev` are **not** yet installed (`/usr/include/boost` and `/usr/include/eigen3` absent). Needed in Phase 1 before configuring Kratos (`sudo apt-get install libboost-all-dev libeigen3-dev`). |
| Python | `/opt/pyenv/shims/python3` → Python 3.12.16 (headers at `/opt/pyenv/versions/3.12.16/include/python3.12`) |
| FEniCSx packages (installed in Phase 0 for ABI inspection) | `fenics-ufl 2026.3.0`, `fenics-ffcx 0.12.0`, `fenics-basix 0.12.0`, `numpy 2.6.0`, `cffi 2.1.1` |

---

## 2. Verified Kratos APIs (`file:line`)

### 2.1 Agent Instructions, Build & CI
- **Build entry point** (`agents/skills/build/SKILL.md:8-16`): Always go through a personalized copy of `scripts/standard_configure.sh` at `build/configure.sh` (not ad-hoc `cmake`). Set `KRATOS_APPLICATIONS` via `add_app`, set `KRATOS_BUILD_TESTING=ON` to compile C++ GTest binaries, and set `PYTHONPATH=bin/<BuildType>` and `LD_LIBRARY_PATH=bin/<BuildType>/libs`.
- **Root CMake wiring** (`agents/skills/scaffold-application/SKILL.md:26-29`): Applications are **not** listed in root `CMakeLists.txt`; it loops over `KRATOS_APPLICATIONS`.
- **CMake pattern** (`agents/instructions/cmake.instructions.md:12-63`, `kratos/templates/template_application/CMakeLists.txt.in:1-74`, `cmake_modules/KratosGTest.cmake:2-38`):
  - Core shared lib: `KratosSandboxCore` (`COMPILE_DEFINITIONS "SANDBOX_APPLICATION=EXPORT,API"`).
  - pybind11 module: `KratosSandboxApplication` (`PREFIX ""`, `THIN_LTO`, links `KratosSandboxCore`).
  - Python install (`template_application/CMakeLists.txt.in:49-54`):
    - `SandboxApplication.py` → `KratosMultiphysics/SandboxApplication/__init__.py`
    - `python_registry_lists.py` → `KratosMultiphysics/SandboxApplication/python_registry_lists.py`
    - `python_scripts/` → `KratosMultiphysics/SandboxApplication/` (so **no** `python_scripts/__init__.py`, which would collide with `SandboxApplication.py`).
  - C++ GTests (`cmake_modules/KratosGTest.cmake:2-38`): Use `kratos_add_gtests(TARGET KratosSandboxCore SOURCES "${KRATOS_SANDBOX_TESTING_SOURCES}")` (rather than compiling test `.cpp` files directly into `KratosSandboxCore` as the older template does!). This builds `KratosSandboxCoreTest` linked with `KratosCoreTestUtilities` and `GTest::gmock_main`, installed into `bin/<BuildType>/test/KratosSandboxCoreTest`.
- **C++ conventions** (`agents/instructions/cpp-conventions.instructions.md:10-88`): `#pragma once`, `KRATOS_TRY` / `KRATOS_CATCH("")`, `KRATOS_ERROR_IF*`, `KRATOS_INFO`/`KRATOS_WARNING` (no `std::cout`), `m`/`r`/`p` prefixes, Kratos smart pointers (`KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION` for `Element`/`Condition`, `KRATOS_CLASS_POINTER_DEFINITION` for utilities).
- **Testing & CI** (`agents/instructions/testing.instructions.md`, `kratos/python_scripts/testing/run_python_tests.py`, `run_cpp_tests.py`, `utilities.py:212-267`, `.github/workflows/ci_apps_linux.json`):
  - C++ fast suite: inherit from `KratosCoreFastSuite` and call `this->ImportApplicationIntoKernel(mpSandboxApp)` (pattern verified in `applications/StructuralMechanicsApplication/tests/cpp_tests/structural_mechanics_fast_suite.h:19-25` and `.cpp:21-25`).
  - Run single C++ binary: `bin/<BuildType>/test/KratosSandboxCoreTest --gtest_filter=...` or via `python3 bin/<BuildType>/KratosMultiphysics/testing/run_cpp_tests.py -a SandboxApplication`.
  - Run Python tests: `python3 applications/SandboxApplication/tests/test_SandboxApplication.py` or via `python3 bin/<BuildType>/KratosMultiphysics/testing/run_python_tests.py -a SandboxApplication -l small`.
  - Note: Do **not** touch `.github/workflows/ci_apps_*.json` unless explicitly requested (`agents/skills/ci-cd/SKILL.md:8`).

### 2.2 Application Generator
- `kratos/python_scripts/application_generator/applicationGenerator.py:20-214`: `ApplicationGenerator("Sandbox")` strips any trailing `"Application"`, sets `_nameCamel="Sandbox"`, `_nameUpper="SANDBOX"`, `_nameLower="sandbox"`, copies `kratos/templates/template_application/` into `applications/SandboxApplication/`, renames files, and expands `@{...}` tokens.
- `VariableCreator(name='SANDBOX_KERNEL_ID', vtype='int')` (`kratos/python_scripts/application_generator/classes/variableCreator.py:5-25`) generates `KRATOS_DEFINE_VARIABLE`, `KRATOS_CREATE_VARIABLE`, `KRATOS_REGISTER_VARIABLE`, and `KRATOS_REGISTER_IN_PYTHON_VARIABLE`.

### 2.3 Core Kratos Classes & Registration
- **`KratosApplication`** (`kratos/includes/kratos_application.h:98-152`): Virtual entry point is `void Register() override;` (note: `AGENTS.md` refers to `RegisterComponents()`, while the actual C++ virtual method is `Register()` — see `template_application.h.in:78` and `template_application.cpp.in:31`).
- **Component & Variable Macros** (`kratos/includes/define.h:142-259, 467-487`):
  - `KRATOS_DEFINE_APPLICATION_VARIABLE(SANDBOX_APPLICATION, int, SANDBOX_KERNEL_ID)` / `KRATOS_REGISTER_VARIABLE(...)`
  - `KRATOS_REGISTER_ELEMENT(name, prototype)` registers into `KratosComponents<Element>`, `Registry`, and `Serializer::Register(name, prototype)`.
  - `KRATOS_REGISTER_CONDITION(name, prototype)` does the same for `Condition`.
- **`KratosComponents<T>`** (`kratos/includes/kratos_components.h:88-94, 114-119`): Static `std::map<std::string, const T*>`. Allows multiple names for the same C++ type (`typeid` match check at line 92).
- **`Element` / `Condition`** (`kratos/includes/element.h:58-1213`, `kratos/includes/condition.h:57-1163`):
  - Mandatory overrides: `Create(IndexType, const NodesArrayType&, PropertiesType::Pointer) const`, `Create(IndexType, GeometryType::Pointer, PropertiesType::Pointer) const`, `Clone`, `CalculateLocalSystem`, `CalculateLeftHandSide`, `CalculateRightHandSide`, `EquationIdVector`, `GetDofList`, `Check`, `GetSpecifications`, `save`/`load` (with `friend class Serializer` and default constructor).
  - Prototype construction pattern (`kratos/sources/kratos_application.cpp:93`): `SandboxElement(0, GeometryType::Pointer(new Triangle2D3<NodeType>(GeometryType::PointsArrayType(3))))`.
- **`Properties` & `ProcessInfo`** (`kratos/includes/properties.h:68, 228-238, 329`, `kratos/includes/process_info.h:58`):
  - Both inherit/wrap `DataValueContainer`; support `Has(var)` and `GetValue(var)` for `Variable<double>`, `Variable<int>`, `Variable<std::string>`, `Variable<array_1d<double, 3>>`, `Variable<Vector>`.
- **`Node`** (`kratos/includes/node.h:649-701, 931-941`):
  - Historical nodal values: `r_node.FastGetSolutionStepValue(var, step)` (buffer step `0` = current, `1` = previous, `2` = two steps ago).
  - Non-historical nodal values: `r_node.GetValue(var)`.
  - Reference coordinates: `r_node.GetInitialPosition()` (3D `Point`, safe even when `move_mesh_flag = True` in Total Lagrangian problems); current coordinates: `r_node.Coordinates()`.
  - DOFs: `r_node.pGetDof(var)` and `r_node.GetDof(var).EquationId()`.
- **`Serializer`** (`kratos/includes/serializer.h:181-192, 276-300`):
  - `Serializer::Register(name, prototype)` stores `typeid(T).name() -> name` (first registered name wins) and `name -> Create<T>` (calls `new T`).
  - Base `Element::save/load` (`element.h:1202-1212`) serializes `GeometricalObject` (which serializes exact `Geometry` subtype!) and `mpProperties`.
  - Therefore a **single non-templated** `SandboxElement` class (and `SandboxCondition` class) serializes cleanly across all geometry types!
- **Core Variables verified in `kratos/includes/variables.h`**:
  - `DELTA_TIME` (L79), `TEMPERATURE` (L89), `PRESSURE` (L90), `FACE_HEAT_FLUX` (L94), `DENSITY` (L96), `YOUNG_MODULUS` (L97), `POISSON_RATIO` (L98), `VISCOSITY` (L152), `HEAT_FLUX` (L256), `CONDUCTIVITY` (L259), `SPECIFIC_HEAT` (L260), `VELOCITY` (L330, 3D with `_X/_Y/_Z`), `DISPLACEMENT` (L331, 3D with `_X/_Y/_Z`), `BODY_FORCE` (L345, 3D).
- **Tensor Adaptors** (`kratos/tensor_adaptors/historical_variable_tensor_adaptor.h:55-126`):
  - `HistoricalVariableTensorAdaptor`, `VariableTensorAdaptor`, `NodePositionTensorAdaptor` provide zero-copy/fast NumPy access in Python for postprocessing, error norms, and MMS verification.
- **Standard Residual-Based Strategy Setup** (`kratos/tests/test_linear_constraints.py:21-108`, `kratos/solving_strategies/builder_and_solvers/residualbased_block_builder_and_solver.h:1187-1245`):
  - `ResidualBasedBlockBuilderAndSolver(linear_solver)` assembles `Elements()` then `Conditions()` in an `#pragma omp parallel` loop (lines 1205-1245) calling `pScheme->CalculateSystemContributions` / `CalculateRHSContribution`.
  - `ResidualBasedIncrementalUpdateStaticScheme()` (or `ResidualBasedBossakDisplacementScheme`) + `ResidualCriteria` + `ResidualBasedNewtonRaphsonStrategy` + `SkylineLUFactorizationSolver` or `AMGCLSolver`.

### 2.4 Verified Sign Conventions (Critical)
Verified against **three** independent sources in this repo:
1. `kratos/python_scripts/sympy_fe_utilities.py:460-496`:
   - `rhs[i] = d(functional)/d(v_i)` where `functional = ext - int = -F(u)`
   - `lhs[i,j] = -d(rhs[i])/d(u_j) = +dF_i/du_j`
2. `applications/ConvectionDiffusionApplication/custom_elements/laplacian_element.cpp:121-136`:
   - `LHS = +K = \int k \nabla N \cdot \nabla N`
   - `RHS = \int q N - K u = -F(u)`
3. `applications/StructuralMechanicsApplication/custom_elements/solid_elements/base_solid_element.cpp:1838-1855`:
   - `RHS = +\int N^T b - \int B^T \sigma = -F(u)`
   - `LHS = +\int B^T D B = +dF/du`

**Rule**: For a UFL residual form `F(u; v) = 0` (e.g., `inner(grad(u), grad(v))*dx - f*v*dx`) and Jacobian `J = ufl.derivative(F, u)`:
- `rLeftHandSideMatrix` receives **`+J`**
- `rRightHandSideVector` receives **`-F`**

---

## 3. Verified FEniCSx / UFCx ABI (`ffcx 0.12.0`, `basix 0.12.0`, `ufl 2026.3.0`)

### 3.1 `ufcx.h` (`.../site-packages/ffcx/codegeneration/ufcx.h`)
- **Kernel signature** (`ufcx.h:109-113`):
  ```c
  typedef void (*ufcx_tabulate_tensor_float64)(
      double* restrict A,
      const double* restrict w,
      const double* restrict c,
      const double* restrict coordinate_dofs,
      const int* restrict entity_local_index,
      const uint8_t* restrict quadrature_permutation,
      void* custom_data);
  ```
- **Accumulation semantics** (verified from generated C code): FFCx kernels **accumulate (`+=`)** into `A`; C++ **must zero** the local `A` buffer before calling the kernel.
- **Matrix layout** (verified numerically on asymmetric `Dx(u, 0) * v * dx`): **`A` is row-major**, `A[i * n_dofs + j] = dF_i / du_j` (row `i` = test function, col `j` = trial function).
- **Integral types** (`ufcx.h:53-60`): `cell = 0`, `exterior_facet = 1`, `interior_facet = 2`, `vertex = 3`, `ridge = 4`.
- **`ufcx_form` layout** (`ufcx.h:225-271`):
  - `form_integral_offsets[0..5]` slices `form_integrals` and `form_integral_ids` by `ufcx_integral_type` (default `dx`/`ds` has `id = -1`; tagged `dx(k)`/`ds(k)` has `id = k`).
  - `num_coefficients` and `original_coefficient_positions[0..num_coefficients-1]`: **Crucial finding** — `J = ufl.derivative(F, u)` may prune coefficients that drop out upon differentiation (e.g., linear source `f` or previous-step `u_n`), so `J`'s `w` buffer only holds `J`'s surviving coefficients packed contiguously! Therefore, **`KernelBundle` must store independent coefficient-packing tables for `F` and `J`**.
  - `num_constants`, `constant_ranks`, `constant_shapes`: `c` is a flat `double[]` concatenating all constants in `form.constants()` order (scalar = 1 double, vector `(d,)` = `d` doubles, tensor = product of shape). Store separate constant-packing tables for `F` and `J` as well.
- **JIT compilation** (`.../ffcx/codegeneration/jit.py:183-283, 381-456`):
  - `ffcx.codegeneration.jit.compile_forms([F, J], options=..., cache_dir=..., cffi_extra_compile_args=...)` invokes `ffcx.compiler.compile_ufl_objects(...)` and compiles C17 via `cffi`.
  - Default FFCx options (`ffcx.options.get_options()`): `{'language': 'C', 'scalar_type': 'float64', 'sum_factorization': 'auto', ...}`.
  - Function pointer extraction: `int(mod.ffi.cast("uintptr_t", integral.tabulate_tensor_float64))`.
  - **Lifetime rule**: The compiled CFFI module / `dlopen` handle MUST stay alive for as long as its `KernelBundle` is registered in `KernelRegistry` (keep a reference in Python's registry mirror, or in Phase 6 compile our own `.so` with `-O3 -fPIC -shared` and manage its `dlopen` handle directly in C++ RAII inside `KernelBundle` — even cleaner for MPI/cache/restart!).
- **Basix 0.12 API notes** (verified live):
  - `basix.cell.string_to_type` and `basix.cell.topological_dimension` do **not** exist in Basix 0.12. Use `getattr(basix.CellType, cell_name)` and `el.points.shape[1]` (or `len(basix.cell.sub_entity_connectivity(ct)) - 1`).

---

## 4. Verified Node-Permutation & Facet Tables (Kratos ↔ Basix)

Derived directly from `PointsLocalCoordinates()` in `kratos/geometries/*.h` vs `basix.create_element(ElementFamily.P, ct, deg, LagrangeVariant.equispaced).points` (with affine shift $\xi_b = \tfrac{1}{2}(\xi_k + 1)$ for Kratos's $[-1,1]^d$ vs Basix's $[0,1]^d$ on quads/hexes).

Convention:
- `basix_to_kratos[b] = k`: Basix local node `b` corresponds to Kratos `geometry[k]`. Used when **gathering** `coordinate_dofs` and nodal coefficients `w` from Kratos into Basix order: `coord_basix[b] = geom[basix_to_kratos[b]]`.
- `kratos_to_basix[k] = b`: inverse permutation. Used when **scattering** Basix-ordered results back to Kratos node order.

| Kratos Geometry (`file:line`) | Basix Cell & Degree | `basix_to_kratos[b]` | `kratos_to_basix[k]` | Basix Facets in **Kratos** Vertex IDs (`entity_local_index = 0, 1, ...`) |
|---|---|---|---|---|
| `Triangle2D3` (`triangle_2d_3.h:425-435`) | `triangle`, P1 | `[0, 1, 2]` | `[0, 1, 2]` | `0:[1,2], 1:[0,2], 2:[0,1]` |
| `Triangle2D6` (`triangle_2d_6.h:436-453`) | `triangle`, P2 | `[0, 1, 2, 4, 5, 3]` | `[0, 1, 2, 5, 3, 4]` | `0:[1,2], 1:[0,2], 2:[0,1]` |
| `Tetrahedra3D4` (`tetrahedra_3d_4.h:989-1008`) | `tetrahedron`, P1 | `[0, 1, 2, 3]` | `[0, 1, 2, 3]` | `0:[1,2,3], 1:[0,2,3], 2:[0,1,3], 3:[0,1,2]` |
| `Tetrahedra3D10` (`tetrahedra_3d_10.h:642-674`) | `tetrahedron`, P2 | `[0, 1, 2, 3, 9, 8, 5, 7, 6, 4]` | `[0, 1, 2, 3, 9, 6, 8, 7, 5, 4]` | `0:[1,2,3], 1:[0,2,3], 2:[0,1,3], 3:[0,1,2]` |
| `Quadrilateral2D4` (`quadrilateral_2d_4.h:412-425`) | `quadrilateral`, P1 | `[0, 1, 3, 2]` | `[0, 1, 3, 2]` | `0:[0,1], 1:[0,3], 2:[1,2], 3:[3,2]` |
| `Quadrilateral2D9` (`quadrilateral_2d_9.h:775-798`) | `quadrilateral`, P2 | `[0, 1, 3, 2, 4, 7, 5, 6, 8]` | `[0, 1, 3, 2, 4, 6, 7, 5, 8]` | `0:[0,1], 1:[0,3], 2:[1,2], 3:[3,2]` |
| `Hexahedra3D8` (`hexahedra_3d_8.h:469-507`) | `hexahedron`, P1 | `[0, 1, 3, 2, 4, 5, 7, 6]` | `[0, 1, 3, 2, 4, 5, 7, 6]` | `0:[0,1,3,2], 1:[0,1,4,5], 2:[0,3,4,7], 3:[1,2,5,6], 4:[3,2,7,6], 5:[4,5,7,6]` |
| `Hexahedra3D27` (`hexahedra_3d_27.h:536-650`) | `hexahedron`, P2 | `[0, 1, 3, 2, 4, 5, 7, 6, 8, 11, 12, 9, 13, 10, 15, 14, 16, 19, 17, 18, 20, 21, 24, 22, 23, 25, 26]` | `[0, 1, 3, 2, 4, 5, 7, 6, 8, 11, 13, 9, 10, 12, 15, 14, 16, 18, 19, 17, 20, 21, 23, 24, 22, 25, 26]` | `0:[0,1,3,2], 1:[0,1,4,5], 2:[0,3,4,7], 3:[1,2,5,6], 4:[3,2,7,6], 5:[4,5,7,6]` |

> [!WARNING]
> **Critical geometry details discovered during inspection:**
> 1. In `tetrahedra_3d_10.h:56-68`, the ASCII art disagrees visually with `PointsLocalCoordinates` at lines `642-674`; our table uses `PointsLocalCoordinates` (ground truth) and will be cross-checked against Kratos's own `ShapeFunctionsValues` in `test_permutations.py`.
> 2. In Kratos, `Triangle2D3::GenerateEdges()` (`triangle_2d_3.h:900-906`) uses opposite-vertex numbering while `Triangle2D6::GenerateEdges()` (`triangle_2d_6.h:704-711`) uses cyclic `(0,1), (1,2), (2,0)`! Therefore, facet matching for `ds` integrals **must match by vertex node-ID sets** against the Basix facet table above (never rely on Kratos's `GenerateEdges`/`GenerateFaces` index!).

---

## 5. DOF-Ordering, Coefficient Packing & `ds` Condition Architecture

### 5.1 UFCx vs Kratos DOF Ordering (Verified Live)
- **Scalar Lagrange** (`shape=()`): UFCx index `u = b` (`0..n_nodes-1` in Basix node order).
- **Vector Lagrange** (`shape=(d,)`): UFCx is **node-major (interleaved components)**: `u = b * d + c` (`c in 0..d-1`).
- **Mixed equal-order** (`mixed_element([E_0, E_1, ...])`, e.g. `(v, p)` P1-P1): UFCx is **sub-element-blocked** — all DOFs of `E_0` (interleaved by component per Basix node), followed by all DOFs of `E_1`, etc.
- **Kratos elemental ordering** (`BaseSolidElement::EquationIdVector`, `base_solid_element.cpp:318-350`): Node-major in **Kratos** node order (`k = 0..n_nodes-1`), interleaved across components/fields at each node.
- **Unifying representation in `KernelBundle`**:
  - `dof_vars`: ordered list of Kratos scalar `Variable<double>*` per node (e.g. `[TEMPERATURE]`, or `[DISPLACEMENT_X, DISPLACEMENT_Y]`, or `[VELOCITY_X, VELOCITY_Y, PRESSURE]`).
  - Elemental Kratos DOF index: `k_dof = k_node * num_dofs_per_node + field_slot`.
  - `ufc_to_kratos_dof[u_dof] = k_dof` (precomputed in Python once per form, length `num_dofs`).
  - Assembly scatter (zero-branch, works identically for scalar, vector, mixed, simplex, quad, hex):
    ```cpp
    // RHS: Kratos uses RHS = -F
    for (SizeType i = 0; i < n_dofs; ++i) {
        rRightHandSideVector[ufc_to_kratos[i]] = -b_ufc[i];
    }
    // LHS: Kratos uses LHS = +dF/du; A_ufc is row-major
    for (SizeType i = 0; i < n_dofs; ++i) {
        const SizeType ki = ufc_to_kratos[i];
        for (SizeType j = 0; j < n_dofs; ++j) {
            rLeftHandSideMatrix(ki, ufc_to_kratos[j]) = A_ufc[i * n_dofs + j];
        }
    }
    ```

### 5.2 Coefficient (`w`) and Constant (`c`) Tables
Each kernel (`F_cell`, `J_cell`, `F_facet[tag]`, `J_facet[tag]`) carries its own `KernelInputSpec`:
- `std::vector<CoeffBinding> coeffs`:
  - `enum class Source { NodalHistorical, NodalNonHistorical }`
  - `std::vector<const Variable<double>*> scalar_vars` (length 1 for scalar, `d` for vector `DISPLACEMENT_X/Y[/Z]`, or flat list for mixed sub-elements)
  - `std::vector<IndexType> sub_block_offsets` / `sub_block_ncomp` (handles scalar, vector, and mixed `Coefficient`s uniformly!)
  - `IndexType buffer_step` (`0` = current, `1` = previous step, etc.)
  - `IndexType w_offset` (offset into `w[]`)
  - `std::vector<IndexType> basix_to_kratos` (for that coefficient's space; equals cell permutation for equal-order spaces)
- `std::vector<ConstBinding> constants`:
  - `enum class Source { Properties, ProcessInfo, Literal }`
  - `enum class ValueType { Double, Array3, Vector }`
  - `const VariableData* p_var` (typed pointer resolved via `KratosComponents` at registration time — no string lookup during assembly!)
  - `IndexType c_offset`, `SizeType size` (e.g. `2` for 2D vector constant read from first 2 components of `array_1d<double, 3>`)
  - `std::vector<double> literal_values` (if `Source::Literal`)

### 5.3 Exterior Facet (`ds`) Integrals via `SandboxCondition`
FFCx `exterior_facet` kernels (`ufcx.h:82-83, 139-154`) require the **parent cell's** `coordinate_dofs`, the **parent cell's** `w`, and `entity_local_index[0] = basix_facet_idx`, and produce a **parent-cell-sized** vector `A[n_cell_dofs]` / matrix `A[n_cell_dofs * n_cell_dofs]`.
- **Design for `SandboxCondition`**:
  - Created on boundary sub-model-parts with standard Kratos boundary geometry (`Line2D2`, `Line2D3`, `Triangle3D3`, `Triangle3D6`, `Quadrilateral3D4`, `Quadrilateral3D9`).
  - Stores a pointer/reference to its parent `Element` (either via `NEIGHBOUR_ELEMENTS` / `mpParentElement`, populated once during `form.register(...)` or `Initialize()` by matching the condition's vertex node IDs against adjacent elements' Basix facet vertex sets) and `int mLocalFacetIndex` (Basix facet index `0..n_facets-1`) plus `int mSubdomainId` (for `ds(tag)`).
  - `EquationIdVector` and `GetDofList` return the **parent cell's DOFs** (matching the kernel's `n_cell_dofs` output — works for Neumann, Robin, `FacetNormal(mesh)`, AND Nitsche terms involving `grad(u)` on `ds`!).
  - `CalculateLocalSystem` gathers parent cell `coordinate_dofs` and `w`, passes `&mLocalFacetIndex` to `entity_local_index`, invokes the `exterior_facet` kernel(s) for `mSubdomainId`, and scatters `LHS` / `-RHS` with `ufc_to_kratos_dof`.
  - **Serialization**: `SandboxCondition` saves `mLocalFacetIndex`, `mSubdomainId`, `mKernelId` (and re-links `mpParentElement` from `NEIGHBOUR_ELEMENTS` or via `Initialize()` after restart).

### 5.4 Thread Safety, Kernel Lifetime & Serialization
- **No Python in assembly**: `SandboxElement` / `SandboxCondition` only invoke C function pointers stored in `const KernelBundle`. Scratch buffers (`coord_dofs`, `w`, `c`, `A_ufc`, `b_ufc`) are stack-allocated (`std::array` for small sizes with `std::vector` fallback) per call — 100% OpenMP thread-safe, zero heap churn in hot path, zero GIL.
- **Registry lookup**: `KernelRegistry` maps `int id -> std::shared_ptr<const KernelBundle>` (and `std::string key -> int id`) guarded by `std::shared_mutex`. `SandboxElement` caches `std::shared_ptr<const KernelBundle> mpBundle` in `Initialize()` (and lazily if null) so `CalculateLocalSystem` takes **zero locks**.
- **Shared library lifetime**: In Phase 3 (FFCx CFFI), Python keeps a strong reference to the CFFI module keyed by `kernel_id` until unregistered/process exit. In Phase 6 (standalone compile cache), C++ loads the compiled `.so` via `dlopen` (POSIX) / `LoadLibrary` (Win) owned by an RAII handle inside `KernelBundle`, with cache dir permissions `0700`, SHA-256 verification before `dlopen`, file lock, and MPI rank-0 compile + `DataCommunicator::Barrier()`.
- **Restart / Serialization**: `Properties` stores `SANDBOX_KERNEL_ID` (`int`) and `SANDBOX_KERNEL_KEY` (`std::string`). `SandboxElement::save/load` serializes `BaseClass` (`Element`) + `mKernelId` + `mKernelKey`. On restart in a new process, either the user calls `form.register(...)` (re-binding the key) or `KernelRegistry` resolves by `mKernelKey`.

---

## 6. Refined Target User API

```python
import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox
import ufl, basix.ufl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm

cell = "triangle"
V = basix.ufl.element("Lagrange", cell, 1)
mesh = ufl.Mesh(basix.ufl.element("Lagrange", cell, 1, shape=(2,)))
Vs = ufl.FunctionSpace(mesh, V)
u, v = ufl.Coefficient(Vs), ufl.TestFunction(Vs)
f = ufl.Constant(mesh)
F = ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx - f * v * ufl.dx

form = SandboxForm(
    F,
    unknown=u,                                     # or unknown=(v_u, p_u) for mixed
    variables={u: KM.TEMPERATURE},                 # supports (KM.TEMPERATURE, 1) for step 1,
                                                   # ("non_historical", KM.TEMPERATURE), etc.
    constants={f: ("Properties", KM.HEAT_FLUX)},   # or ("ProcessInfo", KM.DELTA_TIME) or float/array
    metadata={"quadrature_degree": 2},             # optional FFCx quadrature override
    use_current_coordinates=False,                 # False = GetInitialPosition() (Total Lagrangian / fixed mesh)
)
kernel_id = form.register(
    model_part,
    properties=model_part.GetProperties()[1],      # attaches SANDBOX_KERNEL_ID + SANDBOX_KERNEL_KEY
    element_name="SandboxPoisson",                 # optional alias; otherwise uses SandboxElement2D3N etc.
    boundary_sub_model_parts={1: bc_sub_mp},       # optional ds(tag) -> sub_model_part
)
```

- **Verified Kratos variable names**: `KM.TEMPERATURE`, `KM.HEAT_FLUX`, `KM.FACE_HEAT_FLUX`, `KM.CONDUCTIVITY`, `KM.SPECIFIC_HEAT`, `KM.DENSITY`, `KM.DISPLACEMENT`, `KM.VELOCITY`, `KM.PRESSURE`, `KM.VISCOSITY`, `KM.YOUNG_MODULUS`, `KM.POISSON_RATIO`, `KM.BODY_FORCE`, `KM.DELTA_TIME`.

---

## 7. Adjusted File Tree

```text
applications/SandboxApplication/
├── CMakeLists.txt                       # Standard Kratos app + kratos_add_gtests (NO FEniCS link dep)
├── README.md                            # Usage, optional FEniCSx versions, license note
├── PLAN.md                              # Copy of this plan (added in P1 after generator)
├── SandboxApplication.py                # Installed as KratosMultiphysics/SandboxApplication/__init__.py
├── python_registry_lists.py             # Generated by ApplicationGenerator
├── sandbox_application.h/.cpp           # Registers SANDBOX_KERNEL_ID/KEY + SandboxElement* + SandboxCondition*
├── sandbox_application_variables.h/.cpp # SANDBOX_KERNEL_ID (int), SANDBOX_KERNEL_KEY (std::string)
├── custom_elements/
│   └── sandbox_element.h/.cpp           # Single non-templated Element class across all 8 geometries
├── custom_conditions/
│   └── sandbox_condition.h/.cpp         # Exterior facet Condition linked to parent cell + Basix facet idx
├── custom_utilities/
│   ├── kernel_abi.h                     # Own BSD declaration of UFCx-compatible float64 fn ptr typedef
│   ├── kernel_bundle.h                  # KernelBundle, KernelInputSpec, CoeffBinding, ConstBinding
│   └── kernel_registry.h/.cpp           # Thread-safe singleton registry + dynamic element alias helper
├── custom_python/
│   ├── sandbox_python_application.cpp   # PYBIND11_MODULE(KratosSandboxApplication, m)
│   ├── add_custom_utilities_to_python.h/.cpp
│   └── add_custom_strategies_to_python.h/.cpp  # (from generator; keep thin or remove if unused)
├── python_scripts/                      # Installed directly into KratosMultiphysics/SandboxApplication/
│   ├── forms.py                         # SandboxForm front-end + registration & facet linking
│   ├── ffcx_backend.py                  # Lazy-imported UFL/FFCx/Basix compiler & pointer extractor
│   ├── geometry_maps.py                 # Verified Kratos<->Basix node & facet permutation tables
│   ├── compile_cache.py                 # Phase 6: SHA-256 key, 0700 dir, file lock, MPI rank-0 compile
│   ├── reference_backend.py             # Test-only pure NumPy/Basix reference evaluator
│   ├── problem.py                       # Convenience solver setup helpers (NR strategy, linear solver)
│   └── sympy_backend.py                 # Phase 8 (optional): BSD-only SymPy C kernel generator
└── tests/
    ├── test_SandboxApplication.py       # KratosUnittest suite entry point (small/nightly/validation/all)
    ├── test_permutations.py             # P3: Kratos vs Basix ref coords & shape functions (all 8 geoms)
    ├── test_poisson_mms.py              # P2/P3: P1/P2 tri/tet/quad/hex L2 & H1 convergence
    ├── test_compare_laplacian.py        # P2: SandboxElement vs LaplacianElement (tol 1e-10)
    ├── test_elasticity.py               # P3: Vector elasticity vs SmallDisplacement (tol 1e-10)
    ├── test_nonlinear_tangent.py        # P4: Nonlinear diffusion & neo-Hookean FD check (<1e-6) + NR
    ├── test_transient_heat.py           # P5: Buffer step 1/2, DELTA_TIME, BDF1/BDF2 temporal order
    ├── test_neumann_robin.py            # P5: ds integrals (Neumann, Robin, FacetNormal)
    ├── test_restart.py                  # P6: Serializer save/load round-trip
    ├── test_mpi_cache.py                # P6: Concurrent cache / MPI rank-0 compile test
    ├── test_stokes_ns.py                # P7: P1-P1 PSPG/SUPG Stokes & Navier-Stokes cavity + benchmark
    └── cpp_tests/
        ├── sandbox_fast_suite.h/.cpp    # KratosSandboxFastSuite : KratosCoreFastSuite
        └── test_sandbox_element.cpp     # P2: Analytic P1 Poisson C kernel + OpenMP thread-safety (no FEniCS)
```

*(Note: `CLAUDE.md` from the draft tree is omitted unless you specifically want it, since the repo uses `/AGENTS.md` and `agents/`.)*

---

## 8. Key Risks & Mitigations

1. **FFCx coefficient/constant pruning between `F` and `J`**: Verified live — `J` drops unused coefficients. *Mitigation*: Always inspect `ufcx_form.original_coefficient_positions` and `num_constants` independently for `F` and `J` and store separate `KernelInputSpec`s per kernel.
2. **Non-zeroed output buffer `A`**: FFCx kernels accumulate (`+=`). *Mitigation*: Always `std::fill` scratch `A`/`b` to `0.0` before each kernel call.
3. **Node & facet numbering mismatches** (especially `Tetrahedra3D10` and `Hexahedra3D27`, and Kratos's inconsistent `GenerateEdges` between `Triangle2D3` and `Triangle2D6`): *Mitigation*: Dedicated `test_permutations.py` comparing Kratos `Geometry::PointsLocalCoordinates` & `ShapeFunctionsValues` against Basix on all 8 geometries, and matching `ds` facets strictly by vertex node-ID sets.
4. **`Element::Check` / `GetDofList` with custom DOF lists**: `SandboxElement::Check` must validate that every variable in `dof_vars` and `coeffs` exists in nodal data/DOFs with sufficient buffer size (`step < buffer_size`), and every constant exists in `Properties`/`ProcessInfo`.
5. **Element alias registration & `Serializer`**: Dynamic `element_name` aliases registered in `KratosComponents<Element>` require stable prototype storage (`std::deque`/`std::unique_ptr` inside `KernelRegistry`) and careful cleanup/idempotency if registered twice with the same name.
6. **Build time & VM resources**: Compiling Kratos core + 4 applications (`LinearSolvers`, `ConvectionDiffusion`, `StructuralMechanics`, `FluidDynamics`) + `SandboxApplication` on 4 CPUs / 15 GiB RAM. *Mitigation*: Use `Ninja` + `ccache` + `-DKRATOS_GENERATE_PYTHON_STUBS=OFF` (or default) in `build/configure.sh`, starting in Phase 1 with `SandboxApplication` + `LinearSolversApplication` + `ConvectionDiffusionApplication` (and adding `StructuralMechanicsApplication` / `FluidDynamicsApplication` when needed for P3/P7, or all at once if preferred).
7. **MPI / Trilinos availability**: `mpirun` / `TrilinosApplication` are not currently installed on this VM. In Phase 6, we can test file-lock/rank-0 cache logic with Python `multiprocessing` + check whether MPI/Trilinos is desired/available.
8. **Licensing**: Zero FEniCSx source vendored. `kernel_abi.h` defines our own BSD-licensed C function-pointer typedef matching the binary calling convention; `ufl`/`ffcx`/`basix` are imported lazily inside `ffcx_backend.py` only when compiling UFL forms.

---

## 9. Phase Roadmap (Stop & Verify After Each)

- **P1 — Scaffold**: Install `libboost-all-dev` & `libeigen3-dev`, run `ApplicationGenerator("Sandbox")`, wire `kratos_add_gtests` in `CMakeLists.txt`, create `build/configure.sh`, build & install, verify `import KratosMultiphysics.SandboxApplication` and empty Python/C++ test suites pass.
- **P2 — C++ Core (No FEniCS)**: Implement `kernel_abi.h`, `kernel_bundle.h`, `kernel_registry.h/.cpp`, `sandbox_element.h/.cpp`, `sandbox_condition.h/.cpp`, pybind bindings. GTest with hand-written C P1 Poisson kernel (analytic matrix + OpenMP parallel assembly) + Python comparison vs `LaplacianElement` (`1e-10`).
- **P3 — FFCx Backend**: Implement `geometry_maps.py`, `ffcx_backend.py`, `forms.py`, `reference_backend.py`, `problem.py`. Tests: `test_permutations.py`, single-element tensor vs reference (`1e-12`), Poisson MMS P1/P2 across all 8 geometries ($L^2$ order $p+1$, $H^1$ order $p$), elasticity vs `SmallDisplacement` (`1e-10`).
- **P4 — Nonlinear**: `ufl.derivative` Jacobian, nonlinear diffusion + neo-Hookean hyperelasticity, central FD tangent check (`< 1e-6`), quadratic Newton convergence.
- **P5 — Time & Boundaries**: Historical buffer steps (`step=1,2`), `ProcessInfo` constants, `ds` exterior facets (`SandboxCondition` Neumann/Robin/`FacetNormal`), transient heat BDF1 (order 1) & BDF2 (order 2).
- **P6 — Robustness**: Standalone `.so` compile cache (SHA-256, `0700`, file lock, `dlopen` RAII, MPI rank-0 + barrier), rich compiler error diagnostics, `Serializer` restart round-trip test.
- **P7 — Stabilised Flow & Benchmarks**: Stokes & Navier-Stokes P1-P1 (PSPG/SUPG), lid-driven cavity vs `FluidDynamicsApplication`, assembly/compile/cache-hit benchmark table.
- **P8 (Optional) — SymPy Fallback Backend**: BSD-only SymPy C kernel generator emitting the same ABI for Poisson & elasticity, sharing the test suite.

---

## 10. Open Questions Before Phase 1

1. **Git branch**: The repo is currently on `mfront/application`. Should I create a new branch (e.g. `sandbox/ufl-jit-application` per `CONTRIBUTING.md:25`) from the current `HEAD`, or commit directly on the current branch?
2. **Applications to compile in `build/configure.sh`**: For Phase 1, should `build/configure.sh` build `SandboxApplication` + `LinearSolversApplication` + `ConvectionDiffusionApplication` first (faster initial build on 4 cores, then add `StructuralMechanicsApplication` in P3 and `FluidDynamicsApplication` in P7), or compile all 5 upfront?
3. **FEniCSx version series**: PyPI installed the latest consistent release (`ufl 2026.3.0`, `ffcx 0.12.0`, `basix 0.12.0`). Are you happy targeting `0.12.0` (while keeping `ufcx_tabulate_tensor_float64` ABI compatible with `0.10`/`0.11`), or would you prefer pinning `0.10.x` or `0.11.x`?
4. **System packages**: May I run `sudo apt-get install -y libboost-all-dev libeigen3-dev` at the start of Phase 1 so Kratos can configure and compile?
