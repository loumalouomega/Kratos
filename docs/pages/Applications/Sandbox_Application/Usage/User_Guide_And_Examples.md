---
title: User Guide and Worked Examples
keywords: sandbox, examples, dsl, native, poisson, elasticity, neohookean, neumann, robin, bdf2, stokes, taylor-hood, dg, helmholtz, export_cpp, sympy
tags: [sandbox, usage, tutorial, examples, SandboxApplication]
sidebar: sandbox_application
summary: Worked Python examples covering the primary pure-BSD native DSL, nonlinear hyperelasticity, boundary conditions, transient BDF2, Taylor–Hood mixed flow, standalone C++20 export, ProjectParameters.json AnalysisStage, and optional UFL/FFCx extended spaces.
---

All examples below are exercised continuously in `applications/SandboxApplication/tests/`.

## 1. Linear Elasticity — Pure BSD-3-Clause Native DSL (No FEniCSx)

```python
import KratosMultiphysics as KM
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm

mesh = dsl.Mesh("Triangle2D3")
V = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
u, v = dsl.Coefficient(V), dsl.TestFunction(V)
E, nu, b = dsl.Constant(mesh), dsl.Constant(mesh), dsl.Constant(mesh, shape=(2,))

lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
mu = E / (2.0 * (1.0 + nu))
eps = dsl.sym(dsl.grad(u))
sigma = lam * dsl.tr(eps) * dsl.Identity(2) + 2.0 * mu * eps
F = (dsl.inner(sigma, dsl.sym(dsl.grad(v))) - dsl.dot(b, v)) * dsl.dx

form = SandboxForm(
    F,
    unknown=u,
    variables={u: KM.DISPLACEMENT},
    constants={
        E: ("Properties", KM.YOUNG_MODULUS),
        nu: ("Properties", KM.POISSON_RATIO),
        b: ("Properties", KM.BODY_FORCE),
    },
)  # backend="auto" selects "native" (pure BSD-3-Clause)
```

## 2. Nonlinear PDEs & 3D Neo-Hookean Hyperelasticity (`Tetrahedra3D10`)

`SandboxForm` computes the consistent Jacobian `J = dsl.derivative(F, unknown)` automatically. Use `metadata={"quadrature_degree": q}` to control quadrature precision on rational/logarithmic integrands:

```python
mesh = dsl.Mesh("Tetrahedra3D10")
V = dsl.FunctionSpace(mesh, degree=2, shape=(3,))
u, v = dsl.Coefficient(V), dsl.TestFunction(V)
E, nu = dsl.Constant(mesh), dsl.Constant(mesh)
lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
mu = E / (2.0 * (1.0 + nu))

F_def = dsl.Identity(3) + dsl.grad(u)
J_det = dsl.det(F_def)
I_c = dsl.tr(dsl.transpose(F_def) * F_def)
psi = 0.5 * mu * (I_c - 3) - mu * dsl.ln(J_det) + 0.5 * lam * (dsl.ln(J_det) ** 2)
F_res = dsl.derivative(psi * dsl.dx, u, v)

form = SandboxForm(
    F_res,
    unknown=u,
    variables={u: KM.DISPLACEMENT},
    constants={E: ("Properties", KM.YOUNG_MODULUS), nu: ("Properties", KM.POISSON_RATIO)},
    metadata={"quadrature_degree": 4},
)
```

## 3. Exterior Facet Integrals (`ds(tag)`, Neumann, Robin, `FacetNormal`)

```python
F = (
    dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx
    - g_neumann * v * dsl.ds(1)
    + alpha * (u - u_inf) * v * dsl.ds(2)
)
form = SandboxForm(F, unknown=u, variables={u: KM.TEMPERATURE}, constants=...)
# After creating SandboxCondition* entities in sub_neumann and sub_robin:
form.register(
    mp,
    properties=props,
    boundary_sub_model_parts={1: sub_neumann, 2: sub_robin},
)
```

## 4. Transient Problems (Previous Buffer Steps & `ProcessInfo`)

Bind previous time steps with `(VARIABLE, step)`, non-historical nodal fields with `("non_historical", VAR)`, and read `DELTA_TIME` / `TIME` from `ProcessInfo`:

```python
# BDF2 heat equation (requires mp.SetBufferSize(3))
F = (((1.5 * u - 2.0 * u_n + 0.5 * u_nm1) / dt) * v + kappa * dsl.inner(dsl.grad(u), dsl.grad(v)) - f * v) * dsl.dx
form = SandboxForm(
    F,
    unknown=u,
    variables={
        u: KM.TEMPERATURE,
        u_n: (KM.TEMPERATURE, 1),
        u_nm1: (KM.TEMPERATURE, 2),
        kappa: ("non_historical", KM.CONDUCTIVITY),
    },
    constants={
        dt: ("ProcessInfo", KM.DELTA_TIME),
        t: ("ProcessInfo", KM.TIME),
    },
)
```

## 5. Equal-Order Stabilised & Mixed-Order Taylor–Hood Flow (Pure BSD)

```python
# Mixed-order Taylor–Hood P2–P1 on Triangle2D6 (Q2–Q1 on Quadrilateral2D9 also supported)
mesh = dsl.Mesh("Triangle2D6")
V_u = dsl.FunctionSpace(mesh, degree=2, shape=(2,))
V_p = dsl.FunctionSpace(mesh, degree=1)
W = dsl.MixedFunctionSpace([V_u, V_p])
up, vq = dsl.Coefficient(W), dsl.TestFunction(W)
u, p = dsl.split(up)
v, q = dsl.split(vq)

F_stokes = (
    mu * dsl.inner(dsl.grad(u), dsl.grad(v))
    - p * dsl.div(v)
    - q * dsl.div(u)
    - dsl.dot(b, v)
) * dsl.dx

form = SandboxForm(
    F_stokes,
    unknown=up,
    variables={up: (KM.VELOCITY, KM.PRESSURE)},
    constants={mu: ("Properties", KM.DYNAMIC_VISCOSITY), b: ("Properties", KM.BODY_FORCE)},
)
```

## 6. Exporting Prototyped Forms to Standalone Kratos C++20 Code

Once validated, bake any `SandboxForm` into standalone C++20 files with zero dependency on `SandboxApplication` or `ufcx.h`:

```python
# Kernel mode (works with native, sympy, or ffcx forms; includes conditions if ds present)
form.export_cpp("generated_cpp/", "MyPoissonElement", mode="kernel")

# Kratos-classic symbolic Gauss-point mode (directly from dsl.Form OR SymPyFormSpec)
form.export_cpp("generated_cpp/", "MySymbolicElement", mode="sympy_gauss")

# Multi-geometry templated element class: MyElement<TDim, TNumNodes>
SandboxForm.export_templated_cpp(
    [form_2d3n, form_3d4n],
    "generated_templated/",
    "MyTemplatedPoisson",
    mode="sympy_gauss",  # or mode="kernel"
)
```

## 7. Standard Kratos `ProjectParameters.json` Workflow (`SandboxAnalysis`)

```python
from KratosMultiphysics.SandboxApplication.sandbox_analysis import SandboxAnalysis

model = KM.Model()
analysis = SandboxAnalysis(model, parameters, form_factory=build_my_form)
analysis.Run()
```

## 8. Extended Spaces, 27 Geometries, IGA NURBS & Optional UFL / FFCx Fallback

All extended spaces and integrals work natively in the **pure BSD-3-Clause `dsl` + `native` backend** (with zero FEniCSx dependency), and are also supported by the optional `ffcx` fallback for legacy `ufl.Form` scripts:

- **Discontinuous Galerkin (`DG` / `DG0`–`DG2` + `dS`)** interior facet `avg`/`jump`/`u('+')`/`u('-')` integrals,
- **$H(\mathrm{div})$ (`RT1`) and $H(\mathrm{curl})$ (`N1curl`)** Piola spaces with automatic edge-orientation `SetDofTransform`,
- **`complex128` frequency-domain forms** (e.g. Helmholtz with `dsl.conj` / sesquilinear `dsl.inner` and absorbing Robin BCs mapped to real `(RE, IM)` Kratos variable pairs),
- **All 27 Kratos geometries**: 1D curves (`Line2D2/2D3/2D4/2D5/3D2/3D3`), 2D/3D volumes & serendipity (`Triangle2D3/2D6/2D10/2D15`, `Quadrilateral2D4/2D8/2D9`, `Tetrahedra3D4/3D10`, `Hexahedra3D8/3D20/3D27`, `Prism3D6/3D15`, `Pyramid3D5/3D13`), and 3D embedded surfaces (`Triangle3D3/3D6`, `Quadrilateral3D4/3D8/3D9` for Laplace–Beltrami / membrane / shell formulations), plus pure-BSD **IGA NURBS** (`iga_nurbs.py`).

See `applications/SandboxApplication/tests/test_native_dsl.py`, `test_extended_spaces.py`, and `test_higher_order_serendipity_nurbs.py` for complete runnable examples of each.

## 9. Stabilized Formulations, VMS Subscales (ASGS / OSS / DSS) & Discontinuity Capturing

`KratosMultiphysics.SandboxApplication.stabilization` provides pure BSD-3-Clause composable stabilization building blocks on top of `dsl.MetricTensor`, `dsl.hessian`/`dsl.laplacian`, `dsl.FacetArea`/`dsl.FacetDiameter`, `dsl.stop_grad`, and `dsl.GaussPointState`:

```python
from KratosMultiphysics.SandboxApplication import dsl, stabilization as stab
from KratosMultiphysics.SandboxApplication.forms import SandboxForm

mesh = dsl.Mesh("Triangle2D3")
W = dsl.MixedFunctionSpace(mesh, [dsl.FunctionSpace(mesh, shape=(2,)), dsl.FunctionSpace(mesh)])
up, vq = dsl.Coefficient(W), dsl.TestFunction(W)
u, p = dsl.split(up)
v, q = dsl.split(vq)
u_n = dsl.Coefficient(dsl.FunctionSpace(mesh, shape=(2,)), name="u_n")
u_ss_old = dsl.GaussPointState(mesh, shape=(2,), offset=0, name="u_ss_old")
rho, mu, dt = dsl.Constant(mesh), dsl.Constant(mesh), dsl.Constant(mesh)

integrand, gp_updates = stab.navier_stokes_dss(
    u, p, v, q, rho, mu, dsl.as_vector([0.0, 0.0]), mesh,
    dt=dt, u_n=u_n, u_ss_old=u_ss_old,
)
form = SandboxForm(
    integrand * dsl.dx,
    unknown=up,
    variables={up: (KM.VELOCITY, KM.PRESSURE), u_n: (KM.VELOCITY, 1)},
    constants={rho: ("Properties", KM.DENSITY), mu: ("Properties", KM.DYNAMIC_VISCOSITY), dt: ("ProcessInfo", KM.DELTA_TIME)},
    gp_state_updates=gp_updates,
)
```

Also included: `advection_diffusion_supg`, `advection_diffusion_gls` (with `-kappa*laplacian` on P2/Q2), `yzbeta_shock_capturing`, `codina_crosswind_dc`, `cip_gradient_jump` (`dS`), `mixed_up_elasticity_stabilized` (`method="fic"|"ppp"|"bbar"`), `biot_consolidation_stabilized`, `helmholtz_gls`, and `L2ProjectionProcess` for Orthogonal Subgrid Scales (OSS). See `applications/SandboxApplication/tests/test_stabilization.py` for full runnable benchmarks.

## 10. Separate Mass & Damping Kernels (Dynamic & `Kratos::Future` Schemes)

Pass optional `mass_form` and `damping_form` (including boundary `ds(tag)` viscous dampers or added-mass terms) to populate `CalculateMassMatrix`, `CalculateDampingMatrix`, `CalculateLumpedMassVector`, `GetFirstDerivativesVector`, and `GetSecondDerivativesVector` on `SandboxElement`, `SandboxCondition`, and exported C++20 classes:

```python
du = dsl.TrialFunction(V)
F_stat = dsl.inner(sigma(u), eps(v)) * dsl.dx - tx * v[0] * dsl.ds(1)
M_form = rho * dsl.dot(du, v) * dsl.dx
D_form = (
    alpha_r * rho * dsl.dot(du, v) * dsl.dx
    + beta_r * dsl.inner(sigma(du), eps(v)) * dsl.dx
    + c_lysmer * dsl.dot(du, v) * dsl.ds(1)
)
form = SandboxForm(
    F_stat,
    unknown=u,
    variables={u: KM.DISPLACEMENT},  # auto-infers VELOCITY & ACCELERATION
    constants={...},
    mass_form=M_form,
    damping_form=D_form,
)
# Works directly with ResidualBasedBossakDisplacementScheme,
# ResidualBasedBDFDisplacementScheme, Kratos::Future::BDFScheme, and modal solvers.
```

See `applications/SandboxApplication/tests/test_dynamics_future.py` for elastodynamics, boundary Lysmer–Kuhlemeyer damping, modal frequencies, `Kratos::Future::BDFScheme`, and dynamic `export_cpp(mode="kernel")` examples.

## 11. Elemental Post-Processing, `VtkOutput` & A Posteriori Error Estimators

Pass optional `postprocess={KRATOS_VAR: expr_or_integral}` (and optional `postprocess_integration_method="GI_GAUSS_2"`) to compile lightweight C99 kernels hooked into `SandboxElement::CalculateOnIntegrationPoints(...)` and `SandboxElement::Calculate(...)`:

```python
eps = dsl.sym(dsl.grad(u))
sigma = 2.0 * mu * eps + lam * dsl.tr(eps) * dsl.Identity(2)
form = SandboxForm(
    dsl.inner(sigma, dsl.sym(dsl.grad(v))) * dsl.dx,
    unknown=u,
    variables={u: KM.DISPLACEMENT},
    postprocess={
        KM.CAUCHY_STRESS_VECTOR: dsl.voigt_stress(sigma),      # GP vector (CalculateOnIntegrationPoints)
        KM.CAUCHY_STRESS_TENSOR: sigma,                        # GP 2x2 matrix
        SMA.VON_MISES_STRESS: dsl.von_mises(sigma),            # GP scalar -> VtkOutput / GiD
        KM.ERROR_RATIO: 0.5 * dsl.inner(sigma, eps) * dsl.dx,  # Elemental integral -> elem.Calculate(...)
    },
)
# Directly usable with KratosMultiphysics.VtkOutput:
#   "gauss_point_variables_in_elements": ["CAUCHY_STRESS_VECTOR", "VON_MISES_STRESS"]
#   "gauss_point_variables_extrapolated_to_nodes": ["VON_MISES_STRESS"]
```

See `applications/SandboxApplication/tests/test_postprocessing.py` for 2D/3D elasticity vs `SmallDisplacementElement`, `VtkOutput`, P2 residual-based a posteriori error estimation, 3D Neo-Hookean `GI_GAUSS_3`, and standalone C++20 post-processing export.

## 12. High-Level `dsl.constitutive_law` Bridge (Kratos `ConstitutiveLaw` Coupling)

Use `dsl.constitutive_law(strain, *, deformation_gradient=None, stress_measure="Cauchy", strain_size=None, voigt_output=False)` to invoke any Kratos `ConstitutiveLaw` attached to `Properties[CONSTITUTIVE_LAW]` directly inside pure-BSD C99 JIT kernels (zero Python/GIL during assembly, automatic consistent tangent via SymPy `fdiff`, and automatic `InitializeSolutionStep` / `FinalizeSolutionStep` history commit for stateful plasticity/damage laws):

```python
import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm

# Small-strain or thermo-elastic / stateful damage
mesh = dsl.Mesh("Quadrilateral2D4")
V = dsl.FunctionSpace(mesh, shape=(2,))
u, v = dsl.Coefficient(V), dsl.TestFunction(V)
sigma = dsl.constitutive_law(dsl.sym(dsl.grad(u)))  # calls Properties[CONSTITUTIVE_LAW]

form = SandboxForm(
    dsl.inner(sigma, dsl.sym(dsl.grad(v))) * dsl.dx,
    unknown=u,
    variables={u: KM.DISPLACEMENT},
    metadata={"quadrature_degree": 2},
    postprocess={KM.CAUCHY_STRESS_VECTOR: dsl.voigt_stress(sigma)},
)
props[KM.CONSTITUTIVE_LAW] = SMA.LinearElasticPlaneStrain2DLaw()  # or any stateful / anisotropic / MFront CL

# Finite-strain Total Lagrangian (exact material + geometric stiffness automatically differentiated):
F_def = dsl.Identity(2) + dsl.grad(u)
E_gl = 0.5 * (dsl.transpose(F_def) * F_def - dsl.Identity(2))
S_pk2 = dsl.constitutive_law(E_gl, deformation_gradient=F_def, stress_measure="PK2")
F_tl = dsl.inner(S_pk2, dsl.sym(dsl.transpose(F_def) * dsl.grad(v))) * dsl.dx
```

See `applications/SandboxApplication/tests/test_constitutive_law_bridge.py` for 2D/3D/anisotropic laws, coupled thermo-elasticity, finite-strain PK2, stateful cyclic damage, and standalone C++20 `export_cpp(mode="kernel")` examples.




