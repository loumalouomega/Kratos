---
title: User Guide and Worked Examples
keywords: sandbox, examples, poisson, elasticity, neohookean, neumann, robin, bdf2, stokes, navier-stokes, sympy
tags: [sandbox, usage, tutorial, examples, SandboxApplication]
sidebar: sandbox_application
summary: Worked Python examples covering linear and nonlinear PDEs, boundary conditions, time integration, stabilised mixed flow, and the BSD-only SymPy backend.
---

All examples below are exercised continuously in `applications/SandboxApplication/tests/`.

## 1. Linear Elasticity (Vector Space)

```python
import KratosMultiphysics as KM
import basix.ufl, ufl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm

mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
u, v = ufl.Coefficient(V), ufl.TestFunction(V)
E, nu, b = ufl.Constant(mesh), ufl.Constant(mesh), ufl.Constant(mesh, shape=(2,))

lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
mu = E / (2.0 * (1.0 + nu))
eps = ufl.sym(ufl.grad(u))
sigma = lam * ufl.tr(eps) * ufl.Identity(2) + 2.0 * mu * eps
F = (ufl.inner(sigma, ufl.sym(ufl.grad(v))) - ufl.dot(b, v)) * ufl.dx

form = SandboxForm(
    F,
    unknown=u,
    variables={u: KM.DISPLACEMENT},
    constants={
        E: ("Properties", KM.YOUNG_MODULUS),
        nu: ("Properties", KM.POISSON_RATIO),
        b: ("Properties", KM.BODY_FORCE),
    },
)
```

## 2. Nonlinear PDEs & Neo-Hookean Hyperelasticity

`SandboxForm` computes `J = ufl.derivative(F, unknown)` automatically. Use `metadata={"quadrature_degree": q}` to avoid quadrature-degree explosion on rational/logarithmic nonlinear integrands:

```python
I = ufl.Identity(3)
F_def = I + ufl.grad(u)
J_det = ufl.det(F_def)
I_c = ufl.tr(F_def.T * F_def)
psi = 0.5 * mu * (I_c - 3) - mu * ufl.ln(J_det) + 0.5 * lam * (ufl.ln(J_det) ** 2)
F_res = ufl.derivative(psi * ufl.dx, u, v)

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
    ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
    - g_neumann * v * ufl.ds(1)
    + alpha * (u - u_inf) * v * ufl.ds(2)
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

Bind previous time steps with `(VARIABLE, step)` and read `DELTA_TIME` / `TIME` from `ProcessInfo`:

```python
# BDF2 heat equation (requires mp.SetBufferSize(3))
F = (((1.5 * u - 2.0 * u_n + 0.5 * u_nm1) / dt) * v + ufl.inner(ufl.grad(u), ufl.grad(v)) - f * v) * ufl.dx
form = SandboxForm(
    F,
    unknown=u,
    variables={
        u: KM.TEMPERATURE,
        u_n: (KM.TEMPERATURE, 1),
        u_nm1: (KM.TEMPERATURE, 2),
    },
    constants={
        dt: ("ProcessInfo", KM.DELTA_TIME),
        t: ("ProcessInfo", KM.TIME),
    },
)
```

Non-historical nodal data is bound via `("non_historical", KM.CONDUCTIVITY)`.

## 5. Equal-Order Mixed Spaces (Stabilised Stokes / Navier-Stokes)

```python
V_u = basix.ufl.element("Lagrange", "triangle", 1, shape=(2,))
V_p = basix.ufl.element("Lagrange", "triangle", 1)
W = ufl.FunctionSpace(mesh, basix.ufl.mixed_element([V_u, V_p]))
up, vq = ufl.Coefficient(W), ufl.TestFunction(W)
u, p = ufl.split(up)
v, q = ufl.split(vq)

# Pass a tuple of Kratos variables matching the mixed sub-elements:
form = SandboxForm(
    F_ns,
    unknown=up,
    variables={up: (KM.VELOCITY, KM.PRESSURE)},
    constants={rho: ("Properties", KM.DENSITY), mu: ("Properties", KM.DYNAMIC_VISCOSITY)},
    metadata={"quadrature_degree": 3},
)
```

## 6. BSD-Only SymPy Fallback Backend

```python
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.sympy_backend import SymPyFormSpec

def poisson_integrand(u, grad_u, v, grad_v, c):
    return c["k"] * (grad_u.T * grad_v)[0] - c["f"] * v

spec = SymPyFormSpec(
    geometry="Triangle2D3",
    unknown_var=KM.TEMPERATURE,
    value_size=1,
    residual_integrand=poisson_integrand,
    constants=[
        ("k", "Properties", KM.CONDUCTIVITY, 1),
        ("f", "Properties", KM.HEAT_FLUX, 1),
    ],
)
form = SandboxForm(spec, backend="sympy")
form.register(mp, properties=props, element_name="SandboxSymPyPoisson")
```
