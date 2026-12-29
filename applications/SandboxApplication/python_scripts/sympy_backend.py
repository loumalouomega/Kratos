"""BSD-only SymPy fallback backend emitting the SandboxTabulateTensorFloat64 C ABI.

This backend has ZERO dependency on UFL, FFCx, or Basix. It differentiates a
quadrature-point variational residual integrand symbolically with SymPy, applies
common subexpression elimination (CSE), emits C99 code with the exact same
UFCx-compatible float64 ABI as the FFCx backend, and compiles it through
`compile_cache.compile_c_library`.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox

from .compile_cache import compile_c_library
from .geometry_maps import GEOMETRY_SPECS, GeometryMapSpec


@dataclass
class SymPyFormSpec:
    """Declarative specification for a quadrature-point SymPy variational form."""

    geometry: str
    unknown_var: Any
    value_size: int
    residual_integrand: Callable[..., Any]
    constants: List[Tuple[str, str, Any, int]] = field(default_factory=list)
    quadrature_order: int = 2


def _quadrature_rule(geometry: str) -> Tuple[List[Tuple[float, ...]], List[float]]:
    """Return Gauss quadrature points & weights on the reference cell (Kratos node order)."""
    if geometry == "Triangle2D3":
        # Order-2 3-point Dunavant rule on unit triangle (exact up to degree 2)
        return (
            [(1.0 / 6.0, 1.0 / 6.0), (2.0 / 3.0, 1.0 / 6.0), (1.0 / 6.0, 2.0 / 3.0)],
            [1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0],
        )
    if geometry == "Quadrilateral2D4":
        # 2x2 Gauss-Legendre on [-1, 1]^2 (exact up to Q3)
        g = 1.0 / (3.0 ** 0.5)
        return (
            [(-g, -g), (g, -g), (g, g), (-g, g)],
            [1.0, 1.0, 1.0, 1.0],
        )
    if geometry == "Tetrahedra3D4":
        # Order-2 4-point rule on unit tetrahedron
        a = (5.0 - (5.0 ** 0.5)) / 20.0
        b = (5.0 + 3.0 * (5.0 ** 0.5)) / 20.0
        w = 1.0 / 24.0
        return (
            [(a, a, a), (b, a, a), (a, b, a), (a, a, b)],
            [w, w, w, w],
        )
    raise ValueError(
        f"SymPy backend supports Triangle2D3, Quadrilateral2D4, Tetrahedra3D4; got '{geometry}'."
    )


def _reference_shape_functions(geometry: str, sp):
    """Return (xi_syms, N_list, dN_dxi_matrix) in Kratos reference coordinates & node order."""
    if geometry == "Triangle2D3":
        r, s = sp.symbols("xi0 xi1", real=True)
        N = [1 - r - s, r, s]
        xi = [r, s]
    elif geometry == "Quadrilateral2D4":
        r, s = sp.symbols("xi0 xi1", real=True)
        N = [
            sp.Rational(1, 4) * (1 - r) * (1 - s),
            sp.Rational(1, 4) * (1 + r) * (1 - s),
            sp.Rational(1, 4) * (1 + r) * (1 + s),
            sp.Rational(1, 4) * (1 - r) * (1 + s),
        ]
        xi = [r, s]
    elif geometry == "Tetrahedra3D4":
        r, s, t = sp.symbols("xi0 xi1 xi2", real=True)
        N = [1 - r - s - t, r, s, t]
        xi = [r, s, t]
    else:
        raise ValueError(f"Unsupported SymPy geometry '{geometry}'.")

    dN = sp.Matrix([[sp.diff(ni, xj) for xj in xi] for ni in N])  # (n_nodes, dim)
    return xi, N, dN


def _split_kratos_var_components(kratos_var, n_comp: int) -> List[Any]:
    if n_comp == 1:
        return [kratos_var]
    base_name = kratos_var.Name()
    return [KM.KratosGlobals.GetVariable(f"{base_name}_{s}") for s in ("X", "Y", "Z")[:n_comp]]


def _emit_c_function(fn_name: str, exprs: List[Any], sp) -> str:
    """Emit a C99 SandboxTabulateTensorFloat64 kernel for flat output array `A`."""
    replacements, reduced = sp.cse(exprs, symbols=sp.numbered_symbols("t"))
    lines = [
        f"void {fn_name}(double* A, const double* w, const double* c,",
        "                 const double* coordinate_dofs, const int* entity_local_index,",
        "                 const uint8_t* quadrature_permutation, void* custom_data) {",
        "    (void)w; (void)c; (void)coordinate_dofs;",
        "    (void)entity_local_index; (void)quadrature_permutation; (void)custom_data;",
    ]
    for sym, expr in replacements:
        lines.append(f"    const double {sym} = {sp.ccode(expr)};")
    for idx, expr in enumerate(reduced):
        lines.append(f"    A[{idx}] += {sp.ccode(expr)};")
    lines.append("}")
    return "\n".join(lines)


def compile_sympy_form_to_bundle(
    form_spec: SymPyFormSpec,
    cache_dir: Optional[Path] = None,
    data_communicator=None,
    form_name: str = "",
) -> Tuple[Sandbox.SandboxKernelBundle, GeometryMapSpec, Dict[str, Any]]:
    """Compile a SymPyFormSpec into a SandboxKernelBundle via the pure BSD pointwise native compiler.

    Supports all 8 Kratos geometries (Triangle2D3/2D6, Quadrilateral2D4/2D9,
    Tetrahedra3D4/3D10, Hexahedra3D8/3D27) with pre-SymPy caching and zero FEniCSx dependency.
    """
    try:
        import sympy as sp  # noqa: F401
    except ImportError as exc:
        raise ImportError(
            "The SymPy backend requires 'sympy'. Install it with: pip install sympy"
        ) from exc

    from . import dsl
    from .native_backend import compile_native_form_to_bundle

    if form_spec.geometry not in GEOMETRY_SPECS:
        raise ValueError(f"Unknown geometry '{form_spec.geometry}'.")

    mesh = dsl.Mesh(form_spec.geometry)
    val_size = int(form_spec.value_size)
    shape = (val_size,) if val_size > 1 else ()
    V = dsl.FunctionSpace(mesh, "Lagrange", degree=mesh.degree, shape=shape)
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")

    const_syms: Dict[str, Any] = {}
    const_bindings: Dict[Any, Any] = {}
    for cname, src_tag, kvar, c_vs in form_spec.constants:
        c_shape = (int(c_vs),) if int(c_vs) > 1 else ()
        c_obj = dsl.Constant(mesh, shape=c_shape, name=cname)
        const_syms[cname] = c_obj.as_sympy()
        const_bindings[c_obj] = (src_tag, kvar)

    integrand = form_spec.residual_integrand(
        u.as_sympy(), dsl.grad(u), v.as_sympy(), dsl.grad(v), const_syms
    )
    qdeg = max(int(form_spec.quadrature_order), 2 * mesh.degree)
    F = integrand * dsl.dx(metadata={"quadrature_degree": qdeg})

    bundle, spec, stats = compile_native_form_to_bundle(
        F=F,
        unknown=u,
        variables={u: form_spec.unknown_var},
        constants=const_bindings,
        metadata={"quadrature_degree": qdeg},
        cache_dir=cache_dir,
        data_communicator=data_communicator,
        form_name=form_name or f"sympy_{form_spec.geometry}",
    )
    stats["backend"] = "sympy"
    return bundle, spec, stats
