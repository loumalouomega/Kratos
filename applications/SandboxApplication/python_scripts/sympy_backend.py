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
    """Compile a SymPyFormSpec into a SandboxKernelBundle (BSD-only path)."""
    try:
        import sympy as sp
    except ImportError as exc:
        raise ImportError(
            "The SymPy backend requires 'sympy'. Install it with: pip install sympy"
        ) from exc

    if form_spec.geometry not in GEOMETRY_SPECS:
        raise ValueError(f"Unknown geometry '{form_spec.geometry}'.")
    spec = GEOMETRY_SPECS[form_spec.geometry]
    dim = spec.dim
    n_nodes = spec.num_nodes
    val_size = int(form_spec.value_size)
    ndof = n_nodes * val_size

    # Symbols directly indexing the C ABI arrays `coordinate_dofs`, `w`, `c`
    # Use identity node permutation (Kratos order directly!) so coordinates & DOFs match 1:1.
    X = sp.Matrix(
        n_nodes,
        dim,
        lambda a, d: sp.Symbol(f"coordinate_dofs[{3 * a + d}]", real=True),
    )
    U = [sp.Symbol(f"w[{i}]", real=True) for i in range(ndof)]
    V = [sp.Symbol(f"__v_{i}", real=True) for i in range(ndof)]

    # Constant symbols mapped to c[offset]
    const_syms: Dict[str, Any] = {}
    c_off = 0
    for cname, _, _, c_vs in form_spec.constants:
        if c_vs == 1:
            const_syms[cname] = sp.Symbol(f"c[{c_off}]", real=True)
        else:
            const_syms[cname] = sp.Matrix(
                c_vs, 1, lambda i, _: sp.Symbol(f"c[{c_off + i}]", real=True)
            )
        c_off += c_vs

    xi_syms, N_ref, dN_ref = _reference_shape_functions(form_spec.geometry, sp)
    qpts, qwts = _quadrature_rule(form_spec.geometry)

    res_acc = [sp.S.Zero for _ in range(ndof)]
    jac_acc = [sp.S.Zero for _ in range(ndof * ndof)]

    for qpt, qwt in zip(qpts, qwts):
        subs = dict(zip(xi_syms, [sp.Float(v) for v in qpt]))
        N_q = [ni.subs(subs) for ni in N_ref]
        dN_dxi_q = dN_ref.subs(subs)  # (n_nodes, dim)

        # Jacobian J_ij = dX_i / dxi_j = sum_a X_{a,i} * dN_a/dxi_j
        J_mat = X.T * dN_dxi_q  # (dim, dim)
        detJ = J_mat.det()
        invJ_T = J_mat.inv().T
        # Spatial gradients: gradN(a, d) = dN_a / dX_d
        gradN = (invJ_T * dN_dxi_q.T).T  # (n_nodes, dim)

        if val_size == 1:
            u_q = sum(N_q[a] * U[a] for a in range(n_nodes))
            v_q = sum(N_q[a] * V[a] for a in range(n_nodes))
            grad_u_q = sp.Matrix(dim, 1, lambda d, _: sum(gradN[a, d] * U[a] for a in range(n_nodes)))
            grad_v_q = sp.Matrix(dim, 1, lambda d, _: sum(gradN[a, d] * V[a] for a in range(n_nodes)))
        else:
            u_q = sp.Matrix(
                val_size,
                1,
                lambda i, _: sum(N_q[a] * U[a * val_size + i] for a in range(n_nodes)),
            )
            v_q = sp.Matrix(
                val_size,
                1,
                lambda i, _: sum(N_q[a] * V[a * val_size + i] for a in range(n_nodes)),
            )
            grad_u_q = sp.Matrix(
                val_size,
                dim,
                lambda i, d: sum(gradN[a, d] * U[a * val_size + i] for a in range(n_nodes)),
            )
            grad_v_q = sp.Matrix(
                val_size,
                dim,
                lambda i, d: sum(gradN[a, d] * V[a * val_size + i] for a in range(n_nodes)),
            )

        integrand = form_spec.residual_integrand(u_q, grad_u_q, v_q, grad_v_q, const_syms)
        weighted = sp.Float(qwt) * sp.Abs(detJ) * integrand

        # Residual F_i = d(weighted)/dV_i (linear in test function V)
        # Jacobian J_ij = dF_i / dU_j
        for i in range(ndof):
            fi = sp.diff(weighted, V[i])
            res_acc[i] += fi
            for j in range(ndof):
                jac_acc[i * ndof + j] += sp.diff(fi, U[j])

    c_code = "\n\n".join(
        [
            "#include <math.h>",
            "#include <stdint.h>",
            _emit_c_function("sandbox_sympy_residual", res_acc, sp),
            _emit_c_function("sandbox_sympy_jacobian", jac_acc, sp),
        ]
    )

    so_path, cache_key, cache_hit, compile_time = compile_c_library(
        c_source=c_code,
        backend_name="sympy",
        package_versions={"sympy": str(sp.__version__)},
        cache_dir=cache_dir,
        form_description=form_name or f"sympy_{form_spec.geometry}",
        data_communicator=data_communicator,
        export_symbols=["sandbox_sympy_residual", "sandbox_sympy_jacobian"],
    )

    dyn_lib = Sandbox.SandboxDynamicLibrary(str(so_path))

    # Build SandboxKernelBundle with identity permutations (Kratos order natively)
    bundle = Sandbox.SandboxKernelBundle()
    bundle.key = f"sympy_{cache_key}"
    bundle.geometry_name = spec.kratos_name
    bundle.num_nodes = n_nodes
    bundle.num_dofs = ndof
    bundle.geom_basix_to_kratos = list(range(n_nodes))
    bundle.ufc_to_kratos_dof = list(range(ndof))

    dof_vars = _split_kratos_var_components(form_spec.unknown_var, val_size)
    for dv in dof_vars:
        bundle.add_dof_variable(dv)

    # Both residual and Jacobian read the same w (unknown) and c (constants)
    def _make_input_spec():
        in_spec = Sandbox.SandboxKernelInputSpec()
        cb = Sandbox.SandboxCoeffBinding()
        cb.w_offset = 0
        cb.source = Sandbox.SandboxCoeffSource.NodalHistorical
        cb.buffer_step = 0
        blk = Sandbox.SandboxCoeffBlock()
        for dv in dof_vars:
            blk.add_variable(dv)
        blk.basix_to_kratos = list(range(n_nodes))
        cb.add_block(blk)
        in_spec.add_coeff(cb)
        in_spec.num_w = ndof

        off = 0
        for _, src_tag, kvar, c_vs in form_spec.constants:
            kb = Sandbox.SandboxConstBinding()
            kb.c_offset = off
            kb.size = c_vs
            kb.source = (
                Sandbox.SandboxConstSource.ProcessInfo
                if src_tag.lower() == "processinfo"
                else Sandbox.SandboxConstSource.Properties
            )
            if c_vs == 1:
                kb.set_double_variable(kvar)
            else:
                kb.set_array3_variable(kvar)
            in_spec.add_const(kb)
            off += c_vs
        in_spec.num_c = off
        return in_spec

    bundle.cell_residual_inputs = _make_input_spec()
    bundle.cell_jacobian_inputs = _make_input_spec()
    bundle.set_cell_residual_ptr(dyn_lib.get_kernel_ptr("sandbox_sympy_residual"))
    bundle.set_cell_jacobian_ptr(dyn_lib.get_kernel_ptr("sandbox_sympy_jacobian"))
    bundle.set_library(dyn_lib)

    c_path = Path(so_path).with_suffix(".c")
    meta_consts = []
    off = 0
    for _, src_tag, kvar, c_vs in form_spec.constants:
        meta_consts.append({
            "source": "ProcessInfo" if src_tag.lower() == "processinfo" else "Properties",
            "value_type": "Double" if c_vs == 1 else "Array3",
            "var_name": kvar.Name(),
            "c_offset": int(off),
            "size": int(c_vs),
            "literal_values": [],
        })
        off += c_vs

    input_meta = {
        "num_w": int(ndof),
        "num_c": int(off),
        "coeffs": [
            {
                "source": "NodalHistorical",
                "buffer_step": 0,
                "w_offset": 0,
                "blocks": [
                    {
                        "scalar_vars": [dv.Name() for dv in dof_vars],
                        "basix_to_kratos": list(range(n_nodes)),
                    }
                ],
            }
        ],
        "constants": meta_consts,
    }

    export_meta = {
        "backend": "sympy",
        "geometry_name": spec.kratos_name,
        "boundary_geometry_name": spec.boundary_geometry_name,
        "dim": int(spec.dim),
        "num_nodes": int(n_nodes),
        "num_dofs": int(ndof),
        "use_current_coordinates": False,
        "is_complex": False,
        "dof_vars": [dv.Name() for dv in dof_vars],
        "dof_entries": [],
        "geom_basix_to_kratos": list(range(n_nodes)),
        "ufc_to_kratos_dof": list(range(ndof)),
        "c_path": str(c_path),
        "cell_residual_sym": "sandbox_sympy_residual",
        "cell_jacobian_sym": "sandbox_sympy_jacobian",
        "cell_residual_inputs": input_meta,
        "cell_jacobian_inputs": input_meta,
        "facet_residual_syms": {},
        "facet_jacobian_syms": {},
        "facet_residual_inputs": {"num_w": 0, "num_c": 0, "coeffs": [], "constants": []},
        "facet_jacobian_inputs": {"num_w": 0, "num_c": 0, "coeffs": [], "constants": []},
    }

    stats = {
        "backend": "sympy",
        "cache_key": cache_key,
        "cache_hit": cache_hit,
        "compile_time_s": compile_time,
        "so_path": str(so_path),
        "c_path": str(c_path),
        "export_meta": export_meta,
    }
    return bundle, spec, stats
