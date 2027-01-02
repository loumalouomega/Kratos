"""Pure BSD-3-Clause discrete adjoint and parameter/shape sensitivity engine for SandboxApplication.

Uses Kratos's exact adjoint & sensitivity conventions:
  - Primal residual: `F(u, s) = 0`, Kratos residual `r = -F`, primal Jacobian `K = dF/du = -dr/du`.
  - Element::CalculateFirstDerivativesLHS returns `(dr/du)^T = -K^T`.
  - Element::CalculateSensitivityMatrix(s) returns `S_s = (dr/ds)^T = -(dF/ds)^T`.
  - Discrete adjoint system (homogeneous Dirichlet on fixed primal DOFs):
        `(-K^T) * lambda = -(dJ/du)^T`  <=>  `K^T * lambda = (dJ/du)^T`.
  - Total sensitivity:
        `dJ/ds = dJ/ds_partial + S_s * lambda = dJ/ds_partial - (dF/ds)^T * lambda`.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import sympy as sp

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox

from .compile_cache import compile_c_library, get_default_cache_dir
from .dsl import (
    Coefficient,
    Constant,
    Form,
    TestFunction,
    _SYMBOL_OWNER_MAP,
    _to_sympy,
    derivative as dsl_derivative,
    unwrap_stop_grad,
)
from .forms import SandboxForm
from .native_backend import (
    _build_coeff_binding,
    _build_const_binding,
    _generate_integral_c_kernels,
    _generate_postprocess_c_kernel,
    _generate_scalar_shape_derivative_c_kernel,
    _normalize_parameter_sensitivities,
    _parse_var_spec,
    _sanitize_c_ident,
    _split_kratos_var_components,
)
from .reference_elements import make_cell_quadrature


def _collect_cell_integrand(form: Form, default_qdeg: int) -> Tuple[sp.Expr, int]:
    total = sp.S.Zero
    qdeg = default_qdeg
    found = False
    for itg in form.integrals():
        if itg.integral_type != "cell":
            raise ValueError(
                f"Objective functional must use cell integrals (dx), got '{itg.integral_type}'."
            )
        total = total + itg.integrand
        if "quadrature_degree" in itg.metadata:
            qdeg = max(qdeg, int(itg.metadata["quadrature_degree"]))
        found = True
    if not found:
        raise ValueError("Objective functional has no integrals.")
    return total, qdeg


class SandboxAdjointSensitivity:
    """Discrete adjoint solver and parameter/shape sensitivity evaluator for `SandboxForm`."""

    def __init__(
        self,
        primal_form: SandboxForm,
        objective_form: Form,
        design_parameters: Optional[Any] = None,
        shape_sensitivity: bool = False,
        cache_dir: Optional[Path] = None,
    ):
        if not isinstance(primal_form, SandboxForm):
            raise TypeError("primal_form must be a SandboxForm.")
        if not isinstance(primal_form.residual_form, Form):
            raise TypeError("SandboxAdjointSensitivity requires a pure-BSD dsl.Form primal SandboxForm.")
        if not isinstance(objective_form, Form):
            raise TypeError("objective_form must be a scalar dsl.Form (e.g. integrand * dsl.dx).")

        self.primal_form = primal_form
        self.objective_form = objective_form
        self.shape_sensitivity = bool(shape_sensitivity)
        self.cache_dir = Path(cache_dir) if cache_dir is not None else (
            Path(primal_form.cache_dir) if primal_form.cache_dir is not None else get_default_cache_dir()
        )

        # Resolve design parameters from explicit argument or primal_form.parameter_sensitivities
        raw_params = design_parameters if design_parameters is not None else primal_form.parameter_sensitivities
        self.design_params: List[Tuple[str, Constant]] = _normalize_parameter_sensitivities(
            raw_params, primal_form.constants
        )
        self._design_var_objects: Dict[str, Any] = {}
        for dname, _ in self.design_params:
            if KM.KratosGlobals.HasVariable(dname):
                self._design_var_objects[dname] = KM.KratosGlobals.GetVariable(dname)

        # Compile auxiliary objective kernels (J, dJ/du, dJ/dp, dJ/dX) into a helper bundle
        self._obj_bundle: Optional[Sandbox.SandboxKernelBundle] = None
        self._obj_kernel_id: int = -1
        self._compile_objective_bundle()

    def _compile_objective_bundle(self) -> None:
        pf = self.primal_form
        unknown: Coefficient = pf.unknown
        mesh = pf.residual_form.mesh
        spec = mesh.spec
        default_qdeg = int(pf.metadata.get("quadrature_degree", 2 * spec.degree + 2))
        j_expr, j_qdeg = _collect_cell_integrand(self.objective_form, default_qdeg)

        # Build DOF layout matching primal_form
        u_blocks = unknown.space.blocks
        _, raw_u_vars, _ = _parse_var_spec(pf.variables[unknown])
        per_block_u_vars = [raw_u_vars] if len(u_blocks) == 1 else list(raw_u_vars)

        is_equal_order = all(blk.degree == mesh.degree and blk.num_nodes == spec.num_nodes for blk in u_blocks)
        dof_vars: List[Any] = []
        dof_entries: List[Tuple[int, Any]] = []
        dof_map_per_block: List[List[List[int]]] = []
        if is_equal_order:
            slot_starts: List[int] = []
            for blk, kvar in zip(u_blocks, per_block_u_vars):
                slot_starts.append(len(dof_vars))
                dof_vars.extend(_split_kratos_var_components(kvar, blk.value_size, is_complex=False))
            n_per_node = len(dof_vars)
            num_dofs = spec.num_nodes * n_per_node
            for blk, s0 in zip(u_blocks, slot_starts):
                dof_map_per_block.append([
                    [a * n_per_node + s0 + c for c in range(blk.value_size)]
                    for a in range(blk.num_nodes)
                ])
        else:
            per_blk_comps = [
                _split_kratos_var_components(kvar, blk.dofs_per_node, is_complex=False)
                for blk, kvar in zip(u_blocks, per_block_u_vars)
            ]
            lookup: Dict[Tuple[int, int, int], int] = {}
            for k_node in range(spec.num_nodes):
                for b_idx, (blk, comp_vars) in enumerate(zip(u_blocks, per_blk_comps)):
                    if k_node in blk.kratos_nodes:
                        for c, cv in enumerate(comp_vars):
                            lookup[(b_idx, k_node, c)] = len(dof_entries)
                            dof_entries.append((k_node, cv))
            num_dofs = len(dof_entries)
            for b_idx, blk in enumerate(u_blocks):
                dof_map_per_block.append([
                    [lookup[(b_idx, k_node, c)] for c in range(blk.dofs_per_node)]
                    for k_node in blk.kratos_nodes
                ])

        self._dof_vars = dof_vars
        self._dof_entries = dof_entries
        self._num_dofs = num_dofs
        self._spec = spec

        # Collect coefficients & constants needed by objective_form and design_params
        coeffs_map: Dict[int, Coefficient] = {unknown.count(): unknown}
        consts_map: Dict[int, Constant] = {}
        for c in self.objective_form.coefficients():
            coeffs_map[c.count()] = c
        for k in self.objective_form.constants():
            consts_map[k.count()] = k
        for _, p_c in self.design_params:
            consts_map[p_c.count()] = p_c
        ordered_coeffs = [coeffs_map[k] for k in sorted(coeffs_map.keys())]
        ordered_consts = [consts_map[k] for k in sorted(consts_map.keys())]

        in_spec = Sandbox.SandboxKernelInputSpec()
        coeff_w_offsets: Dict[int, int] = {}
        w_off = 0
        for coeff in ordered_coeffs:
            coeff_w_offsets[coeff.count()] = w_off
            cb, _, w_off = _build_coeff_binding(coeff, pf.variables[coeff], w_off, is_complex=False)
            in_spec.add_coeff(cb)
        in_spec.num_w = w_off

        const_c_offsets: Dict[int, int] = {}
        c_off = 0
        for const in ordered_consts:
            const_c_offsets[const.count()] = c_off
            kb, _, c_off = _build_const_binding(const, pf.constants[const], c_off, is_complex=False)
            in_spec.add_const(kb)
        in_spec.num_c = c_off

        # Compute dJ/du symbolically via dsl.derivative
        v_obj = TestFunction(unknown.space, name="_v_obj")
        dJ_du_form = dsl_derivative(self.objective_form, unknown, v_obj)
        dJ_du_expr, _ = _collect_cell_integrand(dJ_du_form, j_qdeg)

        c_parts = [
            "#include <math.h>",
            "#include <stddef.h>",
            "#include <stdint.h>",
        ]
        export_syms: List[str] = []

        # 1. Scalar objective value J (elemental integral)
        qpts, qwts = make_cell_quadrature(spec.kratos_name, j_qdeg)
        j_val_sym = "sandbox_obj_value"
        c_parts.append(_generate_postprocess_c_kernel(
            j_val_sym, "elemental_integral", [_to_sympy(j_expr)], spec, mesh, qpts, qwts,
            ordered_coeffs, coeff_w_offsets, ordered_consts, const_c_offsets, [],
        ))
        export_syms.append(j_val_sym)

        # 2. Objective partial w.r.t. u: dJ/du (stored as cell_residual_fn -> RHS = -dJ/du!)
        dj_du_sym = "sandbox_obj_dj_du"
        dj_du_code, has_dj_du, _, _ = _generate_integral_c_kernels(
            dj_du_sym, "_unused_obj_jac", "cell", dJ_du_expr, spec, unknown, v_obj,
            ordered_coeffs, coeff_w_offsets, ordered_consts, const_c_offsets,
            dof_map_per_block, num_dofs, j_qdeg, is_complex=False,
            emit_residual=True, emit_jacobian=False,
        )
        if not has_dj_du:
            dj_du_code = (
                f"void {dj_du_sym}(double* A, const double* w, const double* c,\n"
                "    const double* coordinate_dofs, const int* entity_local_index,\n"
                "    const uint8_t* quadrature_permutation, void* custom_data) {\n"
                "  (void)A; (void)w; (void)c; (void)coordinate_dofs;\n"
                "  (void)entity_local_index; (void)quadrature_permutation; (void)custom_data;\n"
                "}"
            )
        c_parts.append(dj_du_code)
        export_syms.append(dj_du_sym)

        # 3. Objective partial w.r.t. each scalar design parameter p: dJ/dp (elemental integral)
        param_obj_syms: Dict[str, str] = {}
        j_unwrapped = unwrap_stop_grad(_to_sympy(j_expr))
        for dname, const_obj in self.design_params:
            psym = f"sandbox_obj_dj_dp_{_sanitize_c_ident(dname)}"
            dj_dp = sp.diff(j_unwrapped, const_obj._syms[0])
            c_parts.append(_generate_postprocess_c_kernel(
                psym, "elemental_integral", [dj_dp], spec, mesh, qpts, qwts,
                ordered_coeffs, coeff_w_offsets, ordered_consts, const_c_offsets, [],
            ))
            export_syms.append(psym)
            param_obj_syms[dname] = psym

        # 4. Objective partial w.r.t. nodal coordinates X: dJ/dX (length num_nodes * dim)
        shape_obj_sym = None
        if self.shape_sensitivity:
            shape_obj_sym = "sandbox_obj_dj_dX"
            c_parts.append(_generate_scalar_shape_derivative_c_kernel(
                shape_obj_sym, j_expr, spec, mesh,
                ordered_coeffs, coeff_w_offsets, ordered_consts, const_c_offsets, j_qdeg,
            ))
            export_syms.append(shape_obj_sym)

        c_source = "\n\n".join(c_parts) + "\n"
        pkg_versions = {"sympy": str(sp.__version__), "numpy": str(np.__version__)}
        so_path, cache_key, _, _ = compile_c_library(
            c_source=c_source,
            backend_name="native_bsd_adjoint_obj",
            package_versions=pkg_versions,
            cache_dir=self.cache_dir,
            form_description=f"adjoint_obj_{spec.kratos_name}",
            export_symbols=sorted(set(export_syms)),
        )
        dyn_lib = Sandbox.SandboxDynamicLibrary(str(so_path))

        bundle = Sandbox.SandboxKernelBundle()
        bundle.key = f"native_obj_{cache_key}"
        bundle.geometry_name = spec.kratos_name
        bundle.num_nodes = spec.num_nodes
        bundle.num_dofs = num_dofs
        bundle.use_current_coordinates = pf.use_current_coordinates
        for dv in dof_vars:
            bundle.add_dof_variable(dv)
        for kn, dvar in dof_entries:
            bundle.add_dof_entry(kn, dvar)
        bundle.geom_basix_to_kratos = list(range(spec.num_nodes))
        bundle.ufc_to_kratos_dof = list(range(num_dofs))
        bundle.set_library(dyn_lib)

        bundle.set_cell_residual_ptr(dyn_lib.get_kernel_ptr(dj_du_sym))
        bundle.cell_residual_inputs = in_spec

        # Register J and dJ/dp as ElementalIntegral postprocess entries on the helper bundle
        j_entry = Sandbox.SandboxPostprocessEntry()
        j_entry.variable_name = KM.ERROR_RATIO.Name()
        j_entry.kind = Sandbox.SandboxPostprocessKind.ElementalIntegral
        j_entry.num_points = 1
        j_entry.rows = 1
        j_entry.cols = 1
        j_entry.set_fn_ptr(dyn_lib.get_kernel_ptr(j_val_sym))
        j_entry.inputs = in_spec
        bundle.add_postprocess_kernel(j_entry)

        self._param_obj_var_names: Dict[str, str] = {}
        for dname, psym in param_obj_syms.items():
            pe = Sandbox.SandboxPostprocessEntry()
            pe.variable_name = dname
            pe.kind = Sandbox.SandboxPostprocessKind.ElementalIntegral
            pe.num_points = 1
            pe.rows = 1
            pe.cols = 1
            pe.set_fn_ptr(dyn_lib.get_kernel_ptr(psym))
            pe.inputs = in_spec
            bundle.add_postprocess_kernel(pe)
            self._param_obj_var_names[dname] = dname

        if shape_obj_sym is not None:
            se = Sandbox.SandboxPostprocessEntry()
            se.variable_name = KM.INTERNAL_VARIABLES.Name()
            se.kind = Sandbox.SandboxPostprocessKind.ElementalIntegral
            se.num_points = 1
            se.rows = int(spec.num_nodes * spec.dim)
            se.cols = 1
            se.set_fn_ptr(dyn_lib.get_kernel_ptr(shape_obj_sym))
            se.inputs = in_spec
            bundle.add_postprocess_kernel(se)

        self._obj_bundle = bundle
        self._obj_kernel_id = Sandbox.KernelRegistry.register(bundle)

    def _build_dof_numbering(self, model_part) -> Tuple[Dict[Tuple[int, str], int], np.ndarray, List[Tuple[int, Any]]]:
        """Build deterministic global DOF index map `(node_id, var_name) -> gid` and fixed mask."""
        dof_map: Dict[Tuple[int, str], int] = {}
        dof_list: List[Tuple[int, Any]] = []
        fixed_flags: List[bool] = []

        if self._dof_entries:
            per_node_vars = None
        else:
            per_node_vars = self._dof_vars

        for elem in model_part.Elements:
            geom = elem.GetGeometry()
            if per_node_vars is not None:
                for node in geom:
                    nid = int(node.Id)
                    for dv in per_node_vars:
                        key = (nid, dv.Name())
                        if key not in dof_map:
                            dof_map[key] = len(dof_list)
                            dof_list.append((nid, dv))
                            fixed_flags.append(bool(node.IsFixed(dv)))
            else:
                for kn, dv in self._dof_entries:
                    node = geom[kn]
                    nid = int(node.Id)
                    key = (nid, dv.Name())
                    if key not in dof_map:
                        dof_map[key] = len(dof_list)
                        dof_list.append((nid, dv))
                        fixed_flags.append(bool(node.IsFixed(dv)))

        return dof_map, np.array(fixed_flags, dtype=bool), dof_list

    def _element_global_dofs(self, elem, dof_map: Dict[Tuple[int, str], int]) -> List[int]:
        geom = elem.GetGeometry()
        gids: List[int] = []
        if not self._dof_entries:
            for node in geom:
                nid = int(node.Id)
                for dv in self._dof_vars:
                    gids.append(dof_map[(nid, dv.Name())])
        else:
            for kn, dv in self._dof_entries:
                gids.append(dof_map[(int(geom[kn].Id), dv.Name())])
        return gids

    def _with_objective_bundle(self, model_part, fn):
        """Temporarily point element Properties at the auxiliary objective bundle and restore cleanly."""
        saved = []
        for prop in model_part.Properties:
            old_id = prop.GetValue(Sandbox.SANDBOX_KERNEL_ID) if prop.Has(Sandbox.SANDBOX_KERNEL_ID) else None
            old_key = prop.GetValue(Sandbox.SANDBOX_KERNEL_KEY) if prop.Has(Sandbox.SANDBOX_KERNEL_KEY) else None
            saved.append((prop, old_id, old_key))
            prop.SetValue(Sandbox.SANDBOX_KERNEL_ID, self._obj_kernel_id)
            prop.SetValue(Sandbox.SANDBOX_KERNEL_KEY, self._obj_bundle.key)
        try:
            return fn()
        finally:
            for prop, old_id, old_key in saved:
                if old_id is not None:
                    prop.SetValue(Sandbox.SANDBOX_KERNEL_ID, old_id)
                if old_key is not None:
                    prop.SetValue(Sandbox.SANDBOX_KERNEL_KEY, old_key)

    def evaluate_objective(self, model_part) -> float:
        """Evaluate scalar objective functional `J(u, p, X)` across `model_part.Elements`."""
        pi = model_part.ProcessInfo

        def _eval():
            total = 0.0
            for elem in model_part.Elements:
                total += float(elem.Calculate(KM.ERROR_RATIO, pi))
            return total

        return self._with_objective_bundle(model_part, _eval)

    def solve_adjoint(self, model_part) -> Tuple[np.ndarray, Dict[Tuple[int, str], int]]:
        """Assemble exact `-K^T` via `CalculateFirstDerivativesLHS` and `-dJ/du`, and solve for `lambda`."""
        pi = model_part.ProcessInfo
        dof_map, fixed_mask, _ = self._build_dof_numbering(model_part)
        n_total = len(dof_map)

        # Assemble (-K^T) from primal elements via Element::CalculateFirstDerivativesLHS
        rows: List[int] = []
        cols: List[int] = []
        vals: List[float] = []
        for elem in model_part.Elements:
            gids = self._element_global_dofs(elem, dof_map)
            # Returns (dr/du)^T = -K^T
            d_lhs = np.array(Sandbox.calculate_element_first_derivatives_lhs(elem, pi), dtype=np.float64)
            n_loc = len(gids)
            for i in range(n_loc):
                gi = gids[i]
                for j in range(n_loc):
                    v = d_lhs[i, j]
                    if v != 0.0:
                        rows.append(gi)
                        cols.append(gids[j])
                        vals.append(v)

        # Assemble -(dJ/du)^T using the auxiliary objective bundle (RHS = -dJ/du)
        rhs_global = np.zeros(n_total, dtype=np.float64)

        def _assemble_obj_rhs():
            for elem in model_part.Elements:
                gids = self._element_global_dofs(elem, dof_map)
                rhs_e = KM.Vector()
                elem.CalculateRightHandSide(rhs_e, pi)
                for i, gi in enumerate(gids):
                    rhs_global[gi] += float(rhs_e[i])

        self._with_objective_bundle(model_part, _assemble_obj_rhs)

        # Solve reduced system on free DOFs: (-K^T)_ff * lambda_f = -(dJ/du)_f
        free_idx = np.where(~fixed_mask)[0]
        lam = np.zeros(n_total, dtype=np.float64)
        if len(free_idx) == 0:
            return lam, dof_map

        try:
            import scipy.sparse as sp_sparse
            import scipy.sparse.linalg as sp_linalg

            A_full = sp_sparse.coo_matrix((vals, (rows, cols)), shape=(n_total, n_total)).tocsr()
            A_ff = A_full[free_idx][:, free_idx]
            lam[free_idx] = sp_linalg.spsolve(A_ff, rhs_global[free_idx])
        except ImportError:
            A_full = np.zeros((n_total, n_total), dtype=np.float64)
            for r, c, v in zip(rows, cols, vals):
                A_full[r, c] += v
            lam[free_idx] = np.linalg.solve(A_full[np.ix_(free_idx, free_idx)], rhs_global[free_idx])

        return lam, dof_map

    def compute_parameter_sensitivities(
        self,
        model_part,
        adjoint_vector: Optional[np.ndarray] = None,
        dof_map: Optional[Dict[Tuple[int, str], int]] = None,
    ) -> Dict[str, float]:
        """Compute total derivatives `dJ/dp = partial_J/partial_p + S_p * lambda` for all design parameters."""
        if adjoint_vector is None or dof_map is None:
            adjoint_vector, dof_map = self.solve_adjoint(model_part)
        pi = model_part.ProcessInfo
        results: Dict[str, float] = {}

        # 1. Partial objective derivative dJ/dp
        partials: Dict[str, float] = {dname: 0.0 for dname, _ in self.design_params}

        def _eval_partials():
            for dname, _ in self.design_params:
                kvar = self._design_var_objects.get(dname)
                if kvar is None:
                    continue
                total = 0.0
                for elem in model_part.Elements:
                    total += float(elem.Calculate(kvar, pi))
                partials[dname] = total

        self._with_objective_bundle(model_part, _eval_partials)

        # 2. Adjoint contraction S_p * lambda using Element::CalculateSensitivityMatrix
        for dname, _ in self.design_params:
            kvar = self._design_var_objects.get(dname)
            if kvar is None:
                raise ValueError(f"Design variable '{dname}' is not a registered Kratos double variable.")
            adj_term = 0.0
            for elem in model_part.Elements:
                gids = self._element_global_dofs(elem, dof_map)
                lam_e = adjoint_vector[gids]
                S_e = np.array(
                    Sandbox.calculate_element_sensitivity_matrix_double(elem, kvar, pi),
                    dtype=np.float64,
                )
                if S_e.size > 0:
                    adj_term += float(S_e[0, :] @ lam_e)
            results[dname] = partials[dname] + adj_term

        return results

    def compute_shape_sensitivities(
        self,
        model_part,
        adjoint_vector: Optional[np.ndarray] = None,
        dof_map: Optional[Dict[Tuple[int, str], int]] = None,
        store_on_nodes: bool = True,
    ) -> Dict[int, np.ndarray]:
        """Compute total nodal shape gradients `dJ/dX_node = partial_J/partial_X + S_X * lambda`.

        Returns `{node_id: np.ndarray([dJ/dX, dJ/dY, dJ/dZ])}` and optionally stores
        `KM.SHAPE_SENSITIVITY` on each node in `model_part.Nodes`.
        """
        if not self.shape_sensitivity:
            raise RuntimeError("Initialize SandboxAdjointSensitivity with shape_sensitivity=True.")
        if adjoint_vector is None or dof_map is None:
            adjoint_vector, dof_map = self.solve_adjoint(model_part)

        pi = model_part.ProcessInfo
        dim = self._spec.dim
        nodal_grad: Dict[int, np.ndarray] = {
            int(node.Id): np.zeros(3, dtype=np.float64) for node in model_part.Nodes
        }

        # 1. Partial objective shape gradient dJ/dX (Vector of length num_nodes * dim)
        def _eval_obj_shape_vec():
            for elem in model_part.Elements:
                vec = np.array(elem.Calculate(KM.INTERNAL_VARIABLES, pi), dtype=np.float64)
                if vec.size == 0:
                    continue
                geom = elem.GetGeometry()
                for a_k, node in enumerate(geom):
                    nid = int(node.Id)
                    for d in range(dim):
                        nodal_grad[nid][d] += vec[a_k * dim + d]

        self._with_objective_bundle(model_part, _eval_obj_shape_vec)

        # 2. Adjoint contraction S_X * lambda via Element::CalculateSensitivityMatrix(SHAPE_SENSITIVITY, ...)
        for elem in model_part.Elements:
            gids = self._element_global_dofs(elem, dof_map)
            lam_e = adjoint_vector[gids]
            S_x = np.array(
                Sandbox.calculate_element_sensitivity_matrix_array3(elem, KM.SHAPE_SENSITIVITY, pi),
                dtype=np.float64,
            )
            if S_x.size == 0:
                continue
            contrib = S_x @ lam_e
            geom = elem.GetGeometry()
            for a_k, node in enumerate(geom):
                nid = int(node.Id)
                for d in range(dim):
                    nodal_grad[nid][d] += float(contrib[a_k * dim + d])

        if store_on_nodes:
            for node in model_part.Nodes:
                g = nodal_grad[int(node.Id)]
                node.SetValue(KM.SHAPE_SENSITIVITY, KM.Array3([float(g[0]), float(g[1]), float(g[2])]))

        return nodal_grad
