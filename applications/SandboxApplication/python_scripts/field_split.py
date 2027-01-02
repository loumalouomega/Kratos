"""Pure BSD-3-Clause field-split DOF index set extraction and block/Schur preconditioning.

Automates per-subspace equation ID partitioning for mixed & Taylor-Hood `SandboxForm`
systems (e.g. velocity/pressure Stokes & Navier-Stokes, displacement/pressure poromechanics),
generates Kratos `LinearSolversApplication` / `TrilinosApplication` block-solver JSON
parameters, and provides a sparse block-triangular Schur-complement preconditioned GMRES solver.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

import KratosMultiphysics as KM

from .native_backend import _parse_var_spec, _split_kratos_var_components


def extract_field_split_indices(
    form,
    model_part: KM.ModelPart,
    block_names: Optional[Sequence[str]] = None,
    use_equation_ids: bool = True,
) -> Dict[str, Any]:
    """Extract per-subspace global DOF index sets from a compiled/configured `SandboxForm`.

    Works for scalar, vector, equal-order mixed (e.g. P1-P1 Stokes), and mixed-order
    Taylor-Hood spaces (e.g. P2-P1 `Triangle2D6`, Q2-Q1 `Quadrilateral2D9`).

    If `use_equation_ids=True` and Kratos's `BuilderAndSolver::SetUpSystem` has already
    assigned unique `Dof::EquationId()` values across all active DOFs, returns exact Kratos
    `EquationId` integers; otherwise assigns deterministic contiguous 0..N-1 indices.
    """
    unknown = form.unknown
    if unknown is None or not hasattr(unknown, "space"):
        raise TypeError("extract_field_split_indices requires a pure-BSD dsl SandboxForm with `unknown`.")

    u_blocks = unknown.space.blocks
    _, raw_u_vars, _ = _parse_var_spec(form.variables[unknown])
    per_block_u_vars = [raw_u_vars] if len(u_blocks) == 1 else list(raw_u_vars)
    if len(per_block_u_vars) != len(u_blocks):
        raise ValueError(f"Expected {len(u_blocks)} variable specs, got {len(per_block_u_vars)}.")

    is_complex = getattr(form, "scalar_type", "float64") == "complex128"
    per_block_scalar_vars: List[List[Any]] = []
    resolved_names: List[str] = []
    for b_idx, (blk, kvar) in enumerate(zip(u_blocks, per_block_u_vars)):
        svars = _split_kratos_var_components(kvar, blk.dofs_per_node, is_complex=is_complex)
        per_block_scalar_vars.append(svars)
        if block_names is not None and b_idx < len(block_names):
            resolved_names.append(str(block_names[b_idx]))
        elif hasattr(kvar, "Name"):
            resolved_names.append(kvar.Name())
        else:
            resolved_names.append(f"block_{b_idx}")

    # Collect active (node_id, var_name) pairs per subspace from elements
    per_block_keys: List[Dict[Tuple[int, str], Tuple[Any, Any]]] = [{} for _ in u_blocks]
    all_keys_ordered: List[Tuple[int, str]] = []
    seen_all: set = set()
    key_to_node_var: Dict[Tuple[int, str], Tuple[Any, Any]] = {}

    for elem in model_part.Elements:
        geom = elem.GetGeometry()
        for b_idx, (blk, svars) in enumerate(zip(u_blocks, per_block_scalar_vars)):
            for k_node in blk.kratos_nodes:
                node = geom[k_node]
                nid = int(node.Id)
                for sv in svars:
                    key = (nid, sv.Name())
                    if key not in per_block_keys[b_idx]:
                        per_block_keys[b_idx][key] = (node, sv)
                    if key not in seen_all:
                        seen_all.add(key)
                        all_keys_ordered.append(key)
                        key_to_node_var[key] = (node, sv)

    # Decide whether Kratos EquationIds are initialized and bijective on [0, N-1]
    id_source = "contiguous_dof_order"
    index_map: Dict[Tuple[int, str], int] = {}
    if use_equation_ids and all_keys_ordered:
        eq_ids = []
        valid_eq = True
        for key in all_keys_ordered:
            node, sv = key_to_node_var[key]
            if not node.HasDofFor(sv):
                valid_eq = False
                break
            eq_ids.append(int(node.GetDof(sv).EquationId))
        if valid_eq and len(set(eq_ids)) == len(all_keys_ordered) and max(eq_ids) < len(all_keys_ordered) + 1000000:
            # Verify non-trivial numbering (either N==1 or not all zero)
            if len(all_keys_ordered) == 1 or len(set(eq_ids)) == len(all_keys_ordered):
                id_source = "equation_id"
                for key, eid in zip(all_keys_ordered, eq_ids):
                    index_map[key] = eid

    if not index_map:
        for idx, key in enumerate(all_keys_ordered):
            index_map[key] = idx

    blocks_out: List[Dict[str, Any]] = []
    all_free: List[int] = []
    all_fixed: List[int] = []

    for b_idx, (blk, svars, bname) in enumerate(zip(u_blocks, per_block_scalar_vars, resolved_names)):
        b_all = []
        b_free = []
        b_fixed = []
        b_nodes = set()
        for key, (node, sv) in per_block_keys[b_idx].items():
            gid = index_map[key]
            b_all.append(gid)
            b_nodes.add(int(node.Id))
            if node.IsFixed(sv):
                b_fixed.append(gid)
                all_fixed.append(gid)
            else:
                b_free.append(gid)
                all_free.append(gid)
        blocks_out.append({
            "index": b_idx,
            "name": bname,
            "variables": [sv.Name() for sv in svars],
            "dof_size_per_node": len(svars),
            "degree": int(blk.degree),
            "geometry_name": blk.geometry_name,
            "all_ids": np.array(sorted(b_all), dtype=np.int64),
            "free_ids": np.array(sorted(b_free), dtype=np.int64),
            "fixed_ids": np.array(sorted(b_fixed), dtype=np.int64),
            "node_ids": sorted(b_nodes),
        })

    return {
        "id_source": id_source,
        "total_dofs": len(all_keys_ordered),
        "free_ids": np.array(sorted(all_free), dtype=np.int64),
        "fixed_ids": np.array(sorted(all_fixed), dtype=np.int64),
        "blocks": blocks_out,
        "index_map": index_map,
    }


def generate_block_solver_parameters(
    split_info: Dict[str, Any],
    backend: str = "linear_solvers",
    tolerance: float = 1e-10,
    max_iteration: int = 500,
) -> Dict[str, Any]:
    """Generate Kratos `LinearSolversApplication` or `TrilinosApplication` block/AMG solver settings."""
    blocks = split_info["blocks"]
    total_block_size = sum(int(b["dof_size_per_node"]) for b in blocks)
    backend_low = backend.lower()

    if backend_low == "linear_solvers":
        return {
            "solver_type": "amgcl",
            "smoother_type": "ilu0",
            "krylov_type": "gmres",
            "coarsening_type": "aggregation",
            "max_iteration": int(max_iteration),
            "tolerance": float(tolerance),
            "provide_coordinates": False,
            "gmres_krylov_space_dimension": 100,
            "use_block_matrices_if_possible": True,
            "block_size": int(blocks[0]["dof_size_per_node"]) if len(blocks) == 1 else int(total_block_size),
            "field_split_metadata": [
                {
                    "name": b["name"],
                    "variables": list(b["variables"]),
                    "block_size": int(b["dof_size_per_node"]),
                    "num_dofs": int(len(b["all_ids"])),
                    "num_free_dofs": int(len(b["free_ids"])),
                }
                for b in blocks
            ],
        }
    if backend_low == "trilinos":
        return {
            "solver_type": "aztec",
            "preconditioner_type": "block_schur" if len(blocks) >= 2 else "amg",
            "tolerance": float(tolerance),
            "max_iteration": int(max_iteration),
            "krylov_type": "gmres",
            "field_splits": [
                {
                    "name": b["name"],
                    "variables": list(b["variables"]),
                    "block_size": int(b["dof_size_per_node"]),
                    "num_dofs": int(len(b["all_ids"])),
                    "num_free_dofs": int(len(b["free_ids"])),
                }
                for b in blocks
            ],
        }
    raise ValueError(f"Unsupported backend '{backend}'. Expected 'linear_solvers' or 'trilinos'.")


class _DenseBlockMatrix:
    """Lightweight NumPy-backed matrix wrapper with `.nnz`, `.toarray()`, `.diagonal()` when scipy is unavailable."""

    def __init__(self, array: np.ndarray) -> None:
        self._arr = np.asarray(array, dtype=np.float64)

    @property
    def shape(self) -> Tuple[int, int]:
        return self._arr.shape

    @property
    def nnz(self) -> int:
        return int(np.count_nonzero(self._arr))

    def toarray(self) -> np.ndarray:
        return self._arr

    def diagonal(self) -> np.ndarray:
        return np.diag(self._arr)

    def __matmul__(self, other):
        if isinstance(other, _DenseBlockMatrix):
            return _DenseBlockMatrix(self._arr @ other._arr)
        return self._arr @ other


def _gmres_right_preconditioned_numpy(
    matvec,
    precond,
    b: np.ndarray,
    tol: float = 1e-12,
    maxiter: int = 200,
    restart: int = 50,
) -> Tuple[np.ndarray, Dict[str, Any]]:
    """Pure-NumPy restarted right-preconditioned GMRES (modified Gram–Schmidt)."""
    n = len(b)
    x = np.zeros(n, dtype=np.float64)
    b_norm = float(np.linalg.norm(b))
    if b_norm == 0.0:
        return x, {"converged": True, "info": 0, "iterations": 0, "relative_residual": 0.0}

    m = min(max(1, restart), n)
    total_iters = 0
    for _outer in range(max(1, (maxiter + m - 1) // m)):
        r = b - matvec(x)
        beta = float(np.linalg.norm(r))
        if beta / b_norm <= tol:
            return x, {"converged": True, "info": 0, "iterations": total_iters, "relative_residual": beta / b_norm}

        V = np.zeros((m + 1, n), dtype=np.float64)
        Z = np.zeros((m, n), dtype=np.float64)
        H = np.zeros((m + 1, m), dtype=np.float64)
        V[0] = r / beta

        k_done = 0
        for j in range(m):
            total_iters += 1
            k_done = j + 1
            z_j = precond(V[j])
            Z[j] = z_j
            w = matvec(z_j)
            for i in range(j + 1):
                h_ij = float(np.dot(w, V[i]))
                H[i, j] = h_ij
                w = w - h_ij * V[i]
            # Re-orthogonalize once for numerical stability
            for i in range(j + 1):
                dh = float(np.dot(w, V[i]))
                H[i, j] += dh
                w = w - dh * V[i]
            h_next = float(np.linalg.norm(w))
            H[j + 1, j] = h_next
            if h_next > 1e-15:
                V[j + 1] = w / h_next
            e1 = np.zeros(j + 2, dtype=np.float64)
            e1[0] = beta
            y, *_ = np.linalg.lstsq(H[: j + 2, : j + 1], e1, rcond=None)
            est_res = float(np.linalg.norm(H[: j + 2, : j + 1] @ y - e1)) / b_norm
            if est_res <= tol or h_next <= 1e-15 or total_iters >= maxiter:
                x = x + Z[:k_done].T @ y
                break
        else:
            e1 = np.zeros(m + 1, dtype=np.float64)
            e1[0] = beta
            y, *_ = np.linalg.lstsq(H[: m + 1, :m], e1, rcond=None)
            x = x + Z[:m].T @ y

        rel_res = float(np.linalg.norm(b - matvec(x))) / b_norm
        if rel_res <= tol:
            return x, {"converged": True, "info": 0, "iterations": total_iters, "relative_residual": rel_res}
        if total_iters >= maxiter:
            break

    rel_res = float(np.linalg.norm(b - matvec(x))) / b_norm
    return x, {
        "converged": rel_res <= tol * 10.0,
        "info": 0 if rel_res <= tol * 10.0 else total_iters,
        "iterations": total_iters,
        "relative_residual": rel_res,
    }


def assemble_block_system(
    form,
    model_part: KM.ModelPart,
    split_info: Dict[str, Any],
) -> Dict[str, Any]:
    """Assemble global system from `model_part` and extract free-DOF sub-blocks `A[i][j]`, `b[i]`.

    Uses `scipy.sparse` CSR matrices when `scipy` is installed, and falls back to
    pure-NumPy `_DenseBlockMatrix` blocks otherwise (zero extra dependencies).
    """
    try:
        import scipy.sparse as sp_sparse
    except ImportError:
        sp_sparse = None

    index_map = split_info["index_map"]
    n_total = int(split_info["total_dofs"])
    pi = model_part.ProcessInfo

    # Build helper mapping element -> local global IDs in exact Kratos GetDofList order
    def _entity_gids(entity) -> List[int]:
        bundle = form.bundle
        geom = entity.GetGeometry()
        if bundle is None:
            raise RuntimeError("Call form.compile() or form.register() before assemble_block_system().")
        u_blocks = form.unknown.space.blocks
        _, raw_u_vars, _ = _parse_var_spec(form.variables[form.unknown])
        per_block_u_vars = [raw_u_vars] if len(u_blocks) == 1 else list(raw_u_vars)
        per_blk_svars = [
            _split_kratos_var_components(kv, blk.dofs_per_node, is_complex=False)
            for blk, kv in zip(u_blocks, per_block_u_vars)
        ]
        spec = form.geometry_spec
        is_eq = all(blk.degree == form.residual_form.mesh.degree and blk.num_nodes == spec.num_nodes for blk in u_blocks)
        gids: List[int] = []
        if is_eq:
            for node in geom:
                nid = int(node.Id)
                for svs in per_blk_svars:
                    for sv in svs:
                        gids.append(index_map[(nid, sv.Name())])
        else:
            for k_node in range(spec.num_nodes):
                nid = int(geom[k_node].Id)
                for blk, svs in zip(u_blocks, per_blk_svars):
                    if k_node in blk.kratos_nodes:
                        for sv in svs:
                            gids.append(index_map[(nid, sv.Name())])
        return gids

    b_full = np.zeros(n_total, dtype=np.float64)
    if sp_sparse is not None:
        rows: List[int] = []
        cols: List[int] = []
        vals: List[float] = []
        for elem in model_part.Elements:
            gids = _entity_gids(elem)
            lhs = KM.Matrix()
            rhs = KM.Vector()
            elem.CalculateLocalSystem(lhs, rhs, pi)
            lhs_np = np.array(lhs, dtype=np.float64)
            rhs_np = np.array(rhs, dtype=np.float64)
            n_loc = len(gids)
            for i in range(n_loc):
                gi = gids[i]
                b_full[gi] += rhs_np[i]
                for j in range(n_loc):
                    v = lhs_np[i, j]
                    if v != 0.0:
                        rows.append(gi)
                        cols.append(gids[j])
                        vals.append(v)
        A_full = sp_sparse.coo_matrix((vals, (rows, cols)), shape=(n_total, n_total)).tocsr()
        blocks = split_info["blocks"]
        n_blk = len(blocks)
        A_blocks = [
            [A_full[blocks[i]["free_ids"]][:, blocks[j]["free_ids"]].tocsr() for j in range(n_blk)]
            for i in range(n_blk)
        ]
    else:
        A_dense = np.zeros((n_total, n_total), dtype=np.float64)
        for elem in model_part.Elements:
            gids = _entity_gids(elem)
            lhs = KM.Matrix()
            rhs = KM.Vector()
            elem.CalculateLocalSystem(lhs, rhs, pi)
            lhs_np = np.array(lhs, dtype=np.float64)
            rhs_np = np.array(rhs, dtype=np.float64)
            idx = np.asarray(gids, dtype=np.int64)
            b_full[idx] += rhs_np
            A_dense[np.ix_(idx, idx)] += lhs_np
        A_full = _DenseBlockMatrix(A_dense)
        blocks = split_info["blocks"]
        n_blk = len(blocks)
        A_blocks = [
            [
                _DenseBlockMatrix(A_dense[np.ix_(blocks[i]["free_ids"], blocks[j]["free_ids"])])
                for j in range(n_blk)
            ]
            for i in range(n_blk)
        ]

    b_blocks = [b_full[blocks[i]["free_ids"]].copy() for i in range(n_blk)]
    return {
        "A_full": A_full,
        "b_full": b_full,
        "A_blocks": A_blocks,
        "b_blocks": b_blocks,
    }


def solve_schur_preconditioned_gmres(
    A_blocks: Sequence[Sequence[Any]],
    b_blocks: Sequence[np.ndarray],
    tol: float = 1e-12,
    maxiter: int = 200,
    schur_approx: str = "diag_lumped",
) -> Tuple[List[np.ndarray], Dict[str, Any]]:
    """Solve a 2x2 saddle-point block system `[A00, A01; A10, A11] [x0; x1] = [b0; b1]`
    via right-preconditioned GMRES using a block upper-triangular Schur preconditioner:

        P = [[A00, A01], [0, S_tilde]]

    where `S_tilde = A11 - A10 * diag(A00)^{-1} * A01` (`"diag_lumped"`) or exact
    `A11 - A10 * A00^{-1} * A01` (`"exact"`).
    """
    if len(A_blocks) != 2 or len(b_blocks) != 2:
        raise ValueError("solve_schur_preconditioned_gmres expects a 2x2 block system.")

    b0 = np.asarray(b_blocks[0], dtype=np.float64)
    b1 = np.asarray(b_blocks[1], dtype=np.float64)
    n0, n1 = len(b0), len(b1)
    rhs = np.concatenate([b0, b1])

    try:
        import scipy.sparse as sp_sparse
        import scipy.sparse.linalg as sp_linalg
        use_scipy = not isinstance(A_blocks[0][0], _DenseBlockMatrix)
    except ImportError:
        use_scipy = False

    if use_scipy:
        A00 = A_blocks[0][0].tocsc()
        A01 = A_blocks[0][1].tocsc()
        A10 = A_blocks[1][0].tocsc()
        A11 = A_blocks[1][1].tocsc()
        K = sp_sparse.bmat([[A00, A01], [A10, A11]], format="csr")
        lu_A00 = sp_linalg.splu(A00)
        if schur_approx == "exact":
            A00_inv_A01 = lu_A00.solve(A01.toarray())
            S_mat = sp_sparse.csc_matrix(A11.toarray() - A10 @ A00_inv_A01)
        else:
            d = A00.diagonal().copy()
            d[np.abs(d) < 1e-15] = 1.0
            D_inv = sp_sparse.diags(1.0 / d, format="csc")
            S_mat = (A11 - A10 @ D_inv @ A01).tocsc()
        lu_S = sp_linalg.splu(S_mat)

        def _apply_precond(z: np.ndarray) -> np.ndarray:
            y1 = lu_S.solve(z[n0:])
            y0 = lu_A00.solve(z[:n0] - A01 @ y1)
            return np.concatenate([y0, y1])

        M_op = sp_linalg.LinearOperator((n0 + n1, n0 + n1), matvec=_apply_precond, dtype=np.float64)
        iters = [0]
        sol, info = sp_linalg.gmres(
            K,
            rhs,
            M=M_op,
            rtol=tol,
            atol=1e-14,
            maxiter=maxiter,
            restart=min(50, n0 + n1),
            callback=lambda _rk: iters.__setitem__(0, iters[0] + 1),
            callback_type="pr_norm",
        )
        rel_res = float(np.linalg.norm(K @ sol - rhs) / max(1.0, np.linalg.norm(rhs)))
        return [sol[:n0], sol[n0:]], {
            "converged": (info == 0),
            "info": int(info),
            "iterations": int(iters[0]),
            "relative_residual": rel_res,
        }

    # Pure-NumPy path
    A00 = A_blocks[0][0].toarray()
    A01 = A_blocks[0][1].toarray()
    A10 = A_blocks[1][0].toarray()
    A11 = A_blocks[1][1].toarray()
    K = np.block([[A00, A01], [A10, A11]])
    if schur_approx == "exact":
        S_mat = A11 - A10 @ np.linalg.solve(A00, A01)
    else:
        d = np.diag(A00).copy()
        d[np.abs(d) < 1e-15] = 1.0
        S_mat = A11 - (A10 / d[None, :]) @ A01

    def _matvec(v: np.ndarray) -> np.ndarray:
        return K @ v

    def _precond(z: np.ndarray) -> np.ndarray:
        y1 = np.linalg.solve(S_mat, z[n0:])
        y0 = np.linalg.solve(A00, z[:n0] - A01 @ y1)
        return np.concatenate([y0, y1])

    sol, info = _gmres_right_preconditioned_numpy(
        _matvec, _precond, rhs, tol=tol, maxiter=maxiter, restart=min(50, n0 + n1)
    )
    return [sol[:n0], sol[n0:]], info
