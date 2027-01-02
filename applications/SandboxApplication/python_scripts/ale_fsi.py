"""Pure BSD-3-Clause Updated Lagrangian, ALE moving-mesh, and Partitioned FSI helpers.

Provides:
  - Updated Lagrangian large-deformation Neo-Hookean formulation (`use_current_coordinates=True`)
    consistent with Total Lagrangian equilibrium to machine precision.
  - ALE mesh-motion PDE (`ale_mesh_motion_form`), kinematic mesh update
    (`update_ale_mesh_kinematics`), ALE advection-diffusion (with GCL preservation),
    and stabilized ALE Navier-Stokes (`ale_navier_stokes_form`).
  - Strongly coupled Dirichlet-Neumann `PartitionedFSICoupler` with Aitken dynamic
    under-relaxation, plus `generate_cosimulation_parameters` matching Kratos's
    `CoSimulationApplication` JSON interface contract.
"""

from __future__ import annotations

from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

import KratosMultiphysics as KM

from . import dsl
from .stabilization import tau_adr, tau_vms_fluid


def updated_lagrangian_neohookean_form(
    mesh: dsl.Mesh,
    u: dsl.Coefficient,
    v: dsl.TestFunction,
    lmbda,
    mu,
    body_force=None,
    quadrature_degree: Optional[int] = None,
) -> dsl.Form:
    """Build an Updated Lagrangian (spatial-configuration) compressible Neo-Hookean form.

    Intended to be compiled with `SandboxForm(..., use_current_coordinates=True)` and solved
    with `move_mesh_flag=True` (so `x = X + u`). Uses `F^{-1} = I - grad_x(u)`,
    `F = inv(F^{-1})`, `J = det(F)`, and Cauchy stress
    `sigma = (mu / J) * (F * F^T - I) + (lmbda * ln(J) / J) * I`.
    The body force `body_force` is per unit *reference* volume (`b_0`), pulled forward to
    `b_0 / J` on the current configuration so equilibrium matches Total Lagrangian exactly.
    """
    dim = mesh.dim
    I = dsl.Identity(dim)
    F_inv = I - dsl.grad(u)
    F_def = dsl.inv(F_inv)
    J = dsl.det(F_def)
    b_left = F_def * dsl.transpose(F_def)
    sigma = (mu / J) * (b_left - I) + (lmbda * dsl.ln(J) / J) * I

    integrand = dsl.inner(sigma, dsl.sym(dsl.grad(v)))
    if body_force is not None:
        integrand = integrand - (1.0 / J) * dsl.dot(body_force, v)

    md = {"quadrature_degree": int(quadrature_degree)} if quadrature_degree is not None else {}
    return integrand * dsl.dx(metadata=md)


def ale_mesh_motion_form(
    mesh: dsl.Mesh,
    d_mesh: dsl.Coefficient,
    v_mesh: dsl.TestFunction,
    stiffness_exponent: float = 0.0,
) -> dsl.Form:
    """Harmonic (or Jacobian-stiffened) mesh motion PDE for `MESH_DISPLACEMENT`."""
    weight = 1.0
    if stiffness_exponent > 0.0:
        h = dsl.CellDiameter(mesh)
        weight = h ** (-float(stiffness_exponent))
    return (weight * dsl.inner(dsl.grad(d_mesh), dsl.grad(v_mesh))) * dsl.dx


def update_mesh_coordinates(
    model_part: KM.ModelPart,
    displacement_var=None,
) -> None:
    """Set current nodal coordinates `X = X0 + u` for every node in `model_part`."""
    if displacement_var is None:
        displacement_var = KM.DISPLACEMENT
    for node in model_part.Nodes:
        disp = node.GetSolutionStepValue(displacement_var, 0)
        node.X = node.X0 + float(disp[0])
        node.Y = node.Y0 + float(disp[1])
        node.Z = node.Z0 + float(disp[2])


def update_ale_mesh_kinematics(
    model_part: KM.ModelPart,
    dt: float,
    scheme: str = "bdf1",
    displacement_var=None,
    velocity_var=None,
) -> None:
    """Update current mesh coordinates from `MESH_DISPLACEMENT` and compute `MESH_VELOCITY`.

    Supports `scheme="bdf1"` (`(d^{n+1} - d^n) / dt`) and `scheme="bdf2"`
    (`(3 d^{n+1} - 4 d^n + d^{n-1}) / (2 dt)`).
    """
    if displacement_var is None:
        displacement_var = KM.MESH_DISPLACEMENT
    if velocity_var is None:
        velocity_var = KM.MESH_VELOCITY
    inv_dt = 1.0 / float(dt)
    use_bdf2 = scheme.lower() == "bdf2"
    for node in model_part.Nodes:
        d0 = node.GetSolutionStepValue(displacement_var, 0)
        d1 = node.GetSolutionStepValue(displacement_var, 1)
        node.X = node.X0 + float(d0[0])
        node.Y = node.Y0 + float(d0[1])
        node.Z = node.Z0 + float(d0[2])
        if use_bdf2:
            d2 = node.GetSolutionStepValue(displacement_var, 2)
            vx = (3.0 * float(d0[0]) - 4.0 * float(d1[0]) + float(d2[0])) * (0.5 * inv_dt)
            vy = (3.0 * float(d0[1]) - 4.0 * float(d1[1]) + float(d2[1])) * (0.5 * inv_dt)
            vz = (3.0 * float(d0[2]) - 4.0 * float(d1[2]) + float(d2[2])) * (0.5 * inv_dt)
        else:
            vx = (float(d0[0]) - float(d1[0])) * inv_dt
            vy = (float(d0[1]) - float(d1[1])) * inv_dt
            vz = (float(d0[2]) - float(d1[2])) * inv_dt
        node.SetSolutionStepValue(velocity_var, 0, KM.Array3([vx, vy, vz]))


def ale_advection_diffusion_form(
    mesh: dsl.Mesh,
    u: dsl.Coefficient,
    u_prev: dsl.Coefficient,
    v: dsl.TestFunction,
    w_mesh: dsl.Coefficient,
    vel,
    kappa,
    dt,
    source=None,
    supg: bool = False,
) -> dsl.Form:
    """ALE transient advection-diffusion form on current moving mesh (`use_current_coordinates=True`).

    In non-conservative ALE form:
        `(u - u_prev)/dt + (vel - w_mesh) . grad(u) - div(kappa grad(u)) = source`
    which satisfies the Geometric Conservation Law (GCL) identically for any constant field
    `u = const` under arbitrary mesh velocity `w_mesh`!
    """
    a_ale = vel - w_mesh
    res_strong = (u - u_prev) / dt + dsl.dot(a_ale, dsl.grad(u))
    if source is not None:
        res_strong = res_strong - source

    integrand = (
        ((u - u_prev) / dt) * v
        + dsl.dot(a_ale, dsl.grad(u)) * v
        + kappa * dsl.inner(dsl.grad(u), dsl.grad(v))
    )
    if source is not None:
        integrand = integrand - source * v

    if supg:
        tau = tau_adr(a_ale, kappa, dsl.CellDiameter(mesh), dt=dt)
        integrand = integrand + dsl.stop_grad(tau) * res_strong * dsl.dot(a_ale, dsl.grad(v))

    return integrand * dsl.dx


def ale_navier_stokes_form(
    mesh: dsl.Mesh,
    u,
    p,
    u_prev,
    v,
    q,
    w_mesh,
    rho,
    mu,
    dt,
    body_force=None,
) -> dsl.Form:
    """Stabilized (ASGS/PSPG/SUPG) ALE incompressible Navier-Stokes on current moving mesh."""
    c_ale = u - w_mesh
    c_frozen = dsl.stop_grad(c_ale)
    tau1, tau2 = tau_vms_fluid(c_frozen, rho, mu, dsl.CellDiameter(mesh), dt=dt)

    # Strong momentum residual R_m = rho*(u - u_prev)/dt + rho*(c_ale . grad)u + grad(p) - f
    conv_u = dsl.grad(u) * c_ale
    r_m = (rho / dt) * (u - u_prev) + rho * conv_u + dsl.grad(p)
    if body_force is not None:
        r_m = r_m - body_force
    r_c = dsl.div(u)

    # Galerkin + ASGS momentum/continuity stabilization
    galerkin = (
        (rho / dt) * dsl.dot(u - u_prev, v)
        + rho * dsl.dot(conv_u, v)
        + 2.0 * mu * dsl.inner(dsl.sym(dsl.grad(u)), dsl.sym(dsl.grad(v)))
        - p * dsl.div(v)
        + q * dsl.div(u)
    )
    if body_force is not None:
        galerkin = galerkin - dsl.dot(body_force, v)

    stab_test = rho * (dsl.grad(v) * c_frozen) + dsl.grad(q)
    stab = dsl.stop_grad(tau1) * dsl.dot(r_m, stab_test) + dsl.stop_grad(tau2) * r_c * dsl.div(v)
    return (galerkin + stab) * dsl.dx


class PartitionedFSICoupler:
    """Strongly coupled Dirichlet-Neumann FSI driver with Aitken dynamic under-relaxation.

    Executes fixed-point coupling iterations at each time step:
      1. Transfer relaxed interface displacement `d_tilde` to fluid mesh motion + fluid
         no-slip boundary velocity.
      2. Solve fluid (ALE) problem and extract consistent interface traction/load vector.
      3. Transfer fluid load to structure and solve structural sub-problem -> `d_star`.
      4. Compute interface residual `r_k = d_star - d_tilde` and update via Aitken relaxation
         until `||r_k|| / max(1, ||d_star||) < tol`.
    """

    def __init__(
        self,
        solve_fluid_fn: Callable[[np.ndarray], np.ndarray],
        solve_structure_fn: Callable[[np.ndarray], np.ndarray],
        omega_init: float = 0.5,
        omega_min: float = 0.05,
        omega_max: float = 1.0,
        tol: float = 1e-8,
        max_iterations: int = 40,
    ):
        self.solve_fluid_fn = solve_fluid_fn
        self.solve_structure_fn = solve_structure_fn
        self.omega_init = float(omega_init)
        self.omega_min = float(omega_min)
        self.omega_max = float(omega_max)
        self.tol = float(tol)
        self.max_iterations = int(max_iterations)

    def solve_step(self, d_init: np.ndarray) -> Tuple[np.ndarray, np.ndarray, Dict[str, Any]]:
        """Run Aitken-accelerated Dirichlet-Neumann FSI sub-iterations to convergence."""
        d_tilde = np.array(d_init, dtype=np.float64, copy=True)
        omega = self.omega_init
        r_prev: Optional[np.ndarray] = None
        residual_history: List[float] = []
        omega_history: List[float] = []
        load = np.zeros_like(d_tilde)

        converged = False
        for it in range(1, self.max_iterations + 1):
            load = np.asarray(self.solve_fluid_fn(d_tilde), dtype=np.float64)
            d_star = np.asarray(self.solve_structure_fn(load), dtype=np.float64)
            r_k = d_star - d_tilde
            norm_r = float(np.linalg.norm(r_k))
            rel_r = norm_r / max(1.0, float(np.linalg.norm(d_star)))
            residual_history.append(rel_r)

            if rel_r < self.tol:
                d_tilde = d_star.copy()
                omega_history.append(omega)
                converged = True
                break

            if r_prev is not None:
                dr = r_k - r_prev
                denom = float(np.dot(dr, dr))
                if denom > 1e-30:
                    omega = -omega * float(np.dot(r_prev, dr)) / denom
                    omega = float(np.clip(omega, self.omega_min, self.omega_max))
            omega_history.append(omega)
            d_tilde = d_tilde + omega * r_k
            r_prev = r_k.copy()

        return d_tilde, load, {
            "converged": converged,
            "iterations": len(residual_history),
            "residual_history": residual_history,
            "omega_history": omega_history,
        }


def generate_cosimulation_parameters(
    fluid_param_file: str = "ProjectParametersFluid.json",
    structure_param_file: str = "ProjectParametersStructure.json",
    interface_model_part_name: str = "FSI_Interface",
    start_time: float = 0.0,
    end_time: float = 1.0,
    time_step: float = 0.01,
    aitken_omega_init: float = 0.5,
    rel_tol: float = 1e-6,
    max_iterations: int = 25,
) -> Dict[str, Any]:
    """Generate a standard Kratos `CoSimulationApplication` ProjectParameters dictionary
    coupling two `SandboxAnalysis` solvers via Gauss-Seidel + Aitken acceleration.
    """
    return {
        "problem_data": {
            "problem_name": "SandboxFSI",
            "start_time": float(start_time),
            "end_time": float(end_time),
            "echo_level": 1,
            "parallel_type": "OpenMP",
        },
        "solver_settings": {
            "type": "coupled_solvers.gauss_seidel_strong",
            "num_coupling_iterations": int(max_iterations),
            "echo_level": 1,
            "convergence_accelerators": [
                {
                    "type": "aitken",
                    "solver": "structure",
                    "data_name": "disp",
                    "alpha": float(aitken_omega_init),
                }
            ],
            "convergence_criteria": [
                {
                    "type": "relative_norm_initial_residual",
                    "solver": "structure",
                    "data_name": "disp",
                    "abs_tolerance": float(rel_tol) * 1e-2,
                    "rel_tolerance": float(rel_tol),
                }
            ],
            "coupling_sequence": [
                {
                    "name": "fluid",
                    "input_data_list": [
                        {
                            "data": "mesh_disp",
                            "from_solver": "structure",
                            "from_solver_data": "disp",
                            "data_transfer_operator": "mapper",
                        }
                    ],
                    "output_data_list": [],
                },
                {
                    "name": "structure",
                    "input_data_list": [
                        {
                            "data": "load",
                            "from_solver": "fluid",
                            "from_solver_data": "force",
                            "data_transfer_operator": "mapper",
                        }
                    ],
                    "output_data_list": [],
                },
            ],
            "solvers": {
                "fluid": {
                    "type": "solver_wrappers.kratos.kratos_base_wrapper",
                    "solver_wrapper_settings": {
                        "input_file": fluid_param_file,
                        "analysis_stage_module": "KratosMultiphysics.SandboxApplication.sandbox_analysis",
                        "analysis_stage_class": "SandboxAnalysis",
                    },
                    "data": {
                        "mesh_disp": {
                            "model_part_name": f"Fluid.{interface_model_part_name}",
                            "variable_name": "MESH_DISPLACEMENT",
                            "dimension": 3,
                        },
                        "force": {
                            "model_part_name": f"Fluid.{interface_model_part_name}",
                            "variable_name": "REACTION",
                            "dimension": 3,
                        },
                    },
                },
                "structure": {
                    "type": "solver_wrappers.kratos.kratos_base_wrapper",
                    "solver_wrapper_settings": {
                        "input_file": structure_param_file,
                        "analysis_stage_module": "KratosMultiphysics.SandboxApplication.sandbox_analysis",
                        "analysis_stage_class": "SandboxAnalysis",
                    },
                    "data": {
                        "disp": {
                            "model_part_name": f"Structure.{interface_model_part_name}",
                            "variable_name": "DISPLACEMENT",
                            "dimension": 3,
                        },
                        "load": {
                            "model_part_name": f"Structure.{interface_model_part_name}",
                            "variable_name": "POINT_LOAD",
                            "dimension": 3,
                        },
                    },
                },
            },
            "data_transfer_operators": {
                "mapper": {
                    "type": "kratos_mapping",
                    "mapper_settings": {"mapper_type": "nearest_neighbor"},
                }
            },
        },
        "time_step": float(time_step),
    }
