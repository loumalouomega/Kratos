# Vectorized CFD stage: how it works

Reference for the thermal work. Files: `python_scripts/vectorized_cfd_stage.py`, `cfd_utils.py`,
`cupy_amg_linear_solver.py`, `python_pool.py`.

## Arrays

| Array | Shape | Meaning |
|---|---|---|
| `DN` | `(nel, nnode, dim)` | P1 shape function gradients, constant per element |
| `connectivity` | `(nel, nnode)` int32 | Node Id - 1, so Ids must be consecutive |
| `elemental_volumes`, `h`, `tau_1` | `(nel,)` | `h` is the mean of `1/|DN_i|`, i.e. the mean element height |
| nodal fields | `(nnodes, dim)` or `(nnodes,)` | gathered with `ElemData` (`xp.take`), assembled with `add.at` |
| `M`, `Minv` | `(nnodes,)` | lumped volume `V/nnode`; density is not included |

`elemental_volumes` stays float64 in float32 runs. The in-place products keep the float32 results.

## Spatial terms

- **No Gauss loops.** `a·∇u` is linear in each element, so it is evaluated at the nodes and integrated with the
  exact elemental mass matrix (`GetElementalMassMatrix`, unit volume; the volume is applied at the end).
- **tau:** `1/max(2·rho·s + 4·mu/h², 1e-3·rho/dt)`, where `s = max_i |u_mean·DN_i|` plays the role of `|u|/h`.
  `tau_2` (div-div) is disabled.
- **OSS projections** are computed once per substep from the old velocity (lagged) and frozen in all stages.

## Time integration

1. **Step 1:** Runge-Kutta stages (`FE`, `RK2`, `SSPRK3`, `RK4`) with the old pressure frozen. Slip, outlet and
   Dirichlet conditions are applied, in that order, to each stage velocity and to the final one.
2. **Step 2:** pressure Poisson problem. The factor of the pressure increment is 1 for `FE` and 1/2 otherwise.
   GPU: CG with the AMG preconditioner. CPU: CG without preconditioner or initial guess.
3. **Step 3:** velocity correction, then the boundary conditions again.

`gamma` is a different factor: 1 keeps the old pressure in step 1, 0 is the first order (startup) splitting.

**Substepping.** `dt = min(cfl/s_max, dt_fourier, dt_user)`, adjusted to end at the step time. Dirichlet values and
body force are interpolated linearly in time. A substep is rejected if the velocity is not finite or grows more than
`velocity_safety_factor` (steps 1 and 3), or if the pressure solve fails (step 2). Each rejection multiplies the
**CFL** by 0.7; acceptance multiplies it by 1.05 up to its maximum. More than 50 consecutive rejections abort.

The body force is an acceleration: `ComputeVelocityResidual` multiplies it by the density.

## Backend

`cfd_utils.configure` sets the module globals `xp`, `PRECISION` and `USE_CUPY` once per process (`reset` is for
tests). Each kernel has an explicit `if USE_CUPY` with a fused `RawKernel` on GPU and `matmul`/`multiply` with `out=`
on CPU. Scratch memory comes from `BufferPool`, which raises if a buffer in use is requested again.

## Behaviour found while preparing the thermal solver

- `RK2` could not run: its Butcher tableau had `(1.0)` in place of `(1.0,)`. Fixed.
- Rejections only reduce the CFL. When the Fourier number governs, the retry repeats the same `dt`.
- The diffusive stability limit on right triangles, in terms of this `h`, is Fo = 0.31 (`FE`) and 0.43 (`RK4`). On
  Kuhn tetrahedra it is 0.23 and 0.32. The CFD default (0.5) is above them; it is unchanged.
- From rest and without startup phase, any motion exceeds the velocity check (the reference is 1e-15).
- `VectorizedFluidDynamicsAnalysisTestOpenMP` runs on CPU but is skipped if CuPy is not installed.
- The pressure stabilization of `SolveStep2` has the wrong sign in its projection term. Pure CFD runs keep it so that
  their results do not change; runs with any optional model use the correct one. See `PHASE_3.md`.

## Optional models

All of them are off by default. `VectorizedCFDStage.has_optional_models` is true if any is active, and then:

- the pressure stabilization uses the correct sign and includes the forces in its residual;
- a rejection reduces all the time step limits, not only the CFL.

| File | Contents | Note |
|---|---|---|
| `vectorized_thermal_solver.py` | temperature equation: OSS, crosswind dissipation, FCT | `PHASE_1.md`, `PHASE_2.md` |
| `vectorized_thermal_stage.py` | standalone thermal stage | `PHASE_1.md` |
| `vectorized_thermal_coupling.py` | coupling with the CFD stage, solid regions, subcycling | `PHASE_3.md`, `PHASE_4.md` |
| `vectorized_material_laws.py` | temperature laws, rheology, LES, porous drag | `PHASE_4.md`, `PHASE_5.md` |
| `vectorized_scalar_transport.py` | batch of passive scalars | `PHASE_5.md` |
| `vectorized_low_mach_gas.py` | state of the gas and divergence source | `PHASE_6.md` |
