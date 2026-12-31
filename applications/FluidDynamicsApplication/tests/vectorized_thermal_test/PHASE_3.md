# Phase 3: Boussinesq coupling

**Status: T5, T6 and T7 meet their requirements. T8 does not: the slope of `per_stage` exceeds that of
`staggered` by less than 0.1 and the requirement is 0.8.** `test_T8_temporal_slopes` keeps the required threshold and
is marked as an expected failure.

Settings, in `thermal_settings` (which is off by default):

- `coupling_scheme`: `per_stage` (default) or `staggered`.
- `gravity`, `thermal_expansion_coefficient`: the force is `-beta·(T - T_ref)·g`, and the pressure is the perturbation
  `p - rho0·g·x`. A `BODY_FORCE` filled by other processes is added to it, with a warning.
- `max_buoyancy_number` (0.3): `dt <= 0.3/sqrt(g·beta·dT/L)`, with `L` given by `characteristic_length`.
- `linear_solver_settings.warm_start` (off by default): initial guess of the CPU pressure solver.
- Example: `heated_cavity_parameters.json` (Ra = 1e3, 10x10 mesh).

## An error in the existing pressure stabilization

`SolveStep2` subtracts the projection of the pressure gradient, `rhs_el -= tau·(∇q, Pi)`. With the signs of that system
the stabilization becomes `tau·(∇q, ∇p + Pi)` instead of `tau·(∇q, ∇p - Pi)`. For a linear pressure, whose stabilization
must vanish, the correct expression gives 4.6e-16 and the one in the code 1.0.

In the cavity with Ra = 1e5 this produced a spurious divergence next to the walls and temperatures up to 1.8 between walls
at -0.5 and 0.5. With the thermal problem the correct sign is used, and the residual includes the buoyancy
(`_ComputeForceBalancedPressureStabilization`). **Pure CFD runs still have the error**, because their results must not change.

## Results (float64, CPU, SSPRK3, L = 1, alpha = 1, nu = Pr)

T5, differentially heated cavity, Pr = 0.71, meshes graded towards the walls. Requirement: Nu within 1%, velocities 2%.

| Ra | n | Nu (reference) | u_max (reference) | v_max (reference) |
|---|---|---|---|---|
| 1e3 | 20 | 1.1136 (1.118) | 3.656 (3.649) | 3.697 (3.697) |
| 1e4 | 24 | 2.2368 (2.243) | 16.190 (16.178) | 19.770 (19.617) |
| 1e5 | 32 | 4.5151 (4.519) | 34.600 (34.73) | 69.417 (68.59) |
| 1e6 | 48 | 8.8220 (8.825) | 64.597 (64.63) | 220.287 (219.36) |

T6, Rayleigh-Benard onset. Requirement: within 2% of 1707.76.

| n | Critical Ra | Difference |
|---|---|---|
| 14 | 1773.1 | 3.8% |
| 20 | 1741.1 | 2.0% |
| 24 (test) | 1731.4 | 1.4% |

The growth rates with n = 24 are -0.537, 0.122 and 0.438 for Ra = 1650, 1750 and 1800.

T7, cube, Pr = 0.71. Requirement: within 2%.

| Ra | n | Nu | Reference |
|---|---|---|---|
| 1e4 | 16 | 2.0336 (-1.4%) | 2.062 |
| 1e5 | 20 | 4.3276 (-0.9%) | 4.366 |
| 1e6 | 20 | 8.7894 (+1.7% and +1.0%) | 8.64 and 8.70, only reported |
| 1e6 | 26 | 8.6866 (+0.5% and -0.2%) | 8.64 and 8.70, only reported |

With Ra = 1e6 the result still depends on the mesh, so it does not settle which reference is right: a run with n = 32,
stopped before the steady state, was at 8.661 and decreasing.

T8, manufactured coupled solution, n = 12, 20, 40 and 80 steps. Requirement: slope of `per_stage` >= `staggered` + 0.8.

| Scheme | Velocity slopes | Temperature slopes |
|---|---|---|
| `per_stage` | 1.10, 1.09 | 1.14, 1.15 |
| `staggered` | 1.05, 1.10 | 1.05, 1.10 |

The errors of `per_stage` are about 18 times (velocity) and 11 times (temperature) smaller. Its order is hidden by a small
first order error: the pressure projection is lagged at the beginning of the substep, as specified. Updating the
convective projections in each stage does not change the slopes (1.07, 1.08), and extrapolating the pressure projection is
unstable.

Hydrostatic equilibrium: the spurious velocity is 0.11% of the free-fall velocity with n = 8 and 0.012% with n = 16.

## Remarks

- The convection term includes `(T - T_ref)·div(u)`, not `T·div(u)`: it conserves the energy too, without adding heat in
  proportion to the absolute temperature.
- With the thermal problem a retry reduces all the time step limits, not only the CFL one.
- The check of the temperature bounds rejects the substep if T exceeds the initial and boundary values by more than 10%
  (`temperature_bounds.tolerance`). An overshoot caused by a coarse mesh does not depend on the time step, so the retries
  cannot remove it and the run aborts. It happens in the start of the cube with Ra = 1e6 and n = 16 or 20 (13% and more):
  refine the mesh or increase the tolerance.
- The default `max_fourier_number` of the momentum (0.5) is above the limit of these meshes. The tests use 0.2.

## Regression

The existing `test_cfd_utils`, `test_vectorized_cfd_stage` and `test_python_pool` pass, as do the Phase 1 and 2 tests. The
lid-driven cavity is bit-identical to the original code with FE, SSPRK3 and RK4 in float32 and float64.

## Not verified

- `test_T7_cube_Ra_1e6` itself: the results of the table come from a script with the same cavity and meshes.
- GPU execution and CPU/GPU parity: no GPU was available. From `applications/FluidDynamicsApplication/tests`:

      python3 -m pytest test_vectorized_thermal_coupling.py -k "GPU or cube_Ra_1e6"
