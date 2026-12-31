# Phase 1: explicit thermal solver

- `vectorized_thermal_solver.py`: `VectorizedThermalSolver` (arrays only) and `ThermalModelPartInterface` (Kratos side).
- `vectorized_thermal_stage.py`: standalone stage with zero or prescribed `VELOCITY`.
- Example: `tests/vectorized_thermal_test/heated_slab_parameters.json`.

## Settings (`thermal_settings`)

| Name | Default | Notes |
|---|---|---|
| `max_fourier_number` | 0.2 | below the stability limit of all schemes in 2D and 3D |
| `conservative_form` | true | adds `(T - T_ref)·div(u)`; no effect if the discrete velocity is divergence-free |
| `reference_temperature` | 0.0 | `T_ref` |
| `dynamic_subscales` | false | subscale stored at the nodes of each element |
| `temperature_bounds` | check, 0.1 | with a source or imposed flux only finiteness is checked |
| `thermal_faces` | [] | names of `ApplyThermalFaceProcess`, plus `heat_flux` (positive outwards) |

Materials: `DENSITY`, `SPECIFIC_HEAT`, `CONDUCTIVITY` in property 1. `HEAT_FLUX` is the nodal volumetric source.
`REACTION_FLUX` is the heat (W) that enters through each fixed node.

A rejected substep reduces all the time step limits, not only the CFL.

## Results (float64, CPU)

| Test | Requirement | Measured |
|---|---|---|
| T1, L2 slopes, n = 10 to 80 | >= 1.9 | 2.04, 2.01, 2.00 |
| T1, temporal slope FE / RK2 / SSPRK3 / RK4 | >= order - 0.2 | 1.00 / 2.01 / 3.05 / 4.10 (lowest of each) |
| T2, L2 slopes, h = 1/150, 1/200, 1/300, 1/400 | >= 1.8 | quasi-static 1.94, 2.02, 2.05; dynamic 1.94, 2.04, 2.09 |
| T2, L2 error at h = 1/400 | comparable to 0.001575 | quasi-static 0.001466; dynamic 0.001571 |
| T3, energy drift per step, float64 | < 1e-12 | 2.7e-16 (2D), 2.9e-16 (3D) |
| T3, energy drift per step, float32 | < 1e-6 | 6.0e-9 (2D), 6.1e-9 (3D) |
| T4, Robin slab with source | < 0.5% | 0.006% |
| T4, radiative cooling | < 0.5% | 0.022% |

## Remarks on T2

- `sigma = sqrt(1 + 4kl²)`, as printed in the Kratos example page, does not satisfy the equation. The test uses
  `sqrt(1 + 4kt/l²)`.
- The page gives `k = exp(-3)`. With that value the hill reaches the boundaries, the free-space solution does not
  apply and the error stays at 0.0035 on every mesh. The test uses `k = 1e-3`. This is inferred, not confirmed.
- The page does not state the mesh of its 0.001575. At h = 1/150 the error here is 0.0105, dominated by the
  dispersion of the lumped mass.
- With h = 1/75 (2.5 elements across the hill) the first slope is 1.62. That mesh is not part of the test.

## Not verified

GPU execution and CPU/GPU parity: no GPU was available. The CUDA sources were compiled for CPU and agree with NumPy,
which checks their logic only. To run the GPU tests, from `applications/FluidDynamicsApplication/tests`:

    python3 -m pytest test_vectorized_thermal_solver.py -k GPU
