# Phase 6: low-Mach

**Status: both benchmarks meet their requirements on CPU.**

Settings: `thermal_settings.low_mach` with `enabled` (false), `thermodynamic_pressure`, `gas_constant`, `mean_density` (0 to
take that of the initial temperature) and `closed_domain` (true). It requires absolute temperatures, a positive
`reference_temperature` and `conservative_form` false. Example: `low_mach_cavity_parameters.json`.

`linear_solver_settings.hierarchy_refresh_frequency` (0, never) rebuilds the AMG hierarchy every N pressure solves. It only
has effect on GPU, as the CPU solver has no preconditioner.

## Formulation

- `rho = P/(R·T)` in each stage, with `P` from the conservation of the mass in a closed domain and constant otherwise.
- Momentum: elemental density in the convective and stabilization terms, nodal density in the lumped mass, deviatoric
  viscous stress and force `(rho - rho_0)·g`.
- Pressure: elemental coefficient `1/rho` and source `S = (1/T)·DT/Dt - (1/P)·dP/dt`. `dP/dt` is computed so that the
  discrete integral of S is zero, which is the condition for the pressure problem of a closed domain to have a solution.
- In the nodes with fixed temperature the heat balance gives the reaction, so there `DT/Dt = dT/dt + u·∇T`.

It cannot be combined with `fct`, `solid_regions`, `specific_heat_law`, `porous_regions`, `dynamic_subscales`,
`scalar_settings`, `weak_compressibility` or the `staggered` scheme: these combinations raise an error.

## Results (float64, CPU, SSPRK3)

Le Quere et al. (2005), Ra = 1e6, epsilon = 0.6, T_0 = 600 K, P_0 = 101325 Pa, Pr = 0.71. Requirement: Nu within 1% and
P/P_0 within 0.05%. The reference values were checked in the paper. The mesh is not specified.

| Case | n | Nu hot | Nu cold | P/P_0 |
|---|---|---|---|---|
| T1, constant properties | 24 | 8.7701 (-1.01%) | 8.8378 (-0.25%) | 0.855127 (-0.141%) |
| | 32 | 8.8134 (-0.52%) | 8.8398 (-0.23%) | 0.855461 (-0.103%) |
| | 48 | 8.8408 (-0.21%) | 8.8489 (-0.12%) | 0.855905 (**-0.0506%**) |
| | 64 (test) | 8.8494 (-0.12%) | 8.8536 (-0.07%) | 0.856092 (-0.029%) |
| | reference | 8.85978 | 8.85978 | 0.856338 |
| T2, Sutherland law | 24 | 8.5696 (-1.35%) | 8.6840 (-0.03%) | 0.924340 (-0.016%) |
| | 32 | 8.6246 (-0.71%) | 8.6665 (-0.23%) | 0.924269 (-0.024%) |
| | 48 (test) | 8.6611 (-0.29%) | 8.6702 (-0.19%) | 0.924355 (-0.014%) |
| | reference | 8.6866 | 8.6866 | 0.924487 |

T1 needs n = 64: with n = 48 the pressure is out of the tolerance by 0.0006%. The values of the 24 and 32 meshes are
those of the intermediate steps, with a less strict steady state criterion.

| Own test | Measured |
|---|---|
| Heated closed box, rho·cv·dT/dt = Q | exact to 1e-9 |
| Heated open channel, rho·u constant: maximum error of T, u and the pressure drop with 10 elements | 0.07%, 0.12%, 0.03% |
| Integral of the discrete S, mass of the gas | zero and constant to round-off |
| Boussinesq limit, Ra = 1e3, epsilon = 0.005, n = 12 | Nu = 1.108 (reference 1.118) |

## Remarks

- The heat of the hot and cold walls is not exactly the same: the energy equation is not in conservative form. The
  difference is a discretization error: 4.3%, 1.3% and 0.3% with n = 10, 14 and 20 (T2 properties, Ra = 1e4).
- Most of the error of P/P_0 comes from the nodal quadrature of `1/T`. It is the one that conserves the lumped mass.

## Regression

The existing `test_cfd_utils`, `test_vectorized_cfd_stage` and `test_python_pool` pass, as do the tests of the previous
phases. The lid-driven cavity is bit-identical to the original code with FE, SSPRK3 and RK4 in float32 and float64. The
fast tests also pass with Kratos compiled from this repository, as does the complete `small` suite of the application.

## Not verified

- GPU execution and CPU/GPU parity: no GPU was available. This includes the effect of `hierarchy_refresh_frequency`: only
  its flag is tested. From `applications/FluidDynamicsApplication/tests`:

      python3 -m pytest test_vectorized_low_mach.py -k GPU

- Open domains only have the test of the channel.
