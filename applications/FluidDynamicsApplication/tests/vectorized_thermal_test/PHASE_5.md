# Phase 5: extensions

**Status: implemented and checked on CPU.** The specification does not give tests for these options, so the requirements
of the table are own ones. All the options are off by default and belong to the `solver_settings`.

| Option | Settings |
|---|---|
| LES | `viscosity_settings.turbulence_model`: `smagorinsky`, `wale` or `vreman`; `smagorinsky_constant` (0.17, Vreman uses `2.5·C_s^2`), `wale_constant` (0.325). `thermal_settings.turbulent_prandtl_number` (0.85) |
| Non-Newtonian | `viscosity_settings.rheology`: `power_law` or `bingham` (Papanastasiou). `maximum_viscosity` is mandatory |
| Brinkman-Forchheimer | `porous_regions`: list of `model_part_name`, `permeability`, `forchheimer_coefficient` |
| Dynamic subscales of the momentum | `dynamic_subscales` |
| Passive scalars | `scalar_settings`: list `scalars` of `variable_name`, `diffusivity`, `reference_value`; `fct` (true), `conservative_form` (false) |

Example with all of them: `cavity_with_extensions_parameters.json`.

## Results (float64, CPU, SSPRK3)

| Test | Measured |
|---|---|
| LES, analytic gradients | exact. In a pure shear WALE and Vreman give 0 |
| LES, uniform flow | nu_t < 1e-10 |
| LES, Taylor-Green vortex, 8^3 mesh, energy at t = 1 | 7.0845 without model, 7.0381 Smagorinsky, 7.0779 WALE, 7.0477 Vreman |
| Power law Poiseuille, n = 0.5: maximum relative error with 8, 16, 24 elements | 5.7e-3, 2.1e-3, 1.0e-3 |
| Power law Poiseuille, n = 1.5 | 7.2e-3, 2.7e-3, 1.5e-3 |
| Bingham Poiseuille, 12 elements | 4.2e-3 |
| Bingham Couette in an annulus, 6x30 cells, maximum viscosity 20 | radial velocity 2.4e-4, plug with the maximum viscosity |
| Brinkman channel, 10, 20 and 40 elements | 3.0e-2, 1.1e-2, 3.1e-3 (slopes 1.49, 1.77) |
| Forchheimer, pressure drop, porous half of a channel | relative error 2e-11 |
| Porous medium with dt·sigma/rho = 667 | stable, relative error 5e-11 |
| Dynamic subscales, difference with the quasi-static ones | 7.4e-4 in the transient, 7.5e-7 in the steady state |
| Scalars, difference with the thermal solver, FCT and OSS, 2D and 3D | < 1e-12 |

The slopes of the channels are below 2 in these meshes. They increase with the refinement: the Brinkman boundary layer has
width 0.1, and the power law solutions are not smooth in the centreline.

## Bounds or conservation of the scalars

The velocity is not exactly divergence-free, because of the pressure stabilization and because the stage velocities are not
projected. `(c - c_ref)·div(u)` compensates the mass, but it is a source for the bounds. In a cavity with Re = 1000, 20x20
elements, t = 2 and a scalar initially between 0 and 1:

| Form | Range | Change of the mass |
|---|---|---|
| FCT, not conservative (default) | [0, 1] | 0.8% |
| FCT, conservative | [0, **1.54**] | 3e-15 |
| OSS, conservative | [-0.20, 1.50] | 2e-16 |

The temperature equation keeps the conservative form by default, as specified.

## Remarks

- nu_t is included in the Fourier number of the momentum, of the temperature and of the scalars.
- With a variable viscosity the diffusive time step is `0.5·max_fourier_number·rho·h^2/mu`. The spectral radius of
  `(∇w, mu·(∇u + ∇u^T))` is up to twice the one of the Laplacian form (computed: 2.0 in right triangles, 1.8 in unstructured
  meshes, 1.5 in tetrahedra), so the SSPRK3 limit of the structured meshes is 0.19. Without the factor the Bingham Couette
  flow had a bounded oscillation with `max_fourier_number` = 0.2, which reduced the viscosity of the plug. The straight
  channels did not show it. The low-Mach form has only the deviatoric part (ratio 1.35) and it is not modified.
- The filter width is `volume^(1/dim)` of each element.
- The porous drag is implicit on the lumped diagonal, with sigma frozen in the substep: first order in time, and exact in
  the steady state. The correction of the velocity and the pressure matrix include the same factor.
- The scalars cannot be used together with `solid_regions`.

## Regression

The existing `test_cfd_utils`, `test_vectorized_cfd_stage` and `test_python_pool` pass, as do the tests of the previous
phases. The lid-driven cavity is bit-identical to the original code with FE, SSPRK3 and RK4 in float32 and float64.

## Not verified

GPU execution and CPU/GPU parity: no GPU was available. The new terms use array operations for both NumPy and CuPy, without
fused kernels, except for the FCT ones of Phase 2. From `applications/FluidDynamicsApplication/tests`:

    python3 -m pytest test_vectorized_cfd_extensions.py -k GPU
