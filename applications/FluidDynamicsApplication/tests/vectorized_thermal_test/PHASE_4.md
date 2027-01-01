# Phase 4: variable properties and conjugate heat transfer

**Status: all the requirements are met on CPU.** The reference values of the cavity with a conducting body are those of
the specification: the paper (House, Beckermann and Smith, 1990) could not be accessed to check them.

- `viscosity_settings.temperature_law`, `thermal_settings.conductivity_law` and `thermal_settings.specific_heat_law`:
  `constant` (default), `linear` or `sutherland`, evaluated in each stage with the mean temperature of the element.
- With a variable viscosity the viscous term is `(∇w, mu·(∇u + ∇u^T))`. The Laplacian form, which is still used with a
  constant one, is not valid if the viscosity changes between elements. The natural outlet condition differs in both forms.
- `thermal_settings.solid_regions`: list of `model_part_name`, `density`, `specific_heat` and `conductivity`. The volume
  geometries of these model parts are removed from the fluid and added to the thermal arrays, with zero velocity.
- `thermal_settings.thermal_subcycling` (off by default, `staggered` only): the thermal problem no longer limits the time
  step of the fluid. It subcycles the complete thermal problem, not only the solid.
- `HEAT_FLUX` is nodal. In the nodes of an interface it acts on the elements of both sides, so a source that is uniform in the
  solid extends half an element into the fluid (5% more power in the `cylinder_cooling_Re100_Pr2_vectorized` example). To apply
  the exact power, multiply the values of these nodes by the part of their volume that is solid.
- Example: `cavity_with_wall_parameters.json` (Sutherland viscosity and conductivity, conducting wall).

## Results (float64, CPU, SSPRK3)

| Test | Requirement | Measured |
|---|---|---|
| Composite wall, three layers: temperature, heat flux | < 0.5% | 4.5e-14, 2.9e-13 (nodes on the interfaces) |
| Conducting body, k ratio 0.2: hot wall Nu | 4.6257 within 2% | 4.6150 (-0.23%) |
| Conducting body, k ratio 1 | 4.5061 within 2% | 4.4967 (-0.21%) |
| Conducting body, k ratio 5 | 4.3221 within 2% | 4.3131 (-0.21%) |
| Fluid and solid layers at rest | < 0.5% (own) | passed |
| Slab with `k = 1 + 2T` | < 1e-3 (own) | passed |
| Couette flow with `mu = 1 + 4T`, n = 12, 24: maximum error | < 1e-3 (own) | 1.6e-3, 4.9e-4 |
| Fluid substeps without and with thermal subcycling | | 6304, 224 |

The conducting body has size L/2, with Ra = 1e5, Pr = 0.71 and a 32x32 mesh refined next to the walls and the body.

The slopes of the Couette flow are below 2 but increase with the refinement: 1.57, 1.70 and 1.74 in the maximum norm and
1.62, 1.75 and 1.83 in the L2 norm, between n = 8, 12, 16 and 24. The test requires 1.7 in the maximum norm.

## Regression

The existing `test_cfd_utils`, `test_vectorized_cfd_stage` and `test_python_pool` pass, as do the tests of the previous
phases. The lid-driven cavity is bit-identical to the original code with FE, SSPRK3 and RK4 in float32 and float64.

## Not verified

GPU execution and CPU/GPU parity: no GPU was available. The viscous stress has a single implementation for NumPy and CuPy,
without a fused kernel. From `applications/FluidDynamicsApplication/tests`:

    python3 -m pytest test_vectorized_thermal_properties.py -k GPU
