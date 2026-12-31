# Phase 2: boundedness

**Status: `fct` meets its requirement. `discontinuity_capturing` does not: the undershoot is -11.0% of the peak and the
requirement is -1%.** `test_dc_rotating_hill` keeps the required threshold and is marked as an expected
failure.

- `discontinuity_capturing` (off by default): crosswind dissipation with `discontinuity_capturing_constant` (0.7).
- `fct` (off by default): linearized FEM-FCT in each forward Euler stage of SSPRK3. It replaces the OSS stabilization and
  cannot be combined with `discontinuity_capturing` or `dynamic_subscales`.
- Example: `tests/vectorized_thermal_test/rotating_hill_parameters.json` (`fct`, coarse 10x10 mesh).

## Results (float64, CPU, SSPRK3, CFL 0.5, one revolution)

Cosine hill of radius 0.15 and height 1 in the unit square, right triangles. The specification does not define the hill
or its mesh.

| Test | Requirement | Measured |
|---|---|---|
| `fct`, hill, n = 64: minimum | >= -1e-6 | -9.6e-24 (maximum 0.995, final peak 0.833, L2 error 0.0090) |
| `fct`, slotted disc, n = 48: minimum | >= -1e-6 | -4.6e-20 (maximum 1.000) |
| `fct`, diffusion only: L2 slopes, n = 12, 24, 48 | >= 1.9 (own) | 1.98, 2.00 |
| `fct`, energy drift per step | < 1e-12 (own) | passed in 2D and 3D |
| `discontinuity_capturing`, hill, n = 64: minimum | >= -0.01 | **-0.110, failed** (final peak 0.710, L2 error 0.049) |
| `discontinuity_capturing`, hill, n = 128: minimum | >= -0.01 | **-0.058, failed** (final peak 0.923, L2 error 0.017) |

## Why the crosswind dissipation misses the requirement

The largest undershoot is the wake behind the hill, produced by the dispersion error of the lumped mass. Its gradient is
mostly along the streamlines, the direction that the crosswind projector removes. Experiments with n = 64 (not in the code):

| Variant | Minimum | Final peak | L2 error |
|---|---|---|---|
| OSS only | -0.128 | 0.855 | 0.049 |
| OSS only + mass correction | -0.038 | 0.906 | 0.015 |
| crosswind, projected residual (implemented) | -0.110 | 0.710 | 0.049 |
| crosswind, complete residual (literal formula) | -0.095 | 0.497 | 0.065 |
| crosswind, complete residual, C_dc = 1.4 | -0.072 | 0.381 | 0.075 |
| crosswind, projected residual + mass correction | -0.032 | 0.729 | 0.025 |
| crosswind, complete residual + mass correction | -0.024 | 0.538 | 0.053 |
| isotropic, projected residual | -0.046 | 0.634 | 0.047 |
| isotropic, projected residual + mass correction | -0.0018 | 0.620 | 0.033 |
| isotropic, complete residual | -0.0039 | 0.252 | 0.078 |
| `fct` (implemented) | -1e-23 | 0.833 | 0.0090 |

"Mass correction" is one pass of `k <- k + M_L^-1 (M_L - M_C) k` on the rate of each stage. The undershoot of the crosswind
variants only halves with each refinement: with n = 128 it is -0.058, and -0.016 with the mass correction. At that rate the
requirement would need about n = 700, or n = 200 with the correction (extrapolated, not run).

No variant with the crosswind projector meets the requirement on these meshes. `fct` is the only one without undershoots,
and has the lowest L2 error.

## Remarks

- `k_dc` uses the projected residual `rho·cp·u·∇T - xi`. With the complete residual it is about `0.35·h·|u|` everywhere.
- `k_dc` is limited to `0.5·C_dc·h·rho·cp·|u|`, and the Fourier number includes that limit.
- With `fct` the fixed nodes use the imposed rate and value in the fluxes and in the bounds. Their residual is the
  reaction: using it instead reduces the scheme to first order next to the walls.

## Regression

The existing `test_cfd_utils`, `test_vectorized_cfd_stage` and `test_python_pool` pass, as do the Phase 1 tests. The
lid-driven cavity is bit-identical to the original code with FE, SSPRK3 and RK4 in float32 and float64.

## Not verified

GPU execution and CPU/GPU parity: no GPU was available. The CUDA sources were compiled for CPU and agree with NumPy,
which checks their logic only. To run the GPU tests, from `applications/FluidDynamicsApplication/tests`:

    python3 -m pytest test_vectorized_thermal_boundedness.py -k GPU
