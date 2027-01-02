
## Convection Diffusion Application

A set of elements, conditions, strategies and solvers necessary for the solution of convection-diffusion problems.

<p align="center">
  <img src="https://raw.githubusercontent.com/KratosMultiphysics/Documentation/master/Readme_files/ConvectionDiffusionApplication.png" alt="Solution" style="width: 600px;"/>
</p>

The application includes tests to check the proper functioning of the application

### Features:

- A set of *Neumann* conditions:
     * Flux conditions
     * Thermal conditions

- Elements:
    * Laplacian element (both 2D/3D)
    * Eulerian convection-diffusion (both 2D/3D)
    * Convection-diffusion (both 2D/3D)
    * Nonlinear heat and drying (2D, 3D and axisymmetric)
    * Explicit eulerian convection-diffusion (both 2D/3D)

- Strategies:
	* Non-linear/linear convection-diffusion strategy
	* Eulerian convection-diffusion strategy
	* Semi-Eulerian convection-diffusion strategy

- Utilities and others:
	* BFECC convection utility
	* BFECC elemental limiter convection utility
	* Convection particle
	* Face-heat utilities
	* Move particle utility
	* Pure convection tools
	* Pure convection (Crank-Nicolson) tools

### Nonlinear heat and drying of concrete

`NonlinearHeatElement` (`2D3N`, `2D4N`, `2D6N`, `2D8N`, `2D9N`, `3D4N`, `3D6N`, `3D8N`, `3D10N`, `3D20N` and `3D27N`) and `AxisymmetricNonlinearHeatElement` (`2D3N`, `2D4N`, `2D6N` and `2D8N`, with the axis in X and the radius in Y) solve

```text
( b(u_n+1) - b(u_n) ) / dt + v . grad b(u) = div( k(u) grad u ) + Q
```

The storage `b` is lumped in the nodes and its difference is the exact one, so a step can cross the whole interval of melting and the balance of heat is still exact. The tangent is consistent. The fluxes use `TIME_INTEGRATION_THETA`. With `STATIONARY` = 1 in the `ProcessInfo` (the `stationary` solver sets it) the term in time disappears. The velocity `v` is the convection variable: with the opposite of the velocity of a source, it is the steady solution in the frame of the source, with the stabilisation SUPG in the direction of the flow.

The string property `DIFFUSION_LAW` is the law of `b` and `k`:

| `DIFFUSION_LAW` | Unknown | Properties |
|---|---|---|
| `enthalpy` (default) | `TEMPERATURE` | `DENSITY`, `SPECIFIC_HEAT` and `CONDUCTIVITY`, each one with an optional table of the unknown, and optionally `LATENT_HEAT`, `MELT_TEMPERATURE_1` and `MELT_TEMPERATURE_2`. Or a table `ENTHALPY` (by unit of volume) |
| `granger` | `WATER_CONTENT` | `D = DRYING_DIFFUSIVITY exp(DRYING_EXPONENT C)` |
| `bazant` | `WATER_CONTENT` | `D = DRYING_DIFFUSIVITY (al + (1 - al) / (1 + ((1 - h) / (1 - hc))^n))`, with `DRYING_DIFFUSIVITY_RATIO` (al), `DRYING_CRITICAL_HUMIDITY` (hc), `DRYING_EXPONENT` (n) and a sorption curve |
| `capillary` | `WATER_CONTENT` | Transport of liquid and vapour: `INTRINSIC_PERMEABILITY`, `POROSITY`, `CAPILLARY_PRESSURE_SCALE`, `CAPILLARY_EXPONENT`, and optionally `VAPOUR_POROSITY_EXPONENT` and `VAPOUR_SATURATION_EXPONENT` |

`granger` and `bazant` also take `DRYING_ACTIVATION_TEMPERATURE` (`Q / R`, in kelvin) and `REFERENCE_TEMPERATURE`. The temperatures of these laws are absolute, and they come from the nodal `TEMPERATURE` when the model part has it. The sorption curve is a table of `WATER_CONTENT` and `RELATIVE_HUMIDITY`, or the law of van Genuchten with `POROSITY`, `CAPILLARY_PRESSURE_SCALE` and `CAPILLARY_EXPONENT`.

`DryingFace` and `AxisymmetricDryingFace` are the exchange of water with the air, with `DRYING_SURFACE_COEFFICIENT` `B`:

* `AMBIENT_RELATIVE_HUMIDITY` and a sorption curve: `q = B (h(C) - h_ext)`.
* `AMBIENT_WATER_CONTENT` `C_eq` and `INITIAL_WATER_CONTENT` `C_0`: `q = (B / 2) (C - C_eq) (2 C_0 - C_eq - C) / (C_0 - C_eq)^2`.

`NonlinearHeatUtility` has the amount of heat or water in a model part, the flux through its conditions, and the nodal `RELATIVE_HUMIDITY`. Use `"line_search" : true` in the solver when there is a front (`"line_search_settings"` has its parameters).

The coupled solver `ThermoMechanicallyCoupled` accepts these elements in `"element_replace_settings"` of the thermal solver, and the optional `"drying_solver_settings"`, with the same format as the thermal ones: it solves the temperature, then `WATER_CONTENT` with this temperature, and then the structure, where the laws of creep and shrinkage of the `ConstitutiveLawsApplication` read both and the humidity. The materials of each solver need different `"properties_id"`.

The optional `"metallurgy_settings"` calculate the phases of a steel after the temperature, with `MetallurgicalPhasesUtility` of the `ConstitutiveLawsApplication`, for the laws `SmallStrainImplicitMultiphaseSteel`. With `"heat_source_variable" : "HEAT_FLUX"` the latent heat of the transformations is a source of the next step.
