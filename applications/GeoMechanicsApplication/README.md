## Geo-Mechanics Application

The Geo-Mechanics Application contains features needed for common geotechnical/geomechanical applications within Kratos Multiphysics.

### Features:
- K<sub>0</sub> procedure, Quasi-static, dynamic

- Staged analysis

- Automatic time stepping

- 2D (plane strain and axisymmetric) and 3D UPw small displacement element for saturated and partially saturated porous media (with
equal order interpolation, unstable under incompressible-undrained
conditions)

- 2D (plane strain and axisymmetric) and 3D  Stable UPw small displacement element for saturated and partially saturated porous media
(with higher order interpolation for displacements)

- 2D (plane strain and axisymmetric) and 3D FIC-Stabilized UPw small displacement element for saturated and partially saturated porous media
(with equal order interpolation for displacements)

- UPw Quasi-zero-thickness interface elements for defining cracks and
joints under saturated and partially saturated conditions

- UPw Updated-Lagrangian element for saturated and partially saturated porous media (with
equal order interpolation, unstable under incompressible-undrained
conditions)

- Stable UPw Updated-Lagrangian element for saturated and partially saturated porous media
(with higher order interpolation for displacements)

- 2D and 3D truss and cable elements

- 2D curved beam elemens with 3 nodes

- 1D, 2D and 3D steady-state and transient groundwater flow elements

- Loading User Defined Soil Models (UDSM) dll/so, written in PLAXIS forrmat

- Loading User Materials (UMAT) dll/so, written in ABAQUS forrmat

- Safety of slopes with the method of slices (Bishop, Spencer and Morgenstern-Price), and with strength reduction
- Coupled problems of displacement, water pressure and temperature, for waste storage, geothermal energy and energy piles

- [Progressive excavation](custom_processes/README.md#progressive-excavation-process) of tunnels, with the release ratio and the lining of the convergence-confinement method

### Displacement, water pressure and temperature

With `"solver_type" : "U_Pw_T"` the analysis also solves the temperature. The mesh only needs the U-Pw elements
(`UPwSmallStrainElement...`, `SmallStrainUPwDiffOrderElement...` and the axisymmetric ones): the solver creates the thermal elements,
with linear functions in the elements with linear pressure. The thermal conditions are the ones of `GeoMechanics_T_Solver`.

```json
"solver_settings" : {
    "solver_type"                : "U_Pw_T",
    "coupling_type"              : "monolithic",
    "maximum_coupling_iterations": 30,
    "coupling_tolerance"         : 1.0e-6,
    "water_viscosity"            : true,
    "scheme_type"                : "Backward_Euler"
}
```

`"monolithic"` solves all the fields in one system, and `"staggered"` the temperature and the rest in turns, until they do not
change. Both give the same results. The properties of the ground need the ones of the thermal elements, and the effects of the
temperature are optional:

| Property | Effect |
|---|---|
| `THERMAL_EXPANSION_COEFFICIENT_SOLID` | Linear coefficient of the grains, and of the drained skeleton. The thermal strain is zero with the temperatures of the beginning of each stage |
| `THERMAL_EXPANSION_COEFFICIENT_WATER` | Linear coefficient of the water: a third of the volumetric one. A fast heating increases the water pressure |
| Table `TEMPERATURE` - `DYNAMIC_VISCOSITY` | Viscosity of the water. `"water_viscosity"` creates it, with `DYNAMIC_VISCOSITY` as the value at 20 °C |
| `CONSIDER_HEAT_ADVECTION` | The water transports heat. The element is stabilised (SUPG) |
| `BIOT_COEFFICIENT_VECTOR` | Different coefficients in each direction, as in bedded rocks, in place of `BIOT_COEFFICIENT`. Also without temperature |

The retention law gives the saturation in the three equations. The weight of the water does not change with the temperature.

The condition `PwVapourFluxCondition2D2N`, `2D3N`, `3D3N` and `3D4N` is the evaporation in the wall of a ventilated gallery: the flow is
`VAPOUR_TRANSFER_COEFFICIENT` (m/s) by the density of saturated vapour and by the difference between the relative humidity of the wall, from its
suction with Kelvin's law, and the one of the air, the nodal `AIR_HUMIDITY` in %. It needs the international system of units.

### Slope stability

`slope_limit_equilibrium.py` gives the safety factor of a slope, or the horizontal seismic coefficient of its failure, in some
seconds. The data are layers, or a 2D model part with its densities, strengths and water pressures:

```python
from KratosMultiphysics.GeoMechanicsApplication.slope_limit_equilibrium import LayeredSlope, MeshSlope, SlopeLimitEquilibrium

slope = LayeredSlope({
    "layers"      : [{"top" : [[0, 4.5], [13.5, 4.5], [22.5, 0], [36, 0]], "unit_weight" : 16.0, "cohesion" : 5.0, "friction_angle" : 20.0}],
    "bottom"      : -9.0,
    "water_table" : [[0, 2.0], [22.5, 0], [36, 0]]})
slope = MeshSlope(model_part)                                       # or this one
analysis = SlopeLimitEquilibrium(slope, {"method" : "spencer"})
circle = analysis.SearchCircles()
general = analysis.SearchGeneralSurfaces(circle)                    # polylines, for weak layers. It needs SciPy
print(circle.value, general.value)
analysis.Plot(circle, "slope.png")                                  # with the lowest factor of each entry and exit
```

The settings are described in the classes. The free water over the ground is not considered. Look always at the plot of the scan,
because a search can stop in a local minimum.

`apply_c_phi_reduction_process` reduces the strength in a finite element analysis. Its optional settings `"initial_safety_factor"`
(the factor of the first step, for example 0.9 times the result of the slices) and `"initial_increment"` (0.1 by default) save
steps, and the method `GetSafetyFactor` gives the largest factor with a converged solution.

### Slopes and soils after an earthquake

`newmark_sliding.py` calculates the sliding displacement of a slope with the method of Newmark. `CalculateSlidingDisplacement` integrates a record of
acceleration against the yield acceleration, for example the critical seismic coefficient of the method of slices multiplied by the gravity, and `SlipSurface`
gives the mean acceleration of the mass over a surface, its strength and its shear force in a finite element model. `newmark_sliding_process` does it during a dynamic
analysis:

```json
{
    "python_module": "newmark_sliding_process",
    "kratos_module": "KratosMultiphysics.GeoMechanicsApplication",
    "process_name":  "NewmarkSlidingProcess",
    "Parameters":    {
        "model_part_name":    "PorousDomain.slope",
        "points":             [[10.2, 4.5], [14.0, 0.9], [20.0, 0.1], [23.0, 0.0]],
        "yield_acceleration": 1.3,
        "both_signs":         true,
        "slope_settings":     {"gravity": 9.81}
    }
}
```

`liquefaction_ratio_process` gives the excess of pore pressure divided by the initial effective stress (vertical or mean) in the elements, `PORE_PRESSURE_RATIO`, and
its largest value in time, `MAXIMUM_PORE_PRESSURE_RATIO`, with a warning above 0.8. The sliding block has constant strength, so with liquefaction its displacement is not safe.

### Residual convergence with master-slave constraints

See [residual convergence with master-slave constraints](custom_utilities/README.md#residual-convergence-with-master-slave-constraints)
for the strategy-dependent handling of master and slave residuals.

### How to compile Geo-Mechanics Application

Make sure that the following lines are properly set in the configuration file:

#### Windows:
~~~
CALL :add_app %KRATOS_APP_DIR%\LinearSolversApplication;
CALL :add_app %KRATOS_APP_DIR%\StructuralMechanicsApplication;
CALL :add_app %KRATOS_APP_DIR%\GeoMechanicsApplication;
~~~

#### Linux:
~~~
add_app ${KRATOS_APP_DIR}/LinearSolversApplication;
add_app ${KRATOS_APP_DIR}/StructuralMechanicsApplication;
add_app ${KRATOS_APP_DIR}/GeoMechanicsApplication;
~~~

#### Note: 
- MPI has not been tested and does not work.

- The UMAT/UDSM constitutive models are not included in this repository. Some practical constitutive models can be found at https://soilmodels.com for instance.


