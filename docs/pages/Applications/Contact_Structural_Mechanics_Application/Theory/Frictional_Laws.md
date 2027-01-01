---
title: Catalogue of Frictional Laws
keywords: contact, friction, frictional law, Coulomb, Tresca, Orowan, Wanheim, Bay, Stribeck, slip weakening, rate and state, wear, Archard, thermal, orthotropic, Dahl, LuGre, Kratos
tags: [contact, theory, friction, ContactStructuralMechanicsApplication]
sidebar: contact_structural_mechanics_application
summary: Formulas, parameters, sources, settings and limitations of the frictional laws that can be selected by name in the contact processes, and of the thermo-mechanical contact with frictional heat.
---

This page describes all the laws of `custom_frictional_laws/`. How they are used by the conditions and the active set is explained in [Frictional laws and MPC constraint](../Implementation/Frictional_Laws_And_MPC_Constraint.html), and the frictional formulation in [Frictional contact](Frictional_Contact.html).

Here $$p > 0$$ is the pressure in compression (the code keeps it negative), $$v$$ the slip velocity, $$s$$ the threshold (maximum tangential traction) and $$\mathbf{t}$$ the tangential traction. All the laws work with the ALM and penalty formulations, in 2D and 3D. The MPC contact only supports Coulomb.

## Selection

The law is selected by name, and its parameters are given with the names of their variables. A name which is not a parameter of the law, or a missing mandatory parameter, is an error. The parameters can also be defined in the properties, which have priority.

```json
"contact_type"              : "Frictional",
"frictional_law"            : "SlipWeakening",
"frictional_law_parameters" : {"0" : {"STATIC_FRICTION_COEFFICIENT" : 0.6, "DYNAMIC_FRICTION_COEFFICIENT" : 0.4, "FRICTION_CRITICAL_SLIP" : 1.0e-3}}
```

The friction can also be defined once for each pair of materials, with values that change in time and space: see [Friction between materials](Friction_Between_Materials.html).

The key `"0"` is the contact pair. `friction_coefficients`, `tresca_thresholds` and `friction_cohesions` are equivalent to `FRICTION_COEFFICIENT`, `TRESCA_FRICTION_THRESHOLD` and `FRICTION_COHESION`.

## Laws which depend on the pressure

| Law | Threshold | `frictional_law_parameters` of a pair |
|---|---|---|
| `Coulomb` | $$s = \mu p$$ | `{"FRICTION_COEFFICIENT" : 0.3}` |
| `Tresca` | $$s = \tau_{max}$$ | `{"TRESCA_FRICTION_THRESHOLD" : 1.0e6}` |
| `CappedCoulomb` | $$s = \min(c + \mu p, \tau_{max})$$ | `{"FRICTION_COEFFICIENT" : 0.3, "FRICTION_COHESION" : 1.0e5, "TRESCA_FRICTION_THRESHOLD" : 1.0e6}` |
| `SmoothCappedCoulomb` | $$s = \tau_{max}\tanh\left((c + \mu p)/\tau_{max}\right)$$ | the same |
| `PowerLaw` | $$s = k\,p^n$$, and $$s = k\,p_0^{n-1}\,p$$ if $$p < p_0$$ | `{"FRICTION_POWER_COEFFICIENT" : 2.0, "FRICTION_POWER_EXPONENT" : 0.8, "FRICTION_REFERENCE_PRESSURE" : 1.0e3}` |
| `WanheimBay` | see below | `{"FRICTION_FACTOR" : 0.4, "FRICTION_SHEAR_YIELD_STRESS" : 1.0e8}` |

- `CappedCoulomb` without cohesion is the Coulomb–Orowan law of metal forming. The cohesion only acts while there is contact: it is not an adhesion, and does not resist the opening.
- `PowerLaw` needs the reference pressure $$p_0$$ because the derivative of $$p^n$$ is infinite without pressure if $$n < 1$$.
- `WanheimBay`, with $$m$$ = `FRICTION_FACTOR` and $$k$$ = `FRICTION_SHEAR_YIELD_STRESS`, is proportional up to the limit $$(p', s')$$ and then tends to $$m\,k$$ as the real contact area grows to the apparent one:

<p align="center">$$s = \begin{cases} \dfrac{s'}{p'}\,p & p \le p' \\ s' + (m\,k - s')\left(1 - \exp\left(\dfrac{(p' - p)\,s'}{(m\,k - s')\,p'}\right)\right) & p > p' \end{cases}$$</p>

<p align="center">$$p' = k\,\dfrac{1 + \pi/2 + \arccos m + \sqrt{1 - m^2}}{1 + \sqrt{1 - m}}, \qquad s' = k\left(1 - \sqrt{1 - m}\right)$$</p>

## Laws which depend on the slip, the velocity, the history or the temperature

| Law | Threshold | `frictional_law_parameters` of a pair |
|---|---|---|
| `StaticDynamicCoulomb` | $$\mu = \mu_d + (\mu_s - \mu_d)\,e^{-\alpha v}$$ | `{"STATIC_FRICTION_COEFFICIENT" : 0.4, "DYNAMIC_FRICTION_COEFFICIENT" : 0.2, "FRICTION_DECAY_COEFFICIENT" : 10.0}` |
| `SlipWeakening` | $$\mu = \mu_d + (\mu_s - \mu_d)\,e^{-\gamma/D_c}$$, with $$\gamma$$ the accumulated slip | `{"STATIC_FRICTION_COEFFICIENT" : 0.6, "DYNAMIC_FRICTION_COEFFICIENT" : 0.4, "FRICTION_CRITICAL_SLIP" : 1.0e-3}` |
| `Stribeck` | $$\mu = \mu_d + (\mu_s - \mu_d)\,e^{-(v/v_s)^2} + k_v\,v$$ | `{"STATIC_FRICTION_COEFFICIENT" : 0.15, "DYNAMIC_FRICTION_COEFFICIENT" : 0.05, "STRIBECK_VELOCITY" : 0.1, "VISCOUS_FRICTION_COEFFICIENT" : 0.01}` |
| `RateAndState` | see below | `{"FRICTION_COEFFICIENT" : 0.6, "RATE_STATE_DIRECT_EFFECT" : 0.01, "RATE_STATE_EVOLUTION_EFFECT" : 0.015, "REFERENCE_SLIP_VELOCITY" : 1.0e-6, "FRICTION_CRITICAL_SLIP" : 1.0e-5, "MINIMUM_SLIP_VELOCITY" : 1.0e-12}` |
| `WearCoulomb` | $$\mu = \mu_w + (\mu_0 - \mu_w)\,e^{-W/W_c}$$, with $$W$$ the frictional work by unit of area of the previous steps | `{"FRICTION_COEFFICIENT" : 0.1, "WORN_FRICTION_COEFFICIENT" : 0.3, "FRICTION_CRITICAL_WORK" : 1.0e4, "ARCHARD_WEAR_COEFFICIENT" : 1.0e-14}` |
| `ThermalCoulomb` | $$\mu = \mu_0\left(1 - \left(\dfrac{T - T_0}{T_l - T_0}\right)^n\right)$$ between $$T_0$$ and $$T_l$$ | `{"FRICTION_COEFFICIENT" : 0.3, "FRICTION_REFERENCE_TEMPERATURE" : 293.0, "FRICTION_LIMIT_TEMPERATURE" : 1500.0, "FRICTION_TEMPERATURE_EXPONENT" : 1.0}` |
| `TabulatedCoulomb` | $$\mu = f\,\mu(p, v)$$, bilinear in a table, with $$f$$ = `FRICTION_COEFFICIENT` (1 by default) | Only for the [friction between materials](Friction_Between_Materials.html#dependence-on-the-pressure-and-the-velocity), as the table is not a number |

`RateAndState` is the regularised Dieterich–Ruina law with the ageing law, integrated with backward Euler:

<p align="center">$$\mu = a\,\operatorname{asinh}\left(\dfrac{v}{2 v_0}\exp\left(\dfrac{\mu_0 + b\ln(v_0\,\theta/L)}{a}\right)\right), \qquad \dot\theta = 1 - \dfrac{v\,\theta}{L}$$</p>

In steady state $$\mu \approx \mu_0 + (a - b)\ln(v/v_0)$$. `MINIMUM_SLIP_VELOCITY` is added to $$v$$, so it is never zero. It gives the threshold of the stick state. If it is too small there is almost no friction at rest, any tangential force causes creep, and the convergence is difficult when the surfaces do not slide. The initial state is $$L/v_0$$.

The slip (length) is the weighted slip of the node divided by the row sum of the mortar operator $$\mathbf{D}$$ of the previous step, and the velocity is the slip divided by `DELTA_TIME`, which must be positive. The states are stored in the nodes once per converged step, as non-historical variables that can be printed: `ACCUMULATED_SLIP`, `RATE_STATE_VARIABLE`, `FRICTIONAL_WORK` and `WEAR_DEPTH`. The last one is the depth of Archard, $$h = \int k\,p\,v\,dt$$, and **it does not modify the geometry**.

## Laws which are not isotropic or without stick state

| Law | `frictional_law_parameters` of a pair |
|---|---|
| `OrthotropicCoulomb` | `{"FRICTION_COEFFICIENT" : 0.3, "FRICTION_COEFFICIENT_2" : 0.1, "FRICTION_DIRECTION_X" : 1.0, "FRICTION_DIRECTION_Y" : 0.0, "FRICTION_DIRECTION_Z" : 0.0}` |
| the same, not associated | the previous ones and `"SLIP_POTENTIAL_COEFFICIENT_1" : 1.0, "SLIP_POTENTIAL_COEFFICIENT_2" : 1.0` |
| `Dahl` | `{"FRICTION_COEFFICIENT" : 0.3, "BRISTLE_STIFFNESS" : 1.0e4}` |
| `LuGre` | `{"STATIC_FRICTION_COEFFICIENT" : 0.4, "DYNAMIC_FRICTION_COEFFICIENT" : 0.3, "STRIBECK_VELOCITY" : 0.1, "VISCOUS_FRICTION_COEFFICIENT" : 0.0, "BRISTLE_STIFFNESS" : 1.0e4, "BRISTLE_DAMPING" : 10.0}` |

**Orthotropic.** The traction is in an ellipse, and the slip is normal to other ellipse, the slip potential:

<p align="center">$$\left(\dfrac{t_1}{\mu_1}\right)^2 + \left(\dfrac{t_2}{\mu_2}\right)^2 = p^2, \qquad \left(v_1, v_2\right) \propto \left(\dfrac{t_1}{\nu_1^2}, \dfrac{t_2}{\nu_2^2}\right)$$</p>

The direction 1 is `FRICTION_DIRECTION` projected into the tangent plane, which must not be normal to the surface. By default $$\nu = \mu$$ (associated friction). With $$\nu_1 = \nu_2$$ the slip has the direction of the traction. With $$\mu_1 = \mu_2$$ and $$\nu_1 = \nu_2$$ it is Coulomb. In 2D there is only one tangential direction, so only one coefficient is considered.

**Dahl and LuGre.** The surfaces are connected with elastic bristles, with a deflection $$\mathbf{z}$$ stored in `BRISTLE_DEFLECTION`:

<p align="center">$$\dot{\mathbf{z}} = \mathbf{v} - \sigma_0\dfrac{\Vert\mathbf{v}\Vert}{g(v)}\,\mathbf{z}, \qquad \mathbf{t} = p\left(\sigma_0\,\mathbf{z} + \sigma_1\,\dot{\mathbf{z}} + \sigma_2\,\mathbf{v}\right), \qquad g(v) = \mu_d + (\mu_s - \mu_d)\,e^{-(v/v_s)^2}$$</p>

Dahl is the case $$g = \mu$$, $$\sigma_1 = \sigma_2 = 0$$. The evolution is integrated with backward Euler. These laws do not have a stick state: the active nodes are always in `SLIP`, and the traction before sliding is the one of the bristles. $$\sigma_0$$ is divided by the pressure, so it has units of inverse of length. The traction is saturated with a slip of about $$\mu/\sigma_0$$. If it is much smaller than the slip of a step the response is the one of Coulomb, but the Newton-Raphson method may not converge: in the tests it always converges up to a slip of 100 times this value.

## Thermo-mechanical contact with frictional heat

The solver `contact_thermo_mechanical_solver` solves in each step the structural problem with contact and the thermal one, several times (staggered), until the displacement and the temperature do not change. It needs the ConvectionDiffusionApplication, and is selected in the `StructuralMechanicsAnalysis` with the name of its module:

```json
"solver_settings" : {
    "solver_type"               : "KratosMultiphysics.ContactStructuralMechanicsApplication.contact_thermo_mechanical_solver",
    "domain_size"               : 2,
    "time_stepping"             : {"time_step" : 0.1},
    "frictional_heat_partition" : 0.5,
    "coupling_settings"         : {
        "first_solver"                    : "structural",
        "max_iteration"                   : 20,
        "temperature_relative_tolerance"  : 1.0e-6,
        "temperature_absolute_tolerance"  : 1.0e-9,
        "displacement_relative_tolerance" : 1.0e-6,
        "displacement_absolute_tolerance" : 1.0e-9
    },
    "structural_solver_settings" : { "contact_settings" : {"mortar_type" : "ALMContactFrictional"} },
    "thermal_solver_settings"    : { "solver_type" : "Transient", "model_import_settings" : {"input_type" : "use_input_model_part"} }
}
```

The power of a slave node is the product of its contact force and its slip, divided by the time step. A node which was not in contact in the previous step does not generate heat, because its slip is not known. `frictional_heat_partition` is the part which goes to the slave surface. The rest goes to the master nodes, distributed with the mortar operators. The flux, `FRICTIONAL_HEAT_FLUX`, is added to `FACE_HEAT_FLUX` during the solution of the step, and the heat applied is equal to the one generated. The thermal faces of the contact surfaces are created if the mesh does not have them. With `ThermalCoulomb` the coupling has both directions. The iterations converge if the friction does not change much with the increase of temperature of one step. If they do not converge (there is a warning), reduce the time step.

It does not include the heat conduction between the surfaces, nor the axisymmetric case. The thermal element `EulerianConvDiff` computes the gradient in the barycentre, so with quadrilaterals and hexahedra the temperature can have a checkerboard pattern which is not diffused. Use triangles and tetrahedra if the local temperature is important.

## Limitations

- **Several solutions.** The laws whose friction decreases (`StaticDynamicCoulomb`, `SlipWeakening`, `Stribeck`, `RateAndState`, `LuGre`) can have several solutions or jumps between them. Small steps may be needed.
- **Time step.** The slip velocity is the mean one of the step. In a quasi-static analysis the result of the laws which depend on the velocity depends on the time given to the load.
- **Tangential penalty.** With a small `tangent_factor` in the ALM, such as the previous default (`2.5e-2`, now `1.0`), the slip equation can have a second solution, where the traction of a node has the direction of its slip instead of the opposite one. Newton converges to it without warning, also with Coulomb. It appears with large slips per step, a changing direction of slip or a velocity which decreases fast. It has not been seen in converged steps with `1.0`. The result of the old default is recovered by giving the value in the settings. Check the sign of the traction if the friction force is lower than expected.
- **History.** `WearCoulomb` uses the work of the previous steps (explicit), so its error is proportional to the step. The others are implicit.
- **Nodes with several pairs.** The law is evaluated in each condition. If a slave node is paired with several master faces their pressures are different, and a law which is not proportional to the pressure is approximate. In the 3D patch of `tests/test_frictional_laws.py` the tangential force of the ALM is 3% lower than the one of the law with the automatic penalty, also with Coulomb, and 0.4% with a manual penalty ten times lower. In the penalty formulation Coulomb is exact, but the difference of the other laws is up to 13%. For the same reason, in the penalty formulation the states of these nodes are computed with the mean pressure of their pairs.
- **Axisymmetric conditions.** Their operators include the factor $$2\pi r/t$$, which the slip divided by the weight compensates, but a threshold given as a traction in the penalty formulation does not.

## Sources and verification

| Law | Source |
|---|---|
| `WanheimBay` | T. Wanheim, N. Bay, *A model for friction in metal forming processes*, CIRP Annals 27(1), 189–194, 1978 |
| `RateAndState` | J. H. Dieterich, 1979; A. Ruina, 1983. Regularised form: N. Lapusta et al., 2000, as reproduced in [arXiv:2509.04909](https://arxiv.org/pdf/2509.04909) |
| `Dahl` | P. R. Dahl, *A solid friction model*, The Aerospace Corporation, 1968 |
| `LuGre` | C. Canudas de Wit, H. Olsson, K. J. Åström, P. Lischinsky, *A new model for control of systems with friction*, IEEE Transactions on Automatic Control 40(3), 419–425, 1995 |

> **Note.** The original papers of `WanheimBay`, `Dahl` and `LuGre` were not available when the laws were implemented, so their equations have not been compared with them line by line. They have been checked against known results: the limit of proportionality of about 1.5 times the yield stress with $$m = 1$$ and the limit $$m\,k$$ (`WanheimBay`), the exponential solution and the hysteresis loop (`Dahl`), and the steady state $$g(v) + \sigma_2 v$$ (`LuGre`). Compare them with the original papers before using them in a validation.

Each law is verified with the derivatives by finite differences, the tangent of the conditions, a patch in 2D and 3D with ALM and penalty where the transferred force is the one of the law, and its reduction to a simpler law (`tests/cpp_tests/frictional_laws/`, `tests/test_frictional_laws.py`). The thresholds are also compared with their symbolic definition (`automatic_differentiation/frictional_laws/`), except the ones of `OrthotropicCoulomb`, `Dahl` and `LuGre`, which are not scalar functions, and the one of `TabulatedCoulomb`, which is compared with `Coulomb` and `Stribeck` with equivalent tables.
