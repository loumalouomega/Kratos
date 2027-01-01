---
title: Friction Between Materials
keywords: contact, friction, tribology, tribological pair, materials, surface state, lubrication, friction coefficient, temperature, spatial distribution, TabulatedCoulomb, Kratos
tags: [contact, theory, friction, tribology, ContactStructuralMechanicsApplication]
sidebar: contact_structural_mechanics_application
summary: Definition of the friction for each pair of materials and state of their surfaces, with coefficients that change with the time, the position, the temperature, the accumulated slip, the pressure and the velocity.
---

Friction is not a property of a material, nor of a contact pair of the model: it is a property of **two surfaces in contact and of their state**. With the setting `tribology` of the contact processes it is defined once for each pair of materials, with any of the [frictional laws](Frictional_Laws.html), and each slave node takes the one of the materials which are really in contact with it. If a body slides from steel to ice, its friction changes.

The definition by contact pair (`friction_coefficients` and the other keys of the [settings](../Usage/Contact_Process_Settings_Reference.html#frictional-parameters)) is still valid and did not change. Only one of them can be used: it is an error if both define the friction.

## Definition

```json
"contact_type" : "Frictional",
"tribology"    : {
    "filename"           : "Tribology.json",
    "materials_filename" : "StructuralMaterials.json"
}
```

The materials are identified by their `"name"` in the file of the materials (`"Material" : {"name" : "Steel", ...}`). The tribology can be in a different file, or in the file of the materials itself, as the solver ignores the additional keys.

```json
{
    "surface_states" : {"Lubricated" : ["Structure.Oil_Zone"]},
    "tribological_pairs" : [{
        "materials"      : ["Steel", "Rubber"],
        "frictional_law" : "Coulomb",
        "parameters"     : {"FRICTION_COEFFICIENT" : 0.6}
    },{
        "materials"      : ["Steel", "Rubber"],
        "surface_states" : ["Lubricated", ""],
        "parameters"     : {"FRICTION_COEFFICIENT" : 0.05}
    }],
    "default_pair" : {"frictional_law" : "Tresca", "parameters" : {"TRESCA_FRICTION_THRESHOLD" : 1.0e6}}
}
```

| Key | Meaning |
|---|---|
| `surface_states` | Optional. Names of the states of the surfaces, each one with the sub model parts where it is. A face has the state if all its nodes are in the sub model part |
| `materials` | The two materials. The order does not matter, and they can be the same one |
| `surface_states` (in a pair) | The state of each one of the two materials, in the same order. Empty means any state |
| `frictional_law` | Any law of the [catalogue](Frictional_Laws.html), `Coulomb` by default |
| `parameters` | The parameters of the law, by the name of their variables |
| `table` | Only for the law `TabulatedCoulomb`, see below |
| `default_pair` | Optional. The friction of all the materials without definition |

**Selection.** The most specific definition has priority: the one with two states, then with one, then without states, and finally the default one. Two definitions equally specific are an error. If two materials come into contact and there is no definition for them, nor a default one, it is an error which says their names. The friction of a pair is never computed from values of each material, as there is no physical basis for it.

## Values of the parameters

Each parameter can be a number, or depend on the state of the interface:

| Definition | Value |
|---|---|
| `0.3` | Constant |
| `"0.3*exp(-0.1*t)*(1 + 0.2*sin(10*X))"` | Function of the time `t`, the current coordinates `x`, `y`, `z` and the initial ones `X`, `Y`, `Z` |
| `{"function" : "1 + 0.2*sin(10*X)", "attached_to" : "Steel"}` | The same, evaluated in the surface of that material |
| `{"variable" : "TEMPERATURE", "data" : [[20, 0.3], [400, 0.1]]}` | Table of a nodal variable, linear between the points and constant out of them |
| `{"variable" : "MY_VARIABLE"}` | The nodal variable itself, for example a field which comes from a measure |
| `{"value" : 0.3, "factors" : [...]}` | The product of several of the previous ones |

With `factors` the effects are combined, as in $$\mu = \mu_0\,f(T)\,g(s)\,h(X)$$:

```json
"FRICTION_COEFFICIENT" : {
    "value"   : 0.3,
    "factors" : [
        {"variable" : "TEMPERATURE",      "data" : [[20, 1.0], [400, 0.6]]},
        {"variable" : "ACCUMULATED_SLIP", "data" : [[0.0, 1.0], [0.5, 1.4]]},
        {"function" : "1 + 0.2*sin(10*X)", "attached_to" : "Steel"}
    ]
}
```

- **Nodal variables.** Any scalar nodal variable, historical or not. If a node does not have it, it is an error. The history of the friction, `ACCUMULATED_SLIP` and `FRICTIONAL_WORK`, is stored with all the laws, and it is zero at the beginning. `WEAR_DEPTH` is only computed by `WearCoulomb`. A process which assigns a nodal field must be before the contact process in the project parameters.
- **Which surface.** By default the functions and variables are evaluated in the slave node. With `attached_to` they are evaluated in the surface of the material, or of the surface state, with that name. If it is the master, this is the closest point of the master surface, so a pattern given with the initial coordinates moves with that body. If the two surfaces have the same name it is an error, as it is not possible to know which one is meant: give them different names or states.

## Dependence on the pressure and the velocity

The previous values are constant during the solution of a step. The pressure and the slip velocity change in each iteration, so their dependence is part of the law, `TabulatedCoulomb`, which is considered in the tangent matrix:

```json
{
    "materials"      : ["Steel", "Rubber"],
    "frictional_law" : "TabulatedCoulomb",
    "table"          : {
        "pressures"  : [1.0e5, 1.0e6, 1.0e7],
        "velocities" : [0.0, 0.1],
        "values"     : [[0.60, 0.50],
                        [0.45, 0.35],
                        [0.30, 0.20]]
    }
}
```

There is one row for each pressure and one column for each velocity. The value is bilinear between the points, and constant out of them. `pressures` or `velocities` can be omitted if there is only one. The table is multiplied by `FRICTION_COEFFICIENT`, which is one by default, so it can be combined with the other dependences. This law can only be used with `tribology`.

## How it works

1. At the beginning, each face of the contact surfaces takes the material of the element which contains all its nodes, and the state of the sub model parts where it is.
2. After each contact search, `AssignTribologicalPropertiesProcess` looks for the definition of each pair of faces, and stores the law and its parameters in the **slave node**. The conditions, the active set and the convergence criteria already read them there first, so all the formulations are the same as with a contact pair.
3. If a slave node is in contact with several materials, the parameters are averaged with the area of the overlap of each one:

<p align="center">$$\mu_j = \frac{\sum_k \mu_k \int_{\Gamma_k} N_j\,d\Gamma}{\sum_k \int_{\Gamma_k} N_j\,d\Gamma}$$</p>

If the laws are different, or are different tables, they cannot be averaged, and only the definitions with the law of the biggest overlap are considered.

4. In the [thermo-mechanical contact](Frictional_Laws.html#thermo-mechanical-contact-with-frictional-heat) the values are updated before each structural solution of the staggered scheme, so the friction corresponds to the temperature of the step.

It is available in `alm_contact_process`, `penalty_contact_process`, `explicit_penalty_contact_process` and `mpc_contact_process`. The last one only supports the law `Coulomb`.

## Limitations

- **Values of the beginning of the step.** The position and the nodal variables are the ones of the beginning of each step, when the contact search is done. With fast changes the result depends on the time step. `SlipWeakening` and `ThermalCoulomb` are implicit, and can be used instead for these dependences.
- **Resolution.** The friction is known in the slave nodes. A zone smaller than an element of the slave surface is not seen, and the change between two materials is distributed in one element.
- **History.** It is stored in the slave nodes, also if they slide to other material. The wear of the master surface is not stored.
- **Ids of the properties.** The contact process creates the properties of the contact pairs with the next Id after the number of properties, so the Ids of the materials must be consecutive.
- **Restart.** It has not been checked.
- **Explicit contact.** The friction force of `explicit_penalty_contact_process` is `tangent_factor` $$\cdot\,\varepsilon$$ times the slip of one step, until it reaches the threshold of the law. With Coulomb, this is only when `tangent_factor` times the slip of the step is greater than $$\mu$$ times the penetration. With a smaller slip the friction force is smaller than the real one, so a very small time step or sliding velocity can require to increase the default value (`1.0e2`). Too large values (from `1.0e3`, with time steps close to the critical one) add noise to the velocity of the nodes in stick. In the first step in contact there is no friction force.

## Verification

In `tests/test_tribology.py` (ALM and penalty, 2D and 3D):

| Test | Checks |
|---|---|
| `test_contact_pair_*` | A pair of materials gives the same displacements (14 decimal places) and number of iterations as the same friction defined by contact pair, in any order of the materials |
| `test_sliding_*` | A block slides over two materials: the friction is the one of each material, and the average with the overlap in the transition |
| `test_evolution_*` | Dependence on the time, the temperature, the position and the accumulated slip |
| `test_attached_to_strip_*` | A pattern attached to the master surface |
| `test_table_*` | The table of pressure and velocity. In 3D with penalty the difference is up to 10%, see [the limitations of the laws](Frictional_Laws.html#limitations) |
| `test_remeshing_*` | The contact created again during the simulation |
| `test_mpc_*`, `test_explicit_penalty_3D` | The MPC and explicit contact give the same result as the friction defined by contact pair |
| `test_explicit_penalty_without_friction_3D` | The explicit contact with an almost null friction gives the result of the frictionless one |
| `test_explicit_sliding_3D` | In explicit, a block touches other one and slides over it: the friction force is the friction coefficient times the normal force in both bodies, opposite to the sliding, and the accumulated slip is the displacement |
| `test_friction_defined_twice`, `test_missing_pair` | The errors |

`tests/test_contact_thermo_mechanical.py` compares a table of the temperature with `ThermalCoulomb`, and the C++ tests check the selection, the overlap, the values with several threads and the derivatives of the table.
