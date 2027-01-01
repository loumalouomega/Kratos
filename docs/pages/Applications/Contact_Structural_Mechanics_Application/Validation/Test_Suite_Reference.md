---
title: Test Suite Reference
keywords: tests, unittest, gtest, small, nightly, validation, test factory, patch test, regression
tags: [validation, tests, unit tests, regression, CI]
sidebar: contact_structural_mechanics_application
summary: How the Python and C++ test suites of the application are organised, how to run them, what every test category validates and which tests are gated or disabled.
---

> **Sources.** [`tests/test_ContactStructuralMechanicsApplication.py`](https://github.com/KratosMultiphysics/Kratos/blob/master/applications/ContactStructuralMechanicsApplication/tests/test_ContactStructuralMechanicsApplication.py), [`contact_structural_mechanics_test_factory.py`](https://github.com/KratosMultiphysics/Kratos/blob/master/applications/ContactStructuralMechanicsApplication/tests/contact_structural_mechanics_test_factory.py), `SmallTests.py`, `NightlyTests.py`, `ValidationTests.py`, the stand-alone `test_*.py` files and [`tests/cpp_tests/`](https://github.com/KratosMultiphysics/Kratos/tree/master/applications/ContactStructuralMechanicsApplication/tests/cpp_tests); [`CMakeLists.txt`](https://github.com/KratosMultiphysics/Kratos/blob/master/applications/ContactStructuralMechanicsApplication/CMakeLists.txt) for the gtest registration. Counts were taken from the sources at the time of writing.

<p align="center"><img src="images/csma_test_suite_map.svg" alt="Test suite map" width="1000"/></p>
<p align="center"><em>Figure: the nested Python suites, their categories, and the C++ gtest files.</em></p>

## Running the tests

```sh
# Python tests (from applications/ContactStructuralMechanicsApplication/tests/)
python3 test_ContactStructuralMechanicsApplication.py            # small level (default)
python3 test_ContactStructuralMechanicsApplication.py -l nightly
python3 test_ContactStructuralMechanicsApplication.py -l validation
python3 test_ContactStructuralMechanicsApplication.py -l all

# through the global Kratos runner (what the CI does)
python3 kratos/python_scripts/testing/run_python_tests.py -v 2 -l nightly -c python3

# C++ gtests (application configured with -DKRATOS_BUILD_TESTING=ON)
python3 kratos/python_scripts/testing/run_cpp_tests.py
```

Requirements: the compiled `StructuralMechanicsApplication` and `ContactStructuralMechanicsApplication`; about 15 tests are gated on the `ConstitutiveLawsApplication` (`has_CL_application`, detected at run time) and the adaptive-remeshing tests need the `MeshingApplication`. Test data is installed with the Python scripts when `INSTALL_TESTING_FILES=ON`. The application is part of the Linux CI application list (`.github/workflows/ci_apps_linux.json`).

## Organisation

### Suites

`AssembleTestSuites()` fills the standard Kratos suites, nested so that a level always contains the previous one:

| Level | Added tests | Content | Typical duration |
|---|---|---|---|
| `small` | 52 | patch tests of every formulation, normals check, process factory | seconds |
| `nightly` | +39 (91 total) | complex geometries, non-matching and mixed meshes, Taylor and Hertz sphere, beams, integration, mapping, remeshing | minutes |
| `validation` | +41 (132 total) | large problems: Hertz complete (ALM and Uzawa), press fit (Uzawa), large displacements, mesh moving, self-contact, multi-layer, frictional block, explicit dynamics, dynamic search | tens of minutes |
| `all` | = nightly | alias used by the runner (`validation` also adds `all`) | |

Five validation tests are registered but commented out: `TALMHertzSphereTestContact` and `TComponentsALMHertzSphereTestContact` (`# FIXME: requires axisymmetric to work (memory error)`), `TALMIroningTestContact`, `TALMIroningDieTestContact` and `TMultiLayerContactTest`. `TComponentsALMHyperSimplePatchTestWithEliminationContact` is skipped on Windows (random failure noted in the source).

### The test factory

Every simulation test is a class of `SmallTests.py` (32 classes), `NightlyTests.py` (55) or `ValidationTests.py` (25) deriving from `ContactStructuralMechanicsTestFactory` and declaring only a `file_name`, for example

```python
class ALMHertzSimpleTestContact(TestFactory):
    file_name = "ALM_frictionless_contact_test_2D/hertz_simple_test"
```

The factory reads `<file_name>_parameters.json`, builds a `StructuralMechanicsAnalysis` in the test folder (`controlledExecutionScope`) and runs it (`test_execution`). The parameter files contain `from_json_check_result_process` entries that compare `DISPLACEMENT` (and the augmented pressure, non-historical) with the reference `<file_name>_results.json` / `<file_name>_results_LM.json`; to regenerate a reference, run the case with the `_json_output_process` block renamed to `json_output_process`.

`frictionless_by_components = True` in a class (the `ComponentsALM*` tests) makes the factory switch the case to the vector-multiplier formulation: `mortar_type` becomes `ALMContactFrictionlessComponents`, the process `contact_type` `FrictionlessComponents`, and the checked variable `LAGRANGE_MULTIPLIER_CONTACT_PRESSURE` is replaced by `VECTOR_LAGRANGE_MULTIPLIER`. Every frictionless ALM case is therefore run twice, exercising both condition families and the `MixedULMLinearSolver`.

Some cases (`hyper_simple_patch_test`) are built from two `.mdpa` files with the `SerialModelPartCombinatorModeler` (`model_import_settings.input_type: use_input_model_part`), which is why their `.mdpa` names end in `1` and `2`.

### Data folders

| Folder | Formulation |
|---|---|
| `ALM_frictionless_contact_test_2D/`, `ALM_frictionless_contact_test_3D/` | ALM frictionless (patch tests, Taylor, Hertz, beams, large displacement, mesh moving, self-contact, multi-layer) |
| `ALM_frictional_contact_test_2D/`, `ALM_frictional_contact_test_3D/` | ALM frictional (stick/slip patch tests, pure friction, evolution load, Hertz frictional, block) |
| `penalty_frictionless_contact_test_2D/`, `penalty_frictionless_contact_test_3D/`, `penalty_frictional_contact_test_2D/` | penalty formulations (incl. the explicit 3D patch test) |
| `mpc_contact_tests/` | multipoint-constraint contact (patch tests, beams, plate, multi-layer) |
| `mesh_tying_test/` | mesh tying |
| `auxiliary_files_for_python_unittest/` | meshes for the stand-alone unit tests (inverted normals, S-shape, integration) |

Each case has `<name>.mdpa`, `<name>_parameters.json`, `<name>_materials.json` and the reference `<name>_results.json` (plus `_results_LM.json` when the pressure is checked).

## Categories

| Category | Small | Nightly | Validation | What is validated |
|---|---|---|---|---|
| Processes / utilities | `TestProcessFactory` (2) | – | – | `ProcessFactoryUtility` wrapping Python process lists |
| Normals | `TestCheckNormals` (`test_check_normals`, `_quads`) | `test_check_normals_s_shape` | – | `NormalCheckProcess` on inverted / S-shaped skins |
| Mesh tying | `SimplePatchTestTwoDMeshTying`, `SimpleSlopePatchTestTwoDMeshTying`, `SimplestPatchTestThreeDMeshTying` | `SimplestPatchTestThreeDTriQuadMeshTying`, `SimplestPatchTestThreeDQuadTriMeshTying`, `SimplePatchTestThreeDMeshTying` | `LargeDisplacementPatchTestHexa`, `MeshTyingValidationTest` | tied non-matching interfaces (thesis A.3) |
| ALM frictionless patch tests | `ALMHyperSimplePatchTestContact`, `…Triangles…`, `…WithElimination…`, `…WithEliminationWithConstraint…`, `ALMHyperSimpleSlopePatchTestContact`, `ALMThreeDSimplestPatchMatchingTestContact` (+ `ComponentsALM*` twins) | `ALMTwoDPatchComplexGeom(Slope)TestContact`, `ALMSimplePatch(Slope)TestContact`, `ALMSimplePatchNotMatchingA/B…`, `ALMThreeDSimplestPatchTestTriQuad/QuadTri…`, `ALMThreeDSimplestPatchMatchingSlope…`, `ALMThreeDPatchComplexGeom…`, `ALMTThreeDPatchMatching…`, `ALMThreeDPatchNotMatching…` (+ twins) | `ALMLargeDisplacementPatchTestTetra/Hexa`, `ALMMeshMovingMatching/NotMatchingTestContact`, `ALMMultiLayerContactTest` (+ twins) | constant pressure transfer through matching, non-matching, sloped and mixed tri/quad interfaces; block vs elimination builders; large displacements; moving meshes; stacked bodies (thesis §4.5.1) |
| Taylor patch test | – | `ALMTaylorPatchTestContact` (+ twin) | `ALMTaylorPatchDynamicTestContact` (+ twin), `ALMTaylorPatchFrictionalTestContact` | thesis §4.5.2 |
| Hertz | – | `ALMHertzSimpleSphereTestContact` (+ twin) | `ALMHertzSimpleTestContact`, `ALMHertzCompleteTestContact` (+ twins), `ALMHertzTestFrictionalContact` | thesis §4.5.4 (pressure distribution vs analytical) |
| Beams / structures | – | `ALMBeamsTestContact` (+ twin) | – | contact between beam-modelled bodies |
| ALM frictional | `ALMHyperSimplePatchFrictionalTestContact`, `ALMNoFriction…`, `ALMPerfectStick…`, `ALMThresholdSlip…`, `ALM…FrictionalSlipTest…`, `ALM…FrictionalStickTest…` | `ALMPureFrictionalTestContact`, `ALMBasicFrictionTestContact`, `ALMStaticEvolutionLoadFrictionTestContact` | `ALMEvolutionLoadFrictionTestContact`, `ALMBlockTestFrictionalContact`, `ALMMeshMovingMatching/NotMatchingTestFrictionalPureSlipContact` | Coulomb stick, slip, threshold, zero friction, evolving loads (thesis §4.5.3, §4.5.4.1.2.2) |
| Penalty | `PenaltyFrictionlessHyperSimplePatchTestContact`, `PenaltyThreeDSimplestPatchMatchingTestContact`, `PenaltyNoFriction…`, `PenaltyPerfectStick…`, `PenaltyThresholdSlip…`, `Penalty…FrictionalSlip/StickTestContact` | – | `ExplicitPenaltyThreeDSimplestPatchMatchingTestContact` | penalty frictionless / frictional, implicit and explicit |
| Uzawa outer loop | `TestUzawaContactPatch` (14), `TestUzawaContactFriction` (8) | – | `TestUzawaContactHertz` (2), `TestUzawaContactPressFit` (2) | patch tests, friction, Hertz and press fit compared with the exact solution and with the ALM, see [below](#uzawa-outer-loop) |
| MPC contact | `TwoDSimplestPatchMatchingTestContact`, `TwoDSimplestWithFriction…`, `ThreeDSimplestPatchMatching…`, `ThreeDSimplestWithFriction…`, `ThreeDSimplestPatchMatchingSlope…`, `ThreeDPatchMatching/NotMatchingTestContact` | `BeamAxilSimpleContactTest`, `BeamContactTest`, `BeamContactWithTyingTest`, `BeamContactWithFrictionTest` | `BeamAxilContactTest`, `BeamAxilTetraContactTest`, `PlateTest` | constraint-based contact incl. friction and tying (thesis App. D.5) |
| Adaptive remeshing | – | `ALMThreeDSimplestPatchMatchingAdaptativeTestContact` (+ twin; needs `MeshingApplication`) | – | error-driven remeshing path (thesis Ch. 6) |
| Integration | – | `TestDoubleCurvatureIntegration.test_moving_mesh_integration_quad` | `test_double_curvature_integration_triangle/_quad`, `test_moving_mesh_integration_quad` (+ `test_integration_quad_non_matching` in the file) | exact mortar integration on doubly curved and moving meshes (thesis App. A.2) |
| Dynamic search | – | – | `TestDynamicSearch.test_dynamic_search_triangle/_quad` | velocity-based search (thesis §4.4) |
| Mortar mapping | – | `TestMortarMapperCore.test_less_basic_/test_simple_curvature_mortar_mapping_triangle` | `test_mortar_mapping_triangle/_quad` | core `SimpleMortarMapperProcess` (thesis App. E; imported from `kratos/tests/test_mortar_mapper.py`) |
| Self-contact | – | – | `ALMSelfContactContactTest` (+ twin) | thesis §4.4.5 |

The mapping between the thesis benchmarks and these classes is given in [Benchmarks](Benchmarks.html).

## Direction of the friction

`test_friction_direction.py` (`TestFrictionDirection`, small suite) uses the mesh of `hyper_simple_patch_test`, where one block is pressed and moved over the other, without reference files:
- `test_warning`: the warning is printed when the step converges with the friction in the direction of the slip, and not with a higher friction or without it.
- `test_correction`: with [`correct_friction_direction`](../Usage/Solver_Settings_Reference.html#correct_friction_direction) the friction is opposed to the slip in both directions of the movement, and its value is the one of Coulomb's law.
- `test_settings`: errors with incompatible settings.

The reference results of `ALMHyperSimplePatchFrictionalTestContact` were obtained with the friction in the direction of the slip.

## Uzawa outer loop

`test_uzawa_contact.py` tests the [`uzawa_settings`](../Usage/Solver_Settings_Reference.html#uzawa_settings-uzawa-outer-loop) without reference files. `TestUzawaContactPatch` creates its own meshes, two blocks with guided sides under an uniform pressure:

- `test_patch_2D_matching`, `test_patch_2D_not_matching`, `test_patch_3D_linear` (tetrahedra) and `test_patch_3D_quadratic` (`Tetrahedra3D10`, with the mid-side nodes constrained by `PrepareLinearConstraintsForQuadraticContactProcess`): the pressure of each node must be the applied one and the one of the ALM with a relative tolerance of $$10^{-6}$$, with and without `nesterov`. The outer tolerances are tightened by the test, because the default ones do not reach this accuracy (see the table).
- `test_patch_3D_aligned_edges`: the same checks with the edges of both sides aligned, where the vertices of the segmentation are almost coincident.
- `test_patch_3D_hexahedra`: only compared with the ALM. The contact splits the quadrilaterals into triangles, so the nodal pressure is not uniform in any of the formulations (25% below and 50% above the applied one).
- `test_default_settings`, `test_disabled_by_default`, `test_not_converged`, `test_not_compatible_settings` and `test_wrong_settings`: behaviour of the settings.
- `test_adaptive_penalty` and `test_inexact_inner_solve`: the same solution as without these options, with fewer outer iterations the first one.
- `test_anti_cycling_settings`: behaviour of [`active_set_anti_cycling`](../Usage/Solver_Settings_Reference.html#active_set_anti_cycling), with the ALM and with the penalty formulation.

`TestUzawaContactFriction` uses the same blocks. The upper one is pressed in the first step and moved in the next two:

- `test_slip_2D`, `test_slip_3D` ($$\mu = 0.1$$ and $$0.3$$): the resultant must be $$\mu N$$ in the direction of the motion, with a tolerance of $$10^{-3}$$.
- `test_slip_3D_default_tangent_factor`: the same with the default `tangent_factor`, which is increased during the step. The force of the first step, where the nodes stick, must be the one obtained with `0.3` within 2%.
- `test_reversals_2D`: small and abrupt reversals with the loop and $$\mu = 0.4$$. They only converge if the nodes that open keep their friction until the multiplier is updated.
- `test_stick_2D` ($$\mu = 10$$) and `test_stick_3D` ($$\mu = 1$$, $$3$$ and $$10$$), with a small motion: the forces of each step must be the ones of the ALM within 0.5%.
- `test_penalty_slip_2D`, `test_penalty_slip_3D`: the same resultants without the loop, also when the motion is reversed (within 0.5% in the last case).
- `test_penalty_small_reversal`: a reversed motion that is too small to slide converges, with a force between both Coulomb limits.
- `test_penalty_reversals`: small and abrupt reversals with $$\mu = 0.2$$, $$0.3$$ and $$0.4$$ and a `tangent_factor` larger than the default one. They only converge with the relaxation of the increment.
- `test_penalty_stick`: the force of each step is the one of the ALM within 5%, with `tangent_factor` `0.1`.
- `test_penalty_stick_number_of_steps`: the force of the nodes that stick is the same with 1, 2 and 20 steps (within 1%), and zero when the motion is removed.
- `test_penalty_contact_openings`: a node without a right state is accepted with a tension smaller than 1% of the maximum pressure, and the `CONTACT TENSION` warning is printed once.

`TestUzawaContactPressFit` pushes a tapered block in a channel with the same material, with large sliding, $$10\,E/h$$ with friction and `active_set_anti_cycling`. The force of each step must be the one of the ALM within 0.1% of the maximum. See [Large sliding](#large-sliding).

`TestUzawaContactHertz` runs `hertz_simple_test` and `hertz_complete_test` with the default Uzawa settings. The nodal pressures must be within 1% of the maximum pressure of the ALM. The half-width, computed from the second moment of the nodal forces, must be within 2% of the analytical one. The maximum pressure is compared with the analytical one (2%) only in `hertz_simple_test`:

| Case | $$p_0$$ analytical | $$p_{max}$$ Uzawa | $$p_{max}$$ ALM | $$a$$ analytical | $$a$$ Uzawa |
|---|---|---|---|---|---|
| `hertz_simple_test` | 5.293 | 5.366 (+1.4%) | 5.366 | 0.3853 | 0.3808 (−1.2%) |
| `hertz_complete_test` | 7.975 | 8.146 (**+2.15%**) | 8.146 | 0.5806 | 0.5698 (−1.9%) |

The error of the pressure of `hertz_complete_test` is above 2% with both formulations, so it is not produced by the outer loop.

### Comparison with the ALM

Default Uzawa settings. The patch tests use the meshes and the inner tolerance ($$10^{-12}$$) of `test_uzawa_contact.py`, the Hertz cases the settings of their files. The iterations are the sum of the steps, and each Newton iteration needs one linear solve. The residual is the last ratio of the criterion (squared norms). The penetration is $$-\tilde{g}/D$$ in the active nodes. The time is the one of the solution, in seconds, with one thread, the best of five runs.

| Case | Formulation | Outer | Newton = linear solves | Residual | Max. / mean penetration | Max. pressure | Active nodes | Time |
|---|---|---|---|---|---|---|---|---|
| Patch 2D matching | ALM | – | 1 | – | < $$10^{-15}$$ / < $$10^{-15}$$ | 1.0000 | 4 | 0.0005 |
|  | Uzawa | 6 | 12 | $$1.9\cdot 10^{-9}$$ | $$1.9\cdot 10^{-10}$$ / $$4.8\cdot 10^{-11}$$ | 1.0001 | 4 | 0.0035 |
|  | Uzawa, `nesterov` | 6 | 12 | $$2.1\cdot 10^{-9}$$ | $$9.0\cdot 10^{-11}$$ / $$3.8\cdot 10^{-11}$$ | 1.0001 | 4 | 0.006 |
| Patch 2D not matching | ALM | – | 1 | – | < $$10^{-15}$$ / < $$10^{-15}$$ | 1.0000 | 4 | 0.0008 |
|  | Uzawa | 9 | 18 | $$2.4\cdot 10^{-9}$$ | $$2.5\cdot 10^{-9}$$ / $$6.3\cdot 10^{-10}$$ | 1.0002 | 4 | 0.0059 |
|  | Uzawa, `nesterov` | 8 | 16 | $$3.0\cdot 10^{-9}$$ | $$2.7\cdot 10^{-9}$$ / $$6.7\cdot 10^{-10}$$ | 1.0003 | 4 | 0.0053 |
| Patch 3D tetrahedra | ALM | – | 1 | – | < $$10^{-15}$$ / < $$10^{-15}$$ | 1.0000 | 16 | 0.0063 |
|  | Uzawa | 19 | 35 | $$4.6\cdot 10^{-8}$$ | $$7.9\cdot 10^{-9}$$ / $$1.4\cdot 10^{-9}$$ | 1.0005 | 16 | 0.18 |
|  | Uzawa, `nesterov` | 15 | 29 | $$7.8\cdot 10^{-8}$$ | $$7.5\cdot 10^{-9}$$ / $$1.3\cdot 10^{-9}$$ | 1.0005 | 16 | 0.16 |
| Patch 3D hexahedra | ALM | – | 1 | – | < $$10^{-15}$$ / < $$10^{-15}$$ | 1.5000 | 16 | 0.0079 |
|  | Uzawa | 17 | 33 | $$6.0\cdot 10^{-8}$$ | $$1.4\cdot 10^{-8}$$ / $$1.5\cdot 10^{-9}$$ | 1.4997 | 16 | 0.22 |
|  | Uzawa, `nesterov` | 10 | 20 | $$1.8\cdot 10^{-14}$$ | $$3.5\cdot 10^{-9}$$ / $$6.5\cdot 10^{-10}$$ | 1.5004 | 16 | 0.13 |
| Patch 3D quadratic | ALM | – | 1 | – | < $$10^{-15}$$ / < $$10^{-15}$$ | 1.0000 | 16 | 0.014 |
|  | Uzawa | 8 | 13 | $$3.7\cdot 10^{-7}$$ | $$3.8\cdot 10^{-9}$$ / $$4.0\cdot 10^{-10}$$ | 1.0001 | 16 | 0.17 |
|  | Uzawa, `nesterov` | 9 | 15 | $$3.7\cdot 10^{-7}$$ | $$5.1\cdot 10^{-9}$$ / $$5.1\cdot 10^{-10}$$ | 1.0001 | 16 | 0.19 |
| `hertz_simple_test` | ALM | – | 8 | $$1.4\cdot 10^{-5}$$ | $$8.9\cdot 10^{-8}$$ / $$1.1\cdot 10^{-8}$$ | 5.3662 | 23 | 0.54 |
|  | Uzawa | 14 | 21 | $$2.7\cdot 10^{-9}$$ | $$1.1\cdot 10^{-7}$$ / $$1.4\cdot 10^{-8}$$ | 5.3660 | 23 | 1.5 |
|  | Uzawa, `nesterov` | 18 | 25 | $$5.9\cdot 10^{-10}$$ | $$4.8\cdot 10^{-8}$$ / $$5.4\cdot 10^{-9}$$ | 5.3660 | 23 | 2 |
| `hertz_complete_test` | ALM | – | 7 | $$7.0\cdot 10^{-6}$$ | $$3.3\cdot 10^{-7}$$ / $$2.6\cdot 10^{-8}$$ | 8.1459 | 23 | 0.69 |
|  | Uzawa | 13 | 21 | $$5.6\cdot 10^{-10}$$ | $$7.0\cdot 10^{-8}$$ / $$1.1\cdot 10^{-8}$$ | 8.1461 | 23 | 1.9 |
|  | Uzawa, `nesterov` | 12 | 20 | $$9.8\cdot 10^{-9}$$ | $$3.9\cdot 10^{-8}$$ / $$1.1\cdot 10^{-8}$$ | 8.1461 | 23 | 1.8 |
| Slip 2D, $$\mu = 0.3$$ | ALM, `tangent_factor` 1 | – | 20 | < $$10^{-12}$$ | < $$10^{-12}$$ / < $$10^{-12}$$ | 1.6176 | 4 | 0.013 |
|  | Uzawa, `nesterov`, `tangent_factor` 0.01 | 21 | 42 | < $$10^{-12}$$ | $$3.5\cdot 10^{-8}$$ / $$1.6\cdot 10^{-8}$$ | 1.6102 | 4 | 0.018 |
| Stick 2D, $$\mu = 10$$ | ALM | – | 6 | $$2.1\cdot 10^{-8}$$ | < $$10^{-12}$$ / < $$10^{-12}$$ | 1.6494 | 4 | 0.005 |
|  | Uzawa, `nesterov`, `tangent_factor` 0.01 | 39 | 80 | < $$10^{-12}$$ | $$9.1\cdot 10^{-9}$$ / $$4.5\cdot 10^{-9}$$ | 1.6447 | 4 | 0.033 |
| Slip 3D, $$\mu = 0.3$$ | ALM | – | 13 | $$2.2\cdot 10^{-4}$$ | < $$10^{-12}$$ / < $$10^{-12}$$ | 1.8815 | 15 | 0.17 |
|  | Uzawa, `nesterov`, `tangent_factor` 0.3 | 41 | 59 | < $$10^{-12}$$ | $$2.5\cdot 10^{-9}$$ / $$7.4\cdot 10^{-10}$$ | 1.8804 | 15 | 0.93 |
| Press fit, 40 steps | ALM, normals updated in each iteration | – | 204 | $$4.4\cdot 10^{-8}$$ | $$1.7\cdot 10^{-7}$$ / $$3.0\cdot 10^{-8}$$ | 97.14 | 9 | 0.40 |
|  | Uzawa, anti-cycling | 200 | 420 | $$1.3\cdot 10^{-12}$$ | $$1.6\cdot 10^{-7}$$ / $$6.2\cdot 10^{-8}$$ | 97.22 | 9 | 1.1 |
| Press fit, 40 steps, $$\mu = 0.2$$ | ALM, `tangent_factor` 1, `slip_augmentation_coefficient` 1 | – | 214 | $$4.0\cdot 10^{-8}$$ | $$5.5\cdot 10^{-10}$$ / $$1.2\cdot 10^{-10}$$ | 97.36 | 9 | 0.64 |
|  | Uzawa, $$10\,E/h$$, anti-cycling, `tangent_factor` 0.1 | 406 | 781 | $$4.7\cdot 10^{-12}$$ | $$3.1\cdot 10^{-6}$$ / $$4.4\cdot 10^{-7}$$ | 97.37 | 9 | 2.0 |

In all of these cases the ALM needs fewer linear solves and less time. The systems of the Uzawa loop do not have multiplier DoFs, but this does not compensate the additional iterations with these sizes.

The next table considers the 16 frictionless ALM cases of the suites with contact, run with the penalty formulation and the Uzawa loop. The Newton iterations are the sum of the cases that converge, with the ones of the ALM in the same cases:

| Penalty | Options | Converge | Newton iterations (ALM) |
|---|---|---|---|
| $$100\,E/h$$ (default) | – | 12 | 134 (47) |
|  | `adaptive_penalty` | 13 | 151 (50) |
|  | `active_set_anti_cycling` | 13 | 144 (51) |
| $$10\,E/h$$ | – | 13 | 178 (44) |
|  | `adaptive_penalty` | 15 | 193 (55) |
|  | `active_set_anti_cycling` | 13 | 178 (44) |

- With the default options `hyper_simple_patch_triangles_test`, `3D_contact_simplest_patch_matching_triquad_test`, `simple_patch_notmatching_a_test` and `3D_contact_simplest_patch_matching_test` do not converge. The last one does not converge with any option, and the ALM does not converge either with the settings of that test.
- `adaptive_penalty` can finish too early: in `3D_contact_patch_nonmatching_test` with $$100\,E/h$$ the difference of pressure with the ALM is 2.5%, and 0.13% without it. With $$10\,E/h$$ it is 0.3%.

### Large sliding

These cases have been used to compare the robustness with the ALM: the press fit of `TestUzawaContactPressFit`, a cylinder sliding over a block (ironing) and two thin arches that cross each other. The last two are not in the suites. The table contains the steps completed before the first failure, **with the best of the settings tested for each formulation** (penalty, `tangent_factor`, `slip_augmentation_coefficient`, `nesterov` and anti-cycling), without splitting the steps:

| Case | ALM | Uzawa |
|---|---|---|
| Press fit, 40 steps | **40** | **40** |
| Press fit, $$\mu = 0.2$$, 40 steps | **40** | **40** |
| Ironing, 100 steps | **100** | 31 |
| Ironing, $$\mu = 0.2$$, 100 steps | 30 | 35 |
| Arches, 150 steps | 58 | 43 |
| Arches, $$\mu = 0.2$$, 150 steps | 26 | 30 |

- **The Uzawa loop is not more robust than the ALM.** Without friction it is worse, and with friction both are similar. No case has been found where it converges and the ALM does not with any settings.
- **The best penalty** of the loop in most of these cases is $$10\,E/h$$.
- **The anti-cycling is needed by the loop**: with the default penalty the frictionless press fit stops in the step 13 of 40 without it, and it is completed with it. It does not change the results of the ALM in these cases.
- **The ALM needs other settings than the default ones in the press fit.** With friction it stops with the default `tangent_factor` and `slip_augmentation_coefficient`, and it is completed with both equal to 1. Without friction the final force depends on the size of the step (1.74, 1.63 and 1.57 with 40, 80 and 160 steps), as the normals are only updated once per step with the default `normal_variation`. With `no_derivatives_computation_with_normal_update` it is 1.518 with any of them. The Uzawa loop updates the normals in each outer iteration, and obtains 1.518 without changing this setting.

## C++ tests (gtest)

108 cases in `KratosContactStructuralMechanicsFastSuite`, registered by `kratos_add_gtests` in the `CMakeLists.txt` and run with `run_cpp_tests.py`.

| File | Cases | Names |
|---|---|---|
| `utilities/test_derivatives_utilities.cpp` | 49 | `JacobianDerivatives{Line1-3,Triangle1-6,Quadrilateral1-3}`, `ShapeFunctionDerivatives{Line1-4,Triangle1-6,Quadrilateral1-3}`, `DualShapeFunctionDerivatives{Line1-3,Triangle1-6,Quadrilateral1-3}`, `NormalDerivatives{Line1-3,Triangle1-6,Quadrilateral1-3}` — the numerical counterpart of the convergence studies of thesis §4.6 |
| `processes/test_weighted_gap.cpp` | 11 | `WeightedGap1` … `WeightedGap9` (+ `3b`, `4b`): weighted gap of pairs of lines, triangles and quadrilaterals |
| `linear_solvers/test_mixedulm_linear_solver.cpp` | 12 | `MixedULMLinearSolver{SimplestSystem, SimplestWithInactiveSystem, SimplestUnorderedSystem, TwoDoFSystem, TwoDoFUnorderedSystem, ThreeDoFSystem, ThreeDoFUnorderedSystem, RealSystem, ValidDualLM, DetectsBrokenDualLM, BrokenDualLMCheckDisabled, Fallback}` |
| `utilities/test_active_set_utilities.cpp` | 7 | `ComputePenaltyFrictionlessActiveSet`, `ComputePenaltyFrictionlessActiveSetUzawa`, `ComputePenaltyFrictionalActiveSet`, `ComputeALMFrictionlessActiveSet`, `ComputeALMFrictionlessComponentsActiveSet`, `ComputeALMFrictionalActiveSet`, `CheckFrictionDirection` |
| `utilities/test_uzawa_utilities.cpp` | 4 | `UzawaUpdateNormalMultiplier`, `UzawaPairGapOffset`, `UzawaUpdateTangentMultiplier`, `UzawaPenaltyScaler`: update and extrapolation of the stored multipliers, convergence measures and offsets of a node shared by two pairs, temporary change of the penalty |
| `utilities/test_active_set_anti_cycling.cpp` | 1 | `ActiveSetAntiCycling`: detection of a cycle, and release of the set |
| `conditions/test_uzawa_penalty_condition.cpp` | 9 | `UzawaPenaltyConditionMatchesALM` (with the same penalty and multiplier, same displacement residual and tangent as the ALM condition), `UzawaPenaltyConditionZeroMultiplier`, `UzawaPenaltyConditionGapOffset`, `UzawaPenaltyConditionAxisymmetricError`, `UzawaPenaltyFrictionalConditionWithoutFriction` (same as the frictionless one), `UzawaPenaltyFrictionalConditionSlipFlag` (the same system with and without the `SLIP` flag), `UzawaPenaltyFrictionalConditionOpenNodes` (the open nodes keep only their friction), `PenaltyFrictionalConditionTraction` (the same checks without the loop), `UzawaPenaltyFrictionalConditionTraction` (Coulomb limit, and tangent compared with finite differences) |
| `utilities/test_integration_utilities.cpp` | 4 | `MassMatrixIntegrationTriangle`, `MassMatrixIntegrationQuadrilateral`, `MassMatrixIntegrationQuadrilateralDeformed`, `TestCheckRotation` |
| `processes/test_search_process.cpp` | 3 | `SearchProcessKDTree`, `SearchProcessKDTreeWithOBB`, `SearchProcessOctree` |
| `utilities/test_selfcontact_utilities.cpp` | 3 | `SelfContactUtilities1-3` (planes and tubular cases of thesis Figs. 4.37–4.39) |
| `conditions/test_mesh_tying_condition.cpp` | 2 | `MeshTyingCondition1`, `MeshTyingCondition2` |
| `utilities/test_interface_preprocess_utilities.cpp` | 2 | `InterfacePreprocessCondition2D`, `InterfacePreprocessCondition3D` |
| `processes/test_aalm_processes.cpp` | 1 | `AALMProcess1` (adapted penalty, thesis Algorithm 7) |
| `convergencecriterias/test_displacement_residual_contact_criteria.cpp` | 1 | `DisplacementResidualContactCriteriaConstraints` (the reactions of the multipoint constraints are not part of the residual) |
| `processes/test_alm_variables_calculation_process.cpp` | 1 | `ALMVariablesProcess` (automatic $$\varepsilon$$, $$k$$) |
| `processes/test_assign_parent_element_conditions_process.cpp` | 1 | `AssignParentElementConditionsProcess1` |
| `utilities/test_contact_utilities.cpp` | 1 | `CheckModelPartHasRotationDoF` |

`contact_structural_mechanics_fast_suite.h/.cpp` defines the suite fixture that registers the application.

## Writing a new test

1. Create `<case>.mdpa`, `<case>_materials.json` and `<case>_parameters.json` in the data folder of the formulation, using an existing case as template (keep the `json_check_process` and `_json_output_process` blocks).
2. Generate the reference: rename `_json_output_process` to `json_output_process`, run once, rename back.
3. Add a class to `SmallTests.py` / `NightlyTests.py` / `ValidationTests.py` with the `file_name` (and `frictionless_by_components = True` for a components twin).
4. Register it in `test_ContactStructuralMechanicsApplication.py` in the right suite (`smallSuite.addTest(T<Class>('test_execution'))`), gated with `if has_CL_application:` if the materials need the `ConstitutiveLawsApplication`.
5. Tests that do not need reference files can be written directly as `KratosUnittest.TestCase`, as `test_uzawa_contact.py`.
6. For C++ tests add a `KRATOS_TEST_CASE_IN_SUITE(<Name>, KratosContactStructuralMechanicsFastSuite)` in the matching `cpp_tests/` file; the CMake glob picks it up.
