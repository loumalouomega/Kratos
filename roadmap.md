# Roadmap: new mechanics features for Kratos

This document lists features worth adding to Kratos and specifies each one in enough detail to be implemented later,
one item at a time. The candidates come from a survey of Code_Aster, of its version 18 manuals, and of the open
literature. It covers constitutive laws, fracture and damage, dynamics and earthquake engineering, elements, contact,
thermo-hydro-mechanics, numerical methods and engineering checks.

It contains 112 items in five phases. [Phase 0](#phases) fixes defects found in Kratos during the survey and builds
the pieces that many later items share, so it comes first.

**Contents**

1. [How to use this document](#how-to-use)
2. [Licensing rules](#licensing)
3. [How the survey was done, and its limits](#method)
4. [Defects found in Kratos](#defects)
5. [Index of items](#index)
6. [Phases and dependencies](#phases)
7. Item specifications
   - [Foundations (FND)](#track-fnd)
   - [Constitutive laws (CL)](#track-cl)
   - [Fracture, damage and fatigue (FR)](#track-fr)
   - [Dynamics and seismic (DY)](#track-dy)
   - [Structural elements (EL)](#track-el) and [contact (CT)](#track-ct)
   - [Thermo-hydro-mechanics (TH)](#track-th), [numerics (NU)](#track-nu) and [post-processing (PP)](#track-pp)
   - [Engineering checks (EN)](#track-en)
8. [Considered and left out](#left-out)
9. [Definition of done](#done)
10. [References](#references)

---

<a id="how-to-use"></a>
## 1. How to use this document

Take the lowest open phase, follow its [suggested order](#phases), and pick the first `TODO` item whose dependencies
are `DONE`. Each item is meant to become one branch and one pull request, except where its steps say otherwise. Set
its status to `IN PROGRESS` when the branch is created and to `DONE` when the [definition of done](#done) is met.

**Status.** `TODO`, `IN PROGRESS`, `DONE`, `DROPPED` (with a reason).

**Value.** `High` means many Kratos users would benefit, or other items need it. `Medium` means it matters to one
community. `Low` means it is specialised.

**Size.** The amount of code and testing, not calendar time.

| Size | Meaning |
|---|---|
| S | One or two classes or one process; one kind of test |
| M | A family of classes, or a change that touches a solver; several tests |
| L | New elements plus solver work, or a law with a difficult local problem |
| XL | A project in its own right; must be split again before starting |

**Dependencies.** *Depends on* means the item cannot be finished without the other one. *Benefits from* means it can
be done first, but part of its scope or validation would wait.

**Conventions in the specifications**

- Stress is positive in tension. `s` is the deviatoric stress, `J(x) = sqrt(3/2 x:x)` the von Mises norm, `p` the
  cumulated plastic strain (`q` is the deviatoric stress in soil laws), `<x>` the positive part.
- Kratos uses the Voigt order `xx, yy, zz, xy, yz, xz` with engineering shear strain (`gamma = 2 eps_xy`).
- `mu` and `K` are the shear and bulk moduli. `D` is damage or a tangent matrix, as stated in each item.
- Names in the *Design* parts are proposals unless the text says they exist. Names in *Kratos today* exist.

**Applications.** SMA = StructuralMechanicsApplication, CLA = ConstitutiveLawsApplication, CSMA =
ContactStructuralMechanicsApplication, Geo = GeoMechanicsApplication, Poro = PoromechanicsApplication, Dam =
DamApplication, SysId = SystemIdentificationApplication, ConvDiff = ConvectionDiffusionApplication, LinSolvers =
LinearSolversApplication.

---

<a id="licensing"></a>
## 2. Licensing rules

Code_Aster is distributed under the GPL version 3. Kratos is BSD. Copying or translating Code_Aster source would make
the result a derived work that Kratos could not ship under its own licence. Everything here is therefore
**reimplemented from published theory**.

| Allowed | Not allowed |
|---|---|
| Journal papers, books, theses, design codes | Opening the Code_Aster routine for a feature while implementing that feature |
| Code_Aster's name for a feature, its parameter names, and which tests exist | Copying or paraphrasing its Fortran, Python, C++ or MFront files |
| Running Code_Aster as a black box and comparing numbers | Copying its test input files, meshes or material data files |
| Rebuilding a test from its physical description | Reusing its generated tables or coefficients without a published source |
| Reading its manuals for the theory, and citing them by number | Copying or translating sentences, figures or pseudo-code from its manuals into Kratos code or documentation |

- The manuals are under the GNU Free Documentation License, which is not compatible with the licence of Kratos. State
  the theory in your own words and cite both the manual and the original paper.
- Tables of allowable stresses, stress indices and fatigue curves in ASME, RCC-M and RCC-MRx are not free to copy.
  Kratos reads them from user files.
- The same rule applies to TFEL/MFront behaviour files and to any other GPL code.
- MGIS, the library that loads compiled MFront behaviours, is LGPL. Kratos may link to it dynamically as an optional
  dependency ([FND-11](#fnd-11)). Confirm the licence text of the release that is used.
- Each new file states in its header comment which publication the formulation comes from.
- Test names such as `ssnv231` below identify Code_Aster test cases, so that somebody with a Code_Aster installation
  can produce comparison values. The geometry and the closed-form solution must be taken from the literature.

This section records a working rule for the project. It is not legal advice.

---

<a id="method"></a>
## 3. How the survey was done, and its limits

**What was compared.** The Kratos tree at commit `865777ba` (December 2026) and a Code_Aster snapshot of May 2017
(version 13). The version 18 manuals were then read in a second pass: theory (R), guides and commands (U) and
validation (V). They are public at `gitlab.com/codeaster/doc/docaster`, read in the state of December 2026. The public
release notes of code_aster 15.4, 16.5, 17.1, 17.2, 17.4 and 18.1, and the names in its current behaviour catalogue,
were used to see what was added, replaced or dropped since 2017.

**How "not in Kratos" was decided.** By searching all applications and the core for the feature's usual names and by
reading the lists of registered elements, conditions and laws. A feature that exists under an unusual name could have
been missed. Every item starts by repeating the search.

**What was not done.**

- Nothing was compiled or run. The defects in [section 4](#defects) were found by reading the source, so each one
  starts with a test that reproduces it. If the test passes, the defect report is wrong and the item is closed.
- Code_Aster was not run. Numbers quoted from its tests are reference values stored in the test files. Closed-form
  numbers were recomputed independently for this document.
- The formulations were written from general knowledge of the theory and from the manuals, not copied line by line
  from the papers. These were checked numerically for this document: the logarithmic-strain projection of FND-10, the
  consistent tangent of FND-08, the one-equation Chaboche update of CL-01, the Kelvin chain update of CL-07, the
  equivalent strains of the `mu` model in CL-05, the strengths in FR-05, the kink angle in FR-02, undrained heating in
  TH-02, the uniaxial response of CL-19 and CL-20, the time-domain impedance weights of DY-17, the error functional of
  DY-18, the equipment transfer function of DY-19, the footing uplift curve of EL-13, the shear stiffness of NU-06,
  two slopes of EN-03, the tank coefficients of EN-06, and every number quoted as a closed form. **Check all other
  formulas against the cited source before coding.**
- Document numbers such as R7.02.01 refer to version 18 of the manuals. Code_Aster tests are cited by name. Tests
  marked "2017 version" no longer exist in version 18.
- The manuals contain some misprints. Where a formula in a manual disagreed with a derivation or with its own
  reference values, the derived form is given here.

**One known bad reference.** Release note 16.5 reports that the older response-spectrum command gave wrong results for
the double-sum rule, for correlated multi-support excitation with quadratic combination, for decorrelated
multi-support excitation with the pseudo-mode correction, and for absolute acceleration with multi-support and
pseudo-mode. Version 13 must not be used to validate those options of [DY-01](#dy-01).

---

<a id="defects"></a>
## 4. Defects found in Kratos

All of these were found by reading the source. **None has been reproduced by running Kratos yet.** Line numbers refer
to commit `865777ba`.

| # | What appears to be wrong | Where | Item |
|---|---|---|---|
| 1 | The back stress uses `2/3 C` on engineering shear strain, so its shear part is twice too large. The plastic strain rate norm has the same problem and is √2 too large in pure shear | `applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/cl_integrators/generic_cl_integrator_kinematic_plasticity.h:348`, `:357`, `:359`, `:371` | [FND-03](#fnd-03) |
| 2 | Laws registered as `...PlaneStrain...` use three-component invariants that assume `sigma_zz = 0`, which is plane stress | `applications/ConstitutiveLawsApplication/custom_utilities/advanced_constitutive_law_utilities.h:116-124`, `:157-178` | [FND-04](#fnd-04) |
| 3 | Generic finite-strain plasticity subtracts a stored plastic strain that is not rotated with the material, and its PK2 path transforms the stress but not the tangent | `applications/ConstitutiveLawsApplication/custom_constitutive/finite_strains/plasticity/generic_finite_strain_isotropic_plasticity.cpp:68-133` | [FND-05](#fnd-05) |
| 4 | Direct harmonic analysis with `assemble_damping_matrix: true` requests `BUILD_LEVEL = 3`, which the scheme rejects with an error | `applications/StructuralMechanicsApplication/custom_strategies/custom_strategies/direct_harmonic_analysis_strategy.hpp:370-371`, `applications/StructuralMechanicsApplication/custom_strategies/custom_schemes/eigensolver_dynamic_scheme.hpp:100-114` | [FND-06](#fnd-06) |
| 5 | The arc-length predictor always increases the load factor, so the strategy cannot follow the descending branch after a limit point | `kratos/solving_strategies/strategies/arc_length_strategy.h:313-315` | [FND-02](#fnd-02) |
| 6 | The arc-length strategy rescales loads by `mLambda / mLambda_old`, which is undefined if the load factor reaches exactly zero, and it does not support nodal vector loads (there is a `TODO`) | `kratos/solving_strategies/strategies/arc_length_strategy.h:411`, `:422`, `:427` | [FND-02](#fnd-02) |
| 7 | Cohesive laws store their history only when `ProcessInfo[IS_CONVERGED]` is true. Only Poro, Dam and Geo code refers to that variable, so in other solvers the damage would never advance | `applications/PoromechanicsApplication/custom_constitutive/interface_element_laws/` | [FND-01](#fnd-01) |
| 8 | The 3D cohesive laws serialise only their base class. Five of the six lose their history on restart (the elastic one has none) | same folder | [FND-01](#fnd-01) |
| 9 | The absorbing boundary of the U-Pw solver takes its P-wave speed from the drained stiffness of the skeleton with the density of the saturated soil. In saturated ground the undrained speed is much higher, so P waves are partly reflected | `applications/GeoMechanicsApplication/custom_conditions/U_Pw_normal_lysmer_absorbing_condition.cpp:178`, `:317-329` | [FND-14](#fnd-14) |

Smaller observations:

- The generalised Maxwell law returns the elastic matrix as its tangent, while the exact one is that matrix times a
  factor below one
  (`applications/ConstitutiveLawsApplication/custom_constitutive/small_strains/viscous/viscous_generalized_maxwell.cpp`).
  Results are right; convergence is slower. Handled in [CL-17](#cl-17).
- The registered name `SmallStrainKinematicPlasticitypePlaneStrainVonMisesVonMises` has a typing error
  (`applications/ConstitutiveLawsApplication/constitutive_laws_application.cpp:157`). Handled in [FND-04](#fnd-04).
- The Geo solver wrapper accepts `"twophase"` but builds the ordinary U-Pw solver
  (`applications/GeoMechanicsApplication/python_scripts/geomechanics_solvers_wrapper.py:17`). See [TH-03](#th-03).
- `kratos/python_scripts/line_output_process.py:50` rejects `"entity_type": "condition"`, although the error message
  says that it is allowed: the `not` applies only to the first comparison. See [EN-07](#en-07).
- `applications/ConvectionDiffusionApplication/custom_elements/conv_diff_change_of_phase_2d.h` exists but no
  registration was found for it. See [TH-01](#th-01).

---

<a id="index"></a>
## 5. Index of items

**Foundations**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [FND-01](#fnd-01) | Cohesive laws: commit rule and serialisation | Poro | High | S | 0 | none | DONE |
| [FND-02](#fnd-02) | Arc-length predictor sign and post-peak test | Core | High | S | 0 | none | DONE |
| [FND-03](#fnd-03) | Kinematic hardening in shear | CLA | High | S | 0 | none | DONE |
| [FND-04](#fnd-04) | Correct plane-strain and axisymmetric inelastic laws | CLA | High | M | 0 | [FND-07](#fnd-07) | DONE |
| [FND-05](#fnd-05) | Objective finite-strain generic plasticity | CLA | Medium | S | 0 | [FND-07](#fnd-07), [FND-10](#fnd-10) | DONE |
| [FND-06](#fnd-06) | Damped direct harmonic analysis | SMA | High | S | 0 | none | DONE |
| [FND-07](#fnd-07) | Material-point driver and constitutive-law robustness suite | CLA | High | M | 0 | none | DONE |
| [FND-08](#fnd-08) | Shared local implicit integrator with consistent tangent | CLA | High | M | 0 | [FND-07](#fnd-07) | DONE |
| [FND-09](#fnd-09) | Generic plane-stress and 1D wrapper for 3D laws | CLA | High | M | 0 | [FND-07](#fnd-07) | DONE |
| [FND-10](#fnd-10) | Logarithmic-strain wrapper for small-strain laws | CLA | High | M | 0 | [FND-07](#fnd-07) | DONE |
| [FND-11](#fnd-11) | MGIS bridge (MFront behaviours) and general UMAT | CLA | High | L | 1 | [FND-07](#fnd-07) | DONE |
| [FND-12](#fnd-12) | Reference-based convergence, event-driven steps, inexact Newton | Core, SMA | High | M | 1 | none | DONE |
| [FND-13](#fnd-13) | `ModalBasis`: participation, effective mass, static modes | SMA | High | M | 0 | none | DONE |
| [FND-14](#fnd-14) | Absorbing boundary with the undrained wave speed | Geo | High | S | 0 | none | DONE |

**Constitutive laws**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [CL-01](#cl-01) | Chaboche family (multi back-stress, viscosity, memory) | CLA | High | M | 1 | [FND-03](#fnd-03), [FND-07](#fnd-07), [FND-08](#fnd-08) | DONE |
| [CL-02](#cl-02) | Norton and Lemaitre creep | CLA | High | S | 1 | [FND-07](#fnd-07), [FND-08](#fnd-08) | DONE |
| [CL-03](#cl-03) | Creep damage (Kachanov-Rabotnov, Hayhurst) | CLA | Medium | M | 2 | [CL-02](#cl-02) | DONE |
| [CL-04](#cl-04) | Cyclic uniaxial steel and concrete laws | CLA | High | S | 1 | [FND-07](#fnd-07) | DONE |
| [CL-05](#cl-05) | Mazars and mu damage for concrete | CLA | High | S | 1 | [FND-07](#fnd-07), [FND-04](#fnd-04) | DONE |
| [CL-06](#cl-06) | Lee-Fenves plastic damage | CLA | High | M | 2 | [FND-04](#fnd-04), [FND-08](#fnd-08), [FND-09](#fnd-09) | DONE |
| [CL-07](#cl-07) | Concrete creep and shrinkage | CLA | High | M | 2 | [FND-07](#fnd-07), [FND-08](#fnd-08) | DONE |
| [CL-08](#cl-08) | Alkali-aggregate reaction and delayed ettringite | CLA | Medium | M | 3 | [CL-07](#cl-07) | DONE |
| [CL-09](#cl-09) | Ductile damage: GTN and Rousselier | CLA | High | L | 3 | [FND-08](#fnd-08), [FND-10](#fnd-10) | DONE |
| [CL-10](#cl-10) | Metallurgical phases and transformation plasticity | CLA | High | L | 3 | [FND-08](#fnd-08), [CL-01](#cl-01) | DONE |
| [CL-11](#cl-11) | Crystal plasticity and polycrystals | CLA | Medium | L | 3 | [FND-08](#fnd-08) | TODO |
| [CL-12](#cl-12) | Modified Cam-Clay and Barcelona Basic Model | CLA, Geo | High | M | 2 | [FND-04](#fnd-04), [FND-08](#fnd-08) | DONE |
| [CL-13](#cl-13) | Hoek-Brown | CLA, Geo | High | M | 2 | [FND-04](#fnd-04), [FND-08](#fnd-08) | DONE |
| [CL-14](#cl-14) | Small-strain cyclic soil laws: Iwan, CSSM, HS-small | CLA, Geo | High | M | 2 | [FND-08](#fnd-08), [CL-12](#cl-12) | DONE |
| [CL-15](#cl-15) | Advanced cyclic soil: SANISAND, PM4Sand, Hujeux | CLA, Geo | Medium | XL | 4 | [CL-14](#cl-14) | TODO |
| [CL-16](#cl-16) | Global laws for reinforced-concrete plates | CLA, SMA | High | M | 2 | [FND-07](#fnd-07), [FND-08](#fnd-08) | DONE |
| [CL-17](#cl-17) | Visco-hyperelasticity | CLA | Medium | S | 2 | [FND-07](#fnd-07) | DONE |
| [CL-18](#cl-18) | Irradiation creep and swelling | CLA | Low | S | 4 | [CL-02](#cl-02) | TODO |
| [CL-19](#cl-19) | Local tension-compression damage for reinforced concrete | CLA | High | M | 2 | [FND-07](#fnd-07), [FND-08](#fnd-08) | DONE |
| [CL-20](#cl-20) | Rubber and foam hyperelasticity | CLA | Medium | S | 1 | [FND-07](#fnd-07) | DONE |
| [CL-21](#cl-21) | Viscous stabilisation for softening laws | CLA | High | S | 1 | [FND-07](#fnd-07) | DONE |
| [CL-22](#cl-22) | Two-branch law for polyethylene pipes | CLA | Low | S | 3 | [FND-07](#fnd-07), [FND-08](#fnd-08) | TODO |

**Fracture, damage and fatigue**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [FR-01](#fr-01) | Energy release rate and stress intensity factors | SMA | High | M | 1 | none | DONE |
| [FR-02](#fr-02) | Fatigue crack growth with remeshing | SMA, Meshing | High | L | 2 | [FR-01](#fr-01) | DONE |
| [FR-03](#fr-03) | Interface elements in SMA and a shared cohesive library | SMA, CLA | High | M | 2 | [FND-01](#fnd-01) | DONE |
| [FR-04](#fr-04) | Mixed interface element with exact initial rigidity | SMA | Medium | L | 3 | [FR-03](#fr-03), [FR-07](#fr-07) | TODO |
| [FR-05](#fr-05) | Phase-field fracture (AT1, AT2, PF-CZM) | SMA, CLA | High | L | 2 | [FND-07](#fnd-07) | DONE |
| [FR-06](#fr-06) | Gradient damage | SMA, CLA | Medium | L | 3 | [FND-08](#fnd-08), [FR-05](#fr-05) | TODO |
| [FR-07](#fr-07) | Path-following framework and IMPL-EX | Core | High | M | 2 | [FND-02](#fnd-02) | DONE |
| [FR-08](#fr-08) | Local approach to fracture: Beremin, Rice-Tracey, Bordet | SMA | High | S | 1 | none | DONE |
| [FR-09](#fr-09) | Uniaxial fatigue post-processing | SMA, CLA | High | S | 1 | none | DONE |
| [FR-10](#fr-10) | Multiaxial and critical-plane fatigue | SMA, CLA | Medium | M | 2 | [FR-09](#fr-09) | DONE |
| [FR-11](#fr-11) | XFEM for solids | SMA | Medium | XL | 4 | [FR-01](#fr-01), [FR-03](#fr-03) | TODO |
| [FR-12](#fr-12) | Dam joints with hydro-mechanical coupling | Dam, Poro | Medium | M | 3 | [FR-03](#fr-03) | DONE |
| [FR-13](#fr-13) | J-integral with residual stress or prior plasticity | SMA | Medium | M | 3 | [FR-01](#fr-01) | DONE |
| [FR-14](#fr-14) | Crack path and opening from a damage field | SMA | Medium | S | 2 | none | DONE |
| [FR-15](#fr-15) | Micro-dilation regularisation for soils | Geo | Medium | M | 3 | none | DONE |

**Dynamics and seismic**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [DY-01](#dy-01) | Response-spectrum analysis | SMA | High | M | 1 | [FND-13](#fnd-13) | DONE |
| [DY-02](#dy-02) | Transient analysis on a modal basis with local nonlinearities | SMA | High | M | 2 | [FND-13](#fnd-13) | DONE |
| [DY-03](#dy-03) | Accelerograms and signal tools | SMA | High | S | 1 | none | DONE |
| [DY-04](#dy-04) | Absorbing boundaries, incident waves, domain reduction | SMA, Geo | High | L | 2 | [FND-14](#fnd-14) | DONE |
| [DY-05](#dy-05) | Quadratic eigenproblem and complex modes | SMA, LinSolvers | Medium | M | 2 | [FND-13](#fnd-13) | DONE |
| [DY-06](#dy-06) | Craig-Bampton, superelements, cyclic symmetry | SMA | High | L | 3 | [FND-13](#fnd-13) | DONE |
| [DY-07](#dy-07) | Hysteretic and viscoelastic damping in frequency | SMA | Medium | M | 2 | [FND-06](#fnd-06) | DONE |
| [DY-08](#dy-08) | Random vibration | SMA | Medium | M | 2 | [FND-13](#fnd-13) | DONE |
| [DY-09](#dy-09) | Vibro-acoustics with the symmetric u-p-phi form | SMA | Medium | L | 3 | [FND-06](#fnd-06) | TODO |
| [DY-10](#dy-10) | Implicit integrators and modal damping | Core, SMA | Medium | M | 2 | [FND-13](#fnd-13) | DONE |
| [DY-11](#dy-11) | Rotordynamics | SMA | Medium | M | 3 | [DY-05](#dy-05) | DONE |
| [DY-12](#dy-12) | Equivalent-linear soil column | SMA, Geo | Medium | S | 2 | [DY-03](#dy-03) | DONE |
| [DY-13](#dy-13) | Test-analysis correlation: MAC and expansion | SMA, SysId | Medium | S | 2 | [FND-13](#fnd-13) | DONE |
| [DY-14](#dy-14) | Nonlinear normal modes | SMA | Low | L | 4 | [FR-07](#fr-07), [FND-13](#fnd-13) | TODO |
| [DY-15](#dy-15) | Soil impedance and soil-structure interaction | SMA | Low | XL | 4 | [DY-04](#dy-04), [DY-06](#dy-06) | TODO |
| [DY-16](#dy-16) | Reduced frequency sweeps with a greedy basis | ROM, SMA | Medium | M | 3 | [FND-06](#fnd-06) | DONE |
| [DY-17](#dy-17) | Time-domain soil impedance by convolution quadrature | SMA | Medium | M | 3 | none | DONE |
| [DY-18](#dy-18) | Model updating by constitutive relation error | SysId | Medium | M | 3 | [DY-13](#dy-13) | DONE |
| [DY-19](#dy-19) | Floor spectra with equipment interaction | SMA | Medium | S | 2 | [DY-03](#dy-03) | DONE |
| [DY-20](#dy-20) | Random matrices for model uncertainty | SMA | Low | S | 3 | [FND-13](#fnd-13) | TODO |

**Structural elements**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [EL-01](#el-01) | Fibre section and section solver for beams | SMA, CLA | High | M | 1 | [CL-04](#cl-04) | DONE |
| [EL-02](#el-02) | Beam with warping and general section properties | SMA | Medium | M | 3 | [EL-01](#el-01) | DONE |
| [EL-03](#el-03) | Three-field u-p-theta solid with log strain | SMA | High | L | 3 | [FND-10](#fnd-10) | DONE |
| [EL-04](#el-04) | Eight-node solid-shell | SMA | Medium | L | 3 | [FND-10](#fnd-10) | TODO |
| [EL-05](#el-05) | Reinforcement grids | SMA, CLA | Medium | M | 2 | [CL-04](#cl-04) | DONE |
| [EL-06](#el-06) | Prestressing tendons | SMA | High | M | 2 | none | DONE |
| [EL-07](#el-07) | General discrete element with nonlinear laws | SMA | Medium | M | 2 | none | DONE |
| [EL-08](#el-08) | Hybrid high-order elements | SMA (new app possible) | Medium | XL | 4 | [FND-08](#fnd-08), [FND-10](#fnd-10) | TODO |
| [EL-09](#el-09) | Axisymmetric shell and Fourier harmonics | SMA | Low | M | 4 | none | TODO |
| [EL-10](#el-10) | Pipe element with ovalisation | SMA | Low | XL | 4 | [EL-01](#el-01) | TODO |
| [EL-11](#el-11) | 3D-beam and shell-beam junctions | SMA | Medium | S | 2 | none | DONE |
| [EL-12](#el-12) | Beam or pile embedded in solids with an interface law | SMA, CLA | High | M | 2 | none | DONE |
| [EL-13](#el-13) | Shallow-footing macro-element | SMA, CLA | Medium | M | 2 | [EL-07](#el-07) | DONE |

**Contact**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [CT-01](#ct-01) | Friction-law interface in the mortar conditions | CSMA | High | M | 1 | none | DONE |
| [CT-02](#ct-02) | Local average contact (LAC) | CSMA | Medium | L | 3 | none | TODO |
| [CT-03](#ct-03) | Thickness offset, thermal contact, wear | CSMA | Medium | M | 3 | [CT-01](#ct-01) | DONE |
| [CT-04](#ct-04) | Nitsche contact | CSMA | Medium | M | 3 | none | DONE |

**Thermo-hydro-mechanics**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [TH-01](#th-01) | Nonlinear heat with enthalpy, and concrete drying | ConvDiff | High | M | 2 | none | DONE |
| [TH-02](#th-02) | Thermo-hydro-mechanical coupling | Geo | High | XL | 3 | none | DONE |
| [TH-03](#th-03) | Two-phase flow in deformable porous media | Geo | Medium | XL | 4 | [TH-02](#th-02), [CL-12](#cl-12) | TODO |

**Numerical methods**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [NU-01](#nu-01) | Null-space elimination of linear constraints | Core | Medium | M | 3 | none | TODO |
| [NU-02](#nu-02) | Nonlinear preconditioning (RASPEN) | Core, Trilinos | Medium | L | 3 | [FND-12](#fnd-12) | TODO |
| [NU-03](#nu-03) | Arlequin coupling | SMA | Medium | XL | 4 | none | TODO |
| [NU-04](#nu-04) | Low-rank direct solvers and robust domain decomposition | LinSolvers | Medium | M | 3 | none | TODO |
| [NU-05](#nu-05) | Limit analysis by regularisation | SMA | Medium | S | 3 | [CL-02](#cl-02), [EL-03](#el-03) | DONE |
| [NU-06](#nu-06) | Homogenised periodic cells and plates with local recovery | SMA | High | M | 2 | none | DONE |
| [NU-07](#nu-07) | Stability check during nonlinear runs | SMA | High | M | 2 | none | DONE |
| [NU-08](#nu-08) | Manufactured-solution tests for solids and heat | SMA, ConvDiff | High | S | 1 | none | DONE |

**Post-processing and tools**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [PP-01](#pp-01) | Reinforcement design for concrete shells | SMA | High | S | 1 | none | DONE |
| [PP-02](#pp-02) | Residual and goal-oriented error estimators | SMA | Medium | M | 3 | none | TODO |
| [PP-03](#pp-03) | Centrifugal load, energy balance, localisation indicator | SMA, CLA | High | S | 1 | none | DONE |
| [PP-04](#pp-04) | Progressive excavation release | Geo | Medium | S | 2 | none | DONE |
| [PP-05](#pp-05) | Material parameter identification | CLA, SysId | Medium | S | 2 | [FND-07](#fnd-07) | DONE |

**Engineering checks**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [EN-01](#en-01) | Section-cut forces and moments | SMA | High | S | 1 | none | DONE |
| [EN-02](#en-02) | Verification of existing reinforcement and load envelopes | SMA | High | S | 2 | [PP-01](#pp-01) | DONE |
| [EN-03](#en-03) | Slope stability by limit equilibrium | Geo | High | M | 2 | none | DONE |
| [EN-04](#en-04) | Sliding displacement and liquefaction ratio | Geo | Medium | S | 2 | [EN-01](#en-01), [EN-03](#en-03) | DONE |
| [EN-05](#en-05) | Seismic fragility curves | SMA | Medium | S | 2 | [DY-03](#dy-03) | DONE |
| [EN-06](#en-06) | Seismic pressure on liquid tanks | SMA | Medium | S | 2 | none | DONE |
| [EN-07](#en-07) | Stress linearisation, stress range and fatigue usage | SMA | Medium | M | 2 | none | DONE |
| [EN-08](#en-08) | Piping checks with stress indices and moment relaxation | SMA | Medium | M | 3 | [EN-07](#en-07) | TODO |

---

<a id="phases"></a>
## 6. Phases and dependencies

### Phase 0: Repairs and shared foundations

*Exit criterion.* The nine defects of [section 4](#defects) are confirmed or refuted, and the confirmed ones fixed. A
new 3D law gets a consistent tangent, plane strain, axisymmetry, plane stress, 1D and finite strain without extra
code. `ModalBasis` gives effective masses.

*Suggested order (12 items).* [FND-07](#fnd-07) → [FND-08](#fnd-08) → [FND-13](#fnd-13) → [FND-10](#fnd-10) →
[FND-04](#fnd-04) → [FND-06](#fnd-06) → [FND-01](#fnd-01) → [FND-02](#fnd-02) → [FND-03](#fnd-03) → [FND-14](#fnd-14)
→ [FND-09](#fnd-09) → [FND-05](#fnd-05)

### Phase 1: High value, limited size

*Exit criterion.* A user can run: a cyclic metal test, creep relaxation, a reinforced-concrete frame with fibre
sections, a response-spectrum check with steel design of shells, stress intensity factors of a crack, a fatigue count,
and the forces across any section cut, all from project files.

*Suggested order (19 items).* [CL-02](#cl-02) → [CL-04](#cl-04) → [CL-05](#cl-05) → [CL-21](#cl-21) → [FR-08](#fr-08)
→ [FR-09](#fr-09) → [DY-03](#dy-03) → [NU-08](#nu-08) → [PP-01](#pp-01) → [PP-03](#pp-03) → [EN-01](#en-01) →
[FND-12](#fnd-12) → [CL-01](#cl-01) → [FR-01](#fr-01) → [DY-01](#dy-01) → [EL-01](#el-01) → [CT-01](#ct-01) →
[FND-11](#fnd-11) → [CL-20](#cl-20)

### Phase 2: Core methods

*Exit criterion.* Cracks can start and grow (cohesive, phase field, remeshing) with post-peak control. Seismic soil
and structure models have proper boundaries and soil laws. Prestress and concrete creep work together in one bridge
example. Slopes, tanks, reinforcement and vessel walls can be checked against a code from project files.

*Suggested order (41 items).* [EN-02](#en-02) → [CL-06](#cl-06) → [CL-07](#cl-07) → [CL-12](#cl-12) → [CL-13](#cl-13)
→ [CL-14](#cl-14) → [CL-16](#cl-16) → [CL-19](#cl-19) → [FR-03](#fr-03) → [FR-07](#fr-07) → [DY-02](#dy-02) →
[EL-06](#el-06) → [EL-12](#el-12) → [TH-01](#th-01) → [NU-06](#nu-06) → [NU-07](#nu-07) → [EN-03](#en-03) →
[FR-02](#fr-02) → [FR-05](#fr-05) → [DY-04](#dy-04) → [CL-17](#cl-17) → [FR-14](#fr-14) → [DY-12](#dy-12) →
[DY-13](#dy-13) → [DY-19](#dy-19) → [EL-11](#el-11) → [PP-04](#pp-04) → [PP-05](#pp-05) → [EN-04](#en-04) →
[EN-05](#en-05) → [EN-06](#en-06) → [CL-03](#cl-03) → [FR-10](#fr-10) → [DY-05](#dy-05) → [DY-07](#dy-07) →
[DY-08](#dy-08) → [DY-10](#dy-10) → [EL-05](#el-05) → [EL-07](#el-07) → [EL-13](#el-13) → [EN-07](#en-07)

### Phase 3: Large developments

*Exit criterion.* Ductile tearing, welding residual stress, gradient damage, substructuring and coupled
thermo-hydro-mechanics each have one validated structural example.

*Suggested order (30 items).* [CL-09](#cl-09) → [CL-10](#cl-10) → [DY-06](#dy-06) → [EL-03](#el-03) → [TH-02](#th-02)
→ [NU-05](#nu-05) → [CL-08](#cl-08) → [FR-12](#fr-12) → [FR-13](#fr-13) → [FR-15](#fr-15) → [DY-11](#dy-11) →
[DY-16](#dy-16) → [DY-17](#dy-17) → [DY-18](#dy-18) → [EL-02](#el-02) → [CT-03](#ct-03) → [CT-04](#ct-04) →
[NU-01](#nu-01) → [NU-04](#nu-04) → [PP-02](#pp-02) → [EN-08](#en-08) → [CL-11](#cl-11) → [FR-04](#fr-04) →
[FR-06](#fr-06) → [DY-09](#dy-09) → [EL-04](#el-04) → [CT-02](#ct-02) → [NU-02](#nu-02) → [CL-22](#cl-22) →
[DY-20](#dy-20)

### Phase 4: Specialised or very large

*Entry rule.* Started only when a user or project needs the feature. Each one is split again before work starts.

*Suggested order (10 items).* [CL-15](#cl-15) → [FR-11](#fr-11) → [EL-08](#el-08) → [TH-03](#th-03) → [NU-03](#nu-03)
→ [CL-18](#cl-18) → [EL-09](#el-09) → [DY-14](#dy-14) → [DY-15](#dy-15) → [EL-10](#el-10)

The order respects every dependency. Inside a phase, items without a dependency between them can run in parallel.

**Dependency graph.** An arrow goes from an item to one that depends on it. Colours show the phase, from dark (0) to
pale (4). Items without hard dependencies in either direction are not drawn.

```mermaid
graph LR
  FND01["FND-01"]:::p0
  FND02["FND-02"]:::p0
  FND03["FND-03"]:::p0
  FND04["FND-04"]:::p0
  FND05["FND-05"]:::p0
  FND06["FND-06"]:::p0
  FND07["FND-07"]:::p0
  FND08["FND-08"]:::p0
  FND09["FND-09"]:::p0
  FND10["FND-10"]:::p0
  FND11["FND-11"]:::p1
  FND12["FND-12"]:::p1
  FND13["FND-13"]:::p0
  FND14["FND-14"]:::p0
  CL01["CL-01"]:::p1
  CL02["CL-02"]:::p1
  CL03["CL-03"]:::p2
  CL04["CL-04"]:::p1
  CL05["CL-05"]:::p1
  CL06["CL-06"]:::p2
  CL07["CL-07"]:::p2
  CL08["CL-08"]:::p3
  CL09["CL-09"]:::p3
  CL10["CL-10"]:::p3
  CL11["CL-11"]:::p3
  CL12["CL-12"]:::p2
  CL13["CL-13"]:::p2
  CL14["CL-14"]:::p2
  CL15["CL-15"]:::p4
  CL16["CL-16"]:::p2
  CL17["CL-17"]:::p2
  CL18["CL-18"]:::p4
  CL19["CL-19"]:::p2
  CL20["CL-20"]:::p1
  CL21["CL-21"]:::p1
  CL22["CL-22"]:::p3
  FR01["FR-01"]:::p1
  FR02["FR-02"]:::p2
  FR03["FR-03"]:::p2
  FR04["FR-04"]:::p3
  FR05["FR-05"]:::p2
  FR06["FR-06"]:::p3
  FR07["FR-07"]:::p2
  FR09["FR-09"]:::p1
  FR10["FR-10"]:::p2
  FR11["FR-11"]:::p4
  FR12["FR-12"]:::p3
  FR13["FR-13"]:::p3
  DY01["DY-01"]:::p1
  DY02["DY-02"]:::p2
  DY03["DY-03"]:::p1
  DY04["DY-04"]:::p2
  DY05["DY-05"]:::p2
  DY06["DY-06"]:::p3
  DY07["DY-07"]:::p2
  DY08["DY-08"]:::p2
  DY09["DY-09"]:::p3
  DY10["DY-10"]:::p2
  DY11["DY-11"]:::p3
  DY12["DY-12"]:::p2
  DY13["DY-13"]:::p2
  DY14["DY-14"]:::p4
  DY15["DY-15"]:::p4
  DY16["DY-16"]:::p3
  DY18["DY-18"]:::p3
  DY19["DY-19"]:::p2
  DY20["DY-20"]:::p3
  EL01["EL-01"]:::p1
  EL02["EL-02"]:::p3
  EL03["EL-03"]:::p3
  EL04["EL-04"]:::p3
  EL05["EL-05"]:::p2
  EL07["EL-07"]:::p2
  EL08["EL-08"]:::p4
  EL10["EL-10"]:::p4
  EL13["EL-13"]:::p2
  CT01["CT-01"]:::p1
  CT03["CT-03"]:::p3
  TH02["TH-02"]:::p3
  TH03["TH-03"]:::p4
  NU02["NU-02"]:::p3
  NU05["NU-05"]:::p3
  PP01["PP-01"]:::p1
  PP05["PP-05"]:::p2
  EN01["EN-01"]:::p1
  EN02["EN-02"]:::p2
  EN03["EN-03"]:::p2
  EN04["EN-04"]:::p2
  EN05["EN-05"]:::p2
  EN07["EN-07"]:::p2
  EN08["EN-08"]:::p3
  FND07 --> FND04
  FND07 & FND10 --> FND05
  FND07 --> FND08
  FND07 --> FND09
  FND07 --> FND10
  FND07 --> FND11
  FND03 & FND07 & FND08 --> CL01
  FND07 & FND08 --> CL02
  CL02 --> CL03
  FND07 --> CL04
  FND07 & FND04 --> CL05
  FND04 & FND08 & FND09 --> CL06
  FND07 & FND08 --> CL07
  CL07 --> CL08
  FND08 & FND10 --> CL09
  FND08 & CL01 --> CL10
  FND08 --> CL11
  FND04 & FND08 --> CL12
  FND04 & FND08 --> CL13
  FND08 & CL12 --> CL14
  CL14 --> CL15
  FND07 & FND08 --> CL16
  FND07 --> CL17
  CL02 --> CL18
  FND07 & FND08 --> CL19
  FND07 --> CL20
  FND07 --> CL21
  FND07 & FND08 --> CL22
  FR01 --> FR02
  FND01 --> FR03
  FR03 & FR07 --> FR04
  FND07 --> FR05
  FND08 & FR05 --> FR06
  FND02 --> FR07
  FR09 --> FR10
  FR01 & FR03 --> FR11
  FR03 --> FR12
  FR01 --> FR13
  FND13 --> DY01
  FND13 --> DY02
  FND14 --> DY04
  FND13 --> DY05
  FND13 --> DY06
  FND06 --> DY07
  FND13 --> DY08
  FND06 --> DY09
  FND13 --> DY10
  DY05 --> DY11
  DY03 --> DY12
  FND13 --> DY13
  FR07 & FND13 --> DY14
  DY04 & DY06 --> DY15
  FND06 --> DY16
  DY13 --> DY18
  DY03 --> DY19
  FND13 --> DY20
  CL04 --> EL01
  EL01 --> EL02
  FND10 --> EL03
  FND10 --> EL04
  CL04 --> EL05
  FND08 & FND10 --> EL08
  EL01 --> EL10
  EL07 --> EL13
  CT01 --> CT03
  TH02 & CL12 --> TH03
  FND12 --> NU02
  CL02 & EL03 --> NU05
  FND07 --> PP05
  PP01 --> EN02
  EN01 & EN03 --> EN04
  DY03 --> EN05
  EN07 --> EN08
  classDef p0 fill:#1f4e79,stroke:#16385a,color:#ffffff
  classDef p1 fill:#3f7fb5,stroke:#1f4e79,color:#ffffff
  classDef p2 fill:#a9cce3,stroke:#3f7fb5,color:#10243a
  classDef p3 fill:#d9e8f2,stroke:#7fa8c5,color:#10243a
  classDef p4 fill:#f4f4f4,stroke:#9a9a9a,color:#333333
```

---

<a id="track-fnd"></a>
## 7.1 Foundations (FND)

<a id="fnd-01"></a>
### FND-01 · Cohesive laws: commit rule and serialisation

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | Poro | High | S | 0 | none | none | [FR-03](#fr-03) |

**Why.** The cohesive laws are the most complete set of interface laws in Kratos and [FR-03](#fr-03) wants to share
them. They currently work only inside solvers that set `IS_CONVERGED`, and a restart loses the damage.

**Kratos today.** The laws are in `applications/PoromechanicsApplication/custom_constitutive/interface_element_laws/`:
elastic, isotropic damage, bilinear, exponential, Mohr-Coulomb and modified Mohr-Coulomb, each in 2D and 3D. The 2D
laws derive from the 3D ones. `FinalizeMaterialResponseCauchy` writes history only if `IS_CONVERGED` is true. The
members missing from `save`/`load` are:

| 3D law | History members to serialise |
|---|---|
| Bilinear | `mStateVariable` |
| Exponential | `mDamageVariable` |
| Isotropic damage | `mDamageVariable`, `mStateVariable`, `mOldStateVariable` |
| Mohr-Coulomb | `mPlasticStrainVector`, `mOldPlasticStrainVector`, `mSlipTendency` |
| Modified Mohr-Coulomb | `mPlasticStrainVector`, `mOldPlasticStrainVector` |

**Design.** Treat a missing flag as "converged", so Poro, Dam and Geo behave as before and other solvers work:

```cpp
const auto& r_info = rValues.GetProcessInfo();
const bool commit = !r_info.Has(IS_CONVERGED) || r_info[IS_CONVERGED];
```

**Steps**

1. Write a C++ test that drives the bilinear law beyond its peak with a `ProcessInfo` that has no flag, finalises,
   unloads, and expects the damaged stiffness. *Check:* it fails before the change.
2. Find out why the flag was introduced (`git log -S IS_CONVERGED`), since the Poro strategies may finalise steps that
   did not converge. *Check:* the reason is written in the pull request.
3. Apply the rule in every law of the folder. *Check:* the step 1 test passes, and Poro and Dam suites are unchanged.
4. Serialise the members of the table. *Check:* a save-load-continue test gives the same curve as an unbroken run, for
   each law in 2D and 3D.

**Validation.** For the bilinear law, the area under the traction-opening curve equals the fracture energy to 1e-10,
with and without a restart in the middle.

**Risks.** Old restart files of these laws become unreadable. State it in the release notes.

**Implementation.** `InterfaceElementUtilities::IsStepConverged` treats a missing flag as converged, and the six 3D laws use it (the 2D laws
derive from them). The history is serialised and the scalar members are initialised. The flag must stay: the Ramm
arc-length strategies of the application finalise steps that did not converge, with `IS_CONVERGED = false`. Tests in
`applications/PoromechanicsApplication/tests/cpp_tests/test_cohesive_laws.cpp`, which is the first C++ suite of the
application. Old restart files of these laws cannot be read.

Found and not changed: the bilinear law computes the stress with the damage of the previous step, so the stress lags one
step behind the opening. The continuum laws `local_damage_3D_law.cpp` and `nonlocal_damage_3D_law.cpp`, and the thermal
ones of Dam that derive from them, need the flag in the same way.

<a id="fnd-02"></a>
### FND-02 · Arc-length predictor sign and post-peak test

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | Core | High | S | 0 | none | none | [FR-07](#fr-07) |

**Why.** Softening, snap-through and collapse analyses need the descending branch. The present strategy cannot take
it. [FR-07](#fr-07) builds a wider framework on top of this one, but the fix is small and useful now.

**Kratos today.** `ArcLengthStrategy` computes the tangential displacement `Dxf = K^-1 f` and then `lambda_increment =
mRadius / |Dxf|`, which is always positive. The radius adapts with `sqrt(desired_iterations / iterations)`. The core
has one arc-length test, in `kratos/tests/cpp_tests/strategies/strategies/test_strategies.cpp`; SMA has none.

**Formulation.** The sign of the predictor follows the direction already travelled:

```text
d_lambda_1 = s * radius / |Dxf|
s = sign( Du_previous_step . Dxf ),   s = +1 in the first step
```

This rule [Feng 1995](#ref-feng1995) handles limit points, and it does not react to the bifurcation points that
mislead rules based on the sign of the determinant of `K`. It can fail with a large step at a sharp snap-back, where
the two vectors become nearly orthogonal; the step must then be cut. Arc-length methods in general: [Crisfield
1981](#ref-crisfield1981).

**Design.** Add `"predictor_sign": "previous_increment"` (new default) and `"positive"` (old behaviour) to the
strategy settings. Keep the last converged increment as a member and serialise it. Replace the multiplicative load
update by storing reference loads, so that `load = lambda * reference` remains defined at zero. Support nodal vector
variables such as `POINT_LOAD`.

**Steps**

1. Write the truss test below. *Check:* it stops at the limit point or jumps, before the change.
2. Add the sign rule. *Check:* the load factor decreases after the limit point and the path is followed to the end.
3. Store reference loads. *Check:* a path that passes through `lambda = 0` gives finite loads. The same problem with
   nodal and with condition loads gives the same curve.
4. Add the test to the SMA nightly suite, run through the JSON interface.

**Validation.** Symmetric two-bar shallow truss, half span `b`, rise `h`, bar length `L`, Green-Lagrange strain:

```text
P(z) = EA (h^2 - z^2) z / L^3,   z = h - w (current rise)
P_max = (2 / (3 sqrt(3))) EA (h/L)^3 = 0.3849 EA (h/L)^3   at z = h / sqrt(3)
```

The computed points must lie on this curve through both limit points, including the part where `P < 0`.

**Risks.** Results of existing arc-length users change after the limit point. That is the purpose, but announce it.

**Implementation.** Setting `"predictor_sign"` in `ArcLengthStrategy` (`"previous_increment"`, the default, or `"positive"`). The loads are
now `lambda * reference`, for nodal and condition loads, scalar and vector. Tests:
`applications/StructuralMechanicsApplication/tests/test_arc_length_snap_through.py`; with the old sign rule the truss does
not pass the limit point. The previous increment is not serialised, because the strategy does not serialise any of its
state: after a restart the first predictor is positive.

<a id="fnd-03"></a>
### FND-03 · Kinematic hardening in shear

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | S | 0 | none | [FND-07](#fnd-07) | [CL-01](#cl-01) |

**Why.** Every kinematic-hardening law in CLA is affected as soon as there is shear, which includes a tension test in
rotated axes. [CL-01](#cl-01) reuses this code.

**Kratos today.** `GenericConstitutiveLawIntegratorKinematicPlasticity::CalculateBackStress` (file in [section
4](#defects)) adds `2/3 C * rPlasticStrainIncrement` to a stress-like vector. The increment holds engineering shear
strains, because the plastic flow vector doubles its shear entries.

**Formulation.** With `d_gamma = 2 d_eps_xy`:

```text
dX_normal = 2/3 C d_eps_normal          dX_shear = 1/3 C d_gamma
d_p^2 = 2/3 ( sum d_eps_normal^2 + 1/2 sum d_gamma^2 )
```

**Design.** Add two functions to `AdvancedConstitutiveLawUtilities`: one that turns a strain-like Voigt vector into a
stress-like one, and one that returns the equivalent plastic strain increment. Use them in the three hardening types
and search CLA for other norms taken directly on strain-like vectors.

**Steps**

1. Pure shear test with linear kinematic hardening. *Check:* the slope of `tau` against plastic shear is `2C/3` before
   the change; it must be `C/3`.
2. Rotated tension test: load at 0 and at 45 degrees. *Check:* the two axial curves differ before the change.
3. Apply the two functions. *Check:* both tests pass for the linear, Armstrong-Frederick and Araujo-Voyiadjis types.
4. Regenerate the references of existing tests that contain shear. *Check:* each changed reference is justified in the
   pull request.

**Validation.** With `C = 20000 MPa`, the shear slope is 6666.7 MPa. Rotation invariance holds to 1e-10.

**Risks.** Users who calibrated `C` on shear or torsion data with the present code must halve it. Say so clearly.

**Implementation.** Fixed in the back stress of the three hardening rules, in the plastic denominator and in the equivalent plastic strain
increment, with two helpers in `AdvancedConstitutiveLawUtilities` (`StrainLikeToStressLikeVector` and
`CalculateEquivalentStrainNorm`). The old code gave a stress 9.5 % different when the axes of a combined path were
rotated. Tests in `test_kinematic_plasticity_constitutive_laws_3d.cpp`: rotated shear, and closed form for linear and
Armstrong-Frederick hardening. Results of these laws with shear change; hardening parameters that were fitted to shear
tests with the old code must be fitted again.

<a id="fnd-04"></a>
### FND-04 · Correct plane-strain and axisymmetric inelastic laws

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | M | 0 | [FND-07](#fnd-07) | none | [CL-05](#cl-05), [CL-06](#cl-06), [CL-12](#cl-12), [CL-13](#cl-13) |

**Why.** Plane strain is the usual assumption for soils, dams and tunnels. A law that sets `sigma_zz = 0` yields too
early there and has the wrong pressure sensitivity. Axisymmetric inelastic laws do not exist in CLA at all.

**Kratos today.** `CalculateI1Invariant` for size 3 returns `sigma_xx + sigma_yy`, and `CalculateJ2Invariant` takes
the out-of-plane deviator as minus the mean pressure, which is correct only for `sigma_zz = 0`. The generic
integrators are templates on the yield surface and on the Voigt size (3 or 6). The affected registered families are
the generic `...PlaneStrain...` laws for isotropic plasticity, kinematic plasticity, isotropic damage and thermal
damage. The separate `SmallStrainJ2PlasticityPlaneStrain2DLaw` uses four components and is not affected; use it as a
comparison.

**Formulation.** Plane strain and axisymmetry are sub-blocks of the 3D problem, so no iteration is needed:

```text
plane strain:   eps = (e_xx, e_yy, 0, g_xy, 0, 0)       total e_zz = 0, but its elastic and plastic parts are not
axisymmetric:   eps = (e_rr, e_zz, e_theta, g_rz, 0, 0)
3D law  ->  sigma (6),  D (6x6);   return the rows and columns that the element uses
```

**Design.** A law template `DimensionReductionLaw<TLaw3D, TReduction>` that owns a 3D law, expands the strain, calls
it, and extracts the result. `TReduction` is `PlaneStrain` (3 components) or `Axisymmetric` (4). History, `Clone` and
serialisation are delegated. The names already registered as `...PlaneStrain...` are pointed at this template, so
input files keep working. `CAUCHY_STRESS_VECTOR` output for plane strain exposes `sigma_zz` through a new variable.
Fix the misspelled registered name and keep the old one as an alias that warns.

**Steps**

1. Reproduce with the test below. *Check:* von Mises plane-strain tension yields at `sigma_y` instead of `1.1547
   sigma_y`.
2. Write the template and its unit tests. *Check:* stress and tangent equal the 3D law under the same strain, to
   1e-12, for one plastic, one damage and one viscous law.
3. Re-point the plane-strain registrations. *Check:* list every changed test reference with its reason.
4. Register axisymmetric versions of the plastic and damage laws. *Check:* patch test with
   `applications/StructuralMechanicsApplication/custom_elements/solid_elements/axisym_small_displacement.h`.
5. Rename the size-3 invariants so that they say "plane stress", or guard them. *Check:* no plane-strain law calls
   them.

**Validation**

- Plane-strain tension, perfect plasticity: limit stress `2/sqrt(3) sigma_y = 1.1547 sigma_y`.
- Thick cylinder under internal pressure, perfect plasticity: `p_lim = 2/sqrt(3) sigma_y ln(b/a) = 0.8004 sigma_y` for
  `b/a = 2`. Run it in plane strain and axisymmetry.

**Risks.** This changes results of published models. Offer the previous behaviour for one release under explicit
plane-stress names.

**Implementation.** Done in `applications/ConstitutiveLawsApplication/`. `DimensionReductionLaw<3|4>`
(`custom_constitutive/wrappers/dimension_reduction_law.h`) holds a 3D law and is registered as `PlaneStrainReduction2DLaw`
and `AxisymmetricReduction2DLaw` for any 3D law of the material file. The 60 generic `...PlaneStrain...` names (isotropic
and kinematic plasticity, damage and thermal damage) now give this law with their 3D counterpart, and there are 60 new
`...Axisymmetric...` names. The out-of-plane stress is in the new variable `OUT_OF_PLANE_STRESS`.

- The previous laws stay for one release with the prefix `Legacy`, not under plane-stress names: their elastic matrix is the
  plane strain one, so "plane stress" would be wrong. Plane-strain tension with perfect plasticity gives `1.1547 sigma_y`
  now and `1.000 sigma_y` with the legacy law.
- `SmallStrainKinematicPlasticitypePlaneStrainVonMisesVonMises` has the right name, and the old one gives a warning.
- Thick cylinder: converges at 0.99 and not at 1.02 times `0.8004 sigma_y` in axisymmetry. In plane strain the fully
  integrated element has displacements above 100 times the elastic ones at 1.02.
- Stress and tangent equal the 3D law to 1e-12 for plastic, damage and viscous laws.

Changed reference: `thermo_mechanical_damage` of ConvectionDiffusionApplication (`DAMAGE` at the first time from 0.381 to
0.285), because `sigma_zz = nu sigma_xx` reduces the von Mises stress; the legacy law still gives the old values. Also
fixed: `AxisymSmallDisplacement` used the deformed radius, which changed the hoop strain of its C++ test from
`u_r / r` to the right `u_r / R` (0.0654 to 0.07), and an unknown law name from Python stopped the program without an error.

Not done: the `SmallStrainDplusDminusDamage...2D` and `SmallStrainOrthotropicDamage...2D` laws have the same problem (plane
strain elasticity with invariants for plane stress). Their names do not say plane strain, so they were not changed;
use `PlaneStrainReduction2DLaw` with the 3D law. The contact test
`hertz_sphere_plate_test`, which was disabled because of a "memory error", had a plane strain law in an axisymmetric element.
Corrected with [CT-01](#ct-01).

<a id="fnd-05"></a>
### FND-05 · Objective finite-strain generic plasticity

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | Medium | S | 0 | [FND-07](#fnd-07), [FND-10](#fnd-10) | none | none |

**Why.** An isotropic law must give the same response after a rigid rotation. The present finite-strain laws do not
appear to.

**Kratos today.** `GenericFiniteStrainIsotropicPlasticity` evaluates `C : (ln b - eps_p)` with a stored `eps_p` in
fixed axes. `J2` plasticity in the older SolidMechanicsApplication uses the usual multiplicative update and is not
affected. The CLA hyperelastic laws are not affected either.

**Formulation.** Work with the material logarithmic strain `E = 1/2 ln(F^T F)`, which does not change under a rotation
of the current configuration. The plastic strain is then a material tensor and needs no rotation. This is exactly what
[FND-10](#fnd-10) provides.

**Steps**

1. Test: stretch into the plastic range, then rotate rigidly by 90 degrees in ten steps. *Check:* the Cauchy stress
   must equal `R sigma R^T`; it does not before the change.
2. Compare the tangent of the PK2 path with a numerical derivative. *Check:* the mismatch is recorded.
3. Build the registered finite-strain generic laws on the wrapper of [FND-10](#fnd-10). *Check:* step 1 holds to
   1e-10, and the tangent matches the numerical derivative to 1e-6 relative.
4. Compare with the older code for proportional loading without rotation. *Check:* identical curves for small strain.

**Validation.** Uniaxial tension to 50 % strain against the exact solution in logarithmic strain, and simple shear
against a reference integrated with very small steps.

**Implementation.** Confirmed by a test: after a rigid rotation of 90 degrees in the plastic range, `R^T sigma R` of the
previous 3D law changes by 140 MPa with a yield stress of 200 MPa, and in plane stress by 96 % of the stress. Now it changes by
less than 1e-12.

- The 48 names `FiniteStrain{Isotropic,Kinematic}Plasticity{3D,PlaneStress}...` are now the small strain laws inside
  `LogarithmicStrainLaw`, and there are also `PlaneStrain` and `Axisymmetric` versions and all the surfaces in `PlaneStress`.
  The previous ones have the prefix `Legacy` for one release.
- New `LogarithmicStrainPlaneStress2DLaw` for any 3D law: it uses `StressStateReductionLaw` ([FND-09](#fnd-09)) in the
  logarithmic space, where the strains in the plane do not depend on the thickness. As in the other plane stress laws, the
  determinant is the one in the plane, and the output of the Cauchy stress does not include the change of thickness.
- Tangent against a numerical derivative: 6e-7 (before, 50 % to 79 % on the same path).
- Uniaxial tension to 50 % of strain: Kirchhoff stress equal to the yield stress to 1e-3, and only elastic change of volume.
  Pure shear with stretches 2 and 1/2: `sigma_y / sqrt(3)`, the same with 200 and 2000 steps. Simple shear against a
  reference with small steps was replaced by this case, which has an exact solution.
- With strains of 1e-5 the result is the one of the previous law to 1e-3.

The integration is the one of the small strain law, which needs small steps when the direction of the strain changes (with
strain increments of 3e-3 its error is 10 %).

Changes of results: all the models with these laws.

<a id="fnd-06"></a>
### FND-06 · Damped direct harmonic analysis

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | S | 0 | none | none | [DY-07](#dy-07), [DY-09](#dy-09), [DY-16](#dy-16) |

**Why.** Direct harmonic analysis is the standard way to get a damped frequency response. The damped option raises an
error today, and [DY-07](#dy-07), [DY-09](#dy-09) and [DY-16](#dy-16) all need it.

**Kratos today.** `DirectHarmonicAnalysisStrategy` sets `BUILD_LEVEL = 3` for the damping matrix.
`EigensolverDynamicScheme` handles 1 (mass) and 2 (stiffness) and raises "Invalid BUILD_LEVEL" otherwise. The only
test, `applications/StructuralMechanicsApplication/tests/test_direct_harmonic_analysis.py`, sets
`"assemble_damping_matrix" : false`.

**Formulation.** `( K + i w C - w^2 M ) u = f`, with `f` complex.

**Steps**

1. Turn the option on in a copy of the existing test with a `SpringDamperElement3D`. *Check:* the error appears.
2. Handle level 3 in both functions of the scheme by calling `CalculateDampingMatrix` on elements and conditions.
   *Check:* the assembled `C` of a two-element model equals the hand-written one.
3. Make sure Dirichlet rows are treated as for `K` and `M`. *Check:* a model with prescribed degrees of freedom has no
   spurious response.
4. Extend the test to Rayleigh damping with `RAYLEIGH_ALPHA` and `RAYLEIGH_BETA`. *Check:* same response as the modal
   harmonic strategy with all modes.

**Validation.** One degree of freedom with `k = 1e4`, `m = 1`, `zeta = 2 %`, `F = 1`:

```text
|u(w)| = F / sqrt( (k - w^2 m)^2 + (w c)^2 ),   |u(w0)| = 1 / (2 zeta k) = 0.0025,  phase -90 degrees at w0
```

**Implementation.** `EigensolverDynamicScheme` assembles the damping matrix with `BUILD_LEVEL = 3`. The elements include their Rayleigh
damping in that matrix, so the direct strategy no longer adds it a second time when `assemble_damping_matrix` is true.
Elements without a damping matrix of their own get the Rayleigh one from the scheme. Tests in
`applications/StructuralMechanicsApplication/tests/test_direct_harmonic_analysis.py`.

<a id="fnd-07"></a>
### FND-07 · Material-point driver and constitutive-law robustness suite

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | M | 0 | none | none | [FND-04](#fnd-04), [FND-05](#fnd-05), [FND-08](#fnd-08), [FND-09](#fnd-09), [FND-10](#fnd-10), [FND-11](#fnd-11), [CL-01](#cl-01), [CL-02](#cl-02), [CL-04](#cl-04), [CL-05](#cl-05), [CL-07](#cl-07), [CL-16](#cl-16), [CL-17](#cl-17), [CL-19](#cl-19), [CL-20](#cl-20), [CL-21](#cl-21), [CL-22](#cl-22), [FR-05](#fr-05), [PP-05](#pp-05) |

**Why.** Testing a law through a finite element mesh is slow and hides errors. A driver that solves one material point
under mixed stress and strain control is the tool that every constitutive item below relies on. It is also what
[PP-05](#pp-05) calls when fitting parameters.

**Origin.** Code_Aster has `SIMU_POINT_MAT` and an automatic checker, `TEST_COMPOR`, which tests invariance to units,
rotation and time step (tests `comp001` to `comp012`). MFront has `mtest`.

**Kratos today.** No equivalent. Tests in `applications/ConstitutiveLawsApplication/tests/cpp_tests/` build a
`ConstitutiveLaw::Parameters` by hand and compare stored numbers. Geo has laboratory tests, but on element meshes.

**Formulation.** At each step find the strain that satisfies six scalar conditions, each on a strain, a stress or a
linear combination:

```text
R(eps) = Bs sigma(eps) + Be eps - L(t) = 0
J = Bs D + Be,    eps <- eps - J^-1 R
```

`Bs` and `Be` are 6x6 matrices. Uniaxial tension has `e_xx` prescribed and the other five stresses zero. For finite
strain the unknowns are the components of `F`, with the rotation fixed by three extra conditions.

**Design**

- C++ `applications/ConstitutiveLawsApplication/custom_utilities/material_point_driver.{h,cpp}`: builds a one-element
  model part so that laws that ask for a geometry or a characteristic length work; owns the `Parameters`,
  `ProcessInfo` and history.
- Python `material_point_analysis.py`, with this input:

```json
{
    "constitutive_law"  : "SmallStrainIsotropicPlasticity3DVonMisesVonMises",
    "material_parameters": {},
    "strain_measure"    : "infinitesimal",
    "time_steps"        : {"end_time": 1.0, "number_of_steps": 100, "max_step_cuts": 6},
    "controls"          : {
        "XX": {"type": "strain", "table": [[0.0, 0.0], [1.0, 0.01]]},
        "YY": {"type": "stress", "value": 0.0},
        "XY": {"type": "strain", "value": 0.0}
    },
    "temperature"       : {"table": []},
    "output_variables"  : ["CAUCHY_STRESS_VECTOR", "EQUIVALENT_PLASTIC_STRAIN"]
}
```

- Python `law_robustness_suite.py`, which takes a law and a loading path and runs the checks of the table.

| Check | Procedure | Pass if |
|---|---|---|
| Tangent | compare with central differences along the path | relative error < 1e-5, quadratic convergence |
| Rotation | rotate the loading axes by an arbitrary rotation | results rotate with it, 1e-8 |
| Units | multiply all stresses by 1e6 (Pa and MPa) | curves scale, 1e-8 |
| Step size | N, 2N, 4N steps | error falls at the order of the scheme |
| Restart | serialise in the middle and reload | identical, 1e-14 |
| Clone | clone in the middle and load both copies differently | no shared state |
| Repeat call | call `CalculateMaterialResponse` twice before finalising | identical; no history written |
| Missing data | remove each material parameter | `Check` reports it by name |

**Steps**

1. Strain-driven path only. *Check:* linear elastic law gives the exact stress for a random path.
2. Mixed control. *Check:* uniaxial tension gives `E` and `-nu`; triaxial compression keeps the lateral stress to
   1e-10.
3. Step cutting and table input. *Check:* a softening law under strain control completes.
4. The robustness suite. *Check:* it passes for `SmallStrainIsotropicPlasticity3DVonMisesVonMises` and reports the
   shear error of [FND-03](#fnd-03) before that fix.
5. Run it on every registered 3D law and save the table of failures. *Check:* the table is attached to the pull
   request and becomes a list of issues.

**Validation.** Linear elasticity in uniaxial tension and simple shear gives `E` and `mu` to 1e-12. Von Mises
plasticity with linear hardening gives the closed-form bilinear curve in tension, and `sigma_y / sqrt(3)` at yield in
shear.

**Risks.** Some of the 350 registered laws will fail. Keep the suite opt-in per law, and enable a law once it passes.

**Implementation.** `MaterialPointDriver` (C++), `material_point_analysis.py` and `law_robustness_suite.py`; tests in
`applications/ConstitutiveLawsApplication/tests/test_material_point_analysis.py`. In finite strain the tangent is
compared as second Piola-Kirchhoff stress against Green-Lagrange strain, and the controls act on a symmetric `F`.

The suite was run on the 197 registered laws with six stress components, along one combined path of six strains. It
found these defects, now corrected, each with a test:

- `SmallStrainJ2Plasticity3D`: the local problem used the hardening of the previous step, so the stress was not on the
  yield surface, and an absolute tolerance made the law elastic when the stress was given in Pa.
- `CalculateThirdVector` (also in FemToDem): the `yz` and `xz` components were swapped, so every law with a Tresca,
  Mohr-Coulomb or modified Mohr-Coulomb surface or potential depended on the orientation of the axes. Two reference
  values of an existing test had been taken from that code and were corrected with an independent calculation.
- Mohr-Coulomb yield surface and potential: the derivatives were not those of the equivalent stress (a factor 0.5,
  `sin 3 theta` instead of `tan 3 theta`, other values at the edges). Some laws returned stresses that were not finite.
- `Check` of the elastic, Kirchhoff-Saint Venant and neo-Hookean laws accepted materials without Poisson ratio.

What is left, not corrected:

| Laws | Finding |
|---|---|
| Finite strain plasticity | The tangent has an error of about 7e-4 |
| `ViscousGeneralizedKelvin3D`, `ViscousGeneralizedMaxwell3D` | The tangent is wrong (Kelvin) or has an error of 1e-3 (Maxwell). Corrected in [CL-17](#cl-17) |
| Plasticity with a Tresca, Mohr-Coulomb or modified Mohr-Coulomb surface or potential | The error does not always fall with the step (1e-2 on the path used). The Lode angle jumps to 30 degrees when `sin 3 theta` is above 0.95, so the flow direction is discontinuous |
| Damage d+/d- with Rankine or Drucker-Prager | The tangent has an error of 4e-2 in some steps, next to the change of branch |
| `UserProvidedLinearElastic3DLaw`, `WrinklingLinear2DLaw` | Crash when they are used without their own data |
| Simo-Ju, masonry, associative plastic-damage, implex, viscoplastic, rule of mixtures, fatigue and thermal laws | Not covered: they need other material parameters or other data |

<a id="fnd-08"></a>
### FND-08 · Shared local implicit integrator with consistent tangent

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | M | 0 | [FND-07](#fnd-07) | none | [CL-01](#cl-01), [CL-02](#cl-02), [CL-06](#cl-06), [CL-07](#cl-07), [CL-09](#cl-09), [CL-10](#cl-10), [CL-11](#cl-11), [CL-12](#cl-12), [CL-13](#cl-13), [CL-14](#cl-14), [CL-16](#cl-16), [CL-19](#cl-19), [CL-22](#cl-22), [FR-06](#fr-06), [EL-08](#el-08) |

**Why.** The items [CL-01](#cl-01) to [CL-16](#cl-16) all solve a small nonlinear system at each integration point.
Writing that solver once, with an exact consistent tangent, saves work and avoids a common source of poor convergence.

**Origin.** Code_Aster has a shared integration environment and MFront an implicit scheme generator. The approach is
standard computational plasticity.

**Kratos today.** The generic integrators in
`applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/cl_integrators/` iterate on the plastic
multiplier and default to a tangent by perturbation (`TangentOperatorEstimation` in
`applications/ConstitutiveLawsApplication/constitutive_laws_application_variables.h`). The option called analytic is
the continuum tangent as far as the reading shows. Core `kratos/utilities/` has small dense solvers.

**Formulation.** Collect the local unknowns in `x = (d_eps_e, d_p, internal variables)` and write the time-discrete
equations as `R(x, d_eps) = 0`. The first block is `d_eps_e + d_eps_p(x) - d_eps = 0`. Then:

```text
Newton:              dx = - J^-1 R,             J = dR/dx
Consistent tangent:  dx/d_eps = - J^-1 dR/d_eps
                     dR/d_eps = -I on the first block and 0 elsewhere, so
                     d_sigma/d_eps = C : (J^-1) restricted to the elastic-strain block
```

Residuals are made dimensionless (strain equations as they are, stress equations divided by `E`). With `n` substeps
the derivative is accumulated:

```text
dx_k/d_eps = - J_k^-1 ( (1/n) dR/d_eps_k + dR/dx_(k-1) dx_(k-1)/d_eps )
```

**Design**

- `custom_utilities/local_newton_solver.h`: `template<std::size_t TSize, class TResidual>`; fixed-size storage, no
  heap allocation; line search on `|R|^2`; returns a status instead of raising an error.
- `custom_utilities/implicit_integrator.h`: adds elastic predictor, substepping and the tangent formula.
- The derivative may be written by hand, or computed with forward automatic differentiation through a small dual
  number type. Keep both: write by hand for production, use the dual type to test it.
- Failure is reported through a `ProcessInfo` flag that asks for a smaller step ([FND-12](#fnd-12)), not through
  `KRATOS_ERROR`.

**Steps**

1. Newton solver with a scalar and a 2x2 example. *Check:* quadratic convergence; failure status on a system without
   solution.
2. Reference law: von Mises with nonlinear isotropic hardening, using the full system. *Check:* same results as the
   one-equation radial return to 1e-12, and tangent equal to the closed-form consistent tangent [Simo & Hughes
   1998](#ref-simohughes1998).
3. Substepping. *Check:* one increment of 5 % strain with 8 substeps equals 8 increments, and its tangent matches a
   numerical derivative.
4. Dual-number tangent. *Check:* equals step 2 to 1e-12.
5. Cost measurement. *Check:* time per call is reported against the present law with perturbation tangent.

**Validation.** Global Newton iterations on a notched specimen fall to a quadratic rate; record the residuals per
iteration in the pull request.

**Implementation.** In `applications/ConstitutiveLawsApplication/custom_utilities/`: `local_newton_solver.h`, `implicit_integrator.h`,
`dual_number.h` and `voigt_operations.h`. `SmallStrainImplicitLaw<TModel, TVoigtSize>`
(`custom_constitutive/small_strains/implicit/`) turns any model into a law for 3D, axisymmetric and plane strain
elements, with initial strain and stress, serialisation and output. **A new law is now one header with the residual,
the stress and the check of the parameters**, plus its registration. The Jacobian by hand is optional.

- The reference model is registered as `SmallStrainImplicitVonMises{3D,Axisymmetric2D,PlaneStrain2D}Law`.
- A model can reject solutions without physical meaning with `IsAdmissible`: with fast softening, Newton finds a root
  with a negative plastic multiplier.
- A failure raises an error unless `LOCAL_INTEGRATION_FAILURE_ALLOWED` is true in the `ProcessInfo`. Then the law returns
  the elastic prediction and gives `LOCAL_INTEGRATION_FAILED`. The `ProcessInfo` is constant for the laws, so
  [FND-12](#fnd-12) has to ask the elements for that value after each assembly.
- Cost of one tangent in a plastic state (`-O1`): 2.4 us, against 9.4 us for the von Mises law with perturbation tangent,
  1.0 us for the J2 law with the closed form and 0.7 us for linear elasticity.
- The notched specimen converges with order above 1.6 in the last iterations of every step
  (`applications/ConstitutiveLawsApplication/tests/test_implicit_laws.py`).

<a id="fnd-09"></a>
### FND-09 · Generic plane-stress and 1D wrapper for 3D laws

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | M | 0 | [FND-07](#fnd-07) | [FND-08](#fnd-08) | [CL-06](#cl-06) |

**Why.** Most published laws are written in 3D. Shells need `sigma_zz = 0`, beams and fibres need a uniaxial state. A
wrapper gives every 3D law these states without rewriting it.

**Origin.** The method of de Borst for plane stress [de Borst 1991](#ref-deborst1991); Code_Aster exposes it as an
option for any law, and its newer versions solve a nested local problem with an absolute stress tolerance.

**Kratos today.** CLA has separate plane-stress versions of some laws, and thickness-integrated shell laws in
`applications/ConstitutiveLawsApplication/custom_constitutive/structural_elements_constitutive_laws/` that ask for a
plane-stress law per layer.

**Formulation.** Split the components into those the element gives (`m`) and those whose stress must vanish (`c`):

```text
repeat:  eps_c <- eps_c - D_cc^-1 sigma_c        until |sigma_c| <= tol_abs + tol_rel |sigma_m|
condensed tangent:  D* = D_mm - D_mc D_cc^-1 D_cm
```

Plane stress has `c = {zz}`, or `{zz, yz, xz}` when the law couples them. The uniaxial case has the other five.

**Design.** `StressStateReductionLaw<TConstraint>` with a pointer to any registered 3D law, chosen in the material
file:

```json
"constitutive_law": {"name": "PlaneStressWrapperLaw", "base_law": "ChabocheViscoplasticity3D"}
```

It stores the converged `eps_c` as history, for the starting guess and for thickness output.

**Steps**

1. Plane stress. *Check:* linear elasticity gives the plane-stress matrix to 1e-13.
2. Compare with the existing plane-stress J2 law. *Check:* equal along a non-proportional path.
3. Uniaxial. *Check:* equal to the 3D driver with five zero stresses ([FND-07](#fnd-07)).
4. Use it in a layered shell. *Check:* plastic bending of a cantilever plate against 3D solids.
5. Softening laws: `D_cc` can become singular. *Check:* the wrapper reports failure and asks for a smaller step.

**Validation.** Von Mises in plane stress: equibiaxial yield at `sigma_y`, pure shear yield at `sigma_y / sqrt(3)`,
and yield at `2/sqrt(3) sigma_y` for a stress ratio of 1/2. In the uniaxial state every law must reproduce its own 3D
driver curve.

**Risks.** The 3D tangent must be consistent or the nested iteration slows down, which is why this uses the tests of
[FND-07](#fnd-07).

**Implementation.** `StressStateReductionLaw<3|1>` in
`applications/ConstitutiveLawsApplication/custom_constitutive/wrappers/`, registered as `PlaneStressReduction2DLaw` and
`UniaxialReduction1DLaw`, with the 3D law in `"base_law"`. The names follow the other reductions instead of
`PlaneStressWrapperLaw`.

- Plane stress always solves for zz, yz and xz. Newton with a line search; the stress and the tangent are condensed, and the
  thickness strain is in `OUT_OF_PLANE_STRAIN`. It works with `TrussElement3D2N` and with the thickness-integrated shell laws.
- Checks (`tests/test_wrapper_laws.py`): elastic matrix to 1e-13; equal to the 3D driver with zero stress for plastic, damage and
  viscous laws; yield at `sigma_y`, `sigma_y / sqrt(3)` and `2 / sqrt(3) sigma_y`; within 0.2 % of the yield stress of the
  plane stress J2 law on a non-proportional path with 1000 steps; robustness suite; truss.
- Plastic bending of a cantilever plate: the layered shell is within 2 % of quadratic solids (1.2 % with finer meshes). Both
  have supports that allow the contraction of the section. With all the displacements of the solids fixed, their force is 5 %
  larger because of the triaxial stress in the support.
- No solution: error, or `LOCAL_INTEGRATION_FAILED` with `LOCAL_INTEGRATION_FAILURE_ALLOWED`. Tested with an incompressible
  material, which has a singular tangent, and not with a softening law.

Limits: the 3D law receives only the strain, without the deformation gradient, so it is for small strains. The robustness
suite and the material point driver now accept laws with one component.

<a id="fnd-10"></a>
### FND-10 · Logarithmic-strain wrapper for small-strain laws

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | M | 0 | [FND-07](#fnd-07) | none | [FND-05](#fnd-05), [CL-09](#cl-09), [EL-03](#el-03), [EL-04](#el-04), [EL-08](#el-08) |

**Why.** It turns any small-strain law into a finite-strain law with an exact symmetric tangent. That gives
large-strain versions of the laws in this document with no extra constitutive work.

**Origin.** Miehe, Apel and Lambrecht [Miehe 2002](#ref-miehe2002). In Code_Aster it is the option `GDEF_LOG` (tests
`ssnv112k`, `ssnv197e` to `g`, `ssnv231`).

**Kratos today.** Not available. CLA has Hencky-type laws tied to specific yield surfaces (see [FND-05](#fnd-05)).

**Formulation**

```text
C = F^T F = sum_a  l_a  M_a,    M_a = N_a (x) N_a            (spectral form)
E = 1/2 ln C = sum_a e_a M_a,   e_a = 1/2 ln l_a
(T, D_T) = small-strain law( E )                             T is work-conjugate to E
S   = T : P,          P = 2 dE/dC
D_S = P^T : D_T : P + T : L,   L = 4 d2E/dC dC
```

For distinct eigenvalues, with `d_a = 1/l_a` and `theta_ab = (e_a - e_b)/(l_a - l_b)`:

```text
P = sum_a d_a M_a (x) M_a  +  sum_a sum_(b != a) theta_ab G_ab
(G_ab)_ijkl = (M_a)_ik (M_b)_jl + (M_a)_il (M_b)_jk
```

The paper gives `L` and the limits for two or three equal eigenvalues (`theta_ab -> d_a / 2`). Use the limits when the
relative difference is below about 1e-6; check the transition numerically. In 2D the eigenvalues are closed form.

**Design.** `LogarithmicStrainWrapperLaw` in
`applications/ConstitutiveLawsApplication/custom_constitutive/finite_strains/`, holding a base law chosen in the
material file. It implements `CalculateMaterialResponsePK2` and derives Kirchhoff, Cauchy and PK1 from it.
`GetLawFeatures` declares `StrainMeasure_Deformation_Gradient` and `FINITE_STRAINS`. The base law receives `E` as its
strain vector with engineering shear, so convert the shear terms on the way in and out.

**Steps**

1. Kinematics (`E`, `P`, `L`) as a utility. *Check:* against differences for random `F`, for two equal eigenvalues,
   for three, and for a pair that differs by 1e-9.
2. Wrap linear elasticity. *Check:* uniaxial Kirchhoff stress `tau = E_young ln(lambda)`.
3. Wrap a plastic law. *Check:* the rotation test of [FND-05](#fnd-05) and a global quadratic rate with
   `TotalLagrangian` and `UpdatedLagrangian` elements.
4. Plane strain and axisymmetry through [FND-04](#fnd-04). *Check:* same as 3D with constrained faces.

**Validation**

- Uniaxial tension: true stress `sigma = tau / J` with `J = exp(tr E)`; closed form for linear hardening.
- Necking of a round bar: load-displacement curve and neck radius against published results.

**Risks.** Additive split in log space is an approximation for strongly rotating plastic flow and for large
anisotropic plastic strain. Say so in the documentation of the law. Crystal plasticity ([CL-11](#cl-11)) should be
multiplicative.

**Implementation.** Done in `applications/ConstitutiveLawsApplication/`. The kinematics (`E`, `P` and the geometric tangent) are in
`custom_utilities/logarithmic_strain_utilities.h`, and the law in `custom_constitutive/wrappers/logarithmic_strain_law.h`
over `wrapper_3d_law.h`, the common base of the laws that hold a 3D law. Registered names: `LogarithmicStrain3DLaw`,
`LogarithmicStrainPlaneStrain2DLaw` and `LogarithmicStrainAxisymmetric2DLaw`; the material file gives the small-strain law
as `"base_law"`. Equal eigenvalues are handled with divided differences, with a series for close values (relative
separation below 0.02) instead of a switch at 1e-6.

Results: derivatives checked against differences for different, equal and almost equal eigenvalues; elastic and plastic
uniaxial closed forms; same stresses with and without a rotation of 1.5 rad and quadratic convergence with
`TotalLagrangianElement3D8N` and `UpdatedLagrangianElement3D8N`; robustness suite. Necking bar: maximum load 79.30 kN,
between the Considere loads of the thin and thick ends, 79.15 and 79.46 kN. The neck radius was **not** compared with
published curves: the only axisymmetric finite-strain elements use full integration and lock after the localization
([EL-03](#el-03) and [EL-04](#el-04) give suitable elements).

Defects found and fixed in the axisymmetric finite-strain elements of StructuralMechanicsApplication: the geometric
stiffness had no hoop term and read outside the shape function gradients; `AxisymTotalLagrangian` used the hoop stretch of
the last step in a total deformation gradient, and the current radius with the undeformed area (5.7 % error in the force
of a bar with a stretch of 1.8); `AxisymUpdatedLagrangian` kept a 2x2 history and failed after the first step. Results of
models with these elements change. Tests: `tests/test_wrapper_laws.py`, `tests/test_axisymmetric_finite_strain_elements.py`,
`tests/cpp_tests/test_logarithmic_strain.cpp`, and a tangent test in StructuralMechanicsApplication.

<a id="fnd-11"></a>
### FND-11 · MGIS bridge (MFront behaviours) and general UMAT

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | L | 1 | [FND-07](#fnd-07) | [FND-10](#fnd-10) | none |

**Why.** MFront is a widely used way to write constitutive laws. Current code_aster has moved its Cam-Clay, Barcelona,
CSSM and several concrete laws there. A bridge lets Kratos users run compiled MFront libraries, and gives a second
implementation to compare ours with.

**Origin.** MFrontGenericInterfaceSupport (MGIS), a C++ library that loads behaviours at run time. Several finite
element codes use it. Code_Aster 18 pairs MGIS 3.0.1 with MFront 5.0.1 and accepts Green-Lagrange strain, cohesive
laws and laws with the gradient of an internal variable through this route. The general UMAT convention comes from
Abaqus.

**Kratos today.** `applications/GeoMechanicsApplication/custom_constitutive/small_strain_umat_law.h` calls UMAT
routines for small strain. It passes null pointers for temperature, predefined fields, coordinates, rotation
increment, suggested time step, element length and deformation gradient, so laws that need them fail.

**Formulation.** Only a change of notation is needed. MFront orders components `xx, yy, zz, xy, xz, yz` and scales
shear by `sqrt(2)`:

```text
eps_mfront(shear)  = gamma_kratos / sqrt(2)
sigma_kratos(shear) = sigma_mfront(shear) / sqrt(2)
D_kratos: normal-shear blocks divided by sqrt(2), shear-shear block divided by 2; swap yz and xz
```

**Design**

- CMake option `USE_MGIS` (default off) that finds an installed MGIS. No source is copied into Kratos.
- `MGISConstitutiveLaw` with library path, behaviour name and hypothesis in the material file. Parameters and external
  state variables are matched by name; temperature comes from `TEMPERATURE`.
- State is held per integration point through the MGIS data view. `Clone` and `Serializer` copy the raw arrays and
  store the library, behaviour and version names, which are checked on load.
- A general `UmatConstitutiveLaw` in CLA that supplies every UMAT argument and supports finite strain. Geo keeps its
  own law until this one is proven.

**Steps**

1. Load a behaviour and list its variables from Python. *Check:* names and sizes match what the MFront query tool
   prints.
2. Small-strain elasticity. *Check:* equals the Kratos law under a random strain, including shear.
3. Plasticity with tangent. *Check:* robustness suite of [FND-07](#fnd-07).
4. Finite strain (`F` in, PK1 or Cauchy out, tangent choice). *Check:* against [FND-10](#fnd-10) with the logarithmic
   option of MFront.
5. Full-argument UMAT law. *Check:* a small test routine records its arguments and the test compares them.
6. Continuous integration job with MGIS installed. *Check:* tests are skipped, not failed, without it.

**Validation.** The same law written in MFront and in Kratos ([CL-01](#cl-01) or [CL-02](#cl-02)) gives the same curve
on the loading paths of [FND-07](#fnd-07), to the local tolerance.

**Risks.** MGIS and TFEL versions must match (MGIS 3.2 goes with TFEL 5.2). Behaviour libraries run native code from
the user's machine; document that. MFront files written for Code_Aster are GPL: users may run them, Kratos must not
ship them.

**Implementation.** Done in CLA (`custom_constitutive/user_materials/`), except the job of continuous integration.

- `UserMaterialLaw` has what is common to the compiled laws: kinematics, stress measures, nodal fields, initial stress, history, restart and the failures with `LOCAL_INTEGRATION_FAILURE_ALLOWED`. A new interface only needs one function.
- `MGIS{3D,PlaneStrain2D,PlaneStress2D,Axisymmetric2D}Law`, with the CMake option `USE_MGIS` (off by default). Small strain and finite strain behaviours; in finite strain the library gives the second Piola-Kirchhoff stress and its derivative, so the tangent is exact. Properties and external variables are found by name. The restart checks the names and sizes of the variables, and warns if the version of TFEL is other.
- The parameters of MFront are global variables of the library. Two materials with the same behaviour and different parameters would change each other without notice, so now this is an error while both exist.
- `Umat{3D,PlaneStrain2D,PlaneStress2D,Axisymmetric2D}Law` give a value to all the arguments of the subroutine. In finite strain, the rotation increment is the one of Hughes and Winget, and the matrix of the Jaumann rate is changed to the one of the elements. This tangent is exact only for small steps, as the convention is.
- Checks with MGIS 3.2 and MFront 5.2: elasticity in the four assumptions, one back stress and isotropic hardening against [CL-01](#cl-01) (both converge to the same solution with first order, because the time integration is different), plasticity in logarithmic strain against [FND-10](#fnd-10) (same iterations and reactions in a mesh), thermal expansion, and the suite of [FND-07](#fnd-07). UMAT: recorded arguments, plasticity equal to the law of Kratos, rotation, and simple shear with the Jaumann rate (`mu sin(gamma)`). File `tests/test_user_material_laws.py`.
- Without MGIS, its 9 tests are skipped. With MGIS they need `mfront` in the path, or `KRATOS_MFRONT_TEST_LIBRARY`.
- Not done: the job of continuous integration, because the images of Kratos do not have MGIS. It needs the packages `mgis` and `mfront` of conda-forge, or to build both.
- Limits: the cohesive behaviours and the ones with other gradients are rejected. There is no initial state in finite strain, and no native plane stress in finite strain. NOEL of UMAT is the Id of the geometry, as the laws do not know the one of the element. The heat generation of UMAT (RPL) is not used.

<a id="fnd-12"></a>
### FND-12 · Reference-based convergence, event-driven steps, inexact Newton

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | Core, SMA | High | M | 1 | none | [FND-08](#fnd-08) | [NU-02](#nu-02) |

**Why.** Three weaknesses recur in nonlinear structural runs: residual tolerances whose meaning changes from step to
step because they are relative to the first residual, time steps that only react to divergence, and linear solves that
are far more accurate than needed.

**Origin.** Code_Aster users rely on `RESI_REFE_RELA` (it appears in 136 of its tests) and on an event-driven step
manager. The adaptive linear tolerance is due to Eisenstat and Walker [Eisenstat 1996](#ref-eisenstat1996).

**Kratos today.** Criteria in `kratos/solving_strategies/convergencecriterias/` are relative or absolute norms.
`applications/StructuralMechanicsApplication/python_scripts/step_controller.py` cuts steps geometrically.
`kratos/linear_solvers/linear_solver.h` has `SetTolerance`, which iterative solvers override.

**Formulation**

*Reference-based residual.* The user gives a reference stress (and moment, flux, and so on per variable). The
reference nodal force is what an element at that stress produces:

```text
F_e,i   = integral over element e of |grad N_i| dV * sigma_ref       (solids)
F_ref,i = min of F_e,i over the elements connected to node i
converged if  max_i |R_i| / F_ref,i <= tol
```

The minimum is the choice of code_aster (R5.03.01). A sum over the elements also works, but it gives a larger
reference and so a looser test for the same tolerance. The document must say which one is used. Bars, cables and
membranes give zero in some directions: use an estimate from the element size and thickness there. For coupled
problems a second criterion helps: the residual of each variable divided by the largest internal force of that same
variable.

*Events.* After each attempt evaluate a list: no convergence, local integration failure, a residual that stops falling
or exceeds a ceiling, an increment of a chosen variable above a limit, excessive penetration, loss of stability
([NU-07](#nu-07)). Each has an action: cut the step, continue, or stop. Two rules for the size:

```text
cut:     fit a line to log |R_k| over the last iterations and predict how many are missing;
         if that number is within the allowance, continue, else cut in proportion
growth:  dt_new = dt * min over active rules of c,   only after several easy steps in a row
         c = target / largest observed increment,    c = sqrt( N_ref / (N_it + 1) ),    c = fixed growth limit
```

*Inexact Newton.* The relative tolerance of the linear solver at iteration `k` is

```text
eta_k = g ( |R_k| / |R_(k-1)| )^2,   not below g eta_(k-1)^2 when that exceeds 0.1,   eta <= eta_max
```

with `g = 0.9` in [Eisenstat 1996](#ref-eisenstat1996). Code_Aster uses `g = 0.1`, starts at 0.9 and does not let
`eta` fall below 0.4 of its last value in one iteration; both are worth testing.

*Last resort.* A static problem that fails near a limit point can be run as damped slow dynamics (R5.05.05, U2.04.07).
The report must then give the ratio of kinetic and damping energy to strain energy.

**Design.** `ReferenceResidualCriteria` in the core, with settings `{"DISPLACEMENT": {"reference_stress": 1.0e6},
"ROTATION": {"reference_moment": 1.0e4}}`. An `event_step_controller.py` in SMA that reuses the interface of
`step_controller.py`. A setting `"adaptive_linear_tolerance"` in
`kratos/solving_strategies/strategies/residualbased_newton_raphson_strategy.h`; it needs only `SetTolerance`. Repeat
it in `kratos/future/solving_strategies/strategies/` if that branch is in use by then.

**Steps**

1. Criterion for solids. *Check:* on free thermal expansion, where the external force is zero, and on a step with a
   very small load increment, the accepted residual corresponds to the same stress error. Record what the present
   relative criterion accepts in both cases.
2. Rotations, pressures, multipliers. *Check:* scaling the units of the model does not change the iteration count.
3. Event controller with convergence, residual and increment events. *Check:* a softening bar completes with fewer
   total iterations than geometric cutting.
4. Local failure flag from [FND-08](#fnd-08). *Check:* a law that fails on purpose leads to a cut, not to an exit.
5. Adaptive tolerance. *Check:* same converged solution, fewer total Krylov iterations on a 3D plastic problem.

**Validation.** One problem solved in N-m and in N-mm must take the same steps and the same iterations. A plastic
plate with a hole solved with the old and new settings must give the same curve within the tolerance; report the cost
of each.

**Implementation.** In the core, `ReferenceResidualCriteria`
(`kratos/solving_strategies/convergencecriterias/reference_residual_criteria.h`) and `AdaptiveLinearTolerance`
(`kratos/solving_strategies/strategies/adaptive_linear_tolerance.h`), used by `ResidualBasedNewtonRaphsonStrategy`. In
SMA, `IterationMonitorCriteria` for the events of the iterations, `StepControlUtility`, and `EventStepController` in
`python_scripts/step_controller.py`, used by `structural_mechanics_load_stepping_analysis.py`. The settings of the solver
are `"reference_residual_settings"`, `"iteration_monitor_settings"` and `"adaptive_linear_tolerance_settings"`.

- The references are the minimum over the connected elements. They can be a stress, a moment, a flux, a source or a
  force. The thickness, the area of beams and the circumference of axisymmetric elements are included. The gradient of
  the shape function is used with its norm, so there are no directions with a zero reference.
- The residual of the slaves of a constraint is moved to the masters. `ResidualCriteria` ignores both of them, so the
  equilibrium of the masters is not checked there. That criterion was not changed.
- A criterion can now give its normalised error and ask the strategy to stop (`GetNormalizedError`, `IterationsMustStop`).
- Before a repeated step, the state is restored from memory (nodal values and positions) with the event controller. The
  copy of the whole model in a file, of the other controllers, is kept as `"state_storage" : "serializer"`. After loading
  that file, the builder kept the old degrees of freedom and the repeated steps were accepted without moving anything in
  one test, so now the list of degrees of freedom is made again.
- Free thermal expansion of 1 %, both tolerances 0.02: the relative criterion accepts a wrong stress of 76 MPa, and the
  reference one (50 MPa) 0.017 MPa. With a small increment of the load both errors are 0.03 MPa.
- N-m and N-mm: same iterations in a cantilever with large displacements. Shells and beams were checked with their
  references by hand.
- Softening bar with ten elements that can all be damaged: 1605 iterations with geometric cutting (factors 0.5 and 1.5),
  and less than 0.6 of that with the forecast and growth only after three easy steps, both on the exact curve. The old
  `geometric_step_controller` needs only about 200, but its first attempt is always the whole interval and it jumps to
  another equilibrium, with errors of up to 4 N in a force with a maximum of 27 N.
- Law that fails on purpose: two cuts and the run ends. Without the controller, there is an error.
- Plastic cantilever in 3D: 232 Krylov iterations instead of 608, but 15 Newton iterations instead of 7. It is only
  useful if the linear solver costs more than the assembly.
- Plastic plate with a hole, reference of 100 steps with 354 iterations: 20 equal steps need 89 iterations with an error
  of 0.008 %, and the new settings 70 iterations and 12 steps with an error of 0.016 %.
- Tests: `tests/test_solution_control.py` (SMA) and `tests/test_automatic_steps.py` (CLA).

Not done: the strategies of `kratos/future`, the criterion for MPI, the criterion based on the largest internal force of
each variable, excessive penetration as an event, the adaptive tolerance in the arc-length strategy, and the damped slow
dynamics as last resort (`energy_balance_process` already gives the energies for its report).

<a id="fnd-13"></a>
### FND-13 · `ModalBasis`: participation, effective mass, static modes

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | M | 0 | none | none | [DY-01](#dy-01), [DY-02](#dy-02), [DY-05](#dy-05), [DY-06](#dy-06), [DY-08](#dy-08), [DY-10](#dy-10), [DY-13](#dy-13), [DY-14](#dy-14), [DY-20](#dy-20) |

**Why.** Response spectra, modal transient analysis, substructuring and random vibration all start from the same data:
modes, participation factors, effective masses and static corrections. Kratos computes modes but nothing after them.

**Kratos today.** `EigensolverStrategy` stores `EIGENVALUE_VECTOR` and `EIGENVECTOR_MATRIX`. Eigenvalue solvers are in
LinSolvers. `rayleigh_damping_coefficients_utilities.h` fits Rayleigh coefficients. The strategy applies Dirichlet
conditions to the mass matrix, while effective masses need the mass matrix before that.

**Formulation.** For direction `r` (a rigid unit motion of the supports):

```text
m_i = phi_i^T M phi_i                      generalised mass
Gamma_i = phi_i^T M r / m_i                participation factor
M_eff,i = ( phi_i^T M r )^2 / m_i          effective mass;   sum over all modes = r^T M r over the free nodes
psi_r = K^-1 M r                           static response to a unit acceleration
psi_f = K^-1 f                             attachment mode for a unit force
M_res = M r - sum_i Gamma_i M phi_i        inertia not carried by the kept modes
```

The mass carried by fixed nodes never appears in the modes. Report it on its own, or the total never reaches 100 % on
coarse meshes. With supports that move independently, `r` is replaced by the static shape of each group of supports,
and the participation factors can be cross-checked from the modal reactions: `Gamma_i m_i w_i^2` equals the reaction
of mode `i` summed over the supports along the direction.

The number of eigenvalues below a shift equals the number of negative pivots in the `L D L^T` factorisation of `K -
shift M` (Sturm count), which shows whether the eigensolver missed modes.

**Design.** Python class `ModalBasis` backed by a C++ utility in
`applications/StructuralMechanicsApplication/custom_utilities/modal_basis_utility.{h,cpp}`. It holds modes,
frequencies, generalised quantities, static modes and the consistent mass matrix, can be saved to HDF5, and prints a
participation table. `modal_basis_process.py` exposes it in project files. `r` for rotations uses `omega x x`.

**Steps**

1. Keep an unmodified copy of the mass matrix. *Check:* `r^T M r` equals the mass from
   `total_structural_mass_process`.
2. Participation and effective mass. *Check:* the cantilever values below.
3. Static modes and the residual inertia vector. *Check:* with all modes kept, the residual is zero to 1e-8.
4. Sturm count. *Check:* finds a mode removed on purpose from the list. Use a factorisation that reports inertia
   reliably for indefinite matrices.
5. Save and load. *Check:* round trip, and a clear error if the mesh has changed.
6. Repeated eigenvalues. *Check:* the sum of effective masses over a repeated pair does not depend on the solver.
7. Participation from reactions, and groups of supports. *Check:* equal to step 2 for one rigid support.

**Validation.** Uniform Bernoulli cantilever, transverse direction: effective mass fractions 0.6131, 0.1883 and 0.0647
for the first three bending modes; frequencies `w_i = (beta_i L)^2 sqrt(EI / (rho A L^4))` with `beta L` = 1.8751,
4.6941, 7.8548. Code_Aster tests for a comparison: `sdld27a`, `sdlx201a`.

**Implementation.** `ModalBasisUtility` (C++), `modal_basis.py` and `modal_basis_process.py`. Differences with the design:

- The participation factors use the whole rigid vector, supports included. With a consistent mass matrix this is the only
  choice that agrees with the reactions of step 7. The sum of effective masses is then `v^T M_ff^-1 v` with `v = M r` on
  the free dofs, and the rest of the mass is reported as the mass of the supports.
- The modes are saved in a compressed numpy file instead of HDF5, so no other application is needed.
- The Sturm count and the default static solver use the skyline factorisation of the core. It is reliable for the
  inertia, but slow for large models; a faster solver can be given for the static modes.
- MPI is not supported.

<a id="fnd-14"></a>
### FND-14 · Absorbing boundary with the undrained wave speed

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | Geo | High | S | 0 | none | none | [DY-04](#dy-04) |

**Why.** The absorbing boundary of Geo sets its pressure-wave damper from the stiffness of the soil skeleton and the
density of the saturated mixture. In saturated soil under fast loading the water cannot escape, so the wave travels
much faster. The boundary then reflects most of the compression wave instead of absorbing it.

**Origin.** Lysmer and Kuhlemeyer [Lysmer 1969](#ref-lysmer1969) for the boundary. Version 18 of code_aster has a
saturated element, `D_PLAN_ABSO_HM` (R4.02.05).

**Kratos today.** `UPwLysmerAbsorbingCondition` in
`applications/GeoMechanicsApplication/custom_conditions/U_Pw_normal_lysmer_absorbing_condition.cpp` reads
`CONFINED_STIFFNESS` from the neighbour element (lines 317 to 318), builds the mixture density (lines 327 to 329) and
takes `vp = sqrt(Ec / rho)` (line 178). The two integration tests, `lysmer_boundary_column2d_quad` and
`lysmer_boundary_stiff_column2d_quad`, set the bulk modulus of the fluid to 2e-30, which removes the effect of the
water. So the present tests cannot show the problem.

**Formulation.** With `b` the Biot coefficient and `Q` the Biot modulus:

```text
1/Q = n/K_f + (b - n)/K_s
undrained wave speed   vp_u = sqrt( (lam + 2 mu + b^2 Q) / rho ),     vs = sqrt( mu / rho ),     rho: mixture
damper on the total traction:   t = - ( rho vp_u n n + rho vs (I - n n) ) . du/dt
spring part:                    ( lam + 2 mu + b^2 Q ) / L  normal,   mu / L  tangential
reflection of a normal wave with the drained damper:   R = (vp_u - vp_d) / (vp_u + vp_d)
drainage frequency              f_dr = vp_u^2 / ( 2 pi kap Q ),    kap = permeability / viscosity
```

The undrained speed holds for `f` well below `f_dr`: the wave is long compared with the distance water can move in a
period. That is the case for most soils in the seismic range. Only near permeabilities of 0.1 m/s does the drained
speed start to be relevant. The shear part does not change. The water boundary stays at zero flux.

**Design.** A switch on the condition, `"undrained_boundary_stiffness"`, on by default once the test confirms the
defect. The term `b^2 Q` is available from the element properties that build the compressibility matrix. For partly
saturated elements, multiply it by zero when air is present: a few percent of air removes most of the stiffness of the
water.

**Steps**

1. Pulse test in a saturated column with a real fluid bulk modulus and low permeability. *Check:* measure the
   reflected share. With the values below, expect about 73 % if the reading of the code is right. **If the pulse is
   absorbed, close this item and correct [section 4](#defects).**
2. Undrained modulus in the damper. *Check:* reflected share below 2 % at normal incidence.
3. The same modulus in the spring part. *Check:* static settlement of the column unchanged with and without water
   flow.
4. Dry and drained cases. *Check:* the two present tests give the same results as before.
5. Warning when the main frequency of the load is above a tenth of `f_dr`. *Check:* on a coarse gravel example.

**Validation.** Soil with `E` = 117 MPa, `nu` = 0.3, porosity 0.35, `b` = 1, `rho` = 2000 kg/m3 and `K_f` = 2.22 GPa:
`vp_d` = 281 m/s, `vp_u` = 1804 m/s, so `R` = 0.73. [DY-04](#dy-04) extends the boundary to incident waves; the
pressure carried by the incident wave must then be part of the total traction.

**Risks.** Found by reading only. The solver may be used with undrained material parameters (total-stress analysis);
there the present formula is right, and the switch must not add the water twice.

**Implementation.** Confirmed by a test: with the skeleton velocity the pulse of step 1 is reflected 73.8 % (theory 73 %), and with the undrained
one 0.15 %. Both are in `tests/absorbing_boundary.py` (`lysmer_boundary_saturated_column2d_quad`).

- `UPwLysmerAbsorbingCondition` adds `b^2 Q` to the modulus of the damper when the soil is saturated and
  `GEO_DRAINAGE_TYPE` is `FULLY_COUPLED`. With the other types the water is not coupled or is already in the law, so it is
  not added twice. The switch is `"undrained_wave_velocity"` (default `true`) of `SetAbsorbingBoundaryParametersProcess`.
- Different from step 3: the spring keeps the stiffness of the skeleton. The spring is for the static long-term
  displacement, when the water has drained; with `b^2 Q` in it the settlement would depend on the water.
- `"main_frequency"` (optional) gives the warning of step 5; the frequency is `b^2 / (2 pi rho kap)`, without the skeleton
  stiffness. C++ tests cover the damper, the spring, partial saturation, each drainage type and the warning.
- The existing column and condition cases give the same results. All the C++ and nightly Python tests of Geo pass.

Changes of results: models with a saturated, coupled soil next to this boundary. `false` gives the old ones.

<a id="track-cl"></a>
## 7.2 Constitutive laws (CL)

All laws in this track are written in 3D, use the integrator of [FND-08](#fnd-08), and get plane strain and
axisymmetry from [FND-04](#fnd-04), plane stress and 1D from [FND-09](#fnd-09) and finite strain from
[FND-10](#fnd-10). They live in `applications/ConstitutiveLawsApplication/custom_constitutive/`. *Validation* always
includes the robustness suite of [FND-07](#fnd-07), which is not repeated below.

<a id="cl-01"></a>
### CL-01 · Chaboche family (multi back-stress, viscosity, memory)

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | M | 1 | [FND-03](#fnd-03), [FND-07](#fnd-07), [FND-08](#fnd-08) | [FND-09](#fnd-09) | [CL-10](#cl-10) |

**Why.** It is the reference model for metals under cyclic load: ratcheting, mean-stress relaxation and hold-time
effects. Kratos has one back stress and hardens through dissipated energy, which cannot be fitted to a usual Chaboche
data set.

**Origin.** [Chaboche 2008](#ref-chaboche2008), [Lemaitre & Chaboche 1990](#ref-lemaitrechaboche1990). Code_Aster:
`VMIS_CIN1_CHAB`, `VMIS_CIN2_CHAB`, `VISC_CIN1_CHAB`, `VISC_CIN2_CHAB`, `VMIS_CIN2_MEMO`, `VISCOCHAB`.

**Kratos today.** `GenericSmallStrainKinematicPlasticity` with linear, Armstrong-Frederick and Araujo-Voyiadjis
hardening, one back stress, no rate effect. Its isotropic curves are functions of dissipated energy or a table of
points (`CurveDefinedByPoints`), not a sum of exponentials of `p`. `PlasticityIsotropicKinematicJ2Law` combines
isotropic and linear kinematic hardening in 3D.

**Formulation**

```text
sigma = C : (eps - eps_th - eps_p)
f = J(s - X) - R(p),            X = sum_i X_i
X_i = 2/3 C_i(p) a_i,           d a_i = d eps_p - g_i(p) a_i dp
R(p) = R_inf + (R_0 - R_inf) exp(-b p)
C_i(p) = C_i ( 1 + (k-1) exp(-w p) ),    g_i(p) = g_i ( a_inf + (1 - a_inf) exp(-b p) )
rate-independent: f <= 0;       viscoplastic: dp/dt = < f / K >^N
```

*Local problem.* With constant `C_i` and `g_i` and backward Euler it reduces to one equation. Let `theta_i = 1 / (1 +
g_i dp)`:

```text
Z(dp) = s_trial - sum_i theta_i X_i,n
g(dp) = J(Z) - ( 3 mu + sum_i theta_i C_i ) dp - R(p_n + dp) - K (dp/dt)^(1/N) = 0
direction n = 3/2 Z / J(Z),   d eps_p = dp n
```

Variable coefficients are evaluated at `p_n + dp`. `K = 0` gives the rate-independent law, so one implementation
covers both.

*Extensions, in this order:* strain-range memory (a surface in plastic strain space whose size `q` drives `R_inf(q) =
Q_M + (Q_0 - Q_M) exp(-2 MU q)`); non-proportional effect on the back stress (`DELTA1`, `DELTA2`); static recovery a
term `- (X_i / tau_i) (J(X_i)/ M_i)^(m_i - 1)` added to `dX_i/dt` for high temperature; an isotropic curve with one
linear term, two exponentials and a power law, plus a Lüders plateau, as in the version 18 law `VMIS_ISOT_NL`; and a
hardening restoration factor that depends on temperature, for repeated heating.

*Memory surface.* In `VISCOCHAB` (R5.03.12) the share of normality in the memory rule is a parameter `eta`: `eta =
1/2` keeps the largest strain range for ever, smaller values forget it progressively. Keep `eta` as an input.

**Design.** `ChabocheViscoplasticity3D`, with any number of back stresses. New variables: `CHABOCHE_C`,
`CHABOCHE_GAMMA` (vectors of equal length), `YIELD_STRESS_INFINITY`, `ISOTROPIC_HARDENING_EXPONENT`, `NORTON_K`,
`NORTON_N`. Every parameter can be a function of temperature through the existing `Accessor` and `Table` mechanism.
History: `eps_p` (6), `p`, `X_i` (6 each), and memory data if active.

**Steps**

1. Rate-independent law with `n` back stresses. *Check:* the two values in *Validation*.
2. Consistent tangent of the one-equation form. *Check:* equal to the full-system tangent of [FND-08](#fnd-08) to
   1e-10.
3. Viscosity. *Check:* `K -> 0` recovers step 1; relaxation at fixed strain matches a fine reference.
4. Temperature-dependent parameters. *Check:* no spurious plastic strain when only `C_i(T)` changes at zero load.
   Store `a_i`, not `X_i`, for this reason.
5. Memory effect. *Check:* a block with large strain range raises the stress amplitude of a later small block.
6. Non-proportional terms and static recovery. *Check:* they switch off exactly with zero parameters.
7. Plane stress, 1D and logarithmic strain through the wrappers.

**Validation.** With `sigma_y = 100`, `Q = R_inf - R_0 = 50`, `b = 10`, one back stress `C = 20000`, `g = 100` (MPa):

- Monotonic uniaxial: `sigma = sigma_y + Q (1 - e^(-b p)) + (C/g)(1 - e^(-g p))` = 231.18 MPa at `p` = 1 %.
- Stabilised cycle: amplitude `sigma_y + Q + (C/g) tanh(g d_eps_p / 2)` = 242.42 MPa for a plastic strain amplitude of
  0.5 %.
- Ratcheting with a mean stress: constant strain per cycle with one nonlinear back stress; near arrest if one `g_i` is
  zero.
- Code_Aster tests (R5.03.04, R5.03.12): `hsnv124a`, `hsnv125c` to `g`, `ssna107b`, `ssnd105b`, `ssnd115a` (304L
  steel), `ssnv118a`.

**Risks.** Two conventions exist for `C` (with or without the factor 2/3). State the convention in the documentation
and give the uniaxial formula above.

**Implementation.** `SmallStrainImplicitChaboche{3D,PlaneStrain2D,Axisymmetric2D}Law` and `UniaxialChabocheLaw` in
`applications/ConstitutiveLawsApplication`. Both use `custom_constitutive/small_strains/implicit/models/chaboche_equations.h`,
which documents the equations, the parameters and the convention of `C` (with the factor 2/3).

- There are up to five back stresses. The recovery is applied first with its exact solution, and the equations of the back
  stresses and the isotropic hardening are integrated with exponentials and a constant direction of flow. So `dp` is the
  only unknown with all the options, including the non-proportional term, and it is found with a Newton method inside an
  interval. There are no substeps and no local failures in the tests. This replaces the backward Euler rule of the
  formulation above: with proportional loads and constant coefficients there is no error.
- Models that solve their own equations now use `custom_utilities/model_integrator.h` in `SmallStrainImplicitLaw`. A
  response with the tangent takes 2.4 microseconds with three back stresses, and 1.0 with isotropic hardening.
- `C_i` and `g_i` depend on the temperature with `CHABOCHE_TEMPERATURE_TABLE`; the scalar parameters, with accessors.
- The values of the memory surface use `CHABOCHE_MEMORY_ETA`. For `eta = 1/2` its radius is half of the largest range.
- The restoration of the hardening is a rate (`HARDENING_RESTORATION_RATE`, an inverse of time), so that the result does
  not depend on the number of steps. The recovery of the isotropic hardening alone is not included.
- Checks (`tests/test_chaboche_laws.py`, `ChabocheModelReducedEquations`): 231.18 MPa and 242.42 MPa; ratcheting with the
  closed form of one back stress, to 1e-6; stresses and tangent equal to the ones of a full system of 14 equations to
  1e-10; viscosity, with its limits and the relaxation; no strain when only the temperature changes; memory, recovery and
  non-proportional loads; robustness suite with seven sets of parameters; plane stress and uniaxial wrappers.
- After a reversal the error is of first order, but with large steps the measured order is smaller (0.45 with increments
  of strain of 0.04 %).
- Not done: a test with the logarithmic strain wrapper, and the comparison with the tests of Code_Aster, whose data are in
  a repository with another license.

<a id="cl-02"></a>
### CL-02 · Norton and Lemaitre creep

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | S | 1 | [FND-07](#fnd-07), [FND-08](#fnd-08) | none | [CL-03](#cl-03), [CL-18](#cl-18), [NU-05](#nu-05) |

**Why.** Creep and relaxation of metals at high temperature, bolts and pressure equipment. It is also the base of
[CL-03](#cl-03), [CL-18](#cl-18) and [NU-05](#nu-05).

**Origin.** [Lemaitre & Chaboche 1990](#ref-lemaitrechaboche1990). Code_Aster: `NORTON`, `LEMAITRE`, `LEMA_SEUIL`
(R5.03.08); newer versions add `VISC_MAXWELL`, a linear deviatoric dashpot, and `VISC_MAXWELL_MT` with hydrostatic
flow as well.

**Kratos today.** No Norton or strain-hardening creep. `viscoplasticity/` in CLA has a generic Perzyna-type law with a
yield surface, and `viscous/` has linear Maxwell and Kelvin models.

**Formulation**

```text
d eps_v/dt = 3/2 (dp/dt) s / J(s)
Norton:     dp/dt = ( J(s) / K )^n
Lemaitre:   dp/dt = ( J(s) / (K p^(1/m)) )^n          strain hardening; 1/m = 0 gives Norton
local equation:  J(s_trial) - 3 mu dp - K (dp/dt)^(1/n) (p_n + dp)^(1/m) = 0
```

The equation is monotonic in `dp`, so a bracketed Newton always converges. Solve it for `dp` when `J` is large and for
stress when `dp` is close to zero, because the exponents make the slope infinite there.

**Design.** `LemaitreCreep3D` with `CREEP_K`, `CREEP_N`, `CREEP_M_INVERSE`, each allowed to depend on temperature.

**Steps**

1. Local solver with both forms. *Check:* `n` from 1 to 15 over 12 decades of `dt`.
2. Law and tangent. *Check:* quadratic global convergence.
3. A step size rule: creep strain increment below a fraction of the elastic strain, using [FND-12](#fnd-12) if ready.
   *Check:* relaxation test with automatic steps stays within 1 %.
4. Time integration by the generalised midpoint rule as an option. *Check:* second order.

**Validation.** `K = 500`, `n = 5`, `E = 150000` (MPa, s):

- Creep at 100 MPa: rate 3.2e-4 per second.
- Relaxation from 200 MPa: `sigma^(1-n) = sigma_0^(1-n) + (n-1) E t / K^n`, so 26.862 MPa after 100 s.
- Thick sphere and cylinder under pressure in steady creep: closed forms in [Lemaitre & Chaboche
  1990](#ref-lemaitrechaboche1990).
- Code_Aster tests: `ssna104a`, `ssnp05a`, `szlz109a`.

**Implementation.** `SmallStrainImplicitLemaitreCreep{3D,PlaneStrain2D,Axisymmetric2D}Law` in
`applications/ConstitutiveLawsApplication`, with the model in
`custom_constitutive/small_strains/implicit/models/lemaitre_creep_model.h`. The parameters are `CREEP_K`, `CREEP_N`,
`CREEP_M_INVERSE` and `CREEP_THETA`, and each can come from a temperature table with an accessor.

- The increment of `p` is found with a Newton iteration on its logarithm inside an interval, so one unknown covers both
  forms of the local equation. The result is the initial guess of the general integrator, which then gives the tangent.
- Models with von Mises flow now share `von_mises_flow_model.h`. A model can give the integrator an initial guess and a
  factor for the rounding errors: when the stress has almost disappeared its direction is known with few digits.
- Checks (`tests/test_creep_laws.py`, `LemaitreCreepLocalSolver`): `n` from 1 to 15 over 12 decades of `dt` without
  substeps; rate 3.2e-4; relaxation to 26.862 MPa, with first order for backward Euler and second order for the midpoint
  rule; steady creep of a thick cylinder, with an error of 1.3, 0.3 and 0.08 % in three meshes; robustness suite.
- The thick sphere was not computed. The cylinder needs the `SmallDisplacementBbar` element, because the steady flow is
  incompressible.

- Step 3 uses the controller of [FND-12](#fnd-12) with the variable `INELASTIC_STRAIN_RATIO`, the increment of the
  inelastic strain divided by the elastic deviatoric strain. With a target of 0.018 the relaxation stays within 1 % of the
  exact solution at any time in less than 250 steps (`tests/test_automatic_steps.py`); steps of one size would need more
  than 100000 for the same first step. The error is proportional to the target.

<a id="cl-03"></a>
### CL-03 · Creep damage (Kachanov-Rabotnov, Hayhurst)

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | Medium | M | 2 | [CL-02](#cl-02) | none | none |

**Why.** Remaining life of components in the creep range, including tertiary creep and rupture.

**Origin.** Kachanov and Rabotnov; Hayhurst and co-workers [Hayhurst 1972](#ref-hayhurst1972), [Kowalewski
1994](#ref-kowalewski1994). Code_Aster: `VENDOCHAB`, `VISC_ENDO_LEMA`, `HAYHURST` (R5.03.13, R5.03.15).

**Formulation**

```text
Kachanov-Rabotnov:   dp/dt = ( J(s) / ((1-D) K) )^n
                     dD/dt = ( chi / A )^r (1-D)^(-k)
                     chi = alpha sigma_1 + beta tr(sigma) + (1 - alpha - beta) J(s)
Hayhurst (sinh):     dp/dt = eps_0 sinh( J(s) (1-H) / ( K (1-Phi)(1-w) ) )
                     dH/dt = (h / J(s)) dp/dt (1 - H/H*)
                     dPhi/dt = (k_c / 3)(1-Phi)^4
                     dw/dt = A_0 dp/dt ( sigma_1 / J(s) )^nu
```

`sigma_1` is the largest principal stress, `H` primary hardening, `Phi` precipitate coarsening and `w` cavitation.
Damage localises, so results depend on the mesh once cracks form; state it and use [FR-06](#fr-06) later.

**Design.** `KachanovCreepDamage3D` and `HayhurstCreepDamage3D` on the shared integrator, unknowns `(d_eps_e, dp, D or
w)`. Cap `D` at 0.99 and remove failed elements with the existing process `element_deactivation_process.py`, which
acts on a chosen variable and threshold.

**Steps**

1. Kachanov law. *Check:* rupture time below.
2. Multiaxial criterion. *Check:* pure `sigma_1` and pure `J` controlled cases.
3. Hayhurst law. *Check:* the four variables against a separate ODE integration at one point.
4. Step control on `dD`. *Check:* rupture time converges with the limit on `dD`.

**Validation.** Uniaxial constant stress: `t_r = 1 / ( (k+1) (sigma/A)^r )` = 520.83 s for `A = 1000`, `r = k = 5`,
`sigma = 200`. Code_Aster tests: `ssnv126c`, `ssnv183a`, `ssnv225b`.

**Implementation.** `KachanovCreepDamageModel` and `HayhurstCreepDamageModel` in `creep_damage_models.h` (CLA), registered as `SmallStrainImplicitKachanovCreepDamage{3D,Axisymmetric2D,PlaneStrain2D}Law` and
`SmallStrainImplicitHayhurstCreepDamage{...}Law`. Tests: `test_creep_damage_laws.py`. What was learned:

- In the law of Kachanov the creep only depends on the effective stress, so it is the one of CL-02. The equation of the damage then has an exact solution in the step, and there is no local problem with two unknowns. In the
  law of Hayhurst all the variables are functions of the increment of `p`, so there is one equation, which always has one solution.
- `J` and `sigma_1` are the ones of the real stress, which is `(1 - D) C : eps_e`. The creep includes the hardening `p^(1/m)` of CL-02.
- With a constant load the backward Euler rule breaks before the exact time, because a step that is too large near the rupture has no equilibrium. The midpoint rule (`CREEP_THETA = 0.5`) has much less error.
- New output `DAMAGE_INCREMENT` of all the implicit laws with damage, for the limits of `event_step_controller`. With a limit of 0.005 there are 73 steps until 90 % of the life, and the error of the rupture time is 1.4 %.
- Not done: the dependence of `k` on the stress and the threshold of `VENDOCHAB`, and the comparison with the tests `ssnv126c`, `ssnv183a` and `ssnv225b`.

<a id="cl-04"></a>
### CL-04 · Cyclic uniaxial steel and concrete laws

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | S | 1 | [FND-07](#fnd-07) | none | [EL-01](#el-01), [EL-05](#el-05) |

**Why.** Fibre sections ([EL-01](#el-01)) and reinforcement ([EL-05](#el-05)) need cheap uniaxial cyclic laws. Kratos
trusses have only linear isotropic hardening, and Geo has a truss law with a tabulated backbone curve.

**Origin.** Steel: Menegotto and Pinto [Menegotto & Pinto 1973](#ref-menegottopinto1973), with the isotropic shift of
Filippou, Popov and Bertero [Filippou 1983](#ref-filippou1983). Concrete: Kent-Park or Mander envelope. Code_Aster:
uniaxial steel laws of R5.03.09, including `VMIS_CINE_GC` and a law for corroded bars; `PINTO_MENEGOTTO` was removed
in recent versions.

**Formulation**

*Steel.* Between two reversals, with asymptotes meeting at `(eps_0, sig_0)` and the last reversal at `(eps_r, sig_r)`:

```text
e* = (eps - eps_r)/(eps_0 - eps_r),   s* = (sig - sig_r)/(sig_0 - sig_r)
s* = b e* + (1-b) e* / (1 + |e*|^R)^(1/R),     R = R_0 - A_1 xi / (A_2 + xi)
xi = |eps_max - eps_0| / eps_y                  plastic excursion of the previous half cycle
```

The tangent is explicit. Corrosion is a loss of section plus a lower ultimate strain, both functions of one corrosion
ratio, so it needs no new law. Bar buckling can be added as a softening compressive asymptote that depends on the
slenderness of the bar.

*Concrete.* Compression envelope `sig = fc (2 e/e_c - (e/e_c)^2)` up to `e_c`, linear softening to a residual,
straight unloading to a plastic strain that depends on the largest strain, and linear tension with exponential
softening. Softening slopes are scaled by a length (fibre or bar element length) to keep the energy per crack
constant.

**Design.** `UniaxialMenegottoPinto`, `UniaxialKentParkConcrete`, `UniaxialChaboche` (1D form of [CL-01](#cl-01)), all
with strain size 1, like `applications/StructuralMechanicsApplication/custom_constitutive/truss_constitutive_law.h`,
so trusses use them directly.

**Steps**

1. Steel law and tests on a truss element. *Check:* monotonic curve and the value below.
2. Reversals, including partial ones. *Check:* small unload-reload loops do not overshoot the previous branch by more
   than the known amount; document it.
3. Isotropic shift and buckling. *Check:* each can be switched off.
4. Concrete law. *Check:* envelope, stiffness on reload, crack closure at zero strain.
5. Energy regularisation. *Check:* bar with 1, 5 and 20 elements dissipates the same energy.

**Validation.** `s*(2) = 1.0100` for `b = 0.01`, `R = 20`. Compare a symmetric strain history with the published
curves of [Filippou 1983](#ref-filippou1983). Code_Aster tests: `ssnl112c`, `ssnl112e`, `ssnl112k`.

**Implementation.** `UniaxialMenegottoPintoLaw` and `UniaxialKentParkConcreteLaw` in
`applications/ConstitutiveLawsApplication/custom_constitutive/small_strains/uniaxial/`. `UniaxialLaw<TModel>` makes a law with
strain size 1 from a model with a few functions; the truss elements use it directly.

- Steel: isotropic shift of the asymptotes, rupture at `ULTIMATE_STRAIN`, and buckling with the average envelope of Dhakal and
  Maekawa (2002) as a function of `BAR_SLENDERNESS`; each is off by default. Corrosion is the remaining area plus a lower
  ultimate strain, both given by the user.
- Concrete: Kent-Park envelope, plastic strain of Karsan and Jirsa, straight unloading never stiffer than the initial
  modulus, cracks that close at the plastic strain. Softening from fracture energies and the element length, or from
  `CRUSHING_STRAIN`.
- Checks (`tests/test_uniaxial_laws.py`): `s*(2) = 1.0100`; stable and symmetric loop; envelope and reloading stiffness;
  bars of 1, 5 and 20 elements dissipate the same energy in tension and compression, within 1 %.
- Partial unloading: the new branch starts again with the full stiffness, so it goes above the original one. In the test
  (unloading of a quarter of the yield strain at half a cycle) it is between 10 and 100 MPa for a yield stress of 400 MPa.

Not done: comparison with the digitised curves of Filippou 1983, which are not available here. The uniaxial Chaboche law comes
with [CL-01](#cl-01). Learned: the bar elements read `VOLUME_ACCELERATION` without checking that the model part has it, and then use
other data as the body force.

<a id="cl-05"></a>
### CL-05 · Mazars and mu damage for concrete

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | S | 1 | [FND-07](#fnd-07), [FND-04](#fnd-04) | [FR-06](#fr-06) | none |

**Why.** A widely used damage model for concrete, robust and cheap. The newer `mu` version handles crack closure and
cyclic loading.

**Origin.** [Mazars 1986](#ref-mazars1986), [Mazars 2015](#ref-mazars2015). Code_Aster: `MAZARS` (R7.01.08) and
`MAZARS_UNIL` (R7.01.51). The second is the unilateral `mu` model in 3D, plane stress and 1D, not only a uniaxial
version of the first.

**Kratos today.** CLA has generic isotropic damage with a choice of yield surfaces, `d+/d-` laws and masonry laws, but
not this model. Poro and Dam have a Simo-Ju damage law.

**Formulation**

```text
sigma = (1 - D) C : eps

Mazars:   eps_eq = sqrt( sum <eps_i>^2 )                      eps_i principal strains
          D_x = 1 - (1 - A_x) eps_d0 / Y - A_x exp( -B_x (Y - eps_d0) ),   x = t or c,  Y = max over time of eps_eq
          D = a_t^beta D_t + a_c^beta D_c                    a_t, a_c from the signs of the stresses

mu model: Y_t = max[ I/(2(1-2nu)) + sqrt(J)/(2(1+nu)) ],   Y_c = max[ I/(5(1-2nu)) + 6 sqrt(J)/(5(1+nu)) ]
          I = tr eps,   J = 1/2 [ (e1-e2)^2 + (e2-e3)^2 + (e3-e1)^2 ]
          r = sum <sig_i> / sum |sig_i|  (effective stress),   Y = r Y_t + (1-r) Y_c
          Y_0 = r e_0t + (1-r) e_0c                             e_0t, e_0c: thresholds in tension, compression
          D = 1 - (1-A) Y_0 / Y - A exp( -B (Y - Y_0) )
          A = A_t [ 2 r^2 (1-2k) - r (1-4k) ] + A_c ( 2 r^2 - 3 r + 1 )
          B = q B_t + (1-q) B_c,   q = r^(r^2 - 2r + 2)         k: residual shear strength, about 0.7
```

`r = 1` gives `(A_t, B_t)` and `r = 0` gives `(A_c, B_c)`; in pure shear `r = 1/2` and `A = k A_t`. `Y_t` and `Y_c`
are both history maxima, so damage made in tension is not active in compression.

In uniaxial tension `Y_t` equals the strain, and in uniaxial compression `Y_c` equals its absolute value, which is a
quick check of the invariants. Softening is regularised by making `B` depend on the element length and fracture
energy.

**Design.** `MazarsDamage3D` and `MuDamage3D`. The equivalent strain is a separate function so the gradient model of
[FR-06](#fr-06) can replace it with a nodal field.

**Steps**

1. Mazars law, secant and consistent tangents. *Check:* value below and Newton convergence before the peak.
2. Energy regularisation with the characteristic length. *Check:* one-element dissipation equals `Gf * area` for three
   sizes.
3. `mu` law. *Check:* tension, then compression recovers stiffness; then tension follows the damaged branch.
4. 1D version for fibres. *Check:* equals the 3D law under uniaxial stress.
5. Plane stress and plane strain through the wrappers.

**Validation.** Uniaxial tension: `sigma = E [ eps_d0 (1 - A_t) + A_t eps exp( -B_t (eps - eps_d0) ) ]`. Notched
three-point bending with published data [Mazars 2015](#ref-mazars2015). Code_Aster tests: `ssnp113a`, `ssnp113b`,
`ssnl119a`, `ssnl120b`; `ssnp161c` and `ssnp161d` compare with the biaxial envelope measured by Kupfer.

**Risks.** Total secant models do not produce permanent strain. For that use [CL-06](#cl-06).

**Implementation.** `SmallStrainMazarsDamage{3D,PlaneStrain2D,Axisymmetric2D}Law`, `SmallStrainMuDamage{...}Law`,
`UniaxialMazarsDamageLaw` and `UniaxialMuDamageLaw` in `applications/ConstitutiveLawsApplication`. Plane stress uses
`PlaneStressReduction2DLaw`.

- New general class `SmallStrainExplicitLaw<TModel>` (`custom_constitutive/small_strains/explicit/`) for models whose stress is an
  explicit function of the strain and the history. The tangent comes from dual numbers; the secant one is optional. It shares
  `SmallStrainModelLaw` with `SmallStrainImplicitLaw`. The 1D versions use the same model with the lateral strain of uniaxial stress.
- The equivalent strains are separate functions, for [FR-06](#fr-06).
- Regularisation: `MAZARS_B_*` from the fracture energy and the element size (cubic root of the volume without deformation, or
  `REGULARIZATION_LENGTH`). With `A` other than 1 the constant residual stress is not in the energy.
- Checks (`tests/test_concrete_damage_laws.py`): uniaxial curves; energy within 0.5 % for three sizes in tension and compression;
  recovery of the stiffness in compression and damaged branch in tension (`mu`); residual shear strength; 1D equal to 3D;
  Newton in a cantilever with damage; robustness suite.
- Biaxial strength of the `mu` model with the test parameters: 1.25 times the uniaxial one with equal stresses, and 1.35 with a ratio of 1/2.

Not done: the notched beam and the Kupfer envelope, because the published data are not available here. Limits: in the Mazars model
the parameters must satisfy `A_c B_c eps_d0 > A_c - 1`, or the first damage would be negative (it is kept at zero); in both models the
tangent is not continuous when a principal stress is zero, which is always the case in plane stress.

<a id="cl-06"></a>
### CL-06 · Lee-Fenves plastic damage

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | M | 2 | [FND-04](#fnd-04), [FND-08](#fnd-08), [FND-09](#fnd-09) | [FND-12](#fnd-12), [CL-21](#cl-21) | none |

**Why.** Concrete with permanent strain, stiffness loss in tension and compression, and stiffness recovery. It is the
basis of the plastic damage law in Abaqus, so users have parameter sets for it.

**Origin.** [Lee & Fenves 1998](#ref-leefenves1998), [Lubliner 1989](#ref-lubliner1989). Related: [Grassl & Jirasek
2006](#ref-grassljirasek2006), better in confined compression but with one damage variable. Code_Aster:
`BETON_DOUBLE_DP` (R7.01.03). Its newer damage laws `ENDO_LOCA_EXP` and `ENDO_LOCA_TC` are local laws without
permanent strain; see [CL-19](#cl-19).

**Kratos today.** `plastic_damage/` in CLA couples a generic plasticity with a generic damage in one law, and `d+/d-`
laws have no plasticity. Neither reproduces the two-hardening-variable structure of this model.

**Formulation**

```text
sigma = (1 - D) sb,   sb = C : (eps - eps_p)                                 sb: effective stress
F = 1/(1-a) [ sqrt(3 J2) + a I1 + beta <sb_max> - gamma <-sb_max> ] - c_c(k_c) <= 0
a = (fb/fc - 1)/(2 fb/fc - 1) = 0.1212 for fb/fc = 1.16
beta = (1-a) c_c/c_t - (1+a)
flow: non-associated, G = sqrt( (e f_t tan psi)^2 + 3 J2 ) + (I1/3) tan psi
d k_t = r(sb) f_t(k_t) d_eps_p_max / g_t,    d k_c = (1 - r) f_c(k_c) (-d_eps_p_min) / g_c
D = 1 - (1 - D_c)(1 - s D_t),   s = s_0 + (1 - s_0) r(sb),   r = sum <sb_i> / sum |sb_i|
g_t = G_t / l_c,  g_c = G_c / l_c                                          l_c: characteristic length
```

Uniaxial curves are `sigma = f_0 [ (1+q) exp(-b eps_p) - q exp(-2 b eps_p) ]`, or tables.

Because the flow potential is isotropic, principal directions of the effective stress are known from the trial state.
The return mapping is then a system in the three principal values and the two hardening variables. Viscous
regularisation (Duvaut-Lions on `eps_p` and `D`) helps convergence; it must be reported as an extra energy.

**Design.** `PlasticDamageConcrete3D`. Parameters use names already in Kratos where possible (`FRACTURE_ENERGY`,
`FRACTURE_ENERGY_COMPRESSION`, `YIELD_STRESS_TENSION`, `YIELD_STRESS_COMPRESSION`), plus
`BIAXIAL_COMPRESSION_MULTIPLIER`, `DILATANCY_ANGLE` and `STIFFNESS_RECOVERY_FACTOR`. Check each existing variable's
meaning before reuse.

**Steps**

1. Effective-stress plasticity without damage. *Check:* uniaxial and biaxial strengths; biaxial/uniaxial = 1.16.
2. Damage and recovery. *Check:* cyclic tension-compression curve.
3. Consistent tangent, including the coupling through the principal frame. *Check:* numerical derivative.
4. Energy regularisation. *Check:* dissipation independent of the element size, in tension and compression.
5. Plane stress through [FND-09](#fnd-09). *Check:* biaxial failure envelope.
6. Structural test: the notched beam under mixed mode or the Koyna dam under earthquake.

**Validation.** Points of the biaxial envelope; cyclic curves in [Lee & Fenves 1998](#ref-leefenves1998). Code_Aster
tests: `ssnv143a`, `ssnp116a` (different model, similar physics).

**Risks.** Convergence after the peak depends on step control and on a path-following method ([FR-07](#fr-07)), or on
the viscous branch of [CL-21](#cl-21).

**Implementation.** `LeeFenvesModel` (CLA, `custom_constitutive/small_strains/implicit/models/lee_fenves_model.h`) with the laws
`SmallStrainImplicitLeeFenves{3D,PlaneStrain2D,Axisymmetric2D}Law`. Plane stress is `PlaneStressReduction2DLaw`, and the viscous
regularisation is the branch of CL-21, which reports its energy. Tests: `test_plastic_damage_concrete.py`. What was learned:

- The state has the equivalent plastic strains, not the dissipated fractions `k`. The rate equations are equivalent, and in uniaxial
  stress the result is exact for any step.
- All the unknowns are explicit functions of the plastic multiplier, so the return mapping is one scalar equation, which always
  has a solution. Its implicit function gives the tangent, without the derivatives of the principal directions.
- The loss of stiffness also dissipates energy, the integral of `sb^2 / (2E) dD`. With it in the softening rate the dissipation of an
  element is the fracture energy for any size (error below 0.5 percent). Elements that would have snap-back give an error.
- Names: `YIELD_STRESS_COMPRESSION` is the strength and `DAMAGE_ONSET_STRESS_COMPRESSION` the onset, as in the masonry law.
  `STIFFNESS_RECOVERY_FACTOR` is 1 with full recovery, so it is `1 - s_0`.
- Notched beam in bending, elements of 10 and 5 mm: peaks of 27.2 and 27.4 N/mm, and the same work within 1 percent. The fine mesh
  needed 80 steps: with 40 one of them did not converge, without line search or step cuts.

Not done: softening given by tables, the Koyna dam (the accelerogram was not available) and the comparison with the published cyclic
curves, which are not digitised. The cycle is compared with the closed solution instead.

<a id="cl-07"></a>
### CL-07 · Concrete creep and shrinkage

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | M | 2 | [FND-07](#fnd-07), [FND-08](#fnd-08) | [TH-01](#th-01) | [CL-08](#cl-08) |

**Why.** Long-term deflection of bridges, prestress loss and containment vessels are governed by concrete creep and
shrinkage. Kratos has the hydration heat models in Dam but no creep model for ageing or drying concrete.

**Origin.** [Granger 1995](#ref-granger1995), [Benboudjema 2005](#ref-benboudjema2005), [Bazant & Baweja
2000](#ref-bazantbaweja2000). Code_Aster: `BETON_GRANGER` (R7.01.01), `BETON_UMLV` (R7.01.06), `BETON_BURGER`
(R7.01.35); newer `BETON_AGEING` and `FLUA_ENDO_PORO`.

**Formulation.** Strain is split as `eps = eps_e + eps_basic creep + eps_drying creep + eps_autogenous + eps_drying
shrinkage + eps_thermal`.

*Basic creep, stage 1: Kelvin chain.* For each unit with compliance `J_s` and time `tau_s`, assuming stress linear in
the step and `lam = (tau/dt)(1 - exp(-dt/tau))`:

```text
eps_s,n+1 = eps_s,n exp(-dt/tau) + J_s sigma_n (1 - exp(-dt/tau)) + J_s d_sigma (1 - lam)
effective compliance of the step = C^-1 + sum_s J_s (1 - lam_s) A_nu
```

`A_nu` is the elastic compliance operator for a creep Poisson ratio. The update is exact for constant stress, whatever
the step. Ageing makes `J_s` a function of equivalent age, or adds solidification.

*Stage 2: Burgers model* with separate spherical and deviatoric parts, each a Kelvin unit plus a dashpot whose
viscosity grows with the irreversible strain, `eta = eta_0 exp( |eps_irr| / kappa )`. This gives the logarithmic
long-term creep that tests show.

*Moisture effects.* `C` is the water content and `h` the relative humidity:

```text
basic creep multiplied by h
drying creep:      d eps_dc/dt = < -dh/dt > sigma / eta_dc   only while h < h_min,   h_min = min over time of h
drying shrinkage:  eps = - k_ds (C_0 - C) I,       autogenous:  eps = - b_en xi I     (xi: hydration degree)
Arrhenius factor on viscosities:  exp( Q/R (1/T - 1/T_ref) )
```

Drying creep acts only during first drying: wetting, and drying again above the lowest humidity already reached, add
nothing. So `h_min` is a history variable. In the Burgers model of R7.01.35 the Arrhenius factor also multiplies the
Kelvin spring stiffnesses and `kappa`, not only the viscosities, and the fit holds up to about 55 °C.

**Design.** `ConcreteKelvinChainCreep3D` and `ConcreteBurgersCreep3D`. Moisture and hydration are read as nodal
variables, so either a prescribed field or [TH-01](#th-01) can supply them. A Python helper converts the fib Model
Code 2010, EN 1992-1-1 and B4 compliance functions into chain parameters by least squares.

**Steps**

1. Kelvin chain. *Check:* constant stress exact for one step and for a hundred.
2. Chain fit from EN 1992-1-1. *Check:* compliance within 2 % from 1 day to 100 years.
3. Relaxation and recovery. *Check:* against a fine integration of the superposition integral.
4. Shrinkage terms. *Check:* free strain gives no stress; restrained strain gives `-E eps` without creep.
5. Burgers model with the shared integrator. *Check:* long-term slope in logarithmic time.
6. Drying creep with a prescribed humidity history. *Check:* no creep without load; total larger than the sum of basic
   creep and shrinkage; a cycle of wetting and drying adds nothing until `h` passes its earlier minimum.
7. Coupling with damage ([CL-05](#cl-05)) through effective stress. *Check:* tertiary creep appears at high stress.

**Validation.** Code_Aster tests: `ssnv142a` (Granger), `ssnv180a`, `ssnv180b`, `ssnv181a` and `ssnv235a`. Creep tests
reported in [Granger 1995](#ref-granger1995).

**Implementation.** `ConcreteCreepModel<TBasicCreep, TDamage>` (CLA, `custom_constitutive/small_strains/explicit/models/concrete_creep_model.h`) with
`KelvinChainCreep` or `BurgersCreep` (`concrete_basic_creep_models.h`), and with or without the mu damage of CL-05. Laws:
`SmallStrain{KelvinChainCreep,BurgersCreep}[MuDamage]{3D,PlaneStrain2D,Axisymmetric2D}Law`. Fits: `concrete_creep_tools.py`.
The material point driver and the robustness suite accept `"nodal_variables"`. Tests: `test_concrete_creep_laws.py`. What was learned:

- The elastic law is isotropic, so the mean and the deviatoric parts have one equation each. The chain gives the stress directly.
  The Burgers model has one scalar equation, always with one solution between 0 and 1. The tangent comes from dual numbers.
- The dashpot uses the length of the path of the permanent strain, not its norm: both are equal with a proportional load, and the
  viscosity does not drop when the load is reversed. Then `dt` at constant stress has the closed solution and any step is exact.
- Ageing multiplies the stress increments by a function of the age at loading. EN 1992-1-1 has this form, so one chain is good for all
  the ages. The Model Code 2010 and B4 need a fit per age at loading. Eight units give errors below 2 percent from 1 day to 100 years.
- With the temperature factor on `kappa`, as in R7.01.35, a hotter concrete creeps sooner, but its slope per decade is smaller.
- With damage the creep ends in failure with a stress below the strength of a fast test. After it the driver can find a meaningless
  solution (huge strain) with the residual stiffness, so a test must look at the strain and not only at the convergence.

Not done: the comparison with the specimens of Granger and with the numbers of the Code_Aster tests (data not available here; closed
solutions are used instead), a modulus that changes with the age, and TH-01 as the source of the humidity.

<a id="cl-08"></a>
### CL-08 · Alkali-aggregate reaction and delayed ettringite

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | Medium | M | 3 | [CL-07](#cl-07) | [TH-01](#th-01), [CL-06](#cl-06) | none |

**Why.** Swelling of concrete from alkali-aggregate reaction or delayed ettringite is a main cause of dam and bridge
distress. Dam users in Kratos have no model for it.

**Origin.** Larive kinetics [Larive 1998](#ref-larive1998); stress-dependent expansion of Saouma and Perotti [Saouma &
Perotti 2006](#ref-saoumaperotti2006); the poro-mechanical RGI approach of Sellier and co-workers. Code_Aster:
`BETON_RAG`, `RGI_BETON` (about 55 parameters).

**Formulation**

```text
xi(t) = (1 - exp(-t/tc)) / (1 + exp(-(t - tl)/tc))          constant temperature
rate:     dxi/dt = (1 - xi)(1 + a xi) / ( tc (1 + a) ),   a = exp(tl/tc)     integrate this when T varies
tc(T) = tc(T0) exp( Uc (1/T - 1/T0) ),   tl(T) = tl(T0) exp( Ul (1/T - 1/T0) )
d eps_aar = dxi eps_inf g_h(h) g_t(sig_1) g_c(sig) diag(W1, W2, W3)     in principal stress axes, W1+W2+W3 = 1
```

The weights `W` share the volume expansion between the principal directions: a compressed direction expands less.
Stiffness and strength drop linearly with `xi`.

*Pressure-driven alternative.* Instead of an imposed strain, let the gel create a pressure in the pores: `P_g = M_g <
A V_g - < A_0 V_g + b tr(eps) > >`, with `V_g` the gel volume per unit volume, `A` the reaction degree, `A_0` the
share needed to fill the porosity next to the aggregates, and `b` a Biot-type coefficient. Compression then reduces
the free volume and the effect of stress on swelling comes from mechanics, not from the weights. This is the core idea
of the RGI model, with four parameters instead of 55.

**Design.** `AlkaliAggregateReactionLaw`, which adds the expansion strain to a base law chosen in the material file
(creep, damage or both), as the generic thermal strain does. Reaction data are stored per integration point.

**Steps**

1. Kinetics with a temperature history. *Check:* the formula at constant temperature, and the value below.
2. Free expansion. *Check:* no stress.
3. Restrained and confined expansion. *Check:* transfer to the free directions.
4. Coupling with creep from [CL-07](#cl-07). *Check:* restrained stress relaxes to a realistic level.
5. Delayed ettringite with a precipitation threshold from the early temperature. *Check:* no expansion below the
   threshold.
6. Pressure-driven option. *Check:* free swelling equals the imposed-strain option after fitting one constant.
7. Dam example with a seasonal temperature field.

**Validation.** `xi(tl) = (1 - exp(-tl/tc)) / 2` = 0.4371 for `tc` = 83 and `tl` = 172 days. Expansion tests under
axial and radial restraint in [Larive 1998](#ref-larive1998) and [Multon 2006](#ref-multon2006).

**Risks.** The full RGI model has too many parameters for most users. Implement it only if someone asks and has data.

**Implementation.** `ConcreteSwellingLaw` (CLA, `custom_constitutive/wrappers/concrete_swelling_law.h`), registered as `ConcreteSwelling3DLaw`, with the law of the concrete in `"base_law"`. Plane strain and axisymmetric problems use it inside the reductions of FND-08. Tests: `test_concrete_swelling_law.py`. What was learned:

- *Kinetics.* With `y = (1 + a x) / (1 - x)` the equation is `dy/dt = y / tc`, so the step is exact at constant temperature, whatever its size.
- *Influence of the stress.* It uses the stress at the start of the step, so the tangent is the one of the base law and keeps its symmetry. The weights are a closed formula, zero for a direction with the blocking stress, and not the interpolated table of Saouma and Perotti.
- *Deterioration for any law.* `sig = gs sig_base(eps gE / gs)` gives the modulus `gE E` and the strength `gs f` without knowing the parameters of the base law. The energy of fracture changes with `gs^2 / gE`.
- *Ettringite.* It needs the dissolution of the primary ettringite above a threshold temperature, with its own time. Below the threshold there is no expansion.
- *Gel pressure.* `sig = sig_base - b P I`, implicit. The free swelling is the one of an imposed strain of `b Mg Vg / (K + b^2 Mg)`.
- *Results.* Fully restrained expansion of 0.1 %: more than 30 MPa with an elastic law, less than 60 % of it with creep, and never more than the blocking stress with the transfer. Section of a dam during 30 years with seasons: the faces react before the core, because the rate is a convex function of the temperature.

Not done: the comparison with the tests of Larive and Multon, whose data are not available here. Each reaction has one degree by integration point, and the transport of alkali or water is not included.

<a id="cl-09"></a>
### CL-09 · Ductile damage: GTN and Rousselier

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | L | 3 | [FND-08](#fnd-08), [FND-10](#fnd-10) | [EL-03](#el-03), [FR-06](#fr-06) | none |

**Why.** Ductile tearing in metals: pipelines, pressure vessels, forming limits.

**Origin.** [Gurson 1977](#ref-gurson1977), [Tvergaard & Needleman 1984](#ref-tvergaardneedleman1984), [Rousselier
1987](#ref-rousselier1987), [Zhang 2018](#ref-zhang2018). Code_Aster: `ROUSSELIER`, `ROUSS_PR`, `ROUSS_VISC`; newer
built-in `GTN` and `VISC_GTN` with a gradient version (R5.03.29).

**Formulation**

```text
GTN:   F = (q/s_y)^2 + 2 q1 f* cosh( 3 q2 s_m / (2 s_y) ) - 1 - (q1 f*)^2 = 0,     s_y = s_y(p)
       f* = f for f <= f_c,   f* = f_c + (1/q1 - f_c)/(f_F - f_c) (f - f_c) beyond
       df = (1 - f) tr(d_eps_p) + A_N dp,   A_N = f_N/(s_N sqrt(2 pi)) exp( -1/2 ((p - e_N)/s_N)^2 )
       matrix work:  sigma : d_eps_p = (1 - f) s_y dp

Rousselier:  F = J(sigma)/rho + D f s_1 exp( s_m / (rho s_1) ) - R(p) = 0,     rho = (1-f)/(1-f_0)
```

Unknowns of the local problem for the GTN law: `dp`, the volumetric plastic strain, `q`, `s_m` and `f`. A stable
method, used in [Zhang 2018](#ref-zhang2018) and extended in R5.03.29, is staggered:

1. Extrapolate the damage `d = q1 f*` over the step: `d_ex = d_n + theta dt (d_n - d_n-1)/dt_n`. `theta = 0` is first
   order and simple; `theta = 1/2` allows larger steps for the same error.
2. With `d_ex` fixed, solve plasticity by nested scalar equations, each monotonic, so each can be bracketed.
3. Update `f` and `d` with the new plastic strain. Coalescence damage never decreases; growth porosity can, down to
   `f_0`.

*Two definitions of hardening.* If the yield function is written with an equivalent stress `T*(T, d)` that is
homogeneous of degree one, normality gives `T : d_eps_p = R(kappa) d_kappa`, without the factor `(1 - f)` of the
matrix-work form above. `kappa` and `p` then differ by that factor. State which one the hardening curve refers to.

*Two numerical obstacles.* Volume locking, since plastic flow is dilatant and then nearly isochoric: needs
[EL-03](#el-03), or the existing mixed elements. Mesh dependence: use an element size as a material length at first,
then the gradient of `p` ([FR-06](#fr-06)) as in [Zhang 2018](#ref-zhang2018).

**Design.** `GTNPlasticity3D` and `RousselierPlasticity3D`, both used inside the logarithmic wrapper. A broken state
when `f*` reaches `1/q1`: stress goes to zero over a few steps.

**Steps**

1. GTN with fixed porosity. *Check:* hydrostatic limit below; `f = 0` gives von Mises.
2. Porosity growth and nucleation. *Check:* one element under constant triaxiality against a separate ODE solution.
3. Coalescence and failure. *Check:* smooth stress drop, no loss of convergence; the error falls faster with the step
   for `theta = 1/2` than for `theta = 0`.
4. Rousselier law. *Check:* the exponential form at high triaxiality.
5. Notched round bars at three notch radii. *Check:* order of failure strains; load-diameter curves.
6. Compact specimen with the gradient version. *Check:* tearing curve independent of the mesh.

**Validation.** Hydrostatic tension: `s_m / s_y = 2/(3 q2) acosh( (1 + (q1 f)^2) / (2 q1 f) )` = 2.7998 for `q1 =
1.5`, `q2 = 1`, `f = 1 %`. Code_Aster tests: `ssnv103a`, `ssnv147i`, `ssnp117b`, `mfron05c`; GTN in `ssnv250`,
`ssnv257`, `ssnv265` (nucleation) and `ssnv266`.

**Implementation.** In the CLA: `custom_constitutive/small_strains/implicit/models/ductile_damage_models.h`, with the laws `SmallStrainImplicitGTN{3D,Axisymmetric2D,PlaneStrain2D}Law` and `SmallStrainImplicitRousselier{...}Law`. Tests: `test_ductile_damage_laws.py`.

- The step is staggered as in the formulation above: the porosity is extrapolated (not the damage) and then the two scalar equations are nested and bracketed. The points of the GTN surface are given by an angle, so the pure shear and the hydrostatic
  stress are not special cases. The hardening refers to `p` of the matrix, with the factor `(1 - f)`.
- Order of the error, measured with the coalescence: 1 for `theta = 0` and 2 for `theta = 1/2`, more than 10 times smaller with 400 steps.
- The surface of Rousselier has a corner in the hydrostatic axis, where the stiffness to the shear is zero. The law keeps `1e-4` of the trial `q`, so the matrix of the elements is not singular.
- The broken material keeps 1 % of its strength.
- Step 5: round bars with notches of 10, 6 and 4 mm break in this order, and the curves go down to half of the load with the full Newton method (8-node axisymmetric elements with reduced integration).
- Step 6 (compact specimen with the gradient of `p`) needs [FR-06](#fr-06) and is done with it. The viscous versions and the Code_Aster tests were not done.

<a id="cl-10"></a>
### CL-10 · Metallurgical phases and transformation plasticity

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | L | 3 | [FND-08](#fnd-08), [CL-01](#cl-01) | [TH-01](#th-01) | none |

**Why.** Residual stress and distortion after welding, quenching and additive manufacturing. Kratos can solve the heat
problem but ignores phase changes in the solid.

**Origin.** [Leblond & Devaux 1984](#ref-leblonddevaux1984), [Leblond 1989](#ref-leblond1989), [Koistinen & Marburger
1959](#ref-koistinenmarburger1959). Code_Aster: `META_ACIER`, `META_ZIRC` and 24 mechanical laws (R4.04.01, R4.04.02);
newer versions add tempering and an annealing model that does not depend on the time step.

**Formulation**

```text
diffusive phases:   dz/dt = ( z_eq(T) - z ) / tau(T)                        heating (austenite) and cooling
martensite:         z_m = z_gamma ( 1 - exp( -0.011 (Ms - T) ) )
transformation strain:  eps_th = sum_k z_k ( alpha_k (T - T_ref) + d_eps_k )
transformation plasticity:  d eps_tp = 3/2 s sum_k K_k F'(z_k) <dz_k>,     F'(z) = 2 (1 - z)
mixture yield:      s_y = (1 - h(z)) s_y,gamma + h(z) sum_k (z_k/z) s_y,k     z = sum_k z_k, the non-austenitic share
hardening recovery: new phases start with p = 0 (or a share of the parent's), so p_k is stored per phase
annealing:          dp_k/dt = - (p_k - r_inf(T) p_k,0) / tau_ann(T),  integrated exactly over the step
tempering:          Z = 1 - exp( -b(T) t^n(T) )            tempered share of bainite or martensite
   at each step:    t_eq = ( -ln(1 - Z_n) / b(T) )^(1/n(T)),   Z_n+1 = 1 - exp( -b(T) (t_eq + dt)^n(T) )
```

`t_eq` is the time that would have given the present share at the present temperature, so the rule works for any
temperature history. `b` and `n` are fitted from hardness after holding: `Z = (H_max - H)/(H_max - H_min)`. `r_inf` is
the part of the hardening that annealing does not remove; zero gives full recovery. Tempering applies only below the
austenite start temperature.

**Design**

- `MetallurgicalPhasesProcess`: integrates phase fractions at nodes from the temperature history, with cooling
  diagrams given as tables. It runs after the thermal solve of
  `applications/ConvectionDiffusionApplication/python_scripts/coupled_structural_thermal_solver.py`.
- `MultiphaseSteel3D` in CLA: reads phase fractions, holds per-phase hardening, and uses the integrator of
  [CL-01](#cl-01).
- Latent heat goes to the heat equation as a source, or through the enthalpy of [TH-01](#th-01).

**Steps**

1. Kinetics alone. *Check:* Koistinen-Marburger values; isothermal curves; continuous cooling at several rates.
2. Austenitisation and grain size. *Check:* full transformation above Ac3.
3. Mechanical law without transformation plasticity. *Check:* free dilatometry curve.
4. Transformation plasticity. *Check:* integral below.
5. Hardening recovery and annealing. *Check:* same result for 10 and 1000 time steps.
6. Tempering. *Check:* one hold split into 1 and 100 steps gives the same share; values below.
7. Welding benchmark: single bead on plate. *Check:* residual stress profile against published measurements.

**Validation.** `z_m` = 0.667 and 0.889 at 100 and 200 K below `Ms`. Constant stress during a full transformation
gives `eps_tp = K sigma`, since `integral F' dz = 1`. Tempered share of bainite after one hour, from the hardness
values in R4.04.01 (`H_max` = 271, `H_min` = 168): 0.272, 0.485 and 0.680 at 600, 650 and 700 °C. Code_Aster tests:
`hsnv101b`, `hsnv102b`, `hsnv104a`, `hsnv134a`, `mtlp103a`.

**Implementation.** In the CLA: `custom_utilities/metallurgical_kinetics.{h,cpp}` (`MetallurgicalKinetics`, and `MetallurgicalPhasesUtility` for the nodes), `metallurgical_phases_process.py` and the laws `SmallStrainImplicitMultiphaseSteel{3D,Axisymmetric2D,PlaneStrain2D}Law`
(`models/multiphase_steel_model.h`). The coupled solver of the heat and the structure has `"metallurgy_settings"`. Tests: `test_metallurgical_phases.py`, and `test_steel_quenching.py` in the ConvectionDiffusionApplication.

- Each transformation uses its exact solution for a constant temperature, so the isothermal results, the martensite and the tempering do not depend on the steps. Besides the equation above, the isothermal diagrams (times of 1 % and 99 %) can be given.
- The local problem of the law is linear, and it has no iterations. The transformation strain uses the exact integral of `F'` in the step, so a constant stress gives `K sigma` with one step too.
- The annealing needs two hardenings in each phase, with and without it, to have a residual part that does not depend on the steps.
- The state of the nodes is only in historical variables, so the steps can be repeated or restarted. The latent heat goes to the next step, as a source.
- Quenched plate: without transformations the skin has compression, and with the martensite it has tension. Clamped bar that cools (Satoh): the transformation changes the tension to compression, and its plasticity reduces it.
- Not done: the effect of the grain size in the kinetics and in `Ms` (the size is only a result), the alloys of zirconium, and step 7 against published measurements, which were not available. Viscosity is not included.

<a id="cl-11"></a>
### CL-11 · Crystal plasticity and polycrystals

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | Medium | L | 3 | [FND-08](#fnd-08) | [FND-10](#fnd-10), [CL-01](#cl-01) | none |

**Why.** Texture, grain-scale stress, and single-crystal turbine blades.

**Origin.** Méric, Poubanne and Cailletaud [Meric 1991](#ref-meric1991); polycrystal rule of Berveiller and Zaoui
[Berveiller & Zaoui 1979](#ref-berveillerzaoui1979). Code_Aster: `MONOCRISTAL`, `POLYCRISTAL` with several flow rules
(R5.03.11).

**Formulation**

```text
tau_s = sigma : m_s,   m_s = sym( l_s (x) n_s )
d g_s/dt = < ( |tau_s - x_s| - r_s ) / K >^n sign(tau_s - x_s),    eps_p = sum_s g_s m_s
x_s = c a_s,   d a_s = d g_s - d a_s |d g_s|,     r_s = r_0 + b Q sum_t h_st q_t,  d q_s = (1 - b q_s) |d g_s|
finite strain:  F = Fe Fp,   dFp = ( sum_s d g_s l_s (x) n_s ) Fp
polycrystal:    sigma_g = Sigma + 2 mu (1 - beta) a ( Ep - eps_p,g ),    beta = 2(4 - 5 nu) / (15 (1 - nu))
                1/a = 1 + 3/2 mu p / J(Sigma)                                  plastic accommodation
```

Unknowns: `d_eps_e` and one slip per system (12 for fcc). Start with small strain, then multiplicative finite strain.
Do not use the logarithmic wrapper for large strain.

**Design.** `CrystalPlasticity3D` with a slip-system library (fcc, bcc, hcp), interaction matrix by 6 coefficients,
and Euler angles per element. `PolycrystalLaw` loops over grains with volume fractions.

**Steps**

1. Slip geometry. *Check:* `m_s` symmetric, trace-free; Schmid factor below.
2. Single-crystal law. *Check:* eight equal active systems for [001] tension in fcc.
3. Rotation of the crystal. *Check:* rotating load and crystal together changes nothing.
4. Finite strain. *Check:* `det Fp = 1`.
5. Polycrystal. *Check:* one grain reproduces the single crystal; random texture gives isotropy within the scatter of
   the number of grains.
6. Cost: thread scaling, since the local problem dominates.

**Validation.** Schmid factor for [001] fcc is `1/sqrt(6)` = 0.4082, so the axial yield stress is `sqrt(6) r_0`.
Code_Aster tests: `ssnd109a`, `ssnd110a`.

<a id="cl-12"></a>
### CL-12 · Modified Cam-Clay and Barcelona Basic Model

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA, Geo | High | M | 2 | [FND-04](#fnd-04), [FND-08](#fnd-08) | none | [CL-14](#cl-14), [TH-03](#th-03) |

**Why.** The basic model for clays, and its extension to unsaturated soils. Kratos has Cam-Clay laws only for finite
strain in MPM and the older PFEM solid application, where small-strain elements cannot use them.

**Origin.** Roscoe and Burland [Roscoe & Burland 1968](#ref-roscoeburland1968); [Alonso 1990](#ref-alonso1990);
implicit integration in [Borja & Lee 1990](#ref-borjalee1990). Code_Aster: `CAM_CLAY` (R7.01.14), a newer MFront
version written with potentials (R7.01.48), `BARCELONE` (R7.01.17) and a swelling-clay law (R7.01.41).
[FND-11](#fnd-11) can supply comparison results.

**Formulation.** Pressure `p' > 0` in compression, `q = J(s)`:

```text
f = q^2 + M^2 p' (p' - p_c) = 0                         associated flow
p' = p'_0 exp( v (eps_v_e) / kappa )                    v: specific volume, compression positive
d p_c = p_c v / (lambda - kappa) d eps_v_p

Barcelona:  p_0(s) / p_ref = ( p_0*/p_ref )^( (lambda(0) - kappa) / (lambda(s) - kappa) )
            lambda(s) = lambda(0) [ (1 - r) exp(-beta s) + r ]
            f = q^2 - M^2 ( p + k_s s ) ( p_0(s) - p ),     s: suction, p: net stress
            second surface  f_2 = s - s_0,   s_0 grows with the same eps_v_p       (suction increase)
            suction elasticity  d eps_v_e = kappa_s / v  ds / (s + p_atm)
            flow of f: factor a on q^2 / M^2,   a = M (9-M)(3-M) / ( 9 (6-M) )  lambda(0) / (lambda(0) - kappa)
```

The factor `a` is the choice of [Alonso 1990](#ref-alonso1990): it makes one-dimensional compression agree with `K0 =
1 - sin(phi')`. For `M = 1.2`, `lambda(0) = 0.2`, `kappa = 0.04` it is 0.4875. The associated law (`a = 1`)
overestimates `K0`.

The nonlinear elasticity must keep `p' > 0`. Use the exponential form above, not a pressure-dependent modulus updated
explicitly. A small tensile offset avoids the singular point at `p' = 0`: the ellipse is moved by a constant so that
it starts at a small tensile strength. A stored energy exists for this elasticity, with a shear modulus proportional
to the pressure; using it removes the energy created in closed loops when only `K` depends on `p'`.

*Swelling clay.* For bentonite, a nonlinear elastic law on the net stress is often enough:

```text
d s_net = K_0 d eps_v + b (1 + s/A) exp( -beta (s/A)^2 ) ds          compression negative; ds < 0 on wetting
swelling pressure from very dry to saturated, no strain:  P = b A [ sqrt(pi/beta)/2 + 1/(2 beta) ]
```

It has two parameters, `A` and `beta`, and the formula for `P` fits `beta`.

**Design.** `ModifiedCamClay3D` and `BarcelonaBasicModel3D` in CLA with an adapter for Geo elements. Suction comes
from the water pressure through the retention laws in `applications/GeoMechanicsApplication/custom_retention/`.
Initial `p_c` is set from the overconsolidation ratio by a process, after the K0 procedure.

**Steps**

1. Elastic law. *Check:* closed unload-reload loop in isotropic compression, no energy created.
2. Cam-Clay. *Check:* slopes `lambda` and `kappa` in the `v - ln p'` plane.
3. Triaxial tests, drained and undrained. *Check:* values below; both hardening and softening sides.
4. Barcelona model at constant suction. *Check:* reduces to Cam-Clay at `s = 0`.
5. Wetting under load and drying beyond the largest past suction. *Check:* collapse strain equals the closed-form
   value; drying below `s_0` is reversible.
6. Swelling law. *Check:* swelling pressure at zero strain equals the formula above.
7. Footing on clay in Geo with U-Pw elements.

**Validation.** Undrained triaxial compression from isotropic normal consolidation at `p_0`:

```text
p'_f = p_0 (1/2)^((lambda - kappa)/lambda),    q_f = M p'_f,    u = p_0 + q_f/3 - p'_f
lambda = 0.2, kappa = 0.04, M = 1.2, p_0 = 100 kPa :   57.43,  68.92,  65.54 kPa
```

Code_Aster tests: `ssnv202a`, `ssnv160c`, `wtnv124a`, `wtnv126a`; potential form `ssnv160g`, `ssnv202c`.

**Implementation.** `CriticalStateModel<TUseSuction>` (CLA, `custom_constitutive/small_strains/implicit/models/critical_state_model.h`) gives
`SmallStrainImplicitModifiedCamClay{3D,...}Law` and `SmallStrainImplicitBarcelonaBasic{3D,...}Law`; `SwellingClayModel` gives
`SmallStrainSwellingClay{3D,...}Law`. In Geo, `GeoSolidLawAdapterPlaneStrain2D` and `GeoSolidLawAdapter3D`
(`applications/GeoMechanicsApplication/custom_constitutive/solid_law_adapter.h`) use **any 3D small-strain law** in the elements, with
the effective stress of the previous stage as initial stress. Tests: `test_critical_state_laws.py` (CLA) and
`test_solid_law_adapter.py` (Geo). What was learned:

- The direction of the deviator does not change in the return, so there are three unknowns for both models. With the ratio of the
  shear strains as unknown, and not the strain, the tangent has no singularity under isotropic stress.
- The second Barcelona surface is only a lower bound for the plastic volumetric strain of the step.
- Stored energy with a shear modulus proportional to the pressure: `(p_r/k) exp(k eps_v + 3/2 k g eps_q^2)`. The potential with the
  shear term outside of the exponential has a largest stress ratio (0.83 for `nu` = 0.3), below `M`, so it is not usable here.
  Then `p` depends on the shear strain, and the closed values of the undrained test need the constant shear modulus.
- The laws calculate `p_c` from the initial stress and `OVER_CONSOLIDATION_RATIO`, so there is no process. That ratio is the
  one of the yield surfaces, not the `OCR` of the vertical stresses.
- New hooks of `SmallStrainImplicitLaw`, for [CL-14](#cl-14): `CalculateInitialState`, `CalculateFreeStrain`, `SetSuction` and
  `CalculateStrainEnergy`. The material point analysis and the robustness suite accept `"initial_stress"`.
- With suction the adapter converts between the net stress and the Bishop stress of the element, so the equilibrium has the net
  stress with any retention law. The derivative of the stress with respect to the suction is not in the Jacobian.
- Rigid smooth footing, undrained, with 80 quadratic elements: capacity of 5.30 times the strength, against `2 + pi`.
  Newton needs the increment of the last step as initial guess.

Not done: comparison with the laboratory results of Alonso and with the numbers of the Code_Aster tests (closed solutions are used
instead), and a dependence of `M` on the Lode angle.

<a id="cl-13"></a>
### CL-13 · Hoek-Brown

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA, Geo | High | M | 2 | [FND-04](#fnd-04), [FND-08](#fnd-08) | none | none |

**Why.** The standard strength criterion for rock masses in tunnelling and slopes. Geo has Mohr-Coulomb only.

**Origin.** [Hoek 2002](#ref-hoek2002), [Clausen 2008](#ref-clausen2008). Code_Aster: `HOEK_BROWN`, `HOEK_BROWN_EFF`,
`HOEK_BROWN_TOT` (R7.01.18), and a smoothed Mohr-Coulomb law `MOHR_COULOMB_AS` (R7.01.43).

**Formulation.** Compression positive in this item, `s1 >= s3`:

```text
f = s1 - s3 - sci ( mb s3/sci + s )^a
mb = mi exp( (GSI-100)/(28-14 D) ),  s = exp( (GSI-100)/(9-3 D) ),  a = 1/2 + ( e^(-GSI/15) - e^(-20/3) )/6
potential: same form with a dilation parameter mg, or Mohr-Coulomb type with constant dilatancy
apex: s3 = - s sci / mb
```

Work in principal stress space with the exact corners: return to the face, to one of the two edges, or to the apex, as
in [Clausen 2008](#ref-clausen2008). The face return is one scalar equation. Softening: `GSI`, or `mb` and `s`, fall
with plastic strain.

*Smoothed Mohr-Coulomb.* The present Geo law returns to exact corners. A smooth surface [Abbo & Sloan
1995](#ref-abbosloan1995) gives a tangent without jumps, which helps strength reduction near failure:

```text
f = (I1/3) sin(phi) + sqrt( J2 K(theta) + a^2 sin^2(phi) ) - c cos(phi)              tension positive
K = ( cos(theta) - sin(phi) sin(theta)/sqrt(3) )^2          for |theta| < theta_T      theta: Lode angle
K = ( A + B sin(3 theta) + C sin^2(3 theta) )^2             beyond; A, B, C make it twice differentiable
```

`a` rounds the apex and `theta_T` the edges. Usual values are `a = 0.05 c cot(phi)` and `theta_T = 25°`; near 30° the
coefficients are badly conditioned.

**Design.** `HoekBrownLaw` next to `applications/GeoMechanicsApplication/custom_constitutive/mohr_coulomb_law.h`,
sharing its principal-stress tools. Inputs `UNIAXIAL_COMPRESSIVE_STRENGTH`, `HOEK_BROWN_MI`,
`GEOLOGICAL_STRENGTH_INDEX`, `DISTURBANCE_FACTOR`. Extend `apply_c_phi_reduction_process.h` with a strength reduction
for this criterion.

**Steps**

1. Parameters and criterion. *Check:* numbers below.
2. Return mapping by regions, with tangents. *Check:* random trial states end on the surface; robustness suite near
   edges.
3. Geo tests: triaxial and plane strain. *Check:* peak stress for several confinements.
4. Softening with regularisation. *Check:* energy independent of the mesh.
5. Strength reduction. *Check:* slope safety factor against published charts.
6. Smoothed Mohr-Coulomb as an option of the existing law. *Check:* distance to the exact surface below the value set
   by `a` and `theta_T`; slope safety factor changes by less than 1 % and Newton iterations drop.

**Validation.** `GSI = 50`, `mi = 10`, `D = 0` give `mb` = 1.6768, `s` = 0.003866, `a` = 0.50573. With `sci` = 50 MPa
and `s3` = 5 MPa, `s1` = 25.50 MPa. Circular tunnel under isotropic stress: published ground reaction curve.
Code_Aster tests: `ssna116b`; smoothed Mohr-Coulomb in `ssnv232a`, `ssnv233a`, `ssnp104a`.

**Implementation.** Done in CLA and not as a new Geo law: `PrincipalStressPlasticityModel<TCriterion>` with `HoekBrownCriterion`, `MohrCoulombCriterion`
(exact corners) and `SmoothMohrCoulombCriterion`, as `SmallStrainImplicit{HoekBrown,MohrCoulomb,SmoothMohrCoulomb}{3D,...}Law`. Geo uses
them with `GeoSolidLawAdapter` ([CL-12](#cl-12)). The old `MohrCoulombLaw` of Geo does not change. Tests: `test_principal_stress_laws.py` (CLA) and
`test_solid_law_adapter.py` (Geo).

- Hoek-Brown is written as `f = S(q) - s3`, with `S` the value of `s3` on the surface. It is convex and its slope in the apex is finite; the
  usual form has an infinite one.
- Strength reduction is exact: `STRENGTH_REDUCTION_FACTOR` divides the Mohr envelope for each normal stress, in closed form with one scalar
  equation. No equivalent Hoek-Brown curve is fitted. `ApplyCPhiReductionProcess` gives this factor to the laws in the adapter. Its loop also
  had variables shared between threads, which could mix the strengths of two materials; this is fixed.
- The coefficients of the rounded corner are the Taylor polynomial in `sin(3 theta)`, so there is no badly conditioned system.
- In an edge the stiffness of one shear strain is zero, and in the apex all of it. Stress-controlled triaxial tests need equal lateral
  strains, and the apex has a stiffness of 1e-6 of the elastic one in the tangent.
- Slopes need `LineSearchStrategy`. With full integration and 12x8 quadratic elements: Mohr-Coulomb 1.40 and smooth 1.38, and Bishop (own
  calculation, circles through the toe) 1.41. Hoek-Brown with associated flow 1.19, and 1.17 with 20x14 elements, and Bishop 1.16. Without dilatancy it is
  1.11 to 1.13. With 24x16 elements the exact law stops at 1.10 and the smooth one reaches 1.36, so the smooth law is the more robust one.
  Its difference in the safety factor is 1.4 % and not below 1 %.
- Tunnel with isotropic stress: convergence within 0.5 % of the solution of the differential equation of the plastic zone.

Not done: published charts for Hoek-Brown slopes (the paper was not reachable), a tension cut-off in these laws, and the comparison of the
number of iterations with the old law of Geo.

<a id="cl-14"></a>
### CL-14 · Small-strain cyclic soil laws: Iwan, CSSM, HS-small

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA, Geo | High | M | 2 | [FND-08](#fnd-08), [CL-12](#cl-12) | none | [CL-15](#cl-15) |

**Why.** Soil stiffness falls and damping grows with strain already at 0.01 %. Seismic response and settlement near
excavations depend on it.

**Origin.** Iwan and Mróz nested surfaces [Iwan 1967](#ref-iwan1967); HS-small [Benz 2007](#ref-benz2007). Code_Aster:
`Iwan` through MFront (R7.01.38), and newer `CSSM` (R7.01.44), which combines modified Cam-Clay with Iwan surfaces.

**Formulation**

```text
backbone:       tau = G0 g / ( 1 + (g/g_ref)^n )
Iwan:           N von Mises surfaces with radii R_i and Prager moduli C_i chosen so that the piecewise-linear shear
                curve passes through the backbone
   in series:   all elements carry the same stress s,   eps_dev = s/(2 G0) + sum_i eps_p,i
   in parallel: all elements have the same strain,      s = sum_i s_i
Masing damping: hyperbolic case n = 1, x = g/g_ref:
                xi = (4/pi)(1 + 1/x)[ 1 - ln(1+x)/x ] - 2/pi
HS-small:       tangent G = G0 / (1 + 0.385 g_hist/g_0.7)^2, with a strain-history tensor and a reversal rule, on top
                of a double-hardening model (shear and cap)
```

The two arrangements give the same shear curve but not the same local problem. In series each surface has its own
plastic strain and back stress and the active ones are coupled through the common stress. In parallel each element is
an independent radial return. Start with the parallel form. Ten surfaces spaced evenly in log strain between 1e-5 and
1e-2 are a usual start.

*Combination with Cam-Clay.* As in CSSM: the two branches act in parallel for the deviator and in series for the
volume, so the Iwan part controls stiffness and damping at small strain, and Cam-Clay controls strength and volume
change.

**Design.** `IwanMultiSurface3D` first, then `CamClayIwan3D` sharing surfaces with [CL-12](#cl-12), then
`HardeningSoilSmall3D`. Surface data are computed once per property set from `G0`, `REFERENCE_SHEAR_STRAIN` and `n`,
or from a table of `G/G0`.

**Steps**

1. Discretisation of the backbone. *Check:* error against the curve for 5, 10, 20 surfaces.
2. Iwan law. *Check:* damping values below; closed loops; no ratcheting for symmetric load.
3. Pressure dependence of `G0`. *Check:* consistent with a gravity initial state.
4. Combination with Cam-Clay. *Check:* reduces to each parent model.
5. HS-small. *Check:* oedometer and triaxial curves of [Benz 2007](#ref-benz2007).
6. Soil column. *Check:* against [DY-12](#dy-12) at small strain.

**Validation.** Masing damping for `x` = 0.1, 1 and 10: 2.02 %, 14.48 %, 42.81 %. Code_Aster tests: `ssnv205b`,
`ssnv207b` (small unloading loops); CSSM in `ssnv160f`, `ssnv205c`, `ssnv207c`.

**Implementation.** Three laws in CLA, which Geo uses with `GeoSolidLawAdapter` ([CL-12](#cl-12)): `SmallStrainImplicitIwan...Law`, `SmallStrainImplicitCamClayIwan...Law`
(`multi_surface_model.h`) and `SmallStrainImplicitHardeningSoilSmall...Law` (`hardening_soil_model.h`). Tests: `test_small_strain_soil_laws.py`.

- Error against the backbone, divided by `G0 g_ref`: below 11 %, 3 % and 0.7 % with 5, 10 and 20 surfaces. Masing damping within 2 % of the three values, with
  closed cycles. Symmetric shear does not accumulate strain. With a static axial load there is an accumulation that tends to a limit.
- `G0` and `g_ref` depend on the initial pressure only, so an elastic cycle does not produce energy. An initial shear stress is taken as monotonic loading.
- Cam-Clay and Iwan: as in R7.01.44, `CRITICAL_STATE_SHEAR_RATIO` divides the shear modulus. Different from it, the elements do not have plastic volume and
  there is no second isotropic hardening. Both limits are checked: modified Cam-Clay with 1, and Iwan with a small ratio. The critical state is `q = M p + sqrt(3) tau_max`, so
  the strength of the elements is also there with zero pressure. A table with a low `tau_max` is needed for weak soils.
- HS-small: `alpha` and the hardening of the cap are computed in closed form from the oedometer modulus and the coefficient of earth pressure, without the usual iteration;
  both come back within 0.5 %. The hyperbola of the triaxial test is exact.
- HS-small is not the commercial one: the corners are replaced by the Lode function of Willam and Warnke, and the factor of the hardening with small strains is written from
  memory of the thesis, which could not be read. So there is no comparison with its curves, only with closed solutions. Calibrate it with own tests.
- In tension the cap must not act on the volume; otherwise it softens and the integration fails. Random paths with large increments are in the tests.
- The plane strain laws with 3 components cannot receive the initial stress `ZZ`. Use the ones with 4.

The soil column of step 6 is in [DY-12](#dy-12). Not done: the Code_Aster tests.

<a id="cl-15"></a>
### CL-15 · Advanced cyclic soil: SANISAND, PM4Sand, Hujeux

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA, Geo | Medium | XL | 4 | [CL-14](#cl-14) | none | none |

**Why.** Liquefaction and cyclic mobility of sands under earthquakes.

**Origin.** [Dafalias & Manzari 2004](#ref-dafaliasmanzari2004), PM4Sand [Boulanger & Ziotopoulou
2015](#ref-boulangerziotopoulou2015), Hujeux [Hujeux 1985](#ref-hujeux1985). Code_Aster: `HUJEUX` (R7.01.23; 21
parameters, 50 internal variables).

**Formulation (outline).** SANISAND: bounding surface in stress-ratio space; `eta = s/p`, back-stress ratio `alpha`,
state parameter `psi = e - e_c(p)`; dilatancy `D = A_d (alpha_d - alpha) : n` with `alpha_d` depending on `psi`;
fabric tensor `z` that grows in dilation. PM4Sand simplifies it for plane strain with a calibration based on relative
density. Hujeux: three plane-strain deviatoric mechanisms and one isotropic, each monotonic or cyclic.

**Decision.** Start with PM4Sand in plane strain. It has published source equations, default parameters and a clear
calibration path. SANISAND in 3D next. Hujeux only if a user asks, and first through [FND-11](#fnd-11).

**Steps**

1. Explicit integration with error control, as in the reference papers. *Check:* undrained monotonic paths.
2. Undrained cyclic simple shear. *Check:* cycles to 3 % strain against the published cyclic resistance curve.
3. Coupling with U-Pw dynamics. *Check:* permeability effect and energy balance.
4. Centrifuge benchmark (LEAP or VELACS). *Check:* pore pressure histories within the published scatter.
5. Implicit integration. *Check:* same results with larger steps.

**Validation.** Published element tests for each model. Code_Aster tests for Hujeux: `wtnv133a`, `wtnv134a`,
`ssnv205a`.

**Risks.** Split this into one item per model before starting. Calibration takes longer than coding.

<a id="cl-16"></a>
### CL-16 · Global laws for reinforced-concrete plates

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA, SMA | High | M | 2 | [FND-07](#fnd-07), [FND-08](#fnd-08) | [NU-06](#nu-06) | none |

**Why.** Whole-building seismic analysis cannot afford layered concrete shells everywhere. Global laws relate membrane
forces and moments directly to membrane strain and curvature.

**Origin.** Code_Aster: `GLRC_DM` (damage, R7.01.32), `GLRC_DAMAGE` (plasticity and damage, R7.01.31), `DHRC`
(homogenised, R7.01.37). Theory: [Combescure 2013](#ref-combescure2013) for the homogenised model.

**Kratos today.**
`applications/StructuralMechanicsApplication/custom_constitutive/reissner_mindlin_shell_elastic_constitutive_law.h`
shows the generalised 8-component shell law interface. No nonlinear global law exists.

**Formulation (GLRC_DM type).** `E_i` principal membrane strains, `K_i` principal curvatures, `d1` and `d2` damage of
the two faces, `l_m, m_m` and `l_f, m_f` membrane and bending Lamé constants:

```text
W = l_m/2 (tr E + E_zz)^2 x_m(tr E) + m_m ( sum_i E_i^2 x_m(E_i) + E_zz^2 )
  + l_f/2 (tr K)^2 x_f(tr K)        + m_f sum_i K_i^2 x_f(K_i)

x_m(x) = 1/2 sum_j ( 1 + g_mt d_j ) / ( 1 + d_j )           for x > 0
       = 1/2 sum_j ( a_c + g_mc d_j ) / ( a_c + d_j )       for x < 0
x_f(x) = ( a + g_f d1 ) / ( a + d1 )  for x > 0,     ( a + g_f d2 ) / ( a + d2 )  for x < 0

E_zz from dW/dE_zz = 0,   N = dW/dE,   M = dW/dK,    Y_j = - dW/dd_j,    criterion Y_j <= k_0
```

Three details matter:

- Each principal strain has its own factor. With one factor on `tr E`, pure in-plane shear would show no cracking.
- In bending, a curvature of one sign opens only one face, so `x_f` uses `d1` or `d2`, not their mean.
- The dissipated energy is `k_0 (d1 + d2)`, a direct check of the implementation.

`g_mt`, `g_mc` and `g_f` are the ratios of cracked to elastic slope in tension, compression and bending, all between 0
and 1. They are identified from uniaxial curves of the section, which a layered shell or [EL-01](#el-01) can provide.

**Steps**

1. Law in generalised components. *Check:* slopes before and after cracking in tension and bending; damage in pure
   in-plane shear; work done minus stored energy equals `k_0 (d1 + d2)`.
2. Tangent. *Check:* robustness suite adapted to 8 components.
3. Identification tool from concrete, steel and geometry. *Check:* recovers known parameters from a layered section.
4. Kinematic plasticity for the steel (sum with a Johansen-type criterion). *Check:* residual curvature.
5. Shear wall under cyclic load. *Check:* against a layered model, with the cost ratio.
6. `DHRC` as a separate later item: its tables need three membrane, three bending and four bar-slip problems on a
   plate cell for each damage state. `applications/StructuralMechanicsApplication/python_scripts/rve_analysis.py`
   gives only a 3D elastic tensor, so this waits for [NU-06](#nu-06).

**Validation.** Pure bending of a plate strip: cracking moment and post-cracking slope by hand. Code_Aster tests:
`ssns106a`, `ssns112a`, `ssls118t`; for DHRC `ssns106c`, `ssnl119d`.

**Implementation.** `ReinforcedConcretePlateConstitutiveLaw` (CLA, `custom_constitutive/structural_elements_constitutive_laws/`), for the shells with 8 generalised strains
(`MITCThickShellElement3D4N`, `CSDSG3ThickShellElement3D3N`). Tests: `test_reinforced_concrete_plate.py`. Steps 1 to 4 are done, step 5 in part and step 6 waits for
[NU-06](#nu-06).

- The parameters are the cracking force and moment of the section and the slopes after cracking. `k_0`, `a` and `a_c` are computed from them, with the lateral contraction. In compression the lateral
  extension cracks the plate at about `1 / nu` times the cracking force, whatever `a_c` is, so a larger threshold for the damage in compression is an error.
- The plasticity is different from the sum of step 4, and uses only data of the reinforcement: each face has `N/2 +- M/z`, and its largest principal value is limited by the yield force of the steel. That is
  Johansen's criterion in each face, so the axial force changes the plastic moment without any other parameter. The steel does not yield in compression and the concrete does not crush.
- Damage and plasticity are written as projections, without a list of active mechanisms. Newton alone failed in half of the cases with large strains; with a
  projected gradient as the beginning it solves all of them.
- Work minus stored energy is `k_0 (d1 + d2)` within 2e-4, and with yielding also the work of the yield forces.
- `reinforced_concrete_plate_identification.py` gives the parameters from the section, or from curves. The fall of the force of a brittle section at cracking is not in the law; after it the difference is below 5 %.
- Cost of the local system of a shell, without the part of the element: 0.7 times the one of 11 layers of isotropic damage, and 1.5 times the one of 5. So the saving
  in time is small; the advantage is that there are only a few parameters of the section.
- `MaterialPointDriver`, `MaterialPointAnalysis` and the robustness suite accept the laws with 8 components (`XX`, `YY`, `XY`, `KXX`, `KYY`, `KXY`, `YZ`, `XZ`).

Not done: the wall is solved with cyclic loads with this law, but it is not compared with layered shells, because there is no law for layers of bars in one direction. The Code_Aster tests were not run.

<a id="cl-17"></a>
### CL-17 · Visco-hyperelasticity

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | Medium | S | 2 | [FND-07](#fnd-07) | [CL-20](#cl-20) | none |

**Why.** Rubber bearings, seals and dampers need rate effects at large strain.

**Origin.** Simo [Simo 1987](#ref-simo1987); Holzapfel. Newer code_aster: `ELAS_HYPER_VISC` (R5.03.19).

**Kratos today.** Several hyperelastic laws in CLA; linear generalised Maxwell and Kelvin laws for small strain, the
Maxwell law with an approximate tangent (see [section 4](#defects)).

**Formulation**

```text
S = S_vol(J) + S_iso + sum_i H_i,      H_i relaxes with time tau_i towards beta_i S_iso
H_i,n+1 = exp(-dt/tau_i) H_i,n + m_i beta_i ( S_iso,n+1 - S_iso,n )
m_i     = (tau_i/dt) ( 1 - exp(-dt/tau_i) )
tangent = C_vol + ( 1 + sum_i beta_i m_i ) C_iso
```

`m_i` is exact when `S_iso` varies linearly in the step. The common alternative `m_i = exp(-dt/(2 tau_i))` is also
second order for small steps, but at `dt = 10 tau_i` it gives 0.0067 instead of 0.100, so it loses the viscous stress
in large steps.

**Steps**

1. Correct the tangent of the existing Maxwell law by its known scalar factor. *Check:* one Newton iteration for a
   linear problem.
2. `ViscoHyperelasticWrapperLaw` over any hyperelastic law that can return its volumetric and isochoric parts.
   *Check:* infinitely fast and slow limits equal the elastic law with instantaneous and long-term moduli.
3. Relaxation in simple shear at 100 % strain. *Check:* the exponential decay is exact for a constant strain after a
   jump; constant strain rate in the small-strain limit is exact for any step.
4. Time-temperature shift (WLF). *Check:* curves superpose.
5. Optional Mullins damage. *Check:* first loading differs from the second only.

**Validation.** Relaxation: `S(t)/S(0) = (1 + sum beta_i e^(-t/tau_i)) / (1 + sum beta_i)`. Dissipated energy per
cycle against `pi E'' eps^2` for small amplitude. Code_Aster tests: `ssnv518a`, `ssnv519a`.

**Implementation.** In `ConstitutiveLawsApplication`: `ViscoHyperelastic{3D,PlaneStrain2D,PlaneStress2D,Axisymmetric2D}Law` (`visco_hyperelastic_law.h`), with any law of [CL-20](#cl-20) as `"base_law"`. Tests in `test_visco_hyperelastic_law.py`, with the robustness suite for the four potentials.

- **Step 1.** The Maxwell law has its exact tangent. The Kelvin law was worse than its tangent: a factor `dt` was missing in the viscous strain, and the stress was proportional to the time step (1.25e-3 with 400 steps and 6.2e-4 with 800, where the solution is between 0.5 and 1). Now it has the exact solution for a constant strain rate, and its tangent. The reference value of its C++ test was wrong, and it was changed.
- **The Maxwell law still has an error in large steps.** It is of first order after a jump, and for `dt > 2 t (1 + v) / v` its stiffness is negative. It was not changed, because its results are in other tests.
- **Step 2.** A wrapper of the base law and not of its stress: `HyperelasticPotentialLaw` has a new function `PrepareResponse`, so the thickness of the plane stress law is found with the viscous stresses. The laws that are not of `HyperelasticPotentialLaw` are an error.
- **Step 3.** The relaxation after a jump and the constant rate with small strains are exact for any step. The dissipation of a cycle is `pi E'' e^2` within 1e-3.
- **Step 4.** `a_T` changes the time of the step with the mean of the speeds at its two ends. A temperature under the limit of the equation is an error.
- **Step 5.** Mullins effect of Ogden and Roxburgh, also without the viscous branches.
- **Energies.** `STRAIN_ENERGY` is only the one of the elastic law. The model of Simo and Holzapfel does not give the energy of the branches for large strains, so there is no variable for the dissipation.
- **Not done.** The comparison with the tests `ssnv518a` and `ssnv519a`.

<a id="cl-18"></a>
### CL-18 · Irradiation creep and swelling

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | Low | S | 4 | [CL-02](#cl-02) | none | none |

**Why.** Reactor internals and fuel assemblies. Specialised, but short to add after [CL-02](#cl-02).

**Origin.** Code_Aster: `LEMAITRE_IRRA`, `VISC_IRRA_LOG`, `GRAN_IRRA_LOG`, `IRRAD3M`; theory manuals R5.03.08,
R5.03.09 and, for austenitic internals, R5.03.23.

**Formulation.** Creep driven by neutron fluence `Phi` instead of time, plus growth strain in material directions:

```text
dp/dt = ( J(s) / (K p^(1/m)) )^n ( flux/flux_0 )^b exp( -Q/(R T) )
eps_log = A sigma exp(-Q/(R T)) ln(1 + w Phi) + B sigma Phi            logarithmic law
eps_growth = f(T, Phi) along a given direction
```

**Steps.** Add `NEUTRON_FLUENCE` as a nodal or table variable; extend the creep law with the flux factor; add the
logarithmic law; add growth along local axes. *Checks:* zero fluence recovers [CL-02](#cl-02); constant stress closed
form.

**Validation.** Code_Aster tests: `ssnl128b`, `ssna117a`.

<a id="cl-19"></a>
### CL-19 · Local tension-compression damage for reinforced concrete

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | M | 2 | [FND-07](#fnd-07), [FND-08](#fnd-08) | [CL-21](#cl-21), [FR-07](#fr-07), [EL-05](#el-05) | none |

**Why.** In walls, slabs and containment shells the rebar forces many fine cracks at a regular spacing. A nonlocal
model then costs a very fine mesh for no benefit. A local law whose fracture energy is spread over the crack spacing
is enough, if it is robust. This one is explicit in compression, needs one scalar equation in tension, and does not
soften in compression.

**Origin.** Tension part from [Lorentz 2017](#ref-lorentz2017); the local form with compression is recent. Code_Aster:
`ENDO_LOCA_EXP` (R7.01.42) and `ENDO_LOCA_TC` (R7.01.47).

**Kratos today.** CLA has `d+/d-` damage laws and isotropic damage with an element length. None has a tension
threshold that stays valid under confinement together with a bounded, non-softening compression branch.

**Formulation.** `s+` and `s-` are the parts of the elastic stress that come from positive and negative principal
strains (and from positive and negative `tr eps` for the volume part):

```text
sigma = C(c) [ A(a) s+ + s- ],      a: 0 to 1 (tension damage),   c: 1 to infinity (compression damage)

A(a) = (1-a) / e(a),   e(a) = 1 - a + (w/2) [ m0 a + (D1 - m0) a^r ]
m0 = (3 pi/2)(p+2)^(-3/2),   D1 = (3 pi/4) sqrt(1+p),   r = ( 2 (D1 - 1) - m0 ) / ( 2 - m0 )
C(c) = (1/c) [ 1 + q tanh( (c-1)/q ) ],   q = fc/sig_0 - 1

tension:      < S + (1/A(a) - 1) S- >  / ft  <=  e(a)        S: largest principal value of s = s+ + s-,  S- of s-
compression:  c = max over time of ( - smallest principal value of s- ) / sig_0
```

`w` is the fracture energy per unit volume divided by the elastic energy at the peak in confined tension. It carries
the crack spacing `L`:

```text
w = 2 Ec Gf / ( L ft^2 ),     Ec = E (1-nu) / ((1+nu)(1-2nu))
conditions:  w > (4/(3 pi)) (p+2)^(3/2),   fc > sig_0 >= 2 ft,   p between -0.2 and 9
```

`p` sets the shape of the softening curve; 1 to 4 fits plain concrete. The conditions keep the tension response free
of local snap-back and stop tension damage from starting under compression.

Uniaxial responses are explicit. Compression: `sigma = -[ sig_0 + (fc - sig_0) tanh( (E |eps| - sig_0)/(fc - sig_0) )
]` beyond `sig_0`. Confined tension: `sigma = (1-a) ft` at `eps = e(a) ft / Ec`.

**Design.** `TensionCompressionLocalDamage3D`. Inputs `YOUNG_MODULUS`, `POISSON_RATIO`, `YIELD_STRESS_TENSION`,
`YIELD_STRESS_COMPRESSION`, `FRACTURE_ENERGY`, plus new `CRACK_SPACING`, `DAMAGE_ONSET_STRESS_COMPRESSION` and
`SOFTENING_SHAPE_PARAMETER`. The law checks the three conditions at input. Without `CRACK_SPACING` it uses the element
length and prints a warning.

**Steps**

1. Principal split and compression branch. *Check:* value below, and saturation at `fc`.
2. Tension branch with a bracketed scalar solve for `a`. *Check:* dissipated work equals `w ft^2 / (2 Ec)`.
3. Tangent, including the change of principal frame. *Check:* robustness suite with crack closing paths; the law is
   nonlinear elastic at fixed damage.
4. Confinement. *Check:* biaxial strength points in tension-compression against published biaxial tests.
5. Viscous terms: a rate form for `a` and the branch of [CL-21](#cl-21). *Check:* results converge to the
   rate-independent ones as both times go to zero; report the viscous energy.
6. Reinforced tie. *Check:* tension stiffening curve independent of the mesh once elements are smaller than `L`.

**Validation.** `E` = 34000, `nu` = 0.2, `ft` = 3, `w` = 3.5, `p` = 1, `fc` = 40, `sig_0` = 16 (MPa), typical of
concrete with cracks every 30 cm (`Gf` = 125 N/m):

- Uniaxial compression at a strain of 1.1765e-3: 34.28 MPa.
- Confined tension: zero stress at a strain of 4.631e-4; dissipated energy 4.169e-4 MPa.
- Code_Aster tests: `ssnv272`, `ssnv273`, `ssnv274`, `ssnv275`, `ssnp180`.

**Risks.** In plain concrete, or when one crack dominates, the law localises in one row of elements and `L` has no
meaning. Use [FR-06](#fr-06) there. There is no permanent strain; use [CL-06](#cl-06) when it matters. The crack
spacing is an input, not a result.

**Implementation.** `SmallStrainImplicitDistributedCracking{3D,Axisymmetric2D,PlaneStrain2D}Law` (CLA, model `distributed_cracking_model.h`), and plane stress with `PlaneStressReduction2DLaw`. Tests:
`test_distributed_cracking.py`. The formulas above are right: 34.28 MPa, 4.631e-4 and 4.169e-4 MPa are reproduced.

- Without compression in the cracking direction, `a = 1` is always a solution of the criterion. The scalar equation removes it, and with compression a bracket is enough.
- **Condition of the steel.** After the first crack the concrete has a slope of about `-E / (w m0 / 2 - 1)`. The tie has uniform strains, and a result independent of the mesh, only if the bars have more stiffness than this.
  With the values of the validation (cracks every 300 mm) this needs more than 5 % of steel, so "elements smaller than `L`" is not enough for step 6. The test uses 100 mm and 6 %, with and without a weak zone.
  Otherwise the strains localise as in plain concrete.
- **Biaxial tests (step 4).** The strength in tension does not change until the lateral compression is `sig_0`. Compared with the line of Kupfer and Gerstle (1973), `1 + 0.8 s2 / fc`, it is too large: 1.0 and not 0.6 at half of `fc`. This belongs to
  the model and is documented in the law.
- `DAMAGE_RELAXATION_TIME` is the rate form of `a`, and it converges to the law without it. The branch of [CL-21](#cl-21) works as with the other laws.

Not done: the Code_Aster tests were not run.

<a id="cl-20"></a>
### CL-20 · Rubber and foam hyperelasticity

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | Medium | S | 1 | [FND-07](#fnd-07) | [EL-03](#el-03) | none |

**Why.** Seals, bearings, tyres and foams need more than a neo-Hookean law. [CL-17](#cl-17) also needs realistic
elastic laws to wrap.

**Origin.** Rivlin's polynomial series, Yeoh and Ogden; compressible foams after [Hill 1978](#ref-hill1978).
Code_Aster: `ELAS_HYPER` and `HYPER_HILL` (R5.03.19).

**Kratos today.** CLA has neo-Hookean, Kirchhoff and Hencky laws; Ogden exists only in 1D
(`applications/ConstitutiveLawsApplication/custom_constitutive/finite_strains/hyperelasticity/hyper_elastic_isotropic_ogden_1d.h`).
A search finds no Mooney-Rivlin, Yeoh or foam law.

**Formulation.** `Ib1`, `Ib2` are the isochoric invariants and `lb_i` the isochoric stretches:

```text
Mooney-Rivlin:  W = C10 (Ib1 - 3) + C01 (Ib2 - 3) + U(J)
Yeoh:           W = C10 (Ib1 - 3) + C20 (Ib1 - 3)^2 + C30 (Ib1 - 3)^3 + U(J)
Ogden:          W = sum_i (2 mu_i / al_i^2) ( lb_1^al_i + lb_2^al_i + lb_3^al_i - 3 ) + U(J)
Foam:           W = sum_i (2 mu_i / al_i^2) [ l_1^al_i + l_2^al_i + l_3^al_i - 3 + ( J^(-al_i be_i) - 1 ) / be_i ]
                be_i = nu_i / (1 - 2 nu_i)                       no volume split: foams change volume
U(J) = K/2 (J - 1)^2,     initial shear modulus: mu = 2 (C10 + C01)  or  sum_i mu_i
```

Laws in invariants need only `dW/dIb1` and `dW/dIb2`. Laws in stretches need the spectral form, with its limit when
two stretches are equal: use the series expansion, not a perturbation of the stretches.

**Design.** One base class for invariant laws and one for stretch laws, so a new potential is two short functions.
Each law can return its volumetric and isochoric parts separately, as [CL-17](#cl-17) needs. Nearly incompressible use
needs a mixed element ([EL-03](#el-03)).

**Steps**

1. Invariant base class with Mooney-Rivlin and Yeoh. *Check:* tangent by finite differences; the neo-Hookean case
   equals the existing law.
2. Stretch base class with Ogden. *Check:* two and three equal stretches; `al = 2` equals neo-Hookean, `al = 2` and
   `-2` equals Mooney-Rivlin.
3. Foam law. *Check:* uniaxial formula below, including free lateral expansion.
4. Plane strain, plane stress and membranes. *Check:* balloon inflation curve with its limit point.
5. Fit from uniaxial, equibiaxial and shear data by least squares with a stability check (positive tangent in the
   range of the data).

**Validation**

- Incompressible Mooney-Rivlin, nominal stress `P = 2 (l - l^-2)(C10 + C01/l)`: 1.1375 MPa at `l = 2` for `C10 = 0.3`,
  `C01 = 0.05` MPa.
- One-term foam in uniaxial load: lateral stretch `l^(-nu)` and `P = 2 mu / (al l) ( l^al - l^(-nu al) )`: `-1.6644
  mu` at `l = 0.6` for `al = 2`, `nu = 0.3`.
- Code_Aster tests: `ssnv187`, `ssnv520`.

**Implementation.** Done in CLA (`custom_constitutive/finite_strains/hyperelasticity/hyperelastic_potential_law.h` and `potentials/`).

- `HyperElastic{MooneyRivlin,Yeoh,Ogden,Foam}{3D,PlaneStrain2D,PlaneStress2D,Axisymmetric2D}Law`. `InvariantHyperelasticLaw` and `StretchHyperelasticLaw` have the algebra, and a potential only its derivatives. `CalculateIsochoricResponse` and `CalculateVolumetricResponse` give the two parts for [CL-17](#cl-17); the foam has all in the first one and `HasVolumetricPart` is false.
- Equal stretches: instead of a series, the quotients of differences use `expm1(x)/x`, which is exact for any difference. The tangent agrees with finite differences for two and three equal stretches, and for differences of 1e-9 and 1e-5.
- Plane stress finds the thickness with Newton iterations, up to a bulk modulus of a million times the shear modulus. The same laws work in membranes, that only give the strain.
- `hyperelastic_fit.py`: least squares with uniaxial, equibiaxial, planar and simple shear tests, Ogden with the exponents as unknowns, stability in the three loads, and the option of coefficients that are not negative.
- Checks: 1.1375 MPa of Mooney-Rivlin and -1.6644 mu of the foam, simple shear with its normal stresses, Ogden with exponents 2 and -2 equal to Mooney-Rivlin, equality with the neo-Hookean law of Kratos, quadratic convergence in elements, [FND-07](#fnd-07), and the inflation of a balloon with its maximum and minimum of pressure. Files `tests/test_hyperelastic_potentials.py` and `tests/test_follower_pressure.py` (SMA). The Code_Aster tests were not repeated.
- **Defect found and corrected.** The stiffness of the pressure in `SurfaceLoadCondition3D` and `LineLoadCondition2D` had the determinant of the Jacobian twice, and the line also had the thickness, which the force does not have. The axisymmetric line did not have the term of the radius. The results were right, but the convergence with follower pressure was linear. Now it is quadratic.
- Limits: nearly incompressible materials need a mixed element ([EL-03](#el-03)). The fit is for incompressible materials, so not for foams. The laws do not accept an initial state. The copies of these conditions in MPMApplication have their own code and were not changed.

<a id="cl-21"></a>
### CL-21 · Viscous stabilisation for softening laws

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA | High | S | 1 | [FND-07](#fnd-07) | [FND-10](#fnd-10) | none |

**Why.** Softening laws often fail to converge where a crack forms suddenly. A small viscous stress in parallel lets
the solution pass the jump. As a wrapper it serves every damage, cohesive and ductile law at once.

**Origin.** A linear Maxwell branch in parallel with the law. Code_Aster: `REGU_VISC` (R5.03.34), used with its
concrete and ductile laws.

**Kratos today.** No wrapper does this. The parallel mixture law in
`applications/ConstitutiveLawsApplication/custom_constitutive/composites/rule_of_mixtures_law.cpp` combines laws, but
scales its factors so that they add to one, so the base law would lose part of its stiffness.

**Formulation**

```text
sigma = sigma_base(eps) + sv
d sv/dt + sv / tau = k d eps/dt
sv_n+1 = exp(-dt/tau) sv_n + B d_eps,    B = (k tau/dt) ( 1 - exp(-dt/tau) )
tangent = C_base + B I
stored energy  sv : sv / (2 k),    dissipation rate  sv : sv / (k tau)
```

`k` is a stiffness and `tau` a time. For slow loading `sv` tends to `k tau d eps/dt`, so only the product `k tau`
matters there.

**Design.** `ViscousStabilisationLaw`, holding a base law from the sub-properties like the existing composite laws. It
adds six history values and outputs the stored and dissipated viscous energies. With the logarithmic wrapper of
[FND-10](#fnd-10) it works on logarithmic strain.

**Steps**

1. Wrapper. *Check:* exact for constant strain rate, whatever the step; `k = 0` returns the base law bit for bit.
2. Energies. *Check:* stored plus dissipated equals the work of `sv`.
3. A process that reports the ratio of viscous to total energy and warns above a set limit. *Check:* on a softening
   bar.
4. Application to the notched beam of [FR-05](#fr-05) and to [CL-06](#cl-06). *Check:* peak load converges as `tau`
   goes to zero; number of iterations against the unregularised law.

**Validation.** Constant strain rate `r` from rest: `sv = k tau r (1 - exp(-t/tau))` = 1.9989 MPa for `k` = 1000 MPa,
`tau` = 2 s, `r` = 1e-3 per second and `t` = 15 s, with three steps or three hundred.

**Risks.** Too much viscosity hides the failure load. The energy report of step 3 is part of the feature, not an
option. This does not cure mesh dependence.

**Implementation.** `ViscousStabilisation{3D,Axisymmetric2D,2D,1D}Law` in `applications/ConstitutiveLawsApplication/custom_constitutive/wrappers/`, for
any base law with the same number of components. Parameters `VISCOUS_STABILISATION_STIFFNESS` and `VISCOUS_STABILISATION_TIME`.
It works inside `LogarithmicStrain...Law`.

- Steps 1 and 2: validation value with 1, 3 and 300 steps in the four sizes; `k = 0` equal bit for bit; stored plus dissipated energy
  equal to the work (the dissipation is integrated exactly, the work `STRESS_WORK` with the trapezoidal rule); robustness suite.
- Step 3: `viscous_stabilisation_report_process` (`maximum_ratio`, `output_file`). In the first elastic steps the ratio is always large, because
  the total energy is small: the value at the end is the one to look at. It uses the new `ElementResultsUtilities::CalculateIntegral` of
  StructuralMechanicsApplication, which integrates any result of the integration points.
- Step 4: in a softening bar of `SmallStrainMuDamage` the excess of the peak load goes to zero in proportion to `tau` (2.9, 0.72 and 0.18 %).
  The bar needs the same iterations with and without the branch, so it does not show the gain in convergence. The notched beam
  is left for [FR-05](#fr-05) and the ductile case for [CL-06](#cl-06).
- In plane stress laws the branch has no stress from the strain of the thickness.

<a id="cl-22"></a>
### CL-22 · Two-branch law for polyethylene pipes

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | Low | S | 3 | [FND-07](#fnd-07), [FND-08](#fnd-08) | [FND-10](#fnd-10), [CL-02](#cl-02) | none |

**Why.** Polyethylene gas and water pipes creep, relax and keep permanent strain. The present laws cover only one of
the three effects at a time.

**Origin.** [Kichenin 1996](#ref-kichenin1996). Code_Aster: `KICHENIN_NL` (R5.03.36).

**Kratos today.** No such law. The generalised Maxwell law of CLA is linear.

**Formulation.** Two branches in parallel, with total strain as the input:

```text
branch 1:  linear elasticity (E_p, nu_p) + von Mises, yield stress s_c, linear kinematic hardening C       closed form
branch 2:  linear elasticity (E_v, nu_v) + dashpot   d eps_v/dt = ||s2||_d^(g-1) / eta^g  V : s2,    g = 1/n
           ||s||_d = sqrt( s : V : s ),   V: compliance operator of unit modulus with Poisson ratio nu_d
sigma = s1 + s2,    initial modulus = E_p + E_v
```

Branch 2 with backward Euler has one unknown, the ratio `x` between 0 and 1 of the final to the instantaneous stress
norm. The equation is monotonic, so a bracketed Newton is safe.

**Design.** `TwoBranchPolymerLaw3D`. Strain from [FND-10](#fnd-10) when strains exceed a few percent.

**Steps**

1. Branch 1. *Check:* cyclic loop against the closed form.
2. Branch 2. *Check:* relaxation formula below; `n = 1` equals the linear Maxwell law of CLA.
3. Sum and tangent. *Check:* robustness suite.
4. Temperature-dependent parameters. *Check:* no stress from a temperature change at zero load.
5. Pipe under pressure and squeeze-off. *Check:* permanent ovalisation after release.

**Validation.** Relaxation of branch 2 in uniaxial stress: `s^(1-g) = s_0^(1-g) + (g-1) E_v t / eta^g`. With `E_v` =
1000 MPa, `eta` = 20 (MPa, s), `n` = 0.25, `s_0` = 10 MPa: 0.8108 MPa after 100 s. Code_Aster tests: `ssnv267`
(viscous branch), `ssnv268` (plastic branch). Compare a tension-relaxation-unloading test with [Kichenin
1996](#ref-kichenin1996).

<a id="track-fr"></a>
## 7.3 Fracture, damage and fatigue (FR)

Kratos has no fracture-mechanics post-processing, no phase field and no fatigue counting tools. It does have cohesive
elements in Poro, a high-cycle fatigue law in CLA and good remeshing.

<a id="fr-01"></a>
### FR-01 · Energy release rate and stress intensity factors

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | M | 1 | none | none | [FR-02](#fr-02), [FR-11](#fr-11), [FR-13](#fr-13) |

**Why.** Energy release rate and stress intensity factors are the first thing asked of a cracked model. They are pure
post-processing, so they work with every existing solid element.

**Origin.** Domain integral with a virtual crack extension [Destuynder 1983](#ref-destuynder1983); interaction
integral [Yau 1980](#ref-yau1980). Code_Aster: `DEFI_FOND_FISS`, `CALC_G`, `POST_K1_K2_K3` (theory manuals R7.02.01,
R7.02.05).

**Kratos today.** Nothing.
`applications/StructuralMechanicsApplication/custom_elements/solid_elements/base_solid_element.cpp` already returns
strain energy, stress and strain at integration points.

**Formulation.** `theta` is a vector field, parallel to the crack plane, equal to the extension direction at the front
and zero outside a ring:

```text
G(theta) = integral [ sigma : (grad u . grad theta) - W div theta ] dV
         + integral [ (grad f . theta) . u + f . u div theta ] dV              body force
         - integral [ dW/dT (grad T . theta) ] dV                              temperature
         + integral over lips [ p ( u.n div_s theta ) + (grad p . theta) u.n ] dS   pressure p on the lips, u.n opening
         + inertia and initial-stress terms when present
integral along the front of G(s) theta(s).n ds = G(theta)    for a set of theta fields
```

*Along a 3D front*, choose `theta_i = phi_i(s) n(s)` with `phi_i` linear functions on front nodes, or Legendre
polynomials, and solve the small mass system for `G(s)`.

*Mode separation.* `g(u, v)` is the symmetric bilinear form with `g(u, u) = G(u)` and `v_I`, `v_II`, `v_III` are the
asymptotic fields for unit intensity factors:

```text
K_I = E/(1-nu^2) g(u, v_I),   K_II = E/(1-nu^2) g(u, v_II),   K_III = 2 mu g(u, v_III)
Irwin:  G = (1-nu^2)/E (K_I^2 + K_II^2) + K_III^2 / (2 mu)           plane strain; use 1/E in plane stress
```

*T-stress*, the constant stress parallel to the crack: from the mean `u_t` of the two lips behind the front, `T = E' (
u_t(r) - u_t(0) ) / r`, extrapolated to `r = 0`. It ranks specimens by constraint.

*Modal superposition.* For a crack that stays open, `K(s,t) = sum_i q_i(t) K_i(s)` with one static run per mode. It
stops being valid as soon as the lips touch, so the process must check the opening.

**Design**

- `CrackFrontUtility`: from a sub model part with front nodes and the two lips, builds the ordered front, local bases,
  curvilinear abscissa and distances.
- `ThetaMethodProcess` (C++ with Python factory): reads the front and ring radii, integrates over elements with
  `block_for_each`, writes `G`, `K_I`, `K_II`, `K_III` along the front to JSON or CSV.
- A displacement-extrapolation process as a cheap second estimate.
- A utility that moves mid-side nodes to quarter points at the front [Barsoum 1976](#ref-barsoum1976).

```json
{
    "python_module": "compute_energy_release_rate_process",
    "Parameters": {
        "model_part_name"  : "Structure",
        "crack_front_part" : "Structure.CrackFront",
        "crack_lips_part"  : "Structure.CrackLips",
        "ring_radii"       : [0.1, 0.3],
        "symmetry"         : false,
        "smoothing"        : {"type": "legendre", "degree": 5},
        "compute_modes"    : true
    }
}
```

**Steps**

1. Front utility. *Check:* order, length and normals for a straight, a circular and an elliptic front.
2. 2D `G`. *Check:* centre crack below within 1 % and independent of the ring to 1 %.
3. 2D modes. *Check:* inclined crack below; Irwin's formula closes to 1 %.
4. 3D `G(s)` with both smoothings. *Check:* penny-shaped crack.
5. 3D modes. *Check:* lens or inclined penny crack.
6. Thermal and body-force terms. *Check:* same `G` for a crack loaded by temperature and by the equivalent stress.
7. Quarter-point tool. *Check:* the error of the displacement extrapolation drops by an order of magnitude on a coarse
   mesh. The domain integral is already accurate there and should hardly change.
8. Lip pressure and T-stress. *Check:* pressure on the lips equals remote tension of the same size; `T` below.
9. Large strain and plasticity: provide `J` under monotonic load with the same integral. Print an indicator of lost
   proportionality, `1 - |s : ds| / (|s| |ds|)`, at the points of the ring. For unloading and residual stress see
   [FR-13](#fr-13).

**Validation**

| Case | Data | Reference |
|---|---|---|
| Penny crack, tension (`sslv134a`) | `E` = 2e11, `nu` = 0.3, `a` = 2, `sigma` = 1e6 | `G = 4 (1-nu^2) sigma^2 a / (pi E)` = 11.5865 |
| Inclined crack, 37 degrees (`sslp313a`) | `a` = 1e-3, `sigma` = 1e8, `E` = 2e11, plane stress | `K_I` = 3.57497e6, `K_II` = 2.69393e6, `G` = 100.188 |
| Centre crack | `a` = 100, width 1000 (mm), 100 MPa | `K_I = sigma sqrt(pi a / cos(pi a / W))` = 1817.5 MPa sqrt(mm) |
| Interface crack (`sslp314a`) | see literature | `G` = 85.46 |
| T-stress, remote tension `sigma` | through crack; penny crack | `-sigma`; `-sigma (1 + 2 nu)/2` |

Code_Aster test for the modal route: `sdls114`.

**Implementation.** `CrackFrontUtility` and `compute_energy_release_rate_process` in `applications/StructuralMechanicsApplication`. The
header of the utility has the equations and the settings.

- The integral is linear in `theta`, so it is computed once for each node, and then used for every ring and function of the
  front. It has body force, temperature, inertia, and any load in the lips, for `G` and for the intensity factors. In
  axisymmetric models the result is for each unit of length of the front.
- The system for `G(s)` uses the functions of the front as the mesh interpolates them. With the exact functions there is an
  error of 10 % at the ends with polynomials and six elements in the front.
- In curved fronts the asymptotic solutions are not in equilibrium. The missing terms are added with the curvature of the
  front: without them `K_I` of the penny crack changes 2 % to 3 % with the ring, and with them it is within 0.3 %.
- The intensity factors need a surface integral where the front ends, also in the planes of symmetry. Without it the
  value of `K_II` at the end of a penny crack with shear has an error of 50 %, and now it is about 2 %. `G` does not need it if the end
  is free or a plane of symmetry. It is not valid with other prescribed displacements in the end.
- The T-stress uses the interaction integral with a force in the front, instead of the displacement of the lips, and the
  strain along the front.
- With `"accumulated_work"` it is the `J` integral, also with large displacements. The indicator of proportionality is an
  average in the ring weighted with the stress, because the maximum is given by points without stress.
- Modes: `CalculateModes` gives the intensity factors of each vibration mode, with its inertia, to combine them. The
  opening is checked with the sign of `K_I`, with a warning in the process.
- Linear functions in every node of a curved front give oscillations near the ends (4 %). Use polynomials or fewer points.
- Checks (`tests/test_crack_front.py`): centre crack, 1 %, in linear and quadratic elements; inclined crack, 1 %; penny
  crack, `G` 1 % and `K_I` 1 % in axisymmetric models, and in 3D `G` 4 % and `K_I` 2 %; penny crack with shear, `K_II` and
  `K_III` within 2.5 % of the largest one; the three modes in a rotated block; pressure in the lips; temperature, body force and
  large displacements against the change of energy with the size of the crack; modes against the static solution; `J`
  in three rings with plasticity, 1 %.
- Quarter points: with elements of `a / 10` the error of the displacement extrapolation goes from 22 % to 4 %, which is five
  times and not ten.
- Defect found and fixed: `ThermalLinearPlaneStrain` and `ThermalLinearPlaneStress` gave the features of a 3D law.
- Not done: the interface crack, where only `G` has sense, MPI, and the comparison with the tests of Code_Aster other than
  their published reference values.

<a id="fr-02"></a>
### FR-02 · Fatigue crack growth with remeshing

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, Meshing | High | L | 2 | [FR-01](#fr-01) | [FR-09](#fr-09), [FR-14](#fr-14) | none |

**Why.** Life of cracked components. Together with MMG, Kratos can follow a growing crack by remeshing, with no
enriched elements.

**Origin.** Paris law; maximum hoop stress [Erdogan & Sih 1963](#ref-erdogansih1963). Code_Aster: `PROPA_FISS`.

**Kratos today.** `applications/MeshingApplication/python_scripts/mmg_process.py` can cut a mesh along a level set and
map variables. Poro has fracture propagation tools tied to the GiD pre-processor.

**Formulation**

```text
da/dN = C dK_eq^m,   optional threshold and stress ratio (Walker, Forman)
kink angle:   phi = 2 atan( 1/4 ( K_I/K_II - sign(K_II) sqrt( (K_I/K_II)^2 + 8 ) ) )
front point advance:  da_i = da_max ( dK_i / dK_max )^m,    dN = da_max / ( C dK_max^m )
```

**Design.** The crack is a surface mesh of its own, kept separate from the solid mesh. Each step: solve, get `K`
([FR-01](#fr-01)), extend the surface, compute the discontinuous level set, let MMG split the solid along it,
duplicate the nodes of the lips with `split_internal_interfaces_process.h`, refine around the front, and solve again.

**Steps**

1. Crack surface object and extension. *Check:* a circular front with uniform `K` stays circular.
2. 2D loop with straight growth. *Check:* cycles below.
3. Kinking in 2D. *Check:* path in the single-edge notched beam under mixed mode.
4. 3D planar crack. *Check:* an elliptic crack tends to a circle.
5. 3D non-planar crack. *Check:* surface remains valid; the split never leaves lost elements.
6. Restart: the crack surface and cycle count are saved.

**Validation**

- Kink angle in pure mode II: 70.53 degrees.
- Cycles from `a0` = 1 mm to 10 mm in an infinite plate, `C` = 1e-12, `m` = 3, stress range 100 MPa (units MPa, mm):
  `N = ( a^(1-m/2) - a0^(1-m/2) ) / ( C (dS sqrt(pi))^m (1 - m/2) )` = 245 593.
- Code_Aster tests: `sslp318`, `sslp319`, `sslp320a` to `d`.

**Risks.** MMG may fail when the crack comes near a boundary. Keep the last good state and allow a manual restart.

**Implementation.** Done in SMA with `CrackInsertionUtility` (`custom_utilities/crack_insertion_utility.h`) and `FatigueCrackGrowth` (`python_scripts/fatigue_crack_growth.py`). Tests: `tests/test_fatigue_crack_growth.py`.

- The design changed. The level set mode of the MMG process of Kratos replaces the references of the elements, so the materials and the sub model parts would be lost. Now the edges are bisected where they cross the crack and its
  front, or a near node is moved there, and then the nodes of the lips are duplicated. The front is exactly made of edges. The refinement near the front bisects the longest edges, and MMG is optional (`"mmg_refinement"`): the
  intensity factors are the same with both, and in a block of 100 mm with a crack of 6 mm MMG needed 10 times more time.
- As the material is elastic, each step starts from the mesh without crack, so nothing has to be interpolated, and a failed step does not lose the last good state. It is tried again with other sizes, and then the analysis stops.
- Cycles from 1 mm to 10 mm: within 1 % of 245 593, with increments of 0.5 mm. Kink with only mode II: 70.53 degrees, within 0.6. Ellipse of 8 x 4: the intensity factors are within 4 % of the exact ones, and it tends to a circle.
  Half coin in a side: 1.04 in the deepest point and 1.22 in the side, as in the literature. Coin at 45 degrees: 138.0 and 162.4 for 138.2 and 162.6, and after five steps it is turning to the normal of the tension.
- An edge crack can go through all the plate. With a ring larger than the rest of the section the results have no meaning, so a fracture toughness should be given.
- After a kink, the ring of the domain integral is only valid in the new part of the crack, so by default its radius is less than the increment, and the size of the elements is a quarter of it.
- `K_III` changes the velocity but not the direction: the front does not divide in facets. In the coin at 45 degrees it does not go to zero.
- The law uses the maximum load and the load ratio, so the loads must be proportional. There is no retardation after overloads.
- Only meshes of linear triangles and tetrahedra, which become quadratic in the analysis. There are no crossings between cracks.

<a id="fr-03"></a>
### FR-03 · Interface elements in SMA and a shared cohesive library

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, CLA | High | M | 2 | [FND-01](#fnd-01) | [FR-07](#fr-07) | [FR-04](#fr-04), [FR-11](#fr-11), [FR-12](#fr-12) |

**Why.** Delamination, adhesive joints and discrete cracks need interface elements in SMA. Today a user must load a
poromechanics application, and its laws have the limits of [FND-01](#fnd-01).

**Origin.** [Hillerborg 1976](#ref-hillerborg1976), [Camanho 2003](#ref-camanho2003), [Turon 2006](#ref-turon2006),
[Park 2009](#ref-park2009). Code_Aster: elements `*_JOINT`, laws `CZM_EXP_REG`, `CZM_LIN_REG`, `CZM_EXP_MIX`,
`CZM_OUV_MIX`, `CZM_TAC_MIX`, `CZM_TRA_MIX`, `CZM_FAT_MIX`, `CZM_LAB_MIX` (steel-concrete bond), newer `CZM_TURON` and
`CZM_ELAS_MIX` (R7.02.11, R7.02.21).

**Kratos today.** Interface geometries in the core;
`applications/DamApplication/custom_elements/small_displacement_interface_element.hpp`; Poro U-Pw interface elements;
Geo line and surface interface elements; six cohesive laws in Poro; `TractionSeparationLaw` for composites in CLA.

**Formulation**

```text
internal force:  integral over mid-surface of  B^T R^T t(delta) dS,    delta = R [[u]]   (normal, two tangents)
bilinear law:    t = (1 - d) K delta (no damage under closing contact),
                 d = delta_f (delta_m - delta_0) / ( delta_m (delta_f - delta_0) )
mixed mode:      delta_m = sqrt( <delta_n>^2 + delta_s^2 ),
                 Benzeggagh-Kenane: G_c = G_Ic + ( G_IIc - G_Ic ) B^eta,    B = G_shear / G_total
onset:           (t_n/s_n)^2 + (t_s/s_s)^2 = 1   or   s_c^2 = s_n^2 + ( s_s^2 - s_n^2 ) B^eta
fatigue:         extra damage rate linked to da/dN = C dG^m
```

The second onset rule uses the same exponent as propagation. The damage surfaces then stay nested when the mode mix
changes during loading; with the first rule a point can heal, which is not physical. Offer both, with the second as
default.

*Mesh rule.* At least four to five elements in the cohesive zone, whose length is about `E G_c / ((1 - nu^2) s_c^2)`.
The insertion process should print this length and the element size. When symmetry leaves only one lip in the model,
`G_c` must be halved.

Integration: Newton-Cotes (nodal) points avoid the traction oscillations that Gauss points cause with a stiff
interface.

**Design.** Move the laws to CLA under a common base `CohesiveLaw` whose strain vector is the opening in local axes.
Keep the Poro names registered as aliases. Add `SmallDisplacementInterfaceElement` to SMA with 2D4N, 2D6N, 3D6N, 3D8N,
3D12N and 3D16N, and a large-rotation version that takes the local frame from the deformed mid-surface. Check the name
clash with the Dam element. A process creates zero-thickness elements between two sub model parts.

**Steps**

1. Survey differences between the Dam, Poro and Geo elements. *Check:* a table in the pull request justifies one base.
2. Element with an elastic law. *Check:* patch test; correct stiffness for a rotated interface.
3. Moved laws. *Check:* Poro tests unchanged.
4. Mixed-mode bilinear law with consistent tangent, including the coupling terms. *Check:* mode I, II and a 45 degree
   path give `G_Ic`, `G_IIc` and the mixed value; damage never decreases on a path that turns from mode I to mode II.
5. PPR law. *Check:* symmetry of the tangent, limits of the exponent.
6. Insertion process. *Check:* no change of an elastic solution as `K` grows.
7. DCB, ENF and mixed-mode bending. *Check:* below, with at least three elements in the process zone.
8. Fatigue extension. *Check:* reproduces the input Paris line.

**Validation.** Double cantilever beam: `P_c = sqrt(b E I G_c) / a` and `delta = 2 P a^3 / (3 E I)`, so 140.3 N and
2.97 mm for `E` = 70 GPa, `b` = 25, arm height 3, `a` = 50 mm, `G_c` = 0.5 N/mm. Code_Aster tests: `ssnp118`
(one-element energies), `ssna112a` (pull-out).

**Risks.** Snap-back at propagation: use [FR-07](#fr-07) or viscous regularisation, and report the viscous energy.

**Implementation.** SMA: `SmallDisplacementCohesiveElement{2D4N,2D6N,3D6N,3D8N,3D12N,3D16N}`, `LargeRotationCohesiveElement` with the same geometries, `AxisymSmallDisplacementCohesiveElement{2D4N,2D6N}`, `InterfaceInsertionUtility` and
`insert_interface_elements_process`. CLA: `CohesiveLaw<TModel, 2|3>` with the laws `LinearCohesive`, `MixedModeBilinearCohesive` and `ParkPaulinoRoeslerCohesive` (`2D` and `3D`), and `cohesive_fatigue_process`. Core: the three linear interface
geometries were not registered, so a model with them could not be restarted. Tests in CLA: `test_cohesive_laws.py` and `test_cohesive_interfaces.py`.

- **One base (step 1).** The Dam and Poro elements have the strain "sliding, then normal" and Gauss points; the ones of Geo have their own geometry and licence, and the normal first. The new element follows the order of Dam and Poro, with nodal points. Its
  name is different from the one of this design because Dam already has `SmallDisplacementInterfaceElement`.
- **The laws of Poro were not moved (change of step 3).** Its users would have to compile CLA. They work in the new element as they are, which is tested. The Poro and Dam tests do not change.
- **Large rotations.** The force and the matrix are the first and second derivatives of one potential, so the matrix includes the change of the axes.
- **Mixed mode.** With different penalties, the energy is right for any change of mode only if `K_s / K_n = G_I s_s^2 / (G_II s_n^2)` (Turon 2010). This is the default of `COHESIVE_SHEAR_STIFFNESS`. The PPR tangent is symmetric while no mode is truncated to zero.
- **Double cantilever beam.** The peak is 124 N and not 140.3 N, because the arms rotate at the front of the crack. The branch after it agrees within 1.5 % with `P = (b E I G_c)^(3/4) sqrt(2 / (3 E I delta))`, which does not need the crack length.
- **Modes II and mixed (change of step 7).** Arms with end moments replace ENF and mixed-mode bending. The energy does not depend on the crack length, so the critical load is exact: with 0, 30, 50, 70 and 100 % of mode II the crack does not grow at 0.94 of
  the critical moment, and grows along the whole model at 1.07. ENF gave the critical energy at the peak (1.48 against 1.5 N/mm), but its branch after the peak is almost vertical and needs [FR-07](#fr-07).
- **Fatigue (step 8).** With the formulas of the process zone length of the literature the growth was from 0.3 to 0.5 of the Paris law in these thin arms, and it also changed with the load. Two changes solve it: the energy of a point is the work of its
  tractions and not the area of the static curve, and the process measures the length of the zone in each step. Now the growth is from 1.00 to 1.12 of the input line, for two loads and two exponents. The process needs one crack front per model part.
- The quadratic interface geometries have no cell type in the VTK output.

Not done: `ENF` and mixed-mode bending specimens, the pull-out of `ssna112a` and the other Code_Aster tests, and the regularised and mixed (Lagrangian) laws of its list.

<a id="fr-04"></a>
### FR-04 · Mixed interface element with exact initial rigidity

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | L | 3 | [FR-03](#fr-03), [FR-07](#fr-07) | none | none |

**Why.** The elements of [FR-03](#fr-03) need a penalty stiffness before cracking, which softens the structure or
spoils conditioning. A mixed formulation has none, so potential cracks can be placed everywhere.

**Origin.** [Lorentz 2008](#ref-lorentz2008). Code_Aster: elements `*_INTERFACE`, laws `CZM_*_MIX`.

**Formulation**

```text
L(u, delta, lam) = W_bulk(u) + integral [ psi(delta) + lam . ([[u]] - delta) + r/2 | [[u]] - delta |^2 ] dS
stationary in u and lam at nodes; delta eliminated at each integration point from
     lam + r ( [[u]] - delta )  in  d_psi(delta)            (initially rigid: delta = 0 while |tau| < critical)
spaces: u quadratic, lam linear on the interface
```

The solution for `delta` is unique when `r` exceeds the largest softening slope of `psi`. Write `r = c s_c^2 / (2
G_c)`: linear softening needs `c > 1`, an exponential law `c > 2`; code_aster uses 100 by default.

*Integration.* A reduced rule on the interface satisfies the inf-sup condition better, but can give zero pivots on
symmetry planes. Offer the full and the reduced rule.

**Steps**

1. 2D element. *Check:* the elastic problem has zero opening to solver precision, for any `r`.
2. Linear and exponential softening. *Check:* energy per area.
3. 3D elements. *Check:* inf-sup behaviour on refined meshes (no checkerboard in `lam`).
4. Solver: indefinite matrix. *Check:* works with the direct solvers and the block solver settings documented.
5. Crack path chosen among many interfaces. *Check:* independence from `r` over two decades.

**Validation.** DCB of [FR-03](#fr-03) without initial compliance error. Code_Aster tests (R3.06.13, R7.02.11):
`ssnp118` (mixed versions), `ssnp162`.

<a id="fr-05"></a>
### FR-05 · Phase-field fracture (AT1, AT2, PF-CZM)

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, CLA | High | L | 2 | [FND-07](#fnd-07) | [FR-07](#fr-07) | [FR-06](#fr-06) |

**Why.** Crack initiation, branching and merging without tracking a surface. The method is now widely used in the
literature, and Kratos does not have it.

**Origin.** [Bourdin & Francfort & Marigo 2000](#ref-bourdinfrancfortmarigo2000), [Miehe & Hofacker
2010](#ref-miehehofacker2010), [Wu 2017](#ref-wu2017). Not in the Code_Aster snapshot as such; its gradient damage
models are close relatives.

**Formulation**

```text
Pi = integral [ g(d) W+(eps) + W-(eps) ] + (G_c / c_0) integral [ a(d)/l + l |grad d|^2 ] - loads,    0 <= d <= 1
AT2:     a = d^2,          c_0 = 2,     g = (1-d)^2
AT1:     a = d,            c_0 = 8/3,   g = (1-d)^2           elastic stage before damage
PF-CZM:  a = 2d - d^2,     c_0 = pi,    g = (1-d)^p / ( (1-d)^p + a1 d (1 + a2 d + a3 d^2) )
         a1 = 4 E G_c / (pi l f_t^2),   linear softening: p = 2, a2 = -1/2, a3 = 0
damage equation:  g'(d) H + (G_c / c_0) ( a'(d)/l - 2 l lap d ) = 0
irreversibility:  H = max over time of W+   or a bound constraint d >= d_old
```

Energy splits: none, volumetric-deviatoric, spectral, no-tension. PF-CZM is the default for engineering use because
its strength does not depend on `l`.

**Design**

- Nodal variable `CRACK_PHASE_FIELD`; element family `PhaseFieldDamageElement` (2D3N, 2D4N, 3D4N, 3D8N) for the scalar
  equation.
- CLA law wrapper `PhaseFieldDegradedLaw` over an elastic law: splits the energy, applies `g(d)`, returns `W+` and
  `H`.
- Python solver `phase_field_fracture_solver.py`: alternate minimisation, reusing two existing Kratos solving
  strategies; one or many passes per step; Aitken or line-search acceleration; a monolithic option through
  [FR-07](#fr-07) later.
- Bounds: `H` first, then a reduced-space active-set method for AT1.
- Remeshing along the crack with MMG, metric based on `d`.

```json
{
    "solver_type"             : "phase_field_fracture",
    "phase_field_settings"    : {
        "model"               : "pf_czm",
        "length_scale"        : 0.01,
        "energy_split"        : "spectral",
        "irreversibility"     : "history_field",
        "staggered_tolerance" : 1.0e-4,
        "max_staggered_iterations": 200
    }
}
```

**Steps**

1. Scalar element alone with a prescribed `d = 1` line. *Check:* profile `exp(-|x|/l)` for AT2 and dissipated energy
   `G_c` within the known `h/l` error.
2. Law wrapper. *Check:* homogeneous response and strength below.
3. Alternate solver. *Check:* total energy never increases during the iterations of a step.
4. Single-edge notched plate, tension and shear. *Check:* load curve and path of [Miehe & Hofacker
   2010](#ref-miehehofacker2010).
5. AT1 with bounds. *Check:* exact elastic stage.
6. PF-CZM. *Check:* peak load independent of `l` over a factor 4.
7. Adaptive mesh. *Check:* same curve as the uniform mesh with far fewer elements.
8. Dynamics with the Bossak or explicit scheme. *Check:* branching test of a pre-notched plate.

**Validation.** One-dimensional strength for `E` = 210 GPa, `G_c` = 2.7 N/mm, `l` = 0.015 mm: AT2 `9/16 sqrt(E G_c /
(3 l))` = 1996.7 MPa; AT1 `sqrt(3 E G_c / (8 l))` = 3765.0 MPa. Homogeneous AT2: `d = 2W / (2W + G_c/l)`.

**Risks.** Slow staggered convergence near unstable growth, and cost: `h <= l/2` is needed around the crack. Crack
widths come from [FR-14](#fr-14), not from the field itself.

**Implementation.** `PhaseFieldDamageElement` (any linear or quadratic solid geometry), `PhaseFieldModel` (AT1, AT2, PF_CZM with linear, exponential or Cornelissen softening) and `PhaseFieldUtility` in `StructuralMechanicsApplication`; the laws `SmallStrainPhaseField{3D,PlaneStrain2D,Axisymmetric2D}Law` in `ConstitutiveLawsApplication`; the solver `phase_field_fracture_solver.py` (static, implicit and explicit dynamics) and `PhaseFieldFractureAnalysis` for the adaptive mesh. Tests: `test_phase_field_fracture.py` (the long ones in the validation suite) and `test_phase_field_laws.py`.

- **Law.** One elastic law with five splits (none, volumetric-deviatoric, spectral, no-tension and Rankine, which is the default of PF_CZM), in place of a wrapper over any elastic law. Plane stress is `PlaneStressReduction2DLaw` over the 3D one.
- **Results.** Profiles and crack energy within 0.6 % of theory; homogeneous strengths within 1 % of the three formulas; `d = 2W/(2W + G_c/l)` within 1e-6; with the bound and without acceleration each pass reduces the energy; tension and shear paths of the notched plate like the published ones. The comparison with the published load curves was only by eye.
- **Length scale of PF_CZM.** With the history field there is a limit that is stricter than the usual convexity one: `a1 >= p + a2 + 1/2` (2 for linear softening, so `l <= 0.64 E G_c / f_t^2`). Below it the phase field grows without load where the energy is the one of the threshold, and a plate broke at 70 % of its load. It is checked. With lengths over a factor 4 the maximum load of the notched plate changes less than 12 % (6.6 % for 0.03, 0.015 and 0.0075).
- **Acceleration.** Aitken needs up to three times fewer passes before the rupture, and there is no clear gain in the step where the plate breaks (50 to 200 passes). If they are not enough, the step is returned as not converged.
- **Adaptive mesh.** With bisection of the longest edges (`SimplexMeshEditor`, taken from `CrackInsertionUtility`) and not MMG, because it keeps the state of the elements that do not change. Linear triangles and tetrahedra only; only the triangles are tested. The criterion needs the driving energy and not only the phase field, or a coarse mesh gives a load that is too high. `LocalRefineTriangleMesh` of `MeshingApplication` was not used: it does not update the conditions of the sub model parts, nor the elements in them that are divided to close the mesh.
- **Branching.** The crack of the plate with 1 MPa divides in two symmetric branches with Bossak and with central differences. The velocity of the tip is below 0.6 times the one of the Rayleigh waves.
- **Not done.** Monolithic solution; axisymmetric element of the phase field (the law exists); thermal strains; MPI. With the hybrid form or the Rankine split, a closed crack does not resist compression, and with "none" cracks also open in compression.

<a id="fr-06"></a>
### FR-06 · Gradient damage

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA, CLA | Medium | L | 3 | [FND-08](#fnd-08), [FR-05](#fr-05) | [FR-07](#fr-07), [CL-19](#cl-19) | none |

**Why.** Damage and softening plasticity need an internal length. Kratos has only an integral nonlocal model in Poro
and Dam. A gradient model fits the finite element structure better and is easier to parallelise.

**Origin.** [Peerlings 1996](#ref-peerlings1996); [Lorentz & Godard 2011](#ref-lorentzgodard2011), [Lorentz
2017](#ref-lorentz2017). Code_Aster: `GRAD_VARI` (R5.04.01), `3D_GRAD_EPSI`, laws `ENDO_SCALAIRE` (R5.03.25) and
`ENDO_FISS_EXP` (R5.03.28), and an incompressible version with log strain. `ENDO_LOCA_EXP` and `ENDO_LOCA_TC` look
similar but are local laws ([CL-19](#cl-19)).

**Formulation**

```text
Stage 1 (implicit gradient):   e - c lap e = eps_eq(eps),  natural boundary conditions;  D = D( max e )
Stage 2 (gradient of the internal variable a):
    min over u, a:  integral [ W(eps(u), a) + c/2 |grad a_h|^2 + lam (a_h - a) + r/2 (a_h - a)^2 ]
    a_h, lam: nodal fields;   a: local, solved at each integration point with driving term  lam + r a_h
```

Stage 2 keeps the local law nearly unchanged: it receives a modified driving force `phi = lam + r a_h` and adds `r a`
to its criterion. The same elements then serve damage, plasticity and the GTN law.

*A scalar law with closed-form results* for stage 2, damaged stiffness `A(a) E`:

```text
A(a) = ( (1-a) / (1 + g a) )^2,   dissipation k a + (c/2) |grad a|^2
k = 3 G_f / (4 D),   c = 3 D G_f / 8,   g = 3 E G_f / (4 s_y^2 D) - 1          D: half width of the band
final profile in 1D:  a(x) = (1 - |x|/D)^2,        no snap-back of the crack response for g >= 2.8 (R5.03.25)
```

**Design.** Stage 1 reuses the scalar element of [FR-05](#fr-05). Stage 2 adds `SmallDisplacementGradientElement` with
displacement quadratic, `a_h` and `lam` linear, integrated with the points of the linear element to avoid stress
oscillations, and an abstract `NonlocalLaw` interface with `phi` in and `a` out.

**Steps**

1. Stage 1 with [CL-05](#cl-05). *Check:* bar with a weak zone gives the same curve for four meshes.
2. Mixed-mode beam. *Check:* path independent of the mesh orientation.
3. Stage 2 with the scalar law above. *Check:* profile, dissipated energy `G_f` and strength `s_y`, with three to ten
   elements in the band.
4. Behaviour at full damage. *Check:* band width does not keep growing; compare both stages.
5. Plasticity with a softening `R(p)`. *Check:* shear band width scales with `sqrt(c)`.
6. Interface for [CL-09](#cl-09).

**Validation.** Code_Aster test `ssnl125a` is the best first case (bar, `E` = 30000 MPa, strength 3 MPa, `G_f` = 0.1
N/mm, half band 50 mm, which gives `g` = 4 and `c` = 1.875 N). Others: `ssnv223`, `ssnv234`, `ssnp168`.

<a id="fr-07"></a>
### FR-07 · Path-following framework and IMPL-EX

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | Core | High | M | 2 | [FND-02](#fnd-02) | [FND-12](#fnd-12) | [FR-04](#fr-04), [DY-14](#dy-14) |

**Why.** Softening, debonding and collapse often have snap-back, where neither load nor displacement control works. A
general framework lets the user control the quantity that always increases, such as crack opening or dissipated
energy.

**Origin.** [Crisfield 1981](#ref-crisfield1981), [Gutierrez 2004](#ref-gutierrez2004), [Verhoosel
2009](#ref-verhoosel2009), [Lorentz & Badel 2004](#ref-lorentzbadel2004), [Oliver 2008](#ref-oliver2008). Code_Aster:
options `DDL_IMPO`, `LONG_ARC`, `SAUT_IMPO`, `DEFORMATION`, `PRED_ELAS`, `ANA_LIM`.

**Kratos today.** `ArcLengthStrategy` with one constraint ([FND-02](#fnd-02)); a displacement-control condition and
process in SMA.

**Formulation**

```text
R(u, lam) = f_int(u) - f_0 - lam f = 0,    c(u, lam) = 0
du = du_R + d_lam du_f,   K du_R = -R,   K du_f = f            one factorisation, two solves
d_lam = - ( c + c_u . du_R ) / ( c_lam + c_u . du_f )
```

| Control | Constraint `c` |
|---|---|
| Arc length | `du_n . du_n + psi^2 d_lam_n^2 (f . f) - dl^2` |
| One degree of freedom, or a weighted sum | `w . du_n - ds` (covers crack mouth opening and mean opening) |
| Largest strain increment | `max over points of ( eps_n . d_eps ) / norm(eps_n) - ds` |
| Dissipation (secant unloading) | `1/2 ( lam_0 f . du_n - d_lam_n f . u_0 ) - d_tau` |
| Elastic predictor, plasticity | value of the yield function of the trial state at the most loaded point, `max f_el(lam) = ds` |
| Elastic predictor, damage | `f_el(lam, d_n + d_tau) = 0` at the most loaded point, so `d_tau` is the damage increment |

`du_n` and `d_lam_n` are totals over the step. Switch from displacement to dissipation control when dissipation
starts.

The two "most loaded point" controls are piecewise linear in `lam` after linearising each point. Their solution is
found by intersecting one interval per point, in one pass over the mesh. When two values of `lam` are possible, test
both and keep the one with the smaller residual; the angle rule of the arc length fails at a load reversal.

*IMPL-EX* is an alternative with no iterations: the internal variable is extrapolated linearly from two steps to
compute the stress, so the step is linear, and corrected implicitly at its end. CLA uses it in two damage laws.

**Design.** `PathFollowingStrategy` in the core with an abstract `PathConstraint` (`Value`, `Derivative`,
`InitialDirection`) and one class per row. Loads are given as a fixed part and a scaled part. IMPL-EX becomes a mix-in
that any scalar-damage or plastic law can use, with an error measure that drives the step size.

**Steps**

1. Constraint interface, arc length and linear form. *Check:* truss of [FND-02](#fnd-02) with both.
2. Dissipation control and switching. *Check:* bar below.
3. Strain and elastic-predictor controls. *Check:* notched beam with crossing cracks.
4. Step adaptation from the iteration count. *Check:* no user tuning on five test problems.
5. Limit points against bifurcations: detect a negative pivot and report it. *Check:* perfect and imperfect column.
6. IMPL-EX mix-in. *Check:* the difference from the implicit solution with the same steps falls quadratically while
   damage grows smoothly, and linearly across its onset; no divergence. Step rule: `dt_new = Tol dt min over points
   (1/d_alpha)`, kept between 0.5 and 1.2 times the last step.
7. JSON interface, restart and documentation.

**Validation.** Bar of length `L` with one cohesive crack and linear softening: snap-back occurs when `L > 2 E G_f /
f_t^2`, which is 666.7 mm for `E` = 30000, `G_f` = 0.1, `f_t` = 3 (N, mm). The computed branch must have slope
`d(elongation)/d(sigma) = L/E - w_c/f_t`, with `w_c = 2 G_f/f_t`. Code_Aster tests (R5.03.80, R5.03.81): `ssnv147a`,
`ssnv168a`, `ssls126b`, `ssnl134a`, `ssnl137a`.

**Implementation.** Core: `PathFollowingStrategy` (`kratos/solving_strategies/strategies/path_following_strategy.h`) with the constraints of
`kratos/solving_strategies/path_constraints/`, and `ProportionalLoadsUtility`, which `ArcLengthStrategy` also uses. Each iteration has one
factorisation and two solves, if the linear solver can reuse it. The structural solver has it as `"type" : "path_following"`, and its README
describes the settings. Constitutive laws: the function of the elastic predictor in the von Mises law with isotropic hardening, the Mazars and mu damage laws and
the mixed-mode bilinear cohesive law, and `IMPLEX_INTEGRATION` in the two damage laws, von Mises and the Lemaitre creep.

Tests: `applications/StructuralMechanicsApplication/tests/test_path_following.py` (snap-through of a truss with four controls, limit points, bifurcation of a
perfect column, and an imperfect one compared with the elastica, constant loads, prescribed movements, master-slave constraints, restart) and
`applications/ConstitutiveLawsApplication/tests/test_path_following_laws.py` (bar with a cohesive crack shorter and longer than the length of the snap-back with three controls, whose
slope is the one of the theory; notched beam with snap-back; strips with damage and plasticity; IMPL-EX).

Learned:

- The angle rule fails at the sharp peak of the bar, and the smallest residual alone goes back along the elastic branch, which is also in equilibrium. The strategy excludes the
  candidates that are the opposite of the last step, then it takes the smallest residual, and the angle if both are similar.
- After a converged step the tangent of a damage law can be the one of the unloading. With it, the dissipation control found a solution with the crack closed. Each step
  starts with 1e-6 of the last increment, which gives the tangent of the loading.
- The increment of the damage is not a good step for cohesive laws: with a large initial stiffness the damage is almost one just after the onset. The step
  is the increment of the opening relative to the one of the softening. Broken points do not count, otherwise a crack cannot advance.
- The check with crossing cracks was replaced by a beam with one vertical crack, with two controls. The five problems of the step adaptation are the truss, the bar, the beam and the two strips.
- IMPL-EX: the error is quadratic in the flow and linear at the onset in a material point. In a strip with softening the error after the peak decreases only by 1.5
  when the steps are halved, because all the elements have an extrapolated damage at the onset. The rule of the step is the `event_step_controller` with a limit on `IMPLEX_INCREMENT`.
- The detection of critical points needs a symmetric matrix, and it uses the one of the last iteration, so its resolution is one step.

<a id="fr-08"></a>
### FR-08 · Local approach to fracture: Beremin, Rice-Tracey, Bordet

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | S | 1 | none | [CL-01](#cl-01), [EL-03](#el-03) | none |

**Why.** Failure probability by cleavage and void growth from ordinary elastoplastic results. Short to write, useful
for pressure vessel steels, and needed to interpret [CL-09](#cl-09).

**Origin.** [Beremin 1983](#ref-beremin1983), [Rice & Tracey 1969](#ref-ricetracey1969), [Bordet
2005](#ref-bordet2005). Code_Aster: `POST_ELEM` options `WEIBULL` and `RICE_TRACEY`, `POST_BORDET`; newer
`POST_BEREMIN` with a threshold, and an energy criterion for notches, `CALC_GP` (R7.02.06, R7.02.09, R7.02.16).

**Formulation**

```text
Weibull stress:   sw = [ sum_i  max_t ( s1 exp(-e1p/2) )^m V_i / V_0 ]^(1/m)      max over times with dp/dt > 0
probability:      P = 1 - exp( -(sw / s_u)^m ),      s_u may depend on temperature: then use s1/s_u(T) in the maximum
threshold:        replace s1 by <s1 - s_th>,   or keep s1 and restrict the volume to s1 > s_th      two different laws
void growth:      ln(R/R0) = integral 0.283 sign(s_m) exp( 1.5 |s_m| / J ) dp
Bordet:           sb^m = 1/V_0 integral over V, integral over dp of
                         y ( s1^m - s_th^m ) exp( -y p / p_0 ),    y = s_y(T, dp/dt) / s_y0,    only while s1 > s_th
notch energy:     G_p = max over D_a of ( tensile elastic energy in a strip of length D_a ahead of the notch ) / D_a
```

`e1p` is the plastic strain along `s1`; the factor `exp(-e1p/2)` covers large strain. The filter is on *active*
plastic flow: a point that has unloaded elastically no longer nucleates cracks. `G_p` treats the crack as a notch of
small radius `R`, uses only the elastic energy, and is compared with a critical value measured on one specimen type;
it works for cleavage after a warm prestress.

**Design.** `LocalApproachFractureProcess` in SMA, on a sub model part, evaluated at each output time, with table
output. A second tool fits `m` and `s_u` to a set of tests by maximum likelihood with censored data.

**Steps**

1. Weibull stress with history maximum and active plasticity filter. *Check:* uniform stress case below; symmetric
   model factor.
2. Rice-Tracey. *Check:* constant triaxiality values below; voids shrink in compression.
3. Bordet. *Check:* reduces to Beremin in the limit given in the paper.
4. Averaging over blocks of a fixed size. *Check:* less dependence on the mesh at a crack tip.
5. Parameter fit. *Check:* recovers parameters from synthetic samples within the confidence interval.
6. Notch energy `G_p`, strip width at most `R/5` in elements. *Check:* in elasticity it equals `G` of the notch from
   [FR-01](#fr-01).

**Validation.** Uniform stress: `sw = s1 (V/V_0)^(1/m)`, so a factor 1.3689 for `V/V_0` = 1000, `m` = 22. Growth rate
`d ln R / dp` = 0.4666, 1.2683 and 25.475 for triaxiality 1/3, 1 and 3. Code_Aster tests: `ssnv148a`, `zzzz268a`;
`ssnp131` and `ssnv218` for `G_p`.

**Implementation.** `LocalApproachFractureUtility` and `NotchEnergyUtility` (C++), `local_approach_fracture_process` and
`weibull_parameters_fit` (Python) in `applications/StructuralMechanicsApplication`. The tests are in
`applications/ConstitutiveLawsApplication/tests/test_local_approach_fracture.py`, because they need plastic laws.

- Steps 1 to 6 done. The checks use the validation values: factor 1.3689, growth rates for the triaxialities 1/3, 1, 3 and -1/3,
  closed form of Bordet with constant stress, synthetic samples with censored tests and 95 % coverage of the interval.
- The history keeps `max( s / s_u )`, not its power, so the Weibull stress of any exponent comes from one analysis.
- Plane strain needs the stress of the thickness: `SmallStrainImplicit...PlaneStrain2DLaw` now gives `OUT_OF_PLANE_STRESS`. Plastic laws that
  do not give it stop with an error, instead of a wrong triaxiality.
- Step 6: with all the elastic energy, `G_p` tends to the J integral of the notch when the strip gets thin (2 %, limited by the
  integration points that the edge of the strip cuts). With the energy in tension only it is about `nu^2/(1-nu)` smaller, because of the
  lateral contraction, so the check of this item holds only for the total energy.
- Bordet reduces to a Weibull law on `s1` with constant stress. Its parameters are not the Beremin ones.

Not done: blocks across MPI partitions; the history is not in the restart files. The Code_Aster tests were not reproduced.

<a id="fr-09"></a>
### FR-09 · Uniaxial fatigue post-processing

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, CLA | High | S | 1 | none | none | [FR-10](#fr-10) |

**Why.** Every design office checks fatigue from stress histories. CLA has a fatigue law inside the material, but
Kratos has no cycle counting or damage sum for a computed history.

**Origin.** ASTM E1049 rainflow; Basquin, Coffin-Manson, Miner. Code_Aster: `POST_FATIGUE`, `CALC_FATIGUE` (R7.04.01,
U2.05.05).

**Kratos today.** `applications/ConstitutiveLawsApplication/custom_constitutive/small_strains/fatigue/` tracks maxima
and minima with three points, for constant or slowly varying amplitude, in 3D only.

**Formulation**

```text
counting:   rainflow with half cycles for the residue
S-N curve:  N = A S^(-b)  (several slopes, or a table with log interpolation), fatigue limit
strain-N:   d_eps/2 = (s_f'/E)(2N)^b + e_f'(2N)^c
notch:      Neuber  K_t^2 S^2/E = sig eps   with a cyclic curve
mean:       Goodman, Gerber, Smith-Watson-Topper, Morrow
damage:     D = sum n_i / N_i;     nonlinear option of Chaboche or Lemaitre-Sermage
vibration:  largest safe amplitude of a mode,  al = S_l ( 1 - s_stat/S_u ) / |s_mode|       Goodman
                                               al = S_l ( 1 - (s_stat/S_u)^2 ) / |s_mode|   Gerber
```

*Residue.* ASTM counts the cycles left open at the end as half cycles. Code_Aster repeats the residue once and returns
whole cycles. Offer both; results from the two codes differ only through this choice.

*Vibration.* `al` multiplies a mode shape whose stress is `s_mode` at the point. The smallest value over the part,
times the modal displacement at a sensor, is the alarm level of that sensor. With several modes, `|s_mode|` becomes
`sum_i b_i |s_i|` for given ratios `b_i`.

**Design.** `RainflowCounter` in C++ (streaming, so only turning points are stored); `FatiguePostProcess` that
collects a chosen scalar at integration points or nodes, or combines modal results from [DY-02](#dy-02) and unit load
cases with load histories. Output `FATIGUE_DAMAGE` and life. Allowable curves are given by the user.

**Steps**

1. Counting. *Check:* the ASTM example below; invariance to refining the history.
2. Damage with S-N and strain-N curves. *Check:* constant amplitude against the closed form.
3. Mean stress and notch corrections. *Check:* published worked examples.
4. Process on a finite element result. *Check:* memory use for 1e6 points; result equals offline counting.
5. Linear superposition of unit cases. *Check:* equals the direct transient.
6. Safe vibration amplitude. *Check:* values below.
7. Link with the CLA law: replace its three-point tracking by the counter as an option. *Check:* existing tests
   unchanged when off.

**Validation.** ASTM sequence `-2, 1, -3, 5, -1, 3, -4, 4, -2`: ranges 3, 4, 6, 8, 9 with counts 0.5, 1.5, 0.5, 1.0,
0.5. Repeated-residue option: `0, 40, -10, 60, 20, 50, 30, 80, -70, 30, -50, 20, -30, 25, 0` gives 7 cycles
(R7.04.01). Vibration: `s_stat` = 307.71, `s_mode` = 9.80, `S_l` = 500, `S_u` = 1000 MPa give 35.32 (Goodman) and
46.18 (Gerber). Code_Aster tests: `szlz101a`, `szlz105a`, `szlz108a`, `szlz109a`, `sdlv129a` (vibration).

**Implementation.** In `applications/StructuralMechanicsApplication`: `RainflowCounter` (header only), `FatigueDamageModel`,
`FatigueAnalysisUtility` and `fatigue_process`. Results `FATIGUE_DAMAGE`, `FATIGUE_LIFE` and `VIBRATION_SAFE_AMPLITUDE`. Tests in
`tests/test_fatigue.py`.

- Step 1: ASTM example, 7 cycles in the repeated residue, 50 random histories equal to a direct implementation of the standard,
  invariance to refinement. A cycle is closed with the four-point condition, and the residue is counted at the end, so both options use the same
  counter. `minimum_range` removes noise.
- Steps 2 and 3: closed forms. Published worked examples were not available here. With a notch factor in strain life, the largest stress of a
  cycle comes from the cyclic curve, which is exact for constant amplitude and an approximation for the cycles inside others.
- The nonlinear option is the one of Chaboche, checked with the closed form of two load levels.
- Step 4: one million points need 176 MB and 0.02 s per step with 4 threads. Equal to counting outside.
- Step 5: `StoreUnitCase` and `AddCombinations` give the same damage as the direct history.
- Step 6: 35.32 and 46.18. For the modes, [DY-02](#dy-02) only has to store them as unit cases.
- Step 7: `RAINFLOW_COUNTING` in the high cycle fatigue laws of ConstitutiveLawsApplication. In a history with small cycles
  inside large ones, the detection with three points loses the large cycles, and the loss of strength is less than half.

Not done: the history in the restart files for the process (the counter itself can be saved).

<a id="fr-10"></a>
### FR-10 · Multiaxial and critical-plane fatigue

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, CLA | Medium | M | 2 | [FR-09](#fr-09) | [CL-01](#cl-01) | none |

**Why.** Combined bending and torsion, contact and rotating principal axes make uniaxial methods wrong.

**Origin.** [Dang Van 1999](#ref-dangvan1999), [Fatemi & Socie 1988](#ref-fatemisocie1988), Findley, Matake.
Code_Aster: criteria `MATAKE_MODI_AC`, `MATAKE_MODI_AV`, `DANG_VAN_MODI_AC`, `DANG_VAN_MODI_AV`, `FATESOCI_MODI_AV`.

**Formulation**

```text
Dang Van:      max_t [ tau(t) + a p(t) ] <= b,   b = t_-1        f_-1, t_-1: limits in tension and torsion
   form 1:     tau = sqrt(J2) of the deviator measured from the centre of its smallest enclosing hypersphere
               a = ( t_-1 - f_-1/sqrt(3) ) / ( f_-1/3 )
   form 2:     tau = largest shear stress (Tresca/2) of the same shifted deviator
               a = ( t_-1 - f_-1/2 ) / ( f_-1/3 )
Crossland:     radius of the hypersphere + a max_t p <= b,   a and b as in form 1
Fatemi-Socie:  (d_gamma/2) (1 + k s_n,max / s_y) = (t_f'/G)(2N)^b + g_f'(2N)^c      on the worst plane
variable amplitude: rainflow on the shear in each plane, sum the damage, take the plane with the largest sum
```

The constant `a` belongs to its form. Mixing them gives a wrong limit in tension or in torsion.

Rainflow needs a scalar: in each plane, project the shear path on one or two directions first, for example the long
side of the smallest rectangle that encloses the path.

The shear amplitude on a plane is the radius of the smallest circle that encloses the path of the shear vector
(Welzl's algorithm).

**Steps**

1. Smallest enclosing circle and hypersphere. *Check:* random point sets against a brute-force solution.
2. Plane search: coarse grid on the half sphere, then local refinement. *Check:* pure torsion and tension planes to
   0.5 degree.
3. Dang Van in both forms, and Crossland. *Check:* pure bending gives `f_-1`, pure torsion gives `t_-1`, for each
   form.
4. Fatemi-Socie with a cyclic law. *Check:* 90 degree out-of-phase life shorter than in-phase.
5. Variable amplitude per plane. *Check:* reduces to [FR-09](#fr-09) for uniaxial load.
6. Speed: skip points that a cheap bound shows harmless. *Check:* same critical point.

**Validation.** Out-of-phase tension-torsion data of [Fatemi & Socie 1988](#ref-fatemisocie1988). Code_Aster tests
(R7.04.04): `sslv135a` to `d`, `szlz107a`.

**Implementation.** In SMA: `SmallestEnclosingBall` (header only), `MultiaxialFatigueCriterion`, `MultiaxialFatigueUtility` and `multiaxial_fatigue_process.py`. Tests: `test_multiaxial_fatigue.py`. What was learned:

- Criteria: Dang Van in both forms, Crossland, Matake, Findley and Fatemi-Socie. The constants of Findley for the limits `f` and `t` are `a = (2 - f/t) / (2 sqrt(f/t - 1))` and `t sqrt(1 + a^2)`.
- The smallest circle and hypersphere are exact (Welzl with the pivot of Gartner) and were compared with all the possible supports, also with repeated, aligned and regular points.
- The plane search was compared with 4000 planes for random histories, and it is the same in any axes.
- The normal stress of a cycle is the largest one in its own time. The cycles that are closed by the repetition of the history go through its end.
- Variable amplitude: the equivalent amplitude is the one of an uniaxial reversed load with the same value of the criterion. Findley and Fatemi-Socie use the plane with the largest damage. With Matake that would not agree with the uniaxial
  damage, so its plane is the one with the largest shear amplitude.
- With the strains of the law of Chaboche and the same largest equivalent strain, the life with 90 degrees of phase is less than 80 % of the one in phase.
- The cheap bound is used with `only_worst_point`. In the test less than a quarter of the points are calculated.
- All the tensors are stored: 48 bytes by point and step (96 with strains). For long histories use unit cases with `SetCombinations`.
- Not done: the comparison with the data of Fatemi and Socie, and with `sslv135a` to `d` and `szlz107a`.

<a id="fr-11"></a>
### FR-11 · XFEM for solids

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | XL | 4 | [FR-01](#fr-01), [FR-03](#fr-03) | none | none |

**Why.** Fixed mesh with a sharp crack and accurate `K`. [FR-02](#fr-02) and [FR-05](#fr-05) cover most needs, so do
this only if remeshing proves too limiting.

**Origin.** [Moes & Dolbow & Belytschko 1999](#ref-moesdolbowbelytschko1999), [Gravouil & Moes
2002](#ref-gravouilmoes2002). Code_Aster: `DEFI_FISS_XFEM`, `MODI_MODELE_XFEM`.

**Kratos today.** The core has split shape functions (`kratos/modified_shape_functions/`) and discontinuous level
sets, used in fluids.

**Formulation.** `u = sum N_i a_i + sum N_i H b_i + sum N_i F c_i`, with `H` the sign of the normal level set and `F`
the tip functions. A vectorial tip enrichment (one vector unknown per mode) keeps the conditioning acceptable. Two
level sets describe the crack.

**Steps.** Level sets and element classification; Heaviside only in 2D; tip enrichment and integration by sub-cells;
`K` with [FR-01](#fr-01); contact on the lips; 3D; growth. *Checks:* straight crack with a mesh aligned and not
aligned; condition number; energy norm rate 1 with tip enrichment over a fixed area.

**Validation.** Code_Aster tests: `ssnv185`, `ssnp505`.

**Risks.** Extra nodal unknowns, output and contact all need work in core tools. Split into at least four items.

<a id="fr-12"></a>
### FR-12 · Dam joints with hydro-mechanical coupling

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | Dam, Poro | Medium | M | 3 | [FR-03](#fr-03) | none | none |

**Why.** Contraction and foundation joints control the safety of concrete dams. They open, slide, wear, and carry
water pressure.

**Origin.** Code_Aster: `JOINT_MECA_RUPT`, `JOINT_MECA_FROT`, `JOINT_BANDIS`, newer `JOINT_MECA_ENDO` (R7.01.25), and
`CZM_FROT_MIX`, a mixed form with friction (R7.02.23); [Bandis 1983](#ref-bandis1983) for normal closure.

**Kratos today.** Poro has coupled interface elements and Mohr-Coulomb cohesive laws. Dam has interface elements
without pressure.

**Formulation**

```text
friction:      |t_s| <= c - t_n tan(phi), tension cut-off, sawing and grouting change the initial opening
closure:       s_n = K_ni w / (1 - w/w_max)                                      hyperbolic
flow:          q = - ( max(w, w_min)^3 / (12 mu) ) grad p,      uplift: t_total = t_eff - b p n
damage:        cohesion lost with normalised opening and slip
```

*Penalty or mixed.* Stiff penalty joints give oscillating contact pressure and poor conditioning. The mixed element of
[FR-04](#fr-04) with friction avoids both, so use it for dry joints. No published version with water flow was found;
keep the penalty form there at first.

**Steps.** Law with closure and friction with consistent tangent; pressure coupling in one-way and two-way forms;
construction events (grouting, sawing) as processes; Dam example with uplift. *Checks:* cube law flow rate; closure
curve; no water flow through a closed grouted joint.

**Validation.** Code_Aster tests: `ssnp162`, `wtnp125a`. ICOLD benchmark cases for gravity dams.

**Implementation.** Done. In `ConstitutiveLawsApplication`, `FrictionalJoint{2D,3D}Law`
(`custom_constitutive/interface/models/frictional_joint_model.h`): hyperbolic closure, friction without dilatancy, bond
lost with the opening and the slip, uplift from a given `WATER_PRESSURE` (one-way form), grouting and sawing, consistent
tangent. It works in the cohesive elements of Structural Mechanics, and in the interface elements of Dam and
Poromechanics. Processes: `joint_construction_process.py` (events in time) and `joint_uplift_process.py` (levels of the
water, drain, full pressure in the crack). Two-way form: the U-Pl interface elements of `PoromechanicsApplication`, which
have the new property `RESIDUAL_JOINT_WIDTH` and the derivative of the flow with respect to the width in their matrix.

*Checked:* closure curve and its energy; work of the bond `f g_c / 2`; tangent against finite differences; length of the
crack at the base of a stiff dam within 1 % of the equilibrium of the block, with and without pressure in the crack;
cubic law; two-way flow `K (w_1^4 - w_2^4) / (48 mu L)` within 0.1 %; no flow in a grouted joint, which opens again when
it is sawn. *Tests:* `test_frictional_joint_law.py` (Constitutive Laws), `test_joint_flow.py` (Poromechanics),
`test_dam_frictional_joint.py` (Dam).

*Found and corrected:* the U-Pl interface elements used the gravity in global axes with a permeability in local axes, so
the gravity acted across the joint if it was not horizontal, and a hydrostatic state had flow. The reference of
`consolidation_interface_3D`, with a vertical joint, had this error and was calculated again (the pressures change 1.2 %
in quadratic mean, and 7 % at most). The initial width of these elements was not saved in a restart.

*Not done:* the validation cases `ssnp162`, `wtnp125a` and the ICOLD dams, which need their meshes and data. The uplift
process takes the crack at the start of the step. The block builder leaves a zero in the diagonal of a fixed
displacement without stiffness that is coupled with a pressure: use the elimination builder in that case.

<a id="fr-13"></a>
### FR-13 · J-integral with residual stress or prior plasticity

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | Medium | M | 3 | [FR-01](#fr-01) | none | none |

**Why.** Cracks often sit in welds. There the stress exists before the crack, and plastic strain was made by the weld,
not by the load. The usual `J` then depends on the ring that is chosen, so it cannot be used.

**Origin.** [Lei 2000](#ref-lei2000). Code_Aster: `POST_JMOD` (R7.02.22, U4.82.41).

**Kratos today.** Nothing; this follows [FR-01](#fr-01).

**Formulation.** Split the strain into an initial part `eps_0` and the rest. `eps_0` holds the plastic and thermal
strain present before the crack:

```text
J = integral [ sigma : (grad u . grad q) - W div q ] dV  +  integral [ sigma : (grad eps_0 . q) ] dV
W = energy density of the strain change after the initial state, without eps_0
q: virtual extension field, as theta in FR-01
```

The second term cancels the path dependence. `grad eps_0` is computed from values projected to the nodes, so it is
poor in the first rings near the front: leave out about three rings of elements in that term.

*Order of the analysis:* (1) residual stress without crack; (2) one step with no load, to put the mapped stress field
in equilibrium; (3) open the crack by releasing nodes; (4) apply the service load.

**Steps**

1. Mapping and equilibrium step. *Check:* reaction forces of a self-balanced field are zero; stress changes little.
2. Release of the crack lips over several increments. *Check:* same result for 5 and 50 increments in elasticity.
3. Extra term in the ring integral. *Check:* spread over four rings below 3 %, against the plain formula.
4. Plastic case with a residual field and tension. *Check:* tends to the plain `J` when `eps_0 = 0`.
5. Warning about lip pressure and unloading, which the formula does not cover.

**Validation.** First without residual stress, where both formulas must agree: penny crack of radius 2 in a cylinder
of radius 10 mm under 100 MPa tension, `E` = 197000 MPa, `nu` = 0.3. With `x = a/b`, `K = (2/pi) sigma sqrt(pi a) F`
and `F = (1 - 0.5 x + 0.148 x^3)/sqrt(1-x)`: `K` = 160.8 MPa sqrt(mm), `J` = 0.1194 N/mm. Code_Aster test: `ssnv259`,
which quotes 0.118. Then a weld-like field in a plate, by superposition: `K` of the residual field on the lips plus
`K` of the load, in elasticity.

**Implementation.** Done. `CrackFrontUtility::SetInitialState` and the settings `"initial_state_time"` and `"initial_strain_inner_radius"` of
`compute_energy_release_rate_process`; `crack_release_process.py` ties or fixes the lips and releases them little by
little. Tests: `tests/test_residual_stress_fracture.py`.

- `eps_0` is the total strain minus the elastic strain of the stress at that time. It is a linear field by element, and its
  mean goes to the nodes. `W` starts with the elastic energy of the initial stress. The interaction integrals (`K_I`,
  `K_II`, `K_III`) have the same term. Not with finite strain.
- Elasticity, field of a weld in a wide plate plus tension: `K` and `J` within 0.5 % of the superposition (stress on the
  lips), for a residual stress from a strain or from a temperature; spread over four rings below 0.2 %, against more than
  10 % with the plain formula, also with the integrals that touch the front. The result is the same for 1 and 5 steps of
  release, and for a model of one half with fixed lips or a full one with tied lips.
- Plasticity: same `J` as the plain formula without residual stress; with 100 MPa of residual stress the spread over the four
  rings is 3.5 %, and 1.1 % without the first one. The penny crack gives 0.1176 N/mm, and `ssnv259` quotes 0.118; the
  formula for `K` of the validation has an error near 1 %, so the 0.1194 is not exact.
- The warning about a stress that is not proportional appears with the release. It is right: with plasticity, `J` after the
  release is a parameter of the load step, not an energy.
- Defect of the core found here and corrected: `ResidualBasedNewtonRaphsonStrategy` and `ResidualBasedLinearStrategy`
  applied the constraints with `ACTIVE` false to the prediction of each step, so the lips closed again at the start of
  each one.
- `SmallStrainJ2PlasticityPlaneStrain2DLaw` ignores the initial state without any message. Use the implicit laws.

<a id="fr-14"></a>
### FR-14 · Crack path and opening from a damage field

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | Medium | S | 2 | none | [FR-05](#fr-05), [FR-06](#fr-06), [CL-06](#cl-06) | none |

**Why.** Damage and phase-field models give a smeared band. Engineers need crack position and width, for leakage,
durability and design rules.

**Origin.** Code_Aster: `POST_ENDO_FISS` (R7.02.17, U4.86.01).

**Kratos today.** The variable `CRACK_OPENING` is declared in `kratos/includes/variables.h`, line 296, but no code
sets it. Poro has a crack-tip search for its own propagation tools.

**Formulation (2D)**

```text
march:     from the last point P_i, predict P = P_i + a t                      t: last direction, a: step
sample:    damage X(s) on a line through P normal to t
smooth:    Xs(s) = conv( X, exp( -(2 s / l_reg)^2 ) ) / norm
correct:   P_i+1 = point of largest Xs;      stop when Xs < threshold, or at the boundary
opening:   w = [ u(s2) - u(s1) ] . n,   s1, s2: points on each side where X falls to a bound (0.8 for damage)
```

Start from the largest value of `X` and march both ways; repeat on the rest of the mesh to find several cracks.
Without smoothing, the path sticks to element edges. In 3D, use the same idea on a set of parallel planes, or extract
the ridge surface.

**Design.** `DamageCrackExtractionProcess` in SMA. It works on any nodal or integration-point scalar, uses the core
point locator to sample, writes `CRACK_OPENING` on the points of the path, and exports a line mesh.

**Steps**

1. March on a given field. *Check:* a curved ridge defined by a formula, path error below a third of the element size.
2. Several cracks, branches and stop rules. *Check:* two parallel ridges.
3. Opening. *Check:* below.
4. Use with [FR-05](#fr-05), [FR-06](#fr-06) and [CL-06](#cl-06). *Check:* opening at the notch equals the relative
   displacement of its lips.

**Validation.** A bar split by a band of width `l` with uniform strain `e` in the band and zero outside has opening `e
l`. Notched bar: opening against the imposed elongation minus the elastic part. Code_Aster test: `zzzz264` (`a` with a
prescribed field, `b` with a notched bar).

**Implementation.** In `StructuralMechanicsApplication`: `CrackPathExtraction` (`crack_path_extraction.py`) and `crack_path_extraction_process`. Tests in `test_crack_path_extraction.py`. It has this name, and not `DamageCrackExtractionProcess`, because the field can also be the phase field.

- **Steps 1 and 2.** In a mesh that is not regular, the error of a curved crack is less than a third of the element size. Parallel cracks, closed ones and branches; a branch ends in the main crack. Near the boundary the perpendicular line leaves the mesh and its maximum is not the one of the crack, so there the line goes straight.
- **Step 3.** The opening of a band with a uniform strain is exact when its sides are in the mesh. The bound (0.8 by default) is relative to the value in the line. The result is the jump between the two points, with the elastic strain between them. If the field does not fall to the bound in `"opening_width"` there is no result (`null` in the file).
- **Step 4.** In a notched plate after the rupture with [FR-05](#fr-05), the opening is the displacement of the side within 1 %. Behind the tip of the notch the line continues a little in one of its lips, because the phase field is there too.
- **3D.** Parallel planes with any normal, each one with its lines. There is no surface between them.
- **Not done.** MPI, and a test with [FR-06](#fr-06), which does not exist yet. With the damage of the integration points (as the laws of [CL-06](#cl-06)), the value of a node is the mean of its elements, so a band of one element has the half of its damage, and the thresholds must be smaller. This was tested with an artificial field.

<a id="fr-15"></a>
### FR-15 · Micro-dilation regularisation for soils

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | Geo | Medium | M | 3 | none | [FR-06](#fr-06) | none |

**Why.** Strain-softening soil laws give shear bands as thin as one element, so failure loads depend on the mesh. This
method leaves the soil law untouched and adds a stiffness on the gradient of the volume strain. It suits dilatant
soils and rocks.

**Origin.** [Chambon 2001](#ref-chambon2001), [Fernandes 2008](#ref-fernandes2008). Code_Aster: `*_DIL` elements
(R5.04.03). Its full second-gradient version was removed, which is a reason to start with this one.

**Kratos today.** Nothing with second gradient or micro-dilation.
`small_displacement_mixed_volumetric_strain_element.h` in SMA has the volume strain as a nodal field, but no term on
its gradient. Geo has no regularisation.

**Formulation.** `chi` is a nodal volume strain and `lam` its multiplier:

```text
integral [ sigma : eps* + S . grad chi* - lam ( eps_v* - chi* ) + r ( eps_v - chi )( eps_v* - chi* ) ] dV = external work
integral [ lam* ( eps_v - chi ) ] dV = 0
S = 3 a1 grad chi  in plane strain,     S = 4 a1 grad chi  in 3D
u quadratic, chi and lam linear
```

`a1` is a force. Its size follows from the band width wanted: `a1 = l_c^2 A`, where `A` comes from the tangent modulus
`H` in the axes of the band:

```text
A = ( H_1211 H_1112 - H_1111 H_1212 ) / ( 3 H_1212 (2 pi)^2 ),    largest value over the band angle
```

Use at least six elements across `l_c`.

**Steps**

1. Element with a linear elastic law. *Check:* closed-form layer with a prescribed gradient at its edges.
2. Coupling with a softening Drucker-Prager or Mohr-Coulomb law. *Check:* biaxial test, same load curve and band width
   on three meshes.
3. Utility that computes `A` at each point. *Check:* predicts the band width of step 2 within a factor of 1.5.
4. Version with water pressure for Geo. *Check:* undrained limit; [TH-02](#th-02) can use it later.
5. Material with no dilatancy. *Check:* the method stops working, as theory says; print a warning.

**Validation.** Code_Aster tests: `ssll117` (one-dimensional), `ssnv208a`, `ssnp125a`.

**Risks.** No effect when plastic flow keeps the volume constant. [FR-06](#fr-06) on the hardening variable is the
alternative; the two share the element structure, so write them together if both are wanted.

**Implementation.** Done. `MicroDilationElement{2D6N,2D8N,2D9N,3D10N,3D20N,3D27N}` in Structural Mechanics
(`custom_elements/solid_elements/micro_dilation_element.{h,cpp}`), `micro_dilation_process.py`, `micro_dilation.py`.
Tests: `tests/test_micro_dilation.py`, and `tests/test_micro_dilation_geo.py` in Geo.

- The element has only the terms with `chi` and `lam`, which are linear, and goes in the same nodes as the solid
  (superposition). So any law and any solid of second order can be used, also the U-Pw elements of Geo, without a new
  element there (step 4). `GRADIENT_COEFFICIENT` is `c = 3 a1` (`4 a1` in 3D), `NONLOCAL_PENALTY` is `r`.
- The stress added to the one of the law is `-(lam + r (chi - eps_v)) I`.
- Layer with the gradient fixed by its edges: error 0.13 % with 40 elements, second order.
- Biaxial test with Mohr-Coulomb, softening of the cohesion and dilatancy of 20 degrees: load after the peak within 1 % between
  two meshes (0.1 % between 12 and 16 elements), and 7-14 % different without the method.
- Width: `c = A (L / 2 pi)^2` with `A = (H_1211 H_1112 - H_1111 H_1212) / H_1212`, derived again, is the full wave length. The
  measured width (twice the width at half height of the increment of volumetric strain) is within a factor of 1.5, with the
  tangent of the center of the band. The band becomes wider with the strain, because this law stops softening.
- The process needs the tangent before the end of the step: after it the laws give the one of an unloading.
- Without dilatancy there is a warning. In undrained ground the force of a footing changes 0.015 %, against 7 % drained.
- Stages of Geo that reset the displacements: `"reset_displacements"` keeps the stresses of the former stage.
- There is no axisymmetric version. Not compared with the numbers of `ssll117`, `ssnv208a` and `ssnp125a`.
- Defect corrected: the Geo solvers read `"auxiliary_variables_list"`, but their validation did not accept it.
- `corner_interpolation_utilities` has the linear functions of the corners, shared with [EL-03](#el-03) and for
  [FR-06](#fr-06).

<a id="track-dy"></a>
## 7.4 Dynamics and seismic (DY)

Kratos computes modes, direct and modal harmonic response, and transient response with several integrators. It has no
earthquake engineering tools: no response spectra, no accelerogram processing, no incident waves and no
substructuring.

<a id="dy-01"></a>
### DY-01 · Response-spectrum analysis

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | M | 1 | [FND-13](#fnd-13) | [DY-03](#dy-03) | none |

**Why.** It is the standard seismic design method, required by most codes. It is a post-processing of modes, so its
cost is small.

**Origin.** [Der Kiureghian 1981](#ref-derkiureghian1981), [Wilson 1981](#ref-wilson1981), [Gupta
1990](#ref-gupta1990). Code_Aster: `COMB_SISM_MODAL` (theory manual R4.05.03). Newer versions add the NRC grouping,
ten-percent and double-sum rules, envelopes over spectra, and a signed CQC.

**Kratos today.** Nothing. The data come from [FND-13](#fnd-13).

**Formulation.** For mode `i`, direction `k`, any linear response `R` (displacement, force, stress):

```text
R_ik = Gamma_ik  R(phi_i)  Sa_k(f_i, z_i) / w_i^2
CQC:  R_k^2 = sum_i sum_j rho_ij R_ik R_jk
      rho_ij = 8 sqrt(z_i z_j) (z_i + r z_j) r^(3/2) / [ (1-r^2)^2 + 4 z_i z_j r (1+r^2) + 4 (z_i^2 + z_j^2) r^2 ],  r = w_j/w_i
      equal damping:  rho = 8 z^2 (1+r) r^(3/2) / [ (1-r^2)^2 + 4 z^2 r (1+r)^2 ]
SRSS: rho = identity;   others: absolute sum, ten percent, double sum with duration, Gupta split
missing mass:  R_ps,k = R( psi_k - sum_i Gamma_ik phi_i / w_i^2 ) * ZPA_k         psi_k = K^-1 M r_k
in one direction, one support:       R_k = sqrt( R_dyn^2 + ( R_rigid + R_ps )^2 )          R_rigid: rigid part of Gupta, else 0
in one direction, several supports:  R_k = sqrt( R_dyn^2 + R_ps^2 + R_anchor^2 )
directions:    sqrt(sum R_k^2),  or  max over permutations of  +-R_1 +-c R_2 +-c R_3,   c = 0.3 or 0.4 depending on the code
multi-support: per support group, using the static modes psi_s of unit support motions, combined with or without correlation;
               the differential anchor motion is a separate static part
```

The Gupta rule splits each response into a damped-periodic part `sqrt(1 - a^2) R` and a rigid part `a R`, with `a =
ln(f/f1) / ln(f2/f1)` between two key frequencies. The first parts combine by CQC and the second add with their signs.

*Order with several supports.* (1) add the responses of correlated supports, mode by mode, with signs; (2) combine
modes; (3) combine independent support groups; (4) combine directions. Return the inertial part and the anchor-motion
part separately, because design codes give them different limits.

*Absolute acceleration* needs its own missing term, `ZPA ( 1 - sum_i Gamma_i phi_i )`. The default `ZPA` is the
spectrum value at the last mode kept.

Combine **after** computing the requested quantity, never on displacements first: internal forces of a combined
displacement are wrong. For the same reason never combine von Mises or principal stresses; combine components, then
see [EN-02](#en-02) and [PP-01](#pp-01) for their use.

**Design**

- `ResponseSpectrum`: table of acceleration, pseudo-acceleration or velocity against frequency or period, for several
  damping ratios, with interpolation in log-log. Generators for EN 1998-1 and ASCE 7 shapes.
- `response_spectrum_analysis.py`: takes a `ModalBasis`, spectra by direction, rules, and a list of nodal and element
  results. Element results of each mode are obtained by loading the mode as the displacement and calling
  `CalculateOnIntegrationPoints`.
- C++ `ModalCombinationUtility` for the sums.

```json
{
    "modal_combination"      : {"type": "CQC", "missing_mass_correction": true, "cut_off_frequency": 35.0},
    "directional_combination": {"type": "newmark", "factor": 0.3, "signed_by_mode": null},
    "directions"             : [
        {"direction": [1,0,0], "scale": 1.0, "spectrum": {"type": "EN1998-1", "ag": 2.5, "soil": "C", "q": 1.5}}
    ],
    "modal_damping"          : {"constant": 0.05},
    "results"                : ["DISPLACEMENT", "REACTION", "SHELL_MOMENT_GLOBAL"]
}
```

**Steps**

1. Spectrum class and generators. *Check:* corner periods and plateau of the code shapes.
2. SRSS and CQC for displacements and reactions. *Check:* coefficients below; two-storey frame by hand.
3. Element results. *Check:* beam moment equals the hand calculation; the wrong route (combined displacement) gives a
   different value, documented in the test.
4. Missing mass. *Check:* total base shear of a very stiff structure equals `mass * ZPA`.
5. Directions. *Check:* permutation results on a symmetric model.
6. Other rules. *Check:* for well separated modes, SRSS, CQC, double sum, ten percent and grouping agree. The absolute
   sum and Gupta do not, and the test should show it.
7. Multi-support excitation. *Check:* equal motion of all supports, treated as correlated and without missing mass,
   recovers the single-support result exactly; with missing mass a small difference is expected.
8. Signed results: each directional result takes the sign of one mode that the user picks per direction. Allow it only
   with the permutation rule for directions. *Check:* moment and axial force remain compatible in one test section.

**Validation.** CQC coefficients for 5 % damping and `r` = 0.95, 0.9, 0.8 and 0.5: 0.7914, 0.4730, 0.1656, 0.0185. A
response spectrum result must be close to the mean peak of transient runs with ten matching accelerograms from
[DY-03](#dy-03). Code_Aster tests: `sdld30a`, `sdld301a`, `sdld33a`, `sdll23a`. See the warning on version 13 in
[section 3](#method).

**Implementation.** In StructuralMechanicsApplication: `python_scripts/seismic/response_spectrum_analysis.py` (`ResponseSpectrumAnalysis`, `CreateSpectrum`), `seismic/modal_combination.py` (the rules), new spectra in `seismic/response_spectrum_tools.py`, and `response_spectrum_process`. Tests: `test_response_spectrum_analysis.py`.

- The sums use NumPy, so there is no C++ `ModalCombinationUtility`. In C++ there are only `ElementResultsUtilities::GetResults` (any result of the elements in one vector) and `ModalBasisUtility::SetSolution`.
- Each contribution is a static displacement with its absolute acceleration. The reactions are `K u + M a`, so with the missing mass the base shear of a stiff structure is exactly the mass multiplied by the acceleration of the ground, also with the mass of the fixed nodes.
- The modes are scaled to small displacements before the elements calculate, because the corotational shells are not linear with the size of a normalised mode. A result that is not linear (von Mises) is detected with a combination of the states, and gives an error.
- Different from the design above: the sign is `"sign_mode"` in each direction. Each direction can have `"supports"` with their own spectra and `"anchor_displacement"`.
- For the steel, the largest values of the eight forces do not happen together. `CalculateSimultaneousValues` takes the points of the ellipsoid of the possible forces where each one is the largest (Menun and Der Kiureghian 2000). These 16 points are not the complete ellipsoid, so the envelope of the steel is not strictly an upper bound. [EN-02](#en-02) can refine it.
- The mean of ten transient analyses with accelerograms of [DY-03](#dy-03) agrees within 10 % in the displacement of the end of a cantilever, and 15 % in the base shear.
- It found a defect in [PP-01](#pp-01), corrected here: the thin and the legacy thick shells only give their local axes in the first integration point, and the other points were ignored in the design without any message.
- Not done: the Code_Aster tests were not reproduced, and the two-storey frame by hand was replaced by a cantilever with the sums by hand.

<a id="dy-02"></a>
### DY-02 · Transient analysis on a modal basis with local nonlinearities

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | M | 2 | [FND-13](#fnd-13) | [EL-07](#el-07) | none |

**Why.** Long transients of nearly linear structures with a few shocks, gaps, friction points or dampers run orders of
magnitude faster on a modal basis: pipework, spent-fuel racks, equipment, pounding.

**Origin.** Code_Aster: `DYNA_VIBRA` on a modal basis (theory manuals R5.06.01, R5.06.03, R5.06.04) with shock,
friction, buckling and wear.

**Formulation**

```text
m_i q_i'' + c_i q_i' + k_i q_i = phi_i^T [ f(t) + f_nl(u_loc, v_loc, t) ],    u_loc = sum_i phi_i(node) q_i
relative motion under support acceleration:  phi_i^T f = - m_i Gamma_i a_g(t)
shock:     g = gap - relative normal displacement;   Fn = < - k_n g - c_n g' >+ when g < 0
friction:  sticking spring k_t with memory, limited by mu_s Fn;  sliding force mu_d Fn with mu_d <= mu_s
           damping while sticking, per mode:  c_t = 2 sqrt( (k_i + k_t) m_i ) - 2 z_i sqrt( k_i m_i )
dampers:   F = C |v|^a sign(v),  Zener and other laws from EL-07
```

Integrators: exact piecewise-linear solution for uncoupled equations without local forces; explicit Runge-Kutta 5(4)
with error control for local forces; an implicit option when shock stiffness makes explicit steps too small. Add
static modes for loaded nodes to the basis, or local forces are inaccurate.

**Design.** `ModalTransientAnalysis` in C++ (small dense problem) with a Python front end. Results are the generalised
coordinates; physical fields are rebuilt on demand for chosen nodes, elements and times.

**Steps**

1. Linear, exact integrator. *Check:* step load gives a peak of twice the static value without damping.
2. Base acceleration. *Check:* equals the full transient of Kratos with the same modes and damping.
3. Runge-Kutta with error control. *Check:* tolerance controls the energy error.
4. Normal shock. *Check:* bouncing mass against the exact piecewise solution.
5. Friction and dampers. *Check:* stick-slip amplitude of a mass on a belt.
6. Basis enrichment. *Check:* below; contact force error with and without static modes.
7. Event output: impact times, impulses, wear work (Archard). Rebounds closer than a chosen rest time count as one
   impact.

**Validation.** Chain fixed at one end with three equal masses and springs, reduced to its first mode plus the static
shape of a load on the last mass: `w^2` = 0.198 and 1.667 in units of `k/m`, against 0.198 and 1.555 for the first two
exact modes. Code_Aster tests: `sdld21a`, `sdld103a`, `sdld325a`, `sdnd104a` (wear), `sdnd105a`, `sdnd107a`.

**Implementation.** `SMA.ModalTransientAnalysis` (`applications/StructuralMechanicsApplication/custom_utilities/modal_transient_analysis.h`) integrates the generalised coordinates,
`python_scripts/modal_transient_analysis.py` has the structure (loads, base accelerations, connections, fields on demand) and `modal_transient_process.py` the JSON settings.
`ModalBasis.AddStaticModes` adds static modes and solves the reduced eigenvalue problem again. Tests: `applications/StructuralMechanicsApplication/tests/test_modal_transient.py`.

Learned:

- The chain has 0.198 and 1.667 with the first mode and the static shape. The force of a stop on the last mass has an error of 24 % without the static mode, and less than 0.1 % with it.
- The size of the explicit steps in a stick-slip problem needs care. The elongation of the friction spring is corrected at the end of each step, so if the sliding changes its direction inside of a
  large step the friction keeps the wrong sign, and the estimation of the error does not see it. These steps are repeated with a smaller size. The other option, a rate of zero over the limit, makes the steps extremely small.
- The dampers with an exponent lower than one have an infinite slope without velocity: `"linear_velocity"` makes the force linear under a small velocity.
- The stiffness per direction of a shock is constant. The buckling of a shock and other laws with history belong to [EL-07](#el-07). A new law only needs a class derived from `ModalTransientAnalysis::Connection`.
- The tests of code_aster were not reproduced. The validation uses exact solutions: bouncing mass, sliding block, belt, nonlinear damper and Zener model.

<a id="dy-03"></a>
### DY-03 · Accelerograms and signal tools

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | S | 1 | none | none | [DY-12](#dy-12), [DY-19](#dy-19), [EN-05](#en-05) |

**Why.** Every seismic transient starts with a ground motion that must be read, corrected, checked against a spectrum,
or generated.

**Origin.** Code_Aster: `CALC_FONCTION` (spectra, baseline, power density), `GENE_ACCE_SEISME` (R4.05.05, U4.36.04).
Theory: [Nigam & Jennings 1969](#ref-nigamjennings1969), [Gasparini & Vanmarcke 1976](#ref-gasparinivanmarcke1976),
[Boore 2003](#ref-boore2003).

**Formulation**

```text
spectrum:      exact recurrence for a linear oscillator and piecewise-linear acceleration
Arias:         Ia = pi/(2g) integral a^2 dt;     CAV = integral |a| dt
baseline:      remove a fitted polynomial from velocity, then band-pass (zero-phase Butterworth)
generation:    a(t) = env(t) sum_k sqrt(2 S(w_k) dw) cos(w_k t + phase_k),  random phases
spectrum fit:  start from the density that gives the target spectrum for white-noise-like input (Vanmarcke),
               S(w) <- S(w) [ target(w) / computed(w) ]^2, iterate; or wavelet adjustment in time that keeps the record's character
stochastic:    evolutionary density with moving central frequency (Kanai-Tajimi filter, times a Clough-Penzien low cut)
components:    a_2 = c a_1 + sqrt(1 - c^2) b,   b independent of a_1 with the same density
```

**Design.** Pure Python with NumPy, in a new folder `seismic` under
`applications/StructuralMechanicsApplication/python_scripts/`: `Accelerogram`, `response_spectrum_tools`,
`accelerogram_generator`. It reads PEER AT2 and two-column files. A process applies the result as a base acceleration
(`VOLUME_ACCELERATION`) or as support displacement.

**Steps**

1. Reader, units, resampling. *Check:* round trip.
2. Response spectrum. *Check:* harmonic input, steady peak against the closed form; frequency error below 0.5 %.
3. Intensity measures. *Check:* values below.
4. Baseline and filters. *Check:* zero final velocity; displacement within tolerance.
5. Generation to a target spectrum with a random seed. *Check:* mean of 10 records within -10 % and +30 % of the
   target in the band.
6. Three components with controlled correlation, coherency between supports ([DY-15](#dy-15)) and time lag. *Check:*
   sample correlation.
7. Base acceleration process. *Check:* relative and absolute formulations give the same stress.

**Validation.** `a = a0 sin(2 pi f t)` over a whole number of cycles and duration `T`: `Ia = pi a0^2 T / (4 g)`,
`CAV = 2 a0 T / pi`. Code_Aster tests: `zzzz317a`, `zzzz317e`.

**Implementation.** Folder `applications/StructuralMechanicsApplication/python_scripts/seismic/` (`accelerogram`,
`response_spectrum_tools`, `accelerogram_generator`) and `seismic_base_motion_process`. Only NumPy is needed. Tests in
`tests/test_seismic.py`.

- Step 2: the recurrence is exact for a linear acceleration, and the maximum is searched in at least 32 instants of each period, also inside the
  steps of the record. Amplitude and frequency of the steady peak within 0.5 %.
- Step 4: the Butterworth filter is applied to the spectrum of the record, without phase. The final velocity and displacement are made exactly
  zero with a smooth function.
- Step 5: the mean of 10 records is between -10 % and +30 % of an EN 1998-1 spectrum in the band. `MatchSpectrum` has the wavelets of Al Atik and
  Abrahamson (2010): 5 % from the target, with a correlation of 0.87 with the original record.
- Step 6: exact correlation of the components, delay of the wave and Luco and Wong coherency (checked as a mean of 40 samples).
- Step 7: the relative and the absolute formulations give the same moment in a column within 1 %. The difference is the one between the time
  integrator and the exact displacement of the record. In the absolute one the damping proportional to the mass is not the same.

Not done: records in other formats, and comparison with the Code_Aster tests.

<a id="dy-04"></a>
### DY-04 · Absorbing boundaries, incident waves, domain reduction

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, Geo | High | L | 2 | [FND-14](#fnd-14) | [DY-03](#dy-03), [DY-12](#dy-12) | [DY-15](#dy-15) |

**Why.** Soil and rock models need boundaries that let waves leave and let the earthquake enter. Without them the
energy stays trapped.

**Origin.** [Lysmer 1969](#ref-lysmer1969), [Bielak 2003](#ref-bielak2003), [Yoshimura 2003](#ref-yoshimura2003),
[Basu & Chopra 2004](#ref-basuchopra2004). Code_Aster: absorbing elements `3D_ABSO`, `D_PLAN_ABSO`, load `ONDE_PLANE`
(R4.02.05).

**Kratos today.** Geo has a Lysmer condition with virtual springs for U-Pw elements
(`applications/GeoMechanicsApplication/custom_conditions/U_Pw_normal_lysmer_absorbing_condition.h`). SMA has none, and
nothing injects a wave.

**Formulation**

```text
viscous boundary:   t = - rho Vp (v.n) n - rho Vs ( v - (v.n) n )
incident wave:      add  t_inc = sigma_inc . n + rho Vp (v_inc.n) n + rho Vs ( v_inc - (v_inc.n) n )
                    vertical shear wave at a compliant base:  t = 2 rho Vs v_up - rho Vs v
free-field columns: side boundaries carry the 1D column solution plus dampers on the difference
domain reduction:   on one layer of elements between boundary nodes b (inside) and e (outside)
                    P_b = - M_be u0_e'' - C_be u0_e' - K_be u0_e
                    P_e = + M_eb u0_b'' + C_eb u0_b' + K_eb u0_b
saturated soil:     viscous boundary with total density and undrained speed,  Vp = sqrt( (lam + 2 mu + b^2 Q) / rho )
                    incident traction in total stress:  t_inc = ( sigma'_inc - b p_inc I ) . n,   p_inc = - b Q div u_inc
PML:                stretched coordinates in a layer; displacement form with extra history (stress and strain integrals)
```

`Q` is the storage modulus of soil and water, `b` the Biot coefficient. The existing Geo condition uses the skeleton
modulus instead; see [FND-14](#fnd-14).

`u0` is the free-field motion: analytical for plane waves in a layered half-space, or from [DY-12](#dy-12), or from a
larger regional model.

**Design.** `AbsorbingBoundaryCondition` in SMA (2D2N, 2D3N, 3D3N, 3D4N, 3D6N, 3D8N) with a damping matrix, properties
from the parent element, and an optional spring part. `ApplyIncidentWaveProcess`, `DomainReductionProcess` that loads
the element layer. Works with the Bossak and explicit schemes. Geo reuses the wave processes.

**Steps**

1. Viscous condition. *Check:* a pulse in a bar leaves with a reflected amplitude below 1 %. For scalar waves at angle
   `t` from the normal the reflected part is `(1 - cos t)/(1 + cos t)`: 0.072 at 30 and 0.333 at 60 degrees, so keep
   the boundary away from the structure.
2. Compliant base. *Check:* values below.
3. Oblique plane waves P and SV with the free-surface reflections. *Check:* field in a homogeneous half-space against
   the closed form.
4. Free-field sides. *Check:* a flat layered site behaves as a column at every point.
5. Domain reduction. *Check:* zero motion outside the layer for a model without structure.
6. PML in 2D frequency domain, then in time. *Check:* point load on a half-space against a large mesh; stable for long
   runs.
7. Reaction to static load: provide the static-to-dynamic change of boundary conditions between stages.

**Validation.** Elastic column, upward shear wave of amplitude `A`: surface amplitude `2A`, arrival time `H/Vs`.
Code_Aster tests: `sdlv120a`, `sdlv121a`, `wdnp102a`; `wdnp103` for the saturated version.

**Risks.** Split into two pull requests at least: steps 1 to 4, then 5 to 7.

**Implementation.** In `StructuralMechanicsApplication`: `AbsorbingBoundaryCondition`, `PerfectlyMatchedLayerElement`, `FreeFieldMotion` (plane waves and columns of layers), `AbsorbingBoundaryUtility`, `DomainReductionUtility`, `seismic/free_field.py` and the processes `absorbing_boundary_process`, `incident_wave_process` and `perfectly_matched_layer_process`. Tests in `test_absorbing_boundaries.py`.

- **One formula for the base and the sides.** The traction is `s(u0).n + C (u0' - u') + K (u0 - u)` with the complete motion `u0` of the ground without structure. In the base the waves that go down cancel, and it is `2 rho V v_up - rho V v`. So a compliant base and a free-field side are the same condition.
- **Step 1.** Reflection of a pulse below 1 % with the implicit and the explicit schemes. In the explicit one the force of the damper is half a step late, and the reflection is `w dt / 4`. With `VELOCITY` in place of `MIDDLE_VELOCITY` it is a whole step: the velocity of `ExplicitCentralDifferencesScheme` at the end of a step is the one of its beginning. The same delay is in the Rayleigh damping of the solids, which was not changed.
- **Steps 2 and 3.** P, SV and SH waves of any angle with the reflected ones in the free surface. The error of the field goes down with the square of the size: 2 % with 2 m, for 4 Hz and 200 m/s. The SV waves over the critical angle are an error, because the reflected P wave is not plane.
- **Step 4.** A flat site with two layers is like the column within 2 %. The column has the same levels and materials as the side, and it is linear; [DY-12](#dy-12) can add the nonlinear one.
- **Step 5.** Without structure the motion out of the layer is 1e-13 of the one inside with the same time integration, and 4e-4 with Bossak. The solver must be initialized before, as in the analyses.
- **Step 6.** The layer is in the time domain, in 2D and 3D, with displacements only. In place of the strains of Basu and Chopra, each component of the displacement gradient has its own equation, and the matrices are symmetric. Force in the surface of a half-space: 0.6 % of error with 8 elements, and 15 % with the viscous boundary. Stable in 4000 steps. There is no version in the frequency domain, because Kratos does not have an analysis for it.
- **Step 7.** `"release_supports"` changes the supports of a static stage into their reactions. Without load the soil does not move. All the sides must be in the same model part, because of the corners. The matched layer starts from rest, and it does not have static stresses.
- **Saturated soils.** With the parameter `"fluid_modulus"` (`b^2 Q`) the velocity is the undrained one, and the incident traction is the total one. It was tested in the condition, and not in a model with U-Pw elements of Geo.
- **Not done.** Axisymmetric version, records with a horizontal delay in columns, and the comparison with the Code_Aster tests.

<a id="dy-05"></a>
### DY-05 · Quadratic eigenproblem and complex modes

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, LinSolvers | Medium | M | 2 | [FND-13](#fnd-13) | [DY-07](#dy-07) | [DY-11](#dy-11) |

**Why.** Modes of structures with concentrated dampers, gyroscopic effects or strong non-proportional damping. Needed
by [DY-11](#dy-11).

**Origin.** [Tisseur & Meerbergen 2001](#ref-tisseurmeerbergen2001). Code_Aster: `CALC_MODES` with damping,
`MODE_ITER_SIMULT` for quadratic problems.

**Kratos today.** Solvers for `K x = l M x`. FEAST in complex form is wrapped; the bundled Spectra library contains
shift-invert solvers for general matrices that are not wrapped.

**Formulation**

```text
( l^2 M + l C + K ) x = 0,    y = (x, l x)
[ 0  I ; -K  -C ] y = l [ I  0 ; 0  M ] y
shift-invert needs only one n x n complex factorisation of  s^2 M + s C + K
l = - z w +- i w sqrt(1 - z^2)      ->   frequency w = |l|,  damping z = - Re(l)/|l|
biorthogonality for left and right modes gives uncoupled first-order equations
```

**Design.** `QuadraticEigenvalueSolver` in LinSolvers with input `K, C, M`; `EigensolverStrategy` assembles `C`
through level 3 of [FND-06](#fnd-06). Complex eigenvectors are stored as real and imaginary parts. A cheap alternative
projects the problem on real modes and solves a small dense one.

**Steps**

1. Projection method. *Check:* proportional damping gives real modes and the given ratios.
2. Linearised sparse solver with complex shift. *Check:* residual norm of each pair; all pairs in the band against a
   dense solver on a small model.
3. Mass-normalisation and sorting for complex modes. *Check:* free response of a damped system rebuilt from modes.
4. Output and animation of complex modes. *Check:* phase differences visible in a two-mass example.

**Validation.** One mass with a damper: closed form above. Rod with a damper at its end: published complex
eigenvalues.

**Implementation.** LinSolvers: `custom_solvers/quadratic_eigenvalue_solver.h` (shift-invert Arnoldi in complex arithmetic on the linear problem, full orthogonalisation, growing space, no restart; afterwards it starts again orthogonal to the vectors found, to detect repeated eigenvalues) and `custom_utilities/complex_matrix_combination.h` (one pattern, `sum a_i A_i` with complex `a_i`; reused by harmonic analyses). SMA: `ModalBasisUtility::{AssembleMatrix, Condense, CondenseVector, ExpandVector}`, `python_scripts/complex_modes.py` (`ComplexModes.Compute`, `Project`), `complex_modes_process.py`, `tests/test_complex_modes.py`.

- The matrices come from `ModalBasisUtility.AssembleMatrix(model_part, name)`, which uses level 3 of the scheme but not the `EigensolverStrategy`. It accepts a sub model part, so a matrix can be split in parts (used by [DY-07](#dy-07)).
- Normalisation: `y^T (2 l M + C) x = 1`. It does not exist for an exactly critical mode, where the matrix is defective: it is an error with a clear message.
- Only the modes with `Im(l) >= 0` are kept; overcritical modes are real and come in separate values, which are also in the list. A rod whose end damper is over its impedance has one of them.
- Checked: one mass (0, 5 %, 70 %, 150 %), proportional damping with both methods, also with constraints and repeated frequencies, all eigenvalues near two shifts against a dense solver (gyroscopic, repeated, singular mass), rod with a damper at its end, `l = v/L (-atanh(v c / EA) + i pi (n + 1/2))` (error 2e-3 with 200 elements), free and harmonic response rebuilt with the modes (1e-9 or better), left modes, phases and animation.
- With a strong damper the projection needs the static mode of its dof (`AddStaticModes`): the error falls by more than five times.

<a id="dy-06"></a>
### DY-06 · Craig-Bampton, superelements, cyclic symmetry

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | L | 3 | [FND-13](#fnd-13) | none | [DY-15](#dy-15) |

**Why.** Large assemblies: compute each part once, reduce it, join the parts. It also gives reusable superelements and
cyclic symmetry for wheels and turbines.

**Origin.** [Craig & Bampton 1968](#ref-craigbampton1968), MacNeal. Code_Aster: `DEFI_BASE_MODALE`, `MACR_ELEM_DYNA`,
`ASSE_MAILLAGE`, `MODE_ITER_CYCL` (R4.06.02, R4.06.03).

**Kratos today.** `static_condensation_utility.h` for elements, no superelement. Mapping tools exist for non-matching
interfaces.

**Formulation**

```text
u = [ u_b ; u_i ] = [ I  0 ; Psi  Phi ] [ u_b ; q ],    Psi = - K_ii^-1 K_ib   (constraint modes),   Phi: modes with u_b = 0
K_r = T^T K T  (block diagonal),    M_r = T^T M T
non-matching interface:  L^T u = 0 with mortar coupling, or reduce interface motion to its own modes
cyclic symmetry:         u_right = exp(i 2 pi n / N) R u_left,    n = 0 ... N/2      complex Hermitian eigenproblem
```

**Design.** `Superelement` as a Kratos `Element` with many nodes that holds `K_r, M_r, C_r` and the load vectors, so
it can be used in any analysis, linear or not (corotational version later). `SubstructureReductionAnalysis` builds it
from a model part and saves it to HDF5. `CyclicSymmetryProcess` for eigenvalues.

**Steps**

1. Static condensation superelement. *Check:* same displacement as the full model.
2. Craig-Bampton reduction. *Check:* frequencies converge from above as modes are added.
3. Save, load, repeat with rotation. *Check:* a structure made of four copies against the full mesh.
4. Recovery of internal fields. *Check:* stress at a point inside a part.
5. Non-matching interfaces. *Check:* patch test across the interface.
6. Interface reduction. *Check:* number of unknowns against error.
7. Cyclic symmetry. *Check:* a sector model finds all modes of a full wheel, double ones included.
8. Use in a nonlinear analysis: linear parts reduced, plastic part detailed.

**Validation.** Code_Aster tests: `sdls01c` (8.7266, 21.3042 and 53.5542 Hz), `sdls04a`, `sdls106a`, `sdlv301a`.

**Implementation.** `custom_elements/nodal_elements/superelement.h` (any number of nodes, matrices in the properties, local axes, loads, gravity), `superelement.py`
(`SubstructureReduction`, `ReducedPart`, `CyclicSymmetry`, `ReduceInterface`, `TieInterfaces`, `CalculateModes`) and `superelement_process.py`.
The generalised coordinates are the DISPLACEMENT of auxiliary nodes, so all the solvers work without changes. Tests in `test_superelement.py`.
Learned:

- The iterative eigensolver misses one of two equal frequencies in cyclic structures. `CalculateModes` counts the eigenvalues with the inertia of
  `K - s M` and repeats with more, and uses dense matrices under 500 unknowns.
- The mapping of a vector in 2D has only two components, so the mortar operator is filled with as many master nodes at a time as the dimension.
- The stresses inside of a part with loads inside need the static solution of these loads: the recovery with few modes gives the exact interface
  values, not the local field near the load.
- The modes of the interface are calculated once for the assembled model. The validation frequencies of `sdls01c` have not been reproduced: the
  comparisons are with the complete meshes.

<a id="dy-07"></a>
### DY-07 · Hysteretic and viscoelastic damping in frequency

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | Medium | M | 2 | [FND-06](#fnd-06) | none | none |

**Why.** Rubber and constrained-layer damping cannot be represented by Rayleigh coefficients. In frequency response
their stiffness is complex and depends on frequency.

**Origin.** Code_Aster: `AMOR_HYST`, `DYNA_VISCO` (R5.05.09, U2.06.04); test `sdll151a`.

**Formulation**

```text
hysteretic:      K* = K (1 + i eta)                                   per material
viscoelastic:    K*(w) = sum_m ( E_m'(w) + i E_m''(w) ) K_m           K_m: matrix of part m for unit modulus
modal estimate:  eta_i = sum_m eta_m (phi_i^T K_m phi_i) / (phi_i^T K phi_i),   z = eta / 2
nonlinear eigenvalue: iterate on E(w_i) for each mode
   with strong damping use  K' + beta K'',  beta = tr K'' / tr K',   and add the static response with K at zero frequency
master curve:    fractional or Prony model fitted to data, with temperature shift
```

**Design.** Property `LOSS_FACTOR` or a law with `STORAGE_MODULUS_TABLE` and `LOSS_FACTOR_TABLE`. The direct harmonic
strategy keeps one real matrix per viscoelastic part and combines them at each frequency, so assembly is done once.

**Steps**

1. Constant loss factor per property. *Check:* below.
2. Frequency-dependent moduli. *Check:* single oscillator with a Zener material against the closed form.
3. Modal strain energy estimate, with soil springs counted as parts; codes cap the result, for example at 0.3.
   *Check:* within a few percent for small damping.
4. Iterated modes. *Check:* sandwich beam from the literature.
5. Conversion to a time-domain Prony series ([CL-17](#cl-17)). *Check:* frequency and time results agree.

**Validation.** One degree of freedom at resonance: amplitude `F / (eta k)`, phase -90 degrees.

**Implementation.** SMA: `custom_utilities/complex_modulus_utility.{h,cpp}` (parts by Properties), `DirectHarmonicAnalysisStrategy` (one real matrix for each part, `"reassemble_matrices"`), `python_scripts/viscoelastic_damping.py` (`PronySeries`, `FractionalZener`, `MasterCurve`, `AssignModulus`, `ViscoelasticStructure`, `ViscoelasticModes`), `tests/test_viscoelastic_damping.py`. New variables `FREQUENCY` and `LOSS_FACTOR`.

- Data: `LOSS_FACTOR` in the properties, or tables `FREQUENCY` -> `LOSS_FACTOR` and `FREQUENCY` -> `YOUNG_MODULUS`, so no new law is needed and the materials JSON already reads them. The Poisson ratio is constant.
- Defects found in the direct harmonic strategy with master-slave constraints, and corrected: the load vectors applied the constraints to the stiffness again (it added the diagonal value of the slave to its master), the diagonal of the slaves became `1 - w^2 + ...`, singular at `w` = 1 rad/s, and the slaves kept a zero displacement.
- Modes: the real problem `K' + b K''` of the frequency of each mode first (the n-th mode is the n-th one of its own matrix), and then inverse iteration in complex arithmetic. The loss factor is `Im(l) / Re(l)`.
- Checked: one mass in its resonance, Zener closed form, constraints against a dense solution, strain energy within 3 percent of the complex modes (loss factors 0.04 and 0.2 in two parts), sandwich cantilever against published values (0.5 percent in frequency, 2 percent in loss factor), modes and static response as a basis, and the law of [CL-17](#cl-17) in time with the same Prony series (1e-3 in amplitude and phase).

<a id="dy-08"></a>
### DY-08 · Random vibration

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | Medium | M | 2 | [FND-13](#fnd-13) | [DY-03](#dy-03), [FR-09](#fr-09) | none |

**Why.** Wind, traffic, launch and turbulence loads are known through their spectral density. Mean square stress and
fatigue follow directly in the frequency domain.

**Origin.** Code_Aster: `DYNA_ALEA_MODAL`, `POST_DYNA_ALEA`, `POST_FATI_ALEA` (R4.07.02, R7.10.01, R7.04.02). Fatigue
in the frequency domain: [Dirlik 1985](#ref-dirlik1985).

**Formulation**

```text
S_uu(w) = H(w) S_ff(w) H(w)^*,     H from modes;   S_ff may be a full matrix (correlated loads)
moments:  m_n = integral w^n S dw,   rms = sqrt(m_0),   zero up-crossing rate v = sqrt(m_2/m_0) / (2 pi)
peak:     g = sqrt(2 ln(v T)) + 0.5772 / sqrt(2 ln(v T))                 Davenport
fatigue, narrow band:  D = v T / A (sqrt(2) rms)^m Gamma(1 + m/2);   Dirlik formula for wide band
von Mises stress:      quadratic form of the covariance matrix of the stress components
distributed loads:     S_ff(x1, x2) = S_0 exp( -|x1 - x2| / l_c ):  integrate over both points with the mode shape
```

State in the interface whether a density is one-sided or two-sided, and per Hz or per rad/s. A factor of 2 or `2 pi`
here is the most common error.

**Steps**

1. Modal transfer functions and response density. *Check:* white noise below.
2. Correlated loads and base motion. *Check:* full correlation equals one load. A uniform mode of unit length gives
   the factor `2 l_c ( 1 - l_c (1 - exp(-1/l_c)) )`.
3. Moments, peak factors. *Check:* against long simulated histories from [DY-03](#dy-03).
4. Stress and von Mises rms. *Check:* uniaxial case.
5. Fatigue. *Check:* below; Dirlik against rainflow ([FR-09](#fr-09)) on simulated histories.
6. Wind and rough-road input tables.

**Validation**

- Base acceleration as white noise with two-sided density `S0` (per rad/s): `rms = sqrt( pi S0 / (2 z w0^3) )` =
  0.12582 for `S0` = 1, 2 Hz, 5 %.
- Narrow-band damage 0.0423 for `rms` = 50 MPa, `m` = 5, `A` = 1e15, `v` = 2 Hz, `T` = 3600 s.
- Code_Aster tests: `sdld101a`, `sdld23a`, `zzzz180a`, and `szlz106a` for fatigue under random load.

**Implementation.** SMA: `python_scripts/random_vibration.py` (`SpectralDensity`, `SpectralMoments`, `RandomLoad`, `RandomVibration`, `CalculateFatigueDamage`, tables of wind and roads), `random_vibration_process.py`, `tests/test_random_vibration.py`, and the Python binding `ElementResultsUtilities.CalculateStresses`.

- Inside, all the densities are one-sided and per Hz. The factors of other conventions are in only one place, `SpectralDensity.GetFactor`.
- The frequencies of the integrals have points around each mode, with equal increments of the integral of its resonance (`f_i (1 + z tan(t))`). With 800 points by mode, the error in white noise is less than 1e-4.
- All the cross terms of the modes are kept. Absolute accelerations include the motion of the base. The coherence can be complex (waves), and then the loads and modes give the same densities as a dense solution (1e-8).
- von Mises stress: density `trace(A G)` of its square, with the exact quadratic mean. It gives the moments for the fatigue, as an equivalent uniaxial stress.
- Dirlik agrees within 12 percent with rainflow cycles of 12 histories of 600 s, with the mean of the peak factors within 5 percent of Davenport. It changes to the narrow band formula if the irregularity is over 0.9999, where its parameters are 0 / 0.
- The traffic of several wheels (delay between axles) can be given with a complex coherence, but there is no ready function.

<a id="dy-09"></a>
### DY-09 · Vibro-acoustics with the symmetric u-p-phi form

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | L | 3 | [FND-06](#fnd-06) | [DY-05](#dy-05) | none |

**Why.** Acoustic cavities, tanks and submerged structures. With pressure alone the coupled eigenproblem is not
symmetric; adding a displacement potential makes it symmetric.

**Origin.** [Morand & Ohayon 1995](#ref-morandohayon1995). Code_Aster: elements `3D_FLUIDE`, `FLUI_STRU` (R4.02.02),
free surface; newer `U_PSI` form.

**Kratos today.** Dam has a pressure wave element and coupling conditions for time integration; they have no mass
matrix for eigenproblems, and gravity is hard-coded as 9.81 in the free-surface condition.

**Formulation.** `p` pressure and `phi` displacement potential (`p = rho w^2 phi`):

```text
| Ks  0   0 |        | Ms    0     Mfs |
| 0   Kf  0 | - w^2  | 0     0     Mfl |     acting on (u, p, phi)
| 0   0   0 |        | Mfs^T Mfl^T -H  |

Kf = integral p q / (rho c^2),   Mfl = integral phi q / c^2,   H = integral rho grad phi . grad psi,
Mfs = integral on the interface of  rho phi (v.n)
free surface:  extra unknown height z,  terms  rho g z z'  and  rho phi z'
open field:    impedance or Bayliss-Turkel condition on a sphere
```

**Design.** `VibroAcousticFluidElement` (2D3N, 2D4N, 3D4N, 3D8N, 3D10N), `VibroAcousticInterfaceCondition`,
`FreeSurfaceGravityCondition`, `AcousticImpedanceCondition`, all with stiffness, mass and damping matrices. `K` is
singular, so the eigensolver needs a shift. Put them in SMA or a new small application; decide with the Dam
maintainers.

**Steps**

1. Fluid alone. *Check:* closed tube below.
2. Interface. *Check:* piston on a fluid column; added mass of a cylinder.
3. Free surface. *Check:* sloshing frequencies of a rectangular tank, `w^2 = g k tanh(k H)`.
4. Harmonic response. *Check:* same as the pressure-only form.
5. Radiation condition. *Check:* pulsating sphere.
6. Incompressible shortcut: added mass from one Laplace solve per dry mode. *Check:* equals step 2 when `c` grows.
7. Reuse in Dam: reservoir modes, and gravity from input.

**Risks.** The minus sign of `H` matters: with a plus sign the reduced problem has negative energy. Some published
versions print it wrongly, so derive it again in the pull request.

**Validation.** Closed tube, `c` = 343 m/s, `L` = 1 m: 171.5, 343.0, 514.5 Hz. Code_Aster tests: `ahlv100a`,
`adlv100a` (13.8285 Hz), `fdlv101a` (1.696 and 4.128 Hz).

<a id="dy-10"></a>
### DY-10 · Implicit integrators and modal damping

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | Core, SMA | Medium | M | 2 | [FND-13](#fnd-13) | none | none |

**Why.** Kratos has Newmark, Bossak and BDF schemes. Problems with contact and long earthquakes gain from controlled
dissipation and from damping given mode by mode.

**Origin.** Generalised-alpha [Chung & Hulbert 1993](#ref-chunghulbert1993); TR-BDF2 [Bank 1985](#ref-bank1985),
[Bathe 2005](#ref-bathe2005); energy-conserving form [Krenk 2006](#ref-krenk2006). Code_Aster: `NEWMARK`, `HHT`,
`DIFF_CENT`, `TCHAMWA`, newer `NOHHT` (a two-parameter variant without overshoot in the first steps, for displacement
form only) and TR-BDF2 (R5.05.05).

**Formulation**

```text
generalised-alpha:  am = (2r - 1)/(r + 1),  af = r/(r + 1),  g = 1/2 - am + af,  b = (1 - am + af)^2 / 4      r: spectral radius at infinity
TR-BDF2:            trapezoidal rule to t + c dt, then BDF2 to t + dt;  c = 2 - sqrt(2)
modal damping:      C = M [ sum_i (2 z_i w_i / m_i) phi_i phi_i^T ] M        low rank: apply it as a product, never assemble
```

With modal damping the system matrix becomes sparse plus low rank; solve with the Woodbury identity, or keep only the
right-hand side implicit through a few iterations.

**Steps**

1. Generalised-alpha as an extension of the Bossak scheme. *Check:* parameters below; order 2; Bossak recovered with
   `af = 0`.
2. TR-BDF2 with adaptive step. *Check:* error estimate controls the step in a stiff problem.
3. Modal damping operator. *Check:* each kept mode decays at its own ratio; others are undamped or take a residual
   value.
4. Rigid-body motion. *Check:* modal damping does not brake it, while mass-proportional damping does.
5. Energy output per step from [PP-03](#pp-03). *Check:* balance closes.
6. First-step overshoot. *Check:* stiff mass-spring chain, one very stiff spring in series with a soft one and a
   prescribed end motion; the high mode must not appear in the acceleration of the last mass.

**Validation.** `r = 0.8` gives `am` = 0.3333, `af` = 0.4444, `g` = 0.6111, `b` = 0.3086. Measured numerical damping
and period error against the published curves. Code_Aster test for step 6: `sdld110` (`k1` = 1e7, `k2` = 1, unit
masses, `u1 = sin 2t`).

**Implementation.** In the StructuralMechanicsApplication, not in the core: `StructuralDynamicsScheme` (`custom_strategies/custom_schemes/structural_dynamics_scheme.h`) with generalised-alpha, HHT, Bossak,
Newmark and TR-BDF2, for displacements and rotations; `ModalDampingBuilderAndSolver` (`custom_strategies/custom_builder_and_solvers/`) with the identity of Woodbury; `modal_damping.py`; and options of the implicit dynamic
solver: `"scheme_type"`, `"spectral_radius"`, `"adaptive_time_step_settings"`, `"modal_damping_settings"`. Tests: `test_structural_dynamics_scheme.py`.

- The average of forces is `af R_n + (1 - af) R_n+1`, with `R_n` computed again in each entity before the laws are finalised, so the laws only see the states of the steps. The first one is `M a_0 + C v_0`.
- All the amplification matrices are the ones of the equations, and the damping and the period error of free vibrations too. The core Bossak results are recovered with `af = 0`. Order 2 in all the methods.
- The acceleration of generalised-alpha is the one of `t - (af - am) dt`. Compared with the exact one at `t` it has only order 1. It matters with few steps per period, as in the chain of step 6.
- TR-BDF2 needs two steps of Kratos for each one. The step is not repeated when the error is too large: the next one corrects it. Repeating it needs the state of the laws of two steps before.
- The damping of the modes replaces the Rayleigh one in them, so Rayleigh is the residual value for the rest.
- Energy: `EnergyBalanceUtility` does not see the modal damping. Its work is in `GetDissipatedEnergy` of the builder, and with both the balance closes to 1e-9 with the average acceleration.
- Not done: the energy-conserving form for nonlinear problems of Krenk, which is not in the steps.
- Found, not fixed: `LinearTrussElement3D2N` has neither mass nor damping matrix, so its `DENSITY` is ignored without a message in dynamics, and its `Check` crashes before `Initialize`. The core Bossak scheme does
  not update the angular velocities and accelerations, which shells and beams read.
- Found, not fixed: `test_custom_scipy_base_solver` fails at random, in about 5 % of the runs, also in the code before this roadmap: `eigsh` starts from a random vector and the tolerance of the comparison is too close to its error.

<a id="dy-11"></a>
### DY-11 · Rotordynamics

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | Medium | M | 3 | [DY-05](#dy-05) | none | none |

**Why.** Shafts, turbines and machine tools: whirling frequencies change with speed.

**Origin.** Code_Aster: gyroscopic matrices, `CALC_MODE_ROTATION`, bearing laws; tests `sdll123a` to `sdll129a`.

**Formulation**

```text
fixed frame:   M q'' + ( C + W G ) q' + ( K + W' G ) q = f(t),     G skew-symmetric
disc:          G couples the two tilt rotations with the polar inertia Ip
rotating frame (any solid):  + 2 W integral rho N^T [e x] N  (Coriolis)  - W^2 integral rho N^T N  (spin softening) + centrifugal prestress
unbalance:     f = m e W^2 ( cos W t, sin W t )
bearings:      8 coefficients (k and c) as functions of speed
cracked shaft: extra hinge, in rotating axes, with moment jump angle th = |th| (cos p, sin p):
               W = EI/(4L) k(p) |th|^2,    M = dW/dth = EI/(2L) [ k  -k'/2 ; k'/2  k ] th
```

The crack opens and closes as the shaft turns under its weight. The function `k(p)` comes once from a 3D static model
with contact on the crack lips [Andrieux & Vare 2002](#ref-andrieuxvare2002); the rotor model then has one nonlinear
hinge.

**Steps**

1. Gyroscopic matrix for beam sections and discs. *Check:* skew symmetry; values below.
2. Campbell diagram by a loop over speeds with mode tracking (uses the MAC of [DY-13](#dy-13), or the whirl
   direction). *Check:* forward and backward branches.
3. Unbalance response and critical speeds. *Check:* Jeffcott rotor.
4. Bearing tables and stability. *Check:* onset speed of instability in a published case.
5. Rotating-frame solids with [PP-03](#pp-03) prestress. *Check:* same frequencies as the beam model, shifted by the
   rotation speed.
6. Breathing crack. *Check:* `k` constant gives a linear hinge; a real `k(p)` gives a response at twice the rotation
   speed.

**Validation.** Disc tilting on a spring, thin disc `Ip = 2 Id`, 10 Hz at rest, spinning at 50 Hz: whirl frequencies
`A +- sqrt(A^2 + k/Id)` with `A = Ip W / (2 Id)`, so -0.990 Hz and 100.990 Hz. Code_Aster test for the crack:
`sdnl133a`.

**Implementation.** SMA: `GyroscopicCondition3D1N/3D2N` (discs and shafts), Coriolis matrix in `RotatingBodyLoadCondition`, `RotorDynamicsUtility` (circulatory matrix),
`rotor_dynamics.py` and `rotor_process.py`. CLA: component `breathing_crack` of `DiscreteLaw`, with a periodic spline of `k(p)`.
Tests: `test_rotor_dynamics.py` (values of the validation, Jeffcott rotor, limits of stability of coupled bearings and of rotating damping, time against
harmonic solution, solid shaft in the rotating frame) and two in `test_discrete_elements.py`. Learned:

- `BaseLoadCondition` gives the displacements and velocities without the rotations, so a condition with moments of the velocity must define its own vectors.
- In the rotating frame the centrifugal prestress of the section is needed also for bending: without it the frequencies are wrong by an amount
  larger than the gyroscopic effect. Total Lagrangian elements need the mesh to move for it.
- `GyroscopicCondition` is for shafts with the same inertia in all directions. Others are only possible in the rotating frame.
- The damping that turns (`damping_factor`) is only in the modal and harmonic analyses. `sdnl133a` has not been reproduced: `k(p)` has to come from a contact
  analysis, which was not done; the tests use analytic functions.

<a id="dy-12"></a>
### DY-12 · Equivalent-linear soil column

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, Geo | Medium | S | 2 | [DY-03](#dy-03) | [CL-14](#cl-14) | none |

**Why.** The usual first step for a site: filter the rock motion through soil layers and get strain-compatible
properties. Also feeds [DY-04](#dy-04).

**Origin.** Schnabel, Lysmer and Seed (SHAKE) [Schnabel 1972](#ref-schnabel1972). Code_Aster: `DEFI_SOL_EQUI`
(R4.05.06), tests `sdls128`, `sdls141`.

**Formulation**

```text
each layer:  u = A exp(i k* z) + B exp(-i k* z),   k* = w / Vs*,   Vs* = sqrt( G (1 + 2 i xi) / rho )
transfer between layers by continuity of displacement and stress; outcrop or within motion at the base
iterate:  g_eff = 0.65 max |g(t)|  ->  G(g_eff), xi(g_eff)  until change < 5 %, about 10 iterations
modulus with exact amplitude (Lysmer):  G* = G ( 1 - 2 xi^2 + 2 i xi sqrt(1 - xi^2) ),   |G*| = G
```

*Water pressure in sand*, simplified [Byrne 1991](#ref-byrne1991). Count half cycles of shear strain `g`; `N` is the
corrected blow count:

```text
d(ev)/g = 1/2 C1 exp( -C2 ev/g )  per half cycle,   C1 = 8.7 / N^1.25,   C2 = 0.4 / C1
r_u = 1 - exp( -M ev ),   M = 10 N + 160,           G_max = G_max0 sqrt( 1 - c max r_u )
```

*Without an accelerogram*, start from the density that matches the rock spectrum, multiply by the squared transfer
function, and take the peak strain as peak factor times rms ([DY-08](#dy-08)).

Changing `G` leaves one elastic constant free. Let the user keep Poisson's ratio, the bulk modulus or `Vp`; below the
water table keep the bulk modulus.

**Design.** Pure Python and NumPy next to [DY-03](#dy-03). Curves by table, with a few published sets. Output: motion
at any depth, and `G`, `xi`, Rayleigh coefficients per layer as Kratos properties.

**Steps.** Linear transfer function; deconvolution; iteration; export to a model part; pore pressure option; route
without accelerogram. *Checks:* value below; surface to base and back recovers the input; a published SHAKE example.

**Validation.** Uniform layer, `H` = 30 m, `Vs` = 200 m/s, 5 % damping, rigid base: peak amplification 12.77 near
`Vs/(4H)` = 1.667 Hz (approximation `2/(pi xi)` = 12.73). Sand with `N` = 10 under uniform cycles of `g` = 0.1 %:
`r_u` = 0.109, 0.304 and 0.407 after 1, 5 and 10 cycles.

**Implementation.** In `StructuralMechanicsApplication`, `python_scripts/seismic/site_response.py`: `EquivalentLinearColumn`, `SoilLayer` and `SoilCurves`. Only NumPy is needed. Tests in `test_site_response.py`.

- **Transfer functions.** Exact for a layer over a rigid and over an elastic bedrock: 12.77 near 1.667 Hz in the case of the validation. Motions "within" and "outcrop" in any depth, also as the input. From the bedrock to the surface and back gives the record again; the record must have zeros at the end, because the surface still moves.
- **Iteration.** With strong motions the direct iteration is slow (0.9 in each step), so it is accelerated with the method of Anderson: 9 iterations for 1 % with 3 m/s2, where the direct one needed 15.
- **Curves.** Tables, and the equations of Darendeli (2001) and of Ishibashi and Zhang (1993), written from memory and checked only with their qualitative behaviour and the reference strain of 0.0352 %. The ones of Seed and Idriss and the ones of Vucetic and Dobry are not there, because their tables could not be confirmed. `Hyperbolic` is the backbone of the Iwan laws of [CL-14](#cl-14), with the damping of Masing.
- **Water pressure.** The values 0.109, 0.304 and 0.407 of the validation. The reduction of the modulus is inside the iteration.
- **Without accelerogram.** `RunDensity` has the one-sided power density of the acceleration. Strains within 15 % and peak acceleration within 12 % of the mean of 12 records.
- **Export.** `ApplyToModelPart` gives the materials to the elements, with the Rayleigh damping of each layer, and `CreateElasticColumn` or `ElasticSoilColumn.FromBoundary` the motion of the boundaries of [DY-04](#dy-04). The surface of a model has the velocity of the frequency domain within 8 %; the Rayleigh damping is only exact in two frequencies.
- **Nonlinear column (step 6 of [CL-14](#cl-14)).** With the Iwan law in the time domain and an absorbing base: 4 % of difference with small strains, and with a modulus reduced more than 20 %, 6 % in the peak velocity and 25 % in the history.
- **Not done.** A published example of SHAKE, because its data could not be read, and the tests `sdls128` and `sdls141` of Code_Aster.

<a id="dy-13"></a>
### DY-13 · Test-analysis correlation: MAC and expansion

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, SysId | Medium | S | 2 | [FND-13](#fnd-13) | none | [DY-18](#dy-18) |

**Why.** Comparing computed modes with measured ones is needed for model updating, which SysId now addresses only for
static measurements.

**Origin.** [Allemang & Brown 1982](#ref-allemangbrown1982). Code_Aster: `MAC_MODES`, `CALC_ESSAI`, `PROJ_MESU_MODAL`;
tests `sdls112a`, `sdll137a`, `sdld107a`.

**Formulation**

```text
MAC_ij = |a_i^H b_j|^2 / ( a_i^H a_i  b_j^H b_j ),   weighted form uses M
expansion:  q = argmin | P Phi q - y |^2 + reg |q|^2,     u = Phi q       P: sensors (position, direction)
frequency sensitivity:  d(w_i^2)/dp = phi_i^T ( dK/dp - w_i^2 dM/dp ) phi_i / m_i
force from response:    f(w) = argmin | H(w) f - y(w) |^2 + reg |f|^2      H: transfer matrix; or truncated SVD
```

**Steps**

1. MAC and pairing. *Check:* identity for a set with itself; tracks modes that swap order.
2. Sensor projection reusing the SysId sensor classes. *Check:* interpolated value inside an element.
3. Expansion. *Check:* recovers a full mode from a few sensors with noise; error estimate.
4. UNV import of measured modes. *Check:* a sample file.
5. Eigenfrequency response function for SysId with the sensitivity above. *Check:* finite differences; repeated
   eigenvalues raise a clear message.
6. Force identification at given points. *Check:* recovers a known force with 5 % noise; plot of error against
   regularisation.
7. For updating with incomplete data see [DY-18](#dy-18).

**Validation.** Updating the stiffness of one part of a beam from three synthetic frequencies.

**Implementation.** The comparison is in `StructuralMechanicsApplication` (`modal_correlation.py`) and the measurements and the updating in `SystemIdentificationApplication`. Tests: `test_modal_correlation.py` and `test_modal_identification.py`.

- **MAC and pairing.** With or without the mass, also for complex modes. The pairs are the largest values of the matrix, one after another, so modes that swap their order are followed.
- **Sensors.** `CalculateSensorModes` puts each mode in the model and asks the sensors of SysId, so all their types are valid. The displacements are restored.
- **Expansion.** Exact without noise. The estimated deviation of each dof agrees with the one of 400 samples within 15 % of the largest.
- **UNV.** Datasets 15, 2411 and 55 in text format, real and complex. The sample was written with the library pyuff. Binary files and local systems give an error.
- **Sensitivity.** `ModalBasisUtility::CalculatePropertySensitivities` has the derivatives for a property of each element, from copies of the element initialised with the modified property. So the thickness of the shells is valid, and threads do not share the modified properties. Only for linear models. Young's modulus, density, thickness and Poisson's ratio agree with differences of the complete analysis within 1e-4. Repeated eigenvalues give an error with the numbers of the modes.
- **Response.** `EigenfrequencyResponse` works with the algorithms and controls of OptimizationApplication. In 25 iterations of the steepest descent the stiffness of the damaged part is within 0.05 of 0.6.
- **Forces.** One force with 5 % of noise has an error below 5 %. For two near forces the error is 49 % without regularisation, 42 % with cross-validation and 32 % with the best value, so the resultant is better known than the parts.
- **Validation.** `FrequencyUpdating` (Gauss and Newton, not in the initial list) finds the factor 0.6 of a quarter of a cantilever plate from three frequencies with an error of 1e-5, and its covariance agrees with samples.
- **Defect found.** `KM.Vector(array)` and `KM.Array3(array)` ignored the strides, so a column of a NumPy matrix or the real part of a complex array gave other numbers without any message; `KM.Array3` of integers did too, and `KM.ComplexMatrix` of a transposed one. Corrected in the core, with tests.
- **Not done.** FRF files (dataset 58), and the Code_Aster tests.

<a id="dy-14"></a>
### DY-14 · Nonlinear normal modes

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Low | L | 4 | [FR-07](#fr-07), [FND-13](#fnd-13) | none | none |

**Why.** Amplitude-dependent frequencies and internal resonances of structures with gaps or large displacement.
Research use.

**Origin.** Harmonic balance with asymptotic continuation [Cochelin & Vergez 2009](#ref-cochelinvergez2009).
Code_Aster: `MODE_NON_LINE`, tests `sdnd122a`, `sdnl137a`.

**Formulation.** `u(t) = U_0 + sum_h ( Uc_h cos h w t + Us_h sin h w t )`, balance of each harmonic, phase condition,
and continuation in `w` or energy with [FR-07](#fr-07). Work on a reduced basis from [DY-06](#dy-06).

**Steps.** Alternating frequency-time evaluation of nonlinear forces; Newton for forced response; free modes;
stability by Floquet multipliers. *Checks:* Duffing oscillator against its first-order solution `w^2 = w0^2 + 3/4
(k3/m) A^2` at small amplitude.

<a id="dy-15"></a>
### DY-15 · Soil impedance and soil-structure interaction

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Low | XL | 4 | [DY-04](#dy-04), [DY-06](#dy-06) | [DY-17](#dy-17) | none |

**Why.** Frequency-dependent soil stiffness for nuclear and heavy foundations. Specialised, and overlaps with
[DY-04](#dy-04).

**Origin.** Code_Aster delegates it to the boundary element code MISS3D (`CALC_MISS`). Incoherent motion: [Luco & Wong
1986](#ref-lucowong1986).

This item is for linear structures. If the structure or the contact with the soil is nonlinear, use [DY-17](#dy-17).

**Formulation.** `[ K_s - w^2 M_s + Z(w) ] u_b = Z(w) u_free(w)`, with `Z` the impedance of the foundation, from an
external tool, tables, or a cone model. Incoherency: `exp( -(a w d / Vs)^2 )` between two points at distance `d`, then
decomposition in a few independent patterns. A simpler variant takes real springs `Re Z(f_1)` at the first coupled
frequency and iterates; spread over a raft, node `i` gets the share `A_i / A` of the translation stiffness, and
rocking is corrected by rotation springs.

**Steps.** Read impedance tables; solve with the superelement of [DY-06](#dy-06) in frequency; return to time by
Fourier transform; cone models for circular foundations; incoherency. *Checks:* rigid mass on a half-space; coherent
limit; coherency of 0.334 for `a` = 0.2, 5 Hz, `d` = 50 m, `Vs` = 300 m/s; rigid massless disc with `a` = 0.5 at `w R
/ Vs` = 1, 2, 3: power transfer 0.732, 0.402, 0.251 in the literature quoted by code_aster test `sdls118`, which finds
0.767, 0.437, 0.251.

**Risks.** Writing a boundary element code for layered soil is out of scope.

<a id="dy-16"></a>
### DY-16 · Reduced frequency sweeps with a greedy basis

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | ROM, SMA | Medium | M | 3 | [FND-06](#fnd-06) | [DY-07](#dy-07), [DY-09](#dy-09) | none |

**Why.** Frequency sweeps with many frequencies and a few parameters repeat almost the same linear solve. A small
basis chosen by the residual cuts the cost.

**Origin.** Reduced basis method. Code_Aster: `DEFI_BASE_REDUITE` with a greedy option, test `fdlv115a`.

**Kratos today.** `RomApplication` trains by singular value decomposition of snapshots. It has no greedy selection by
residual, and works on real transient or static problems.

**Formulation**

```text
A(m) u = b,    A(m) = sum_k c_k(m) A_k           affine in frequency and moduli
greedy:  m* = argmax_m | b - A(m) V y(m) | / |b|;    solve the full problem at m*;  add real and imaginary parts to V
```

Residual norms are computed from small precomputed products, so the search over parameters is cheap.

**Steps**

1. Expose the affine matrices of the harmonic strategy. *Check:* recombination equals direct assembly.
2. Greedy loop with orthogonalisation. *Check:* residual falls at every step.
3. Error bound with a stability constant, or a check at random points. *Check:* true error below the estimate.
4. Link with [DY-07](#dy-07) and [DY-09](#dy-09). *Check:* speed-up reported on a vibro-acoustic model.

**Validation.** Sweep of 500 frequencies: response error below 1 % at all of them.

**Implementation.** Done. `python_scripts/reduced_frequency_sweep.py` in Structural Mechanics: `AffineModel` (any list of sparse matrices with
complex factors, and `FromStructure` for the structures of [DY-07](#dy-07)) and `GreedyReducedBasis` (`Build`, `Sweep`,
`CalculateResidual`, `EstimateError`, `Verify`). Tests: `tests/test_reduced_frequency_sweep.py`.

- It is not in `RomApplication`: it does not need its projection of elements, only the assembled matrices.
- The residual is calculated in an orthonormal basis of `b` and `A_k V`, and not with the products of these vectors, which
  lose half of the digits.
- The unknowns are scaled with the diagonal of the stiffness, so displacements and rotations can be in the same norm.
- Cantilever with two materials and damping: 500 frequencies up to 1000 Hz with 13 complete solutions, and an error of 2e-7 in
  the response. With two moduli as parameters there are less than 40 solutions for 360 candidates.
- The residual does not fall at every step, as the plan said: near a resonance that the basis does not have it grows (1, 6, 15,
  7.9 ... 4.5e-4). This is normal in problems that are not coercive.
- The estimation of the error uses the smallest singular value of the reduced matrix. It is not a strict bound. In the 30 random
  frequencies of the first test it is larger than the error by a factor of 70 or more, and always larger in the second one. `Verify` solves some complete problems.
- Pending: the vibro-acoustic model of step 4, with [DY-09](#dy-09).

<a id="dy-17"></a>
### DY-17 · Time-domain soil impedance by convolution quadrature

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | Medium | M | 3 | none | [DY-15](#dy-15) | none |

**Why.** The soil under a large foundation has a stiffness that depends on frequency, while uplift and cracking need a
time-domain run. This method brings the first into the second without a soil mesh.

**Origin.** Convolution quadrature [Lubich 1988](#ref-lubich1988); soil-structure use [Wolf 1988](#ref-wolf1988),
[Nieto Ferro 2013](#ref-nietoferro2013). Code_Aster: Laplace-time method (R4.05.07).

**Kratos today.** Nothing with impedance functions.

**Formulation.** `Z(s)` is the impedance matrix for complex `s`, `dt` the time step:

```text
reaction:  R_n = sum_(k=0..n) Z_k u_(n-k)
weights:   Z_k = rho^-k / L  sum_(l=0..L-1) Z(s_l) exp( -2 pi i k l / L ),    s_l = d( rho exp(2 pi i l / L) ) / dt
           d(z) = 3/2 - 2 z + z^2/2                                              second-order backward differences
```

`Z_0` goes into the system matrix, the rest is a known force. With `L = 2N` and `rho^N = sqrt(eps)`, weights are
accurate to about `sqrt(eps)`. If `Z` grows like `s^2`, first remove a mass, a damper and a spring from it, treat
these with the time scheme, and apply the method to the rest.

The static stiffness is `Z(0) = sum_k Z_k`, but the matrix used in the first step is `Z_0`, which is much stiffer. A
static stage before the earthquake must use `Z(0)`.

**Design.** `ConvolutionQuadratureImpedance` condition on the foundation nodes, or on the reduced unknowns of a rigid
foundation. Impedance input: table at the points `s_l`, or a function. A boundary element code must be run at complex
frequencies; tables at real frequencies only are not enough.

**Steps**

1. Weights from a given function. *Check:* `Z = K + C s + M s^2` gives five nonzero weights whose sum is `K`.
2. Condition with history, constant step. *Check:* linear oscillator against its exact solution, second order.
3. Rod on an elastic foundation, `Z = (EA/c) sqrt(s^2 + wc^2)`. *Check:* below.
4. Nonlinear structure: a rocking block above the impedance. *Check:* no uplift gives the result of [DY-15](#dy-15).
5. Memory: keep a window and compress the old part. *Check:* error against the full sum.

**Validation.** Rod of step 3 with `EA/c` = 1, `wc` = 5, displacement `sin 8t`: force amplitude `sqrt(64 - 25)` =
6.245 after the transient, and `wc EA/c` = 5 in statics.

**Risks.** Changing the time step means computing the weights again. Accuracy falls towards the end of the window, so
make it about 1.5 times longer than the analysis.

**Implementation.** Done. `python_scripts/convolution_quadrature.py` (`CalculateWeights`, `GetLaplacePoints`, `RegularPart`, `Convolution`,
`CreateDiskImpedance`) and `soil_impedance_process.py` in Structural Mechanics. Tests: `tests/test_soil_impedance.py`.

- There is no new condition: `Z_0` and the terms of inertia and damping are the matrices of a `Superelement`
  ([DY-06](#dy-06)) in the nodes of the foundation, and the past is its load. So it works with any solver and scheme.
- Impedance: a function of `s`, a file with the values in `GetLaplacePoints` (boundary elements), or a rigid disk on a
  half-space with the cone models of Wolf, with the translations, rocking and torsion.
- `M s^2 + C s + K` of the high frequencies goes to the time scheme (`"regular_part" : "automatic"`), from a fit.
- Static stage (`"static_time"`) with `Z(0)`, and then the quadrature with the change of displacement.
- Memory: the first weights of a window are summed, and the other ones are a recursion from the singular values of their
  Hankel matrix. In the rod, 3000 steps of the past become 64 numbers, with an error below 1e-3 in the reaction.
- Checked: five weights and their sum; oscillator with second order against Runge and Kutta; rod with 6.245 within 2 %; disk
  with the exact static stiffness and plane waves in high frequencies; tower of 1000 t on a disk with a base that can lift:
  without uplift it is the solution in frequency (error below 0.6 %, second order), and with uplift the motion is larger.
- The reference of the last check is a transform of Fourier, because [DY-15](#dy-15) does not exist yet.
- The seismic motion without the structure is given with `SetFreeFieldMotion`.

<a id="dy-18"></a>
### DY-18 · Model updating by constitutive relation error

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SysId | Medium | M | 3 | [DY-13](#dy-13) | none | none |

**Why.** Updating a model from measured modes with a least-squares misfit needs many sensors and says nothing about
where the model is wrong. This method expands the measurement with the model itself and gives an error map by element.

**Origin.** Ladeveze's constitutive relation error; dynamic form [Deraemaeker 2002](#ref-deraemaeker2002). Code_Aster:
`CALC_ERC_DYN` (R4.10.07, U4.53.41).

**Kratos today.** `applications/SystemIdentificationApplication` has displacement and strain sensors and one
measurement residual response, for static data.

**Formulation.** At a measured frequency `w` with data `y` at sensors `H`:

```text
min over u, v, z:   g/2 (u-v)^T K (u-v) + (1-g)/2 w^2 (u-z)^T M (u-z) + (1-a)/a (H u - y)^T G (H u - y)
subject to:         K v = w^2 M z
```

`u - v` measures the stiffness error, `u - z` the mass error. The conditions reduce to one symmetric indefinite system
of size `2n` per frequency, with `u` and `u - v` as unknowns, and `u - z = -g/(1-g) (u - v)`. The first two terms
split by element: the large ones show where the model is wrong. `G` may be the stiffness plus mass reduced to the
sensors.

**Design.** `ConstitutiveRelationErrorResponseFunction` in the SysId application. Gradients with respect to stiffness
parameters need no adjoint solve, because the system is a minimisation. Use the sensors of [DY-13](#dy-13).

**Steps**

1. Assemble and solve the system on a small dense problem. *Check:* the test below.
2. Sparse version with a direct solver for indefinite matrices. *Check:* same values on a beam.
3. Element error map. *Check:* a spring made 20 % softer in the synthetic data has the largest value.
4. Gradient. *Check:* finite differences.
5. Updating loop: correct only the few worst regions, repeat. *Check:* recovers the spring with 2 % noise, better than
   the plain misfit.

**Validation.** Three unit masses between four unit springs, sensors on masses 1 and 2, `a = g = 0.5`, `G = [3, -1;
-1, 2.75]`. Exact first mode: value 0. Second mode `(-1, 0)` with its frequency raised by 25 %: total 0.0896433, model
part 0.0834547, `u = (-0.95742, 0.03811, 0.49458)`. This is code_aster test `sdld107`.

**Implementation.** Done in `SystemIdentificationApplication`: `utilities/constitutive_relation_error.py` and `ConstitutiveRelationErrorResponse`
(`responses/constitutive_relation_error_response.py`) for the optimization process. Tests: `test_constitutive_relation_error.py`.

- `ConstitutiveRelationError` solves the system for given matrices, sparse, with the two unknowns of each dof together and a
  factorization with pivots. `ModalConstitutiveRelationError` takes them from a model part, the sensors of any type and some
  modes. The functional is divided by the energy of the initial model, so the scale of the measured shapes has no effect.
- `G` is by default `K + w^2 M` of the initial model condensed to the sensors. It does not change with the properties.
- Map: `ModalBasisUtility.CalculateElementProducts`, new, gives `u^T (K - s M) v` of each element.
- Gradient: `g/2 (u^T dK u - v^T dK v) + (1 - g)/2 w^2 (u^T dM u - z^T dM z)`. Within 1e-3 of the differences for Young's
  modulus, density and thickness.
- Validation: 0.0896433, 0.0834547 and `u` as above. In a chain of ten springs with all the masses measured, the soft spring has
  always the largest error, five times the next one. With sensors in only four masses the largest one can be another spring.
- `ConstitutiveRelationErrorUpdating` corrects the region with the largest error, and adds others while the error decreases. In a
  plate with eight strips, six sensors and three modes with 2 % of noise (0.2 % in the frequencies), it finds the strip in the
  five samples with an error below 0.02 in the factor. Least squares with the same data and the eight factors has errors of more
  than 0.2.
- The weight of the measurement decides: with `a` = 0.5 or 0.9 the noise hides the error of the model, and with 0.999 it does not,
  because near sensors give a very stiff `G`.
- The processes of the supports free the dofs at the end of each step, so the response applies them again before the matrices.

<a id="dy-19"></a>
### DY-19 · Floor spectra with equipment interaction

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | Medium | S | 2 | [DY-03](#dy-03) | none | none |

**Why.** Heavy equipment changes the motion of the floor that carries it. Usual floor spectra ignore this and can be
much too severe near resonance.

**Origin.** [Igusa & Der Kiureghian 1985](#ref-igusaderkiureghian1985). Code_Aster: `CALC_SPECTRE_IPM` (R4.05.08,
U4.32.12), spectrum smoothing and broadening (U4.32.13).

**Kratos today.** Nothing; needs the tools of [DY-03](#dy-03).

**Formulation.** The building model contains the equipment as plain mass. Its floor mode has mass `m_1 (1+L)`,
circular frequency `w_1`, damping `x_1`, where `L = sum_i L_i` and `L_i` is the mass ratio of equipment oscillator `i`
(`w_i`, `x_i`):

```text
D_i = w_i^2 - p^2 + 2 i x_i w_i p,    T_i = 1 + p^2 / D_i                        motion of oscillator i relative to its floor
D_1* = w_1^2 (1+L) - p^2 + 2 i x_1 w_1 (1+L) p
floor with real equipment:     T_B = 1 + p^2 ( 1 + sum L_i T_i ) / ( D_1* - p^2 sum L_i T_i )
floor with equipment as mass:  T_A = 1 + p^2 / D_1,      D_1 = w_1^2 - p^2 + 2 i x_1 w_1 p
corrected motion:  A_new(p) = A(p) T_B / T_A,   back to time, then the response spectrum
```

**Steps**

1. Transfer function. *Check:* `T_B / T_A = 1` for zero mass and for very stiff equipment; `T_B` equals a direct solve
   with four masses.
2. Correction of a time history. *Check:* direct transient of the full system.
3. Spectra for several dampings, envelope of several runs, broadening by a given percentage, smoothing. *Check:* never
   below the raw curve.
4. Process that takes the floor node history of an analysis.

**Validation.** `m_1` = 1, `k_1` = 4000, `x_1` = 0.07, equipment masses 0.05, 0.025, 0.025 with stiffness 200, 800, 50
and damping 0.05. Near 10 Hz, `|T_B/T_A|` = 0.263. With a 20 Hz sine at the base, code_aster test `sdld109` lists
spectrum values 0.4259, 1.4405, 1.9375, 3.3982 and 1.4601 at 5, 10, 15, 20 and 25 Hz.

**Implementation.** In `StructuralMechanicsApplication`: `python_scripts/seismic/floor_spectra.py` and `floor_spectrum_process.py`. Tests: `test_floor_spectra.py`.

- The factor is written as `1 / (1 + H sum m_i (T_i - 1))`, with the acceleration `H` of the floor for a unit force on it in the model with the equipment as mass. With one mode it is `T_B / T_A`, and it is exact for buildings with any number of modes. Without all the modes, use their residual static flexibility.
- `|T_B / T_A|` = 0.263 near 10 Hz. The five values of `sdld109` are obtained within 0.2 %, with a damping of 5 % and 20 s of the sine.
- With three floors and two pieces of equipment, the history and the spectrum agree with the complete system within 1 %. The spectrum without interaction is more than 1.5 times larger near the equipment.
- Broadening and smoothing are never below the curve, and the smoothing is at most the tolerance over it.
- The frequencies of the process depend on the damping: with 40 per decade and a damping of 2 %, peaks between two of them were 14 % lower.

<a id="dy-20"></a>
### DY-20 · Random matrices for model uncertainty

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Low | S | 3 | [FND-13](#fnd-13) | [DY-02](#dy-02), [DY-06](#dy-06) | none |

**Why.** Parameter studies cover uncertain data, but not a model that is itself wrong. Random matrices around the
reduced model give an estimate of that, with one number per matrix.

**Origin.** [Soize 2000](#ref-soize2000). Code_Aster: `GENE_MATR_ALEA` (R4.03.05).

**Formulation.** For a positive definite reduced matrix `A = L_A^T L_A` of size `n` and a dispersion `d` between 0 and
`sqrt((n+1)/(n+5))`:

```text
A_rand = L_A^T G L_A,    G = L^T L,   L upper triangular, independent entries,   s = d / sqrt(n+1)
i < j:   L_ij = s U,                 U normal (0, 1)
i = j:   L_jj = s sqrt(2 V_j),       V_j gamma variable with shape (n+1)/(2 d^2) + (1-j)/2 and scale 1
E[G] = I,    G is always positive definite
```

**Design.** A Python module with NumPy on the reduced matrices of [FND-13](#fnd-13) or [DY-06](#dy-06). A driver runs
samples through [DY-02](#dy-02) or the harmonic response, and collects quantiles.

**Steps**

1. Generator. *Check:* mean of 20 000 samples equals the identity within statistical error; for `n = 1` the variance
   is `d^2`.
2. Driver with fixed seed and parallel samples. *Check:* same result for any number of threads.
3. Quantiles and convergence plot. *Check:* standard error falls as the square root of the number of samples.
4. Free structures: keep rigid modes. *Check:* their frequencies stay zero.

**Validation.** Code_Aster tests: `sdns01`, `shls200`.

<a id="track-el"></a>
## 7.5 Structural elements (EL)

<a id="el-01"></a>
### EL-01 · Fibre section and section solver for beams

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, CLA | High | M | 1 | [CL-04](#cl-04) | none | [EL-02](#el-02), [EL-10](#el-10) |

**Why.** Frames in reinforced concrete and steel under earthquake or fire need a section that yields point by point.
Kratos beams take a generalised law already, so the missing part is the section.

**Origin.** [Spacone 1996](#ref-spacone1996). Code_Aster: `POU_D_EM`, `POU_D_TGM`, `DEFI_GEOM_FIBRE` (R3.08.08,
R3.08.09), and `MACR_CARA_POUTRE` for section constants (R3.08.03).

**Kratos today.**
`applications/StructuralMechanicsApplication/custom_elements/beam_elements/non_linear_timoshenko_beam_element_3D2N.h`
calls its law with six generalised strains through the Cauchy response. The available beam laws are elastic
(`timoshenko_beam_elastic_constitutive_law_3d.h`). Geo has a tabulated moment-curvature law in plane strain.

**Formulation.** Generalised strain `e = (ea, ky, kz, gy, gz, kx)`; at fibre `f` with position `(y, z)` and area `A`:

```text
eps_f = ea + z ky - y kz
N = sum sig A,   My = sum sig z A,   Mz = - sum sig y A
D_sec = sum E_t A [1, z, -y]^T [1, z, -y]          shear and torsion: elastic, or from a 3D-stress fibre
```

Check the sign convention against the element before coding. *Force-based element (second stage):* section forces come
from exact equilibrium, `s(x) = b(x) q`; a local iteration finds section strains so that compatibility holds; one
element per member captures plastic hinges. Softening needs a hinge length that is tied to the integration weight.

*Section solver.* On a triangle mesh of any section solve `lap w = 0` with `dw/dn = z ny - y nz` for the warping
function. It gives the torsion constant, shear centre and shear coefficients.

**Design**

- `FiberSection3D` utility: list of `(y, z, A, properties)`, from JSON, from patches (rectangle, circle, rows of bars)
  or from a 2D mesh.
- `FiberSectionConstitutiveLaw` with strain size 6 that owns one uniaxial law per fibre ([CL-04](#cl-04)). State
  recovery and output per fibre.
- `section_properties_solver.py` with the Laplace problem on a 2D model part.

```json
"constitutive_law": {
    "name"   : "FiberSectionConstitutiveLaw",
    "section": {
        "patches": [{"type": "rectangle", "y": [-0.15, 0.15], "z": [-0.25, 0.25], "divisions": [6, 20], "properties_id": 2}],
        "bars"   : [{"y": -0.11, "z": -0.21, "diameter": 0.02, "properties_id": 3}],
        "shear"  : {"model": "elastic", "area_y": 0.125, "area_z": 0.125, "torsion_constant": 0.0028}
    }
}
```

**Steps**

1. Section with elastic fibres. *Check:* equals the elastic beam law to the quadrature error `O(1/n^2)`.
2. Nonlinear fibres and section tangent. *Check:* moment-curvature curve below.
3. Use in the existing Timoshenko element. *Check:* cantilever collapse load `M_p / L`.
4. Section solver. *Check:* torsion constants below.
5. Cyclic column of reinforced concrete under constant axial force. *Check:* against published tests.
6. Force-based element as a new element class. *Check:* same result with one element as with eight displacement-based
   ones.
7. Hinge regularisation. *Check:* post-peak response independent of the number of points.
8. Thermal strain field over the section (fire). *Check:* bowing of a heated beam.

**Validation**

- Rectangle, perfect plasticity: `M(k) = M_p ( 1 - (k_y/k)^2 / 3 )`, `M_p = sig_y b h^2 / 4 = 1.5 M_y`.
- Torsion constant: square 0.14058 `a^4`; 2:1 rectangle 0.22868 `a b^3` with `b` the short side.
- Code_Aster tests: `ssll107a` (series), `ssnl502c`, `ssnl136`, `ssll104a`.

**Implementation.** `FiberSectionConstitutiveLaw` and `FiberSectionConstitutiveLaw2D` (SMA) for the Timoshenko beams, with the
uniaxial laws of the fibres in the sub properties; the elements `ForceBasedBeamElement2D2N` and `ForceBasedBeamElement3D2N`;
`SectionPropertiesUtility` with `section_properties_solver.py`; and `fiber_section_temperature_process.py`. `"shear"` is next to
`"section"` in the settings, not inside it. Tests: `test_fiber_sections.py` (SMA) and `test_nonlinear_fiber_sections.py` (CLA),
which has a frame from project files. What was learned:

- The beams did not use the terms of the section that couple axial force and bending, and the linear 3D element has the opposite
  sign in the curvature around `y`. The law says that its curvatures follow the right hand rule (`RIGHT_HANDED_CURVATURES`).
- Defects fixed in the existing 3D beams: `LOCAL_AXIS_2` set by the processes of the local axes was ignored, a beam going along
  `-Y` gave NaN, and the non-linear beam did not save the state of its laws.
- The element with forces is solved with Newton and a line search on the potential of the sections: cracks that open and close
  gave cycles without it. If it does not converge in an iteration, the element continues linear, and the step ends with an error
  only if it is still like that at the end.
- A concrete without tensile strength needs the stiffness of compression at zero strain, or the first iteration depends on
  rounding errors. Changed in `UniaxialKentParkConcreteLaw`.
- The cyclic column is compared with a mesh of elements with displacements (8 percent of difference), because there are no
  digitised published tests.

Not done: fibres with 3D stress for the shear, parameters of the fibres that depend on the temperature, and large displacements in
the element with forces.

<a id="el-02"></a>
### EL-02 · Beam with warping and general section properties

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | Medium | M | 3 | [EL-01](#el-01) | none | none |

**Why.** Open thin-walled steel sections twist and warp; without warping, lateral buckling loads are wrong.

**Origin.** Vlasov theory. Code_Aster: `POU_D_TG`, `POU_D_TGM` (R3.08.04); newer `POU_D_SQUE`.

**Kratos today.** No warping degree of freedom in SMA. The Bernoulli beam in IgaApplication states that warping is
neglected.

**Formulation**

```text
extra unknown: rate of twist a;   torque T = GJ th' - EIw th''',   bimoment B = - EIw th''
u_x = u - y th_z + z th_y + w(y, z) a,      shear centre and centroid differ
geometric stiffness with Wagner term  integral sigma (y^2 + z^2) th'^2
```

**Steps**

1. Constants `Iw`, shear centre and Wagner coefficients from [EL-01](#el-01). *Check:* I and C sections from tables.
2. Linear element with 7 unknowns per node. *Check:* restrained torsion below.
3. Fibre version with warping strain. *Check:* plastic bimoment.
4. Second-order terms. *Check:* lateral buckling moment `M_cr = (pi/L) sqrt( EI_z GJ (1 + pi^2 EIw/(GJ L^2)) )`.
5. Joints: options to transmit, block or free the warping. *Check:* each on a two-member frame.

**Validation.** Cantilever with warping blocked at the support and torque `T` at the tip: `th(L) = (T/GJ)( L -
tanh(kL)/k )` with `k = sqrt(GJ/EIw)`; the factor on `T L / GJ` is 0.518 for `k L` = 2.

**Implementation.** Done in `StructuralMechanicsApplication`. Tests: `test_warping_beams.py`.

- `WarpingBeamElement3D2N` is linear, and `LargeRotationWarpingBeamElement3D2N` corotational, with the terms of second order inside
  of the element (elongation by the slopes, and the helix `phi'^2 / 2` of the fibres, which is the term of Wagner). Both have 14
  dofs: displacement of the centroid, rotation and `WARPING`. The derivatives come from second order dual numbers.
- The section laws have eight strains: the six of the other beams, `phi''` and the helix. `WarpingBeamElasticConstitutiveLaw` uses
  constants, and `FiberSectionWithWarpingConstitutiveLaw` any uniaxial law in the fibres. `section_properties_solver` gives the
  constants, the coefficients of Wagner and the warping of each fibre.
- Restrained torsion: 0.518 at `kL` = 2, with an error below 1e-4 with four elements. Shear centre of a channel in any direction of
  space: a force there does not twist it.
- Buckling with a constant moment: 0.4 % with 16 elements, also with sections without symmetry (Wagner coefficient of 0.08 m
  and -0.08 m). The stiffness of bending has to be large, because the formula neglects the deflection before the buckling: with
  the real section the moment is higher. Column with the shear centre out of the centroid: 0.1 % from the cubic equation.
- Right angle frame (240 x 30 x 0.6): 1.088 and 0.680 for both directions of the force. They are different only if the corner is in
  equilibrium with the turns. Bend of 45 degrees: 46.95, 15.60, 53.56 (Simo and Vu-Quoc: 47.23, 15.79, 53.37).
- Bimoment of plasticity: the one of the flanges for 0.5, 2 and 20 times the elastic curvature, within 1 %.
- `warping_joint_process.py`: "block", "free" and "transmit" with a factor. The last two separate the node with constraints.
- Not included: the inertia of the warping, the shear strain of bending, and the yield by the shear stresses of torsion.

<a id="el-03"></a>
### EL-03 · Three-field u-p-theta solid with log strain

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | L | 3 | [FND-10](#fnd-10) | none | [NU-05](#nu-05) |

**Why.** Metal plasticity at large strain, and soft tissue or rubber, lock with ordinary elements. Kratos has mixed
elements for this, but most are for small strain or not designed for laws written in log strain.

**Origin.** [Taylor 2000](#ref-taylor2000), [Simo & Taylor & Pister 1985](#ref-simotaylorpister1985). Code_Aster:
`3D_INCO_UPG` with `GDEF_LOG` (R3.06.08, R5.03.24); tests `ssnv231`, `ssnv112k`, `sslv130`.

**Kratos today.** `total_lagrangian_q1p0_mixed_element.h`, `total_lagrangian_mixed_volumetric_strain_element.h`, the
small-displacement mixed families, B-bar. Check which already cover quadratic simplices with an inf-sup stable pair.

**Formulation.** Fields `u`, pressure `p`, volumetric log strain `th`; `E` from [FND-10](#fnd-10):

```text
E* = E_dev + (th/3) I ,    (T, D) = law( E* ),    Tm = tr T / 3
u:   integral ( T_dev + p I ) : dE(du) dV = external work
p:   integral ( tr E - th ) dp dV = 0
th:  integral ( Tm - p ) dth dV = 0
spaces: P2 - P1 - P1 (nodal), or P2+ - P1 discontinuous
linear simplices: add a bubble to u, or stabilise p with the part of its gradient orthogonal to the finite element space
```

The two-field form (`u`, `p`) follows by eliminating `th` when the bulk response is elastic.

**Design.** `LogStrainMixedUPGElement` for 2D6N, 3D10N, with 2D8N and 3D20N later. Nodal variables `DISPLACEMENT`,
`PRESSURE`, `VOLUMETRIC_STRAIN` (used by the present mixed elements; check the sign convention). Corner-node-only
unknowns need care in the solver.

**Steps**

1. Compare the present elements on Cook's membrane and an upsetting test. *Check:* a table shows which gap this item
   fills; stop here if there is none.
2. Small-strain element. *Check:* patch test; inf-sup numerical test.
3. Log-strain version and tangent. *Check:* quadratic convergence.
4. Plastic flow at 50 % strain. *Check:* no pressure oscillation; hardening curve recovered.
5. Follower loads. *Check:* internally pressurised sphere.
6. Iterative solver settings for the saddle-point system. *Check:* mesh-independent iteration count.

**Validation.** Notched bar with `sigma_y` = 150 MPa (`ssnv231`): with perfect plasticity the load must not exceed the
limit load. Thick sphere, fully plastic: `p = 2 sigma_y ln(b/a)`.

**Implementation.** `MixedUPThetaElement<TIsFinite>` in SMA, registered as `SmallDisplacementMixedUPThetaElement` and `TotalLagrangianMixedUPThetaElement` with all the plane and solid geometries of first and second order. Axisymmetric when the law has 4 strains.

- *Gap.* The mixed elements that existed are stabilised linear simplices, B-bar or Q1P0. None was a quadratic pair that fulfils the inf-sup condition.
- *Formulation.* The law receives `F* = (e^th / J)^(1/n) F`, and not only the modified logarithmic strain, so all the laws for finite strains work and not only the ones in logarithmic strain. `n` = 2 in plane strain, so that the laws of plane strain can be used; there `PRESSURE` is the mean of the two stresses of the plane. The tangent is exact and symmetric.
- *Linear geometries.* Instead of a bubble, projection of the pressure on its mean in the element (Dohrmann and Bochev 2004). They need at least 4 points in tetrahedra and 3 in triangles: with one the volumetric strain is not determined.
- *Solver.* `"volumetric_strain_dofs"` and the new `"pressure_dofs"`.
- *Results* (`test_mixed_u_p_theta.py`, 9 tests). Patch test in 10 geometries. Inf-sup constant of P2-P1 0.287 in the three meshes. Cook's membrane with Poisson ratio 0.4999 and 16 divisions: standard linear triangle -75 %, mixed one -9 %. Cylinder compressed 50 % (logarithmic strain) between rough plates: mean stress jumps inside the elements five times smaller than with the standard quadratic element, hardening curve within 1e-4. Thick sphere fully plastic `2 s_y ln(b/a)` within 1e-5. Rubber sphere with follower pressure within 0.5 %. Cracked bar with perfect plasticity: between 0.96 and 1 of the limit load of Prandtl, and the standard element exceeds it.
- *Step 6 not achieved.* `amgcl_ns` with `"schur_variable" : "PRESSURE"` and `"adjust_p" : 1` solves the system, but the iterations grow with the mesh (29, 44 and 400 with 8, 16 and 32 divisions). `amgcl` fails because of the zeros in the diagonal. It needs a preconditioner with the mass matrix of the pressure divided by the shear modulus. Use a direct solver with pivoting. The test `ssnv231` was not reproduced; the cracked bar replaces it.
- *Large plastic steps* with imposed displacements need a first guess extrapolated from the previous steps.

<a id="el-04"></a>
### EL-04 · Eight-node solid-shell

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | L | 3 | [FND-10](#fnd-10) | none | none |

**Why.** One element for thin and thick parts, with solid connections and 3D laws, no rotations. Useful for contact on
both faces.

**Origin.** [Abed-Meraim & Combescure 2009](#ref-abedmeraimcombescure2009), [Dia 2020](#ref-dia2020). Code_Aster: the
`SHB` family (6, 8, 15 and 20 nodes) in the 2017 version; `COQUE_SOLIDE`, an eight-node solid-shell with a ninth node
for pinching, in version 18 (R3.07.10).

**Kratos today.**
`applications/StructuralMechanicsApplication/custom_elements/solid_elements/solid_shell_element_sprism_3D6N.h` (six
nodes, needs neighbours). Processes to make solid-shell meshes from shells exist.

**Formulation (main route).** Eight corner nodes plus one node at the centre, which holds a single unknown: the extra
thickness displacement `w9`.

```text
one integration point in the plane, five Gauss-Lobatto points through the thickness (surface points included)
E = E_compatible(u, w9)  with assumed natural shear and thickness strain  +  one enhanced parameter: E33 += z a
w9 and a make E33 linear in z, so bending with Poisson effect and pressure on one face are right
hourglass control: only on the deviatoric part, with the initial or the current modulus; w9 is kept global, a condensed
```

This gives a full 3D stress with a realistic normal component, which contact and forming need.

**Alternative.** The `SHB8` type without a ninth node: strain projected to remove locking, six hourglass modes
controlled in a corotational frame. It is cheaper but gives poor pinching. Decide after step 1.

**Steps**

1. Literature benchmark of both options in a small prototype. *Check:* patch tests, pinched cylinder, Scordelis-Lo
   roof, twisted beam.
2. Linear element. *Check:* eigenvalues: six zero modes only.
3. Corotational and total Lagrangian forms. *Check:* large bending of a cantilever; post-buckling of a cylinder.
4. Plasticity. *Check:* thickness points converge; springback of a bent strip.
5. Mass matrix and critical step for explicit use.
6. Pressure and contact on both faces. *Check:* thickness pinching.

**Validation.** Code_Aster tests: `ssls123a`, `ssls125a`; `ssls133a` and `ssns101a` exist only in the 2017 version.

<a id="el-05"></a>
### EL-05 · Reinforcement grids

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, CLA | Medium | M | 2 | [CL-04](#cl-04) | [CL-16](#cl-16) | none |

**Why.** Reinforcement mats in shells and walls: one direction of steel per layer, at some offset.

**Origin.** Code_Aster: `GRILLE_EXCENTRE`, `GRILLE_MEMBRANE` (R3.08.07); corroded bars (R7.01.20) and bond joint
`JOINT_BA` (R7.01.21).

**Kratos today.** Membranes and layered shells; serial-parallel mixture in solids. No unidirectional membrane.

**Formulation**

```text
strain along the bars:  e = d . ( E + h K ) . d      d: direction in the tangent plane, h: offset
N = As sig(e) d (x) d,   M = h N                     As: steel area per unit width
```

**Design.** Three ways to use it: `UnidirectionalMembraneLaw` in the existing membrane element (nodes shared with a
solid face); a layer in the shell section; an embedded version without shared nodes, tied by interpolation
(constraints) for surface meshes inside solids.

**Steps.** Law; shell layer with offset; embedded option; bond-slip as an extension with [FR-03](#fr-03); corrosion as
a loss of area, of ductility and of bond, given by the user. *Checks:* two orthogonal mats at 45 degrees give the hand
value of shear stiffness; bending of a doubly reinforced strip; embedded and shared-node versions agree.

**Validation.** Cracked reinforced panel in tension: stiffness between bare steel and the uncracked section.

**Implementation.** In the ConstitutiveLawsApplication: `ReinforcementGridLaw` (`custom_constitutive/structural_elements_constitutive_laws/`), registered as `ReinforcementMembraneLaw`, for `MembraneElement`, and `ReinforcedShellSectionLaw`, for the thick
shells with 8 generalised strains, where the mats are added to another law of the section. The settings have a list of mats (area, angle, offset, uniaxial law, sub properties). Tests: `test_reinforcement_grids.py`.

- The embedded option does not need new code: a membrane with its own nodes and `EmbeddedEntityUtility.TieNodes`. With the same mesh the results are the ones of shared nodes, and with other mesh the difference is under 1 %.
- Bond: the membrane is joined to the solid with the cohesive elements of [FR-03](#fr-03). With an elastic bond the slip is the one of the formula of the pulled bar. The loss of bond by corrosion is in the parameters of that interface.
- Corrosion: loss of area, and linear losses of strength and ductility with coefficients of the user. It can come from the material, `REINFORCEMENT_CORROSION`, so an accessor can change it in time. The strain of the law is scaled with the
  strength, so the elastic modulus of the steel does not change.
- The angle is from the first local axis of the element. `MembraneElement` can have `LOCAL_MATERIAL_AXIS_1` and `_2`, and the `CSDSG3` triangle `LOCAL_AXIS_1`. Without them the axis follows the first edge, and in a mesh of triangles
  the bars would change of direction. `MITCThickShellElement3D4N` cannot have other axes.
- The old shells with `ShellCrossSection` do not use the laws of 8 strains. There, the mats can be membranes tied to the shell with an eccentricity.

<a id="el-06"></a>
### EL-06 · Prestressing tendons

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | M | 2 | none | [CL-04](#cl-04), [CL-07](#cl-07) | none |

**Why.** Prestressed bridges, tanks and containment vessels. Users now impose the force by hand and must compute
losses outside Kratos.

**Origin.** EN 1992-1-1 section 5.10. Code_Aster: `DEFI_CABLE_BP`, `CALC_PRECONT` (R7.01.02), sheathed tendon
`CABLE_GAINE` (R3.08.10); tests `ssnv137a`, `ssnv164a` to `d`, `sslv115a`, `ssls137`.

**Kratos today.**
`applications/ConstitutiveLawsApplication/python_scripts/set_up_pre_stressed_oriented_composite_materials.py` imposes
a prestrain in solids crossed by tendons, through the mixture law. No losses, no tensioning sequence.
`applications/CableNetApplication/custom_elements/sliding_cable_element_3D.hpp` is a cable that slides over nodes with
friction; it is not tied to a solid.

**Formulation**

```text
friction:       P(x) = P0 exp( - mu ( th(x) + k x ) )       th: cumulated angle
anchorage slip: find w with  integral_0^w ( P - P_after ) / (E A) dx = slip;   P_after = P(w)^2 / P(x)
                if w exceeds the tendon length: P falls everywhere, P_after = c / P(x), with c from the same integral
two jacks:      P = max( P_1, P_2 ),  each computed from its own end;   if both slips overlap, take the smaller of the two
relaxation:     EN 1992-1-1 3.3.2 classes 1 to 3
elastic, creep and shrinkage losses follow from the model once the tendon is bonded
coupling:       tendon nodes tied to the host element by its shape functions (linear constraints), eccentricity included for shells
```

*Tensioning in three steps.* (1) Compute the nodal forces that balance the force profile on the tendon alone. (2)
Apply them to the concrete, with zero tendon stiffness. (3) Replace them by the initial stress of an active truss;
nothing should move. This avoids the elastic loss that would appear if stiffness were active during jacking.

*Unbonded tendon.* A line element with three unknown fields: the displacement `u` of the sheath, tied to the concrete;
the slip `g` of the tendon along it (both quadratic); and a multiplier for the axial interface force (linear). Coulomb
friction with the threshold `( mu dth/dx + mu k ) P` gives back the exponential law. Free, fixed and rubbing tendons
are the same element with three laws.

**Design.** `PrestressingTendonProcess`: reads a polyline or spline, meshes trusses, finds host elements with
`kratos/utilities/binbased_fast_point_locator.h`, creates `MasterSlaveConstraint` objects, computes the force profile,
and handles the stages. Uses existing truss elements with an initial stress.

**Steps**

1. Geometry and angles. *Check:* circular arc.
2. Losses by friction and slip. *Check:* below, and equilibrium of slip.
3. Coupling. *Check:* force and moment resultants on the concrete are zero for a closed tendon system.
4. Three-step tensioning. *Check:* final tendon force equals the computed one to 0.1 %.
5. Several tendons in sequence. *Check:* elastic shortening loss of the first tendons by hand.
6. Relaxation, creep and shrinkage with [CL-07](#cl-07). *Check:* long-term loss against the code formula.
7. Unbonded tendon element. *Check:* jacking one end gives the profile of step 2; with zero friction the force is
   uniform.

**Validation.** `mu` = 0.2, `k` = 0.01 per m, 20 m, 0.5 rad: `P/P0` = 0.8694. Simply supported beam with a parabolic
tendon: equivalent load `8 P e / L^2`. With the mirror rule, `P(x) P_after(x)` is constant over the slip length.

**Implementation.** `PrestressingTendonProcess` (`applications/StructuralMechanicsApplication/python_scripts/prestressing_tendon_process.py`) has the mesh, ties, losses and stages, and `python_scripts/prestressing_tendon.py` the
geometry and the losses. `EmbeddedEntityUtility` (`custom_utilities/embedded_entity_utility.h`) finds the hosts and creates the constraints; [EL-12](#el-12) can use it. The unbonded tendon is
`UnbondedTendonElement2D3N`/`3D3N` (`custom_elements/truss_elements/unbonded_tendon_element.h`) and the relaxation is `UniaxialPrestressingSteelLaw` in the Constitutive Laws Application.
Tests: `applications/StructuralMechanicsApplication/tests/test_prestressing_tendons.py` and `applications/ConstitutiveLawsApplication/tests/test_uniaxial_laws.py`.

Learned:

- The element with a multiplier for the interface force, as in the formulation above, was prototyped and abandoned: the Newton iterations cycled between stick and slip. The final element has a quadratic `u`, a slip `g` that is linear in each half, and the friction in the nodes with an
  elastic stick stiffness. `TENDON_INTERFACE_FORCE` is only a result.
- With jacks in both ends the whole tendon can move as a rigid body during the iterations, so Newton needs a line search. This showed a defect of `LineSearchStrategy` in the core: after the first two points it projected the
  residual on the last increment instead of on the direction of the search, and it could leave the interval with the solution. Corrected, with the test `test_line_search.py`, which fails with the previous version. With the corrected strategy and the settings of the documentation of the process, 48 of 48 cases converge
  (10 to 60 elements, one or two jacks, several slips).
- `LinearTrussElement`, `TotalLagrangianTrussElement` and `MembraneElement` did not call `FinalizeMaterialResponse`, so the laws with history (plasticity, relaxation) started each step from the virgin state. Corrected, with tests.
- The laws with time of the Constitutive Laws Application added the creep or relaxation of one more step to the results that the elements calculate after the end of the step. Now `FinalizedStepTime` gives a zero increment there.
- The reactions of the fixed nodes that are hosts do not have the forces of their tied nodes, which are in the reactions of the tied nodes. A tied node cannot be the host of other ones.
- Long-term loss of a centred tendon with creep and relaxation: 159.97 MPa against 159.99 of an independent integration of the section. The formula 5.46 of EN 1992-1-1 has a difference of 5 %, due to its fixed factors.
- Not corrected: the axial force of `TotalLagrangianTrussElement` is `A S`, without the stretch `l / L` that `TrussElement3D2N` has, so its error is of the size of the strain.
- The tests of code_aster were not reproduced. The validation uses the analytical losses and equilibrium.
- Four regression tests of the Geo application with the line search had references without convergence (the biaxial one had a lateral stress of 107 kPa with a load of 100). With the corrected strategy and a criterion that sees the tied degrees of freedom the biaxial one gives the exact stresses, 100 and 252.67 kPa, and the references were updated. `ResidualCriteria` ignores the residual of the degrees of freedom of the constraints.

<a id="el-07"></a>
### EL-07 · General discrete element with nonlinear laws

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | Medium | M | 2 | none | none | [EL-13](#el-13) |

**Why.** Connections, bearings, isolators, stops, soil springs. One element with a law per direction covers them all.

**Origin.** Code_Aster: `DIS_T`, `DIS_TR` with laws `DIS_CHOC`, `DIS_ECRO_TRAC`, `DIS_VISC`, `DIS_BILI_ELAS`,
`DIS_GOUJ2E_PLAS`; newer `CHOC_ENDO`, `JONC_ENDO_PLAS` (R5.03.17) and `DASHPOT`. The last one is not a damper: its
force is proportional to the displacement increment of the step.

**Kratos today.** `BushingElement3D2N` and `SpringDamperElement` in
`applications/StructuralMechanicsApplication/custom_elements/nodal_elements/`; stiffness is linear or a table, with no
history.

**Formulation**

```text
local frame R;  d = R (u2 - u1) with rigid offsets;   F = law(d, v, history),   K = dF/dd,  C = dF/dv
laws: general 12x12 matrix · elastic-plastic with kinematic hardening · gap and friction · v^a damper · Zener ·
      bilinear isolator with coupled horizontal directions (Bouc-Wen) · friction pendulum: F = N u/R + mu(v) N sign(v) ·
      impact with a force cap, plastic gap, and stiffness that falls with damage ·
      wall-slab hinge: moment-rotation with a crack in each direction, then plastic rotation with kinematic hardening ·
      quasi-static stabiliser: F = c (d_n+1 - d_n) per step, to hold rigid motion until contact closes
```

Shallow footings have their own item, [EL-13](#el-13).

**Design.** `DiscreteElement3D2N` and a one-node version, with a constitutive law of strain size 6 (relative
displacement and rotation). The laws are ordinary Kratos laws, so the driver of [FND-07](#fnd-07) tests them, and
[DY-02](#dy-02) reuses them.

**Steps**

1. Element with a full matrix and offsets. *Check:* equals the bushing element; rigid motion gives no force.
2. Gap and friction. *Check:* energy lost per friction cycle `4 mu N d`.
3. Plastic and Bouc-Wen. *Check:* loop area; circular path in the plane.
4. Rate laws. *Check:* tangent with respect to velocity in the Bossak scheme.
5. Friction pendulum. *Check:* period `2 pi sqrt(R/g)`.
6. Impact with damage and wall-slab hinge. *Check:* force never exceeds the cap; stiffness after a cycle equals the
   damaged value; positive and negative cracks are independent.
7. Large rotation of the frame. *Check:* a rotating element keeps its force in the local frame.

**Validation.** One-dimensional impact of a mass on a gap spring against the exact solution. Isolated mass on four
pendulum bearings: base shear and residual displacement against a published test. Code_Aster tests: `sdnd105a`,
`sdnd107a`, `ssnd114`.

**Implementation.** In the SMA, `DiscreteElement3D{1N,2N}` and `LargeRotationDiscreteElement3D{1N,2N}` (`custom_elements/nodal_elements/discrete_element.{h,cpp}`) with the base of their laws, `DiscreteElementLaw`. In the CLA, `DiscreteLaw`
(`custom_constitutive/discrete/`), a list of `"components"` in parallel: linear, uniaxial (any uniaxial law), plastic, gap_friction, friction_pendulum, bouc_wen, viscous, zener, impact, hinge and stabilizer. Tests: `test_discrete_elements.py`.

- One law with components, and not one for each device: an isolator with its stop and its damper is a list, and the axes that a component does not use are free.
- Any Kratos law with 6 strains works in the element. `DiscreteElementLaw` also receives the velocity. Without velocities it is the increment divided by the step, so the same laws are for static analyses and for the material point.
- The element gives the force without `C v`, `C = dF/dv`, because the schemes of Kratos add it.
- Fixed: `StructuralDynamicsScheme` of [DY-10](#dy-10) had only order 1 with nonlinear dampers and `af > 0`, because it used the new `C` with the old velocity. Now the stored residual has the force of the damper of its step. Measured again: order 2.
- The rigid arms put the connection in one point, by default in the middle, which is the bushing element. With only one arm, the other one goes to the same point.
- Large rotations: the relative motion is differentiated twice with dual numbers of second order. The tangent is symmetric. The exact one has an antisymmetric part in the moments, which vanishes when the node is in equilibrium. It was checked.
- Bouc-Wen is integrated with the implicit midpoint rule in substeps. `z` can be 1e-5 over its limit in a circular path.
- Validation: impact of a mass on a gap against the exact solution; mass on four pendulums with friction in two directions against an independent integration of the equations. Not done: the comparison with a published test of pendulums, and
  the Code_Aster tests `sdnd105a`, `sdnd107a` and `ssnd114`.
- [DY-02](#dy-02) still has its own laws for the modal connections: they need rates of the states, and these laws work by steps.

<a id="el-08"></a>
### EL-08 · Hybrid high-order elements

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA (new app possible) | Medium | XL | 4 | [FND-08](#fnd-08), [FND-10](#fnd-10) | none | none |

**Why.** Arbitrary order, any polygon, no volume locking, local equilibrium. Recent versions of code_aster offer it
for elasticity, plasticity and heat.

**Origin.** [Di Pietro & Ern 2015](#ref-dipietroern2015), [Abbas & Ern & Pignet 2019](#ref-abbasernpignet2019). Newer
code_aster (R3.06.14): `D_PLAN_HHO`, `3D_HHO` and their `GRAD_HHO` versions with an internal length for mechanics;
`PLAN_HHO`, `AXIS_HHO` and `3D_HHO` for heat.

**Formulation.** Unknowns are polynomials of order `k` on faces and on the cell. Cell unknowns are condensed. A
gradient is reconstructed in the cell:

```text
( G(v), tau )_T = ( grad v_T, tau )_T + ( v_F - v_T, tau n )_dT      for all tau of order k
energy = sum_T  integral W( I + G(u) ) + beta mu / h | S(u) |^2_dT
S uses a displacement of order k+1 rebuilt in the cell, which keeps the high order;   k >= 1 in mechanics (k = 0 has a rigid rotation problem)
convergence: h^(k+1) in energy norm, h^(k+2) in displacement
```

**Kratos fit.** Degrees of freedom sit on faces, while Kratos stores them on nodes. Code_aster solves the same problem
without new data structures: it uses meshes with one node at the centre of every face and of every cell (7-node
triangle, 9-node quadrangle, 27-node hexahedron, 15-node tetrahedron) and attaches the polynomial coefficients to
these nodes. The corner nodes only carry geometry. The assembly then needs no change. Kratos would need a mesh
converter, a few missing geometries, and variables for the coefficients. The master entity feature is an alternative
if it becomes available.

**Steps.** Feasibility note on face unknowns; Poisson equation in 2D; elasticity with condensation; plasticity with
the integrator; log strain; tools for loads, output and contact. *Checks:* convergence rates; quasi-incompressible
Cook's membrane; iteration counts as in [Abbas & Ern & Pignet 2019](#ref-abbasernpignet2019).

**Risks.** Processes that read nodal displacement will not work on face unknowns; project the result to the corner
nodes for output. Code_aster itself still has no contact, buckling or modal analysis with these elements. Decide on a
stand-alone application before starting.

<a id="el-09"></a>
### EL-09 · Axisymmetric shell and Fourier harmonics

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Low | M | 4 | none | none | none |

**Why.** Tanks, pipes and cooling towers can be solved as lines, and non-axisymmetric loads as a sum of harmonics.

**Origin.** Code_Aster: `COQUE_AXIS` (R3.07.02), `AXIS_FOURIER` (R3.06.04).

**Formulation.** Line element with 3 unknowns `(u_r, u_z, beta)`; hoop strain `u_r/r + z beta/r`. For harmonics: `u =
sum_n ( u_n cos n th, v_n sin n th, w_n cos n th )`, uncoupled for linear problems.

**Steps.** Axisymmetric Reissner-Mindlin line element with reduced integration; layered plasticity; harmonic solid
element; load expansion; sum of results. *Checks:* long cylinder under pressure, edge bending with decay length
`sqrt(r t) / (3(1-nu^2))^(1/4)`; cantilever pipe in bending as harmonic 1.

<a id="el-10"></a>
### EL-10 · Pipe element with ovalisation

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Low | XL | 4 | [EL-01](#el-01) | none | none |

**Why.** Elbows ovalise and are more flexible than beams. Useful for power plant piping only.

**Origin.** Code_Aster: `TUYAU_3M`, `TUYAU_6M` (R3.08.06); tests `ssll106a`, `ssnl117a`.

**Formulation.** Beam kinematics plus Fourier modes of the wall displacement around the section, up to order 3 or 6;
integration through the wall and around the circumference with 2D laws. Integrate along the axis with two points for
three-node elements and three for four-node elements, or thin pipes lock.

**Steps.** First provide elbow flexibility and stress factors for ordinary beams (quick win): `k = 1.65/h`, `h = t R /
r^2`, with the code limits. Only then the full element. *Checks:* published elbow flexibility; shell model of a 90
degree elbow. Code checks on the results are in [EN-08](#en-08).

<a id="el-11"></a>
### EL-11 · 3D-beam and shell-beam junctions

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | Medium | S | 2 | none | none | none |

**Why.** Local 3D detail joined to beams, or columns joined to slabs, without artificial stress.

**Origin.** Code_Aster: `LIAISON_ELEM` options `3D_POU`, `COQ_POU`, `COQ_TUYAU` (R3.03.03, R3.03.06); tests
`sslv159c`, `sslx100b`.

**Kratos today.** `RBE2_process.py` and `RBE3_process.py` in SMA. The second already gives an averaged coupling with
nodal weights.

**Formulation.** Six conditions that make the beam motion equal to the mean motion of the section `S`, with area
weights:

```text
U = (1/A) integral_S u dS,     Theta = I^-1 integral_S x (cross) u dS,     x measured from the centroid
shell edge:  same with line integrals over edge and thickness, including the shell rotations
solid-shell: multiplier field on the cut,  l(s, z) = l_1(s) + (z / (t/2)) l_2(s):   integral l . ( u_solid - u_shell(z) ) dA = 0
```

Warping and Poisson contraction remain free, so a beam in tension gives a uniform stress in the solid.

**Steps**

1. Compare with the present RBE3 using consistent area weights. *Check:* decide between an option of that process and
   a new one.
2. Solid-beam junction. *Check:* tension, bending and torsion patch tests with no local stress.
3. Shell-beam junction. *Check:* I-section web and flange.
4. Solid-shell junction in this weak form, which works with non-matching meshes and needs only two vector multipliers
   per edge node. *Check:* bending patch test; shear force transmitted.
5. Large rotation: update the constraint each step; the published forms are for small displacement. *Check:* a rotated
   cantilever gives the rotated solution.

**Validation.** Cantilever, half solid and half beam: tip deflection equal to the full beam within the mesh error of
the solid, and no stress peak at the junction. Code_Aster tests: `sslv159c`, `sslx100b`.

**Implementation.** `JunctionUtility` (C++) and `structural_junction_process.py`, with the tests of `test_structural_junctions.py`. What was learned:

- Step 1: it is a new process. In bending, `RBE3_process` with weights in the nodes has local stresses above 10 % of the
  largest one in a mesh that is not regular, and the integrals have them below 1e-6 (quadratic hexahedra).
- The node of the beam can be out of the centroid. The section can also be an area of shells, for a column over a slab.
- Solid-shell: the functions along the edge are the dual ones, so each node of the edge has its own explicit equations.
  Only the two rotations in the plane of the shell are joined, and the thickness can contract. If the meshes do not match the
  integrals are not exact: in a tension patch the error of the stress is 0.6 % with 2 divisions and 0.2 % with the 4 of the
  default, and zero if the divisions include the sides of the solids. Nodes where shells of different planes meet are refused.
- Half solid and half beam: deflection within 2 % and twist within 3 % of the theory of beams, without a peak of stress.
- Large rotation: the constraints are linear in the increment of each step from the updated configuration. A solid and a
  beam rotated 90 degrees in 30 steps have the same response to a load as without rotation, within 1 %.
- Not done: the junction of a shell with a pipe with ovalisation (`COQ_TUYAU`), which needs EL-02. The values of `sslv159c`
  and `sslx100b` were not compared.

<a id="el-12"></a>
### EL-12 · Beam or pile embedded in solids with an interface law

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, CLA | High | M | 2 | none | [EL-06](#el-06), [FND-08](#fnd-08) | none |

**Why.** Piles, anchors, rock bolts and dowels are beams inside solids. Tied to the solid without slip they are too
stiff and carry too much load.

**Origin.** Multiphase model for reinforced soils [de Buhan & Sudret 2000](#ref-debuhansudret2000). Code_Aster:
`3D_INTERF_POU` with law `INTERF_POU_CINE` (R7.01.49, R7.01.50).

**Kratos today.** Not found for beams in solids.
`applications/IgaApplication/custom_elements/truss_embedded_edge_element.h` places a truss on an IGA surface without
slip. The tools of [EL-06](#el-06) (host search, shape-function coupling) can be shared.

**Formulation.** An interface element along the beam axis links beam and solid by their relative displacement in the
beam frame:

```text
ur = R ( N_solid(x) U_solid - N_beam(x) U_beam ),     force per unit length  s = ( s_t, s_n1, s_n2 )
s = C ( ur - ur_p ),    C = diag( k_t, k_n, k_n )
f = | Y^-1 ( s - r ) |^2 - 1 <= 0,    Y = diag( s_yt, s_yn, s_yn )            r: kinematic hardening,  dr = G dur_p
flow normal to f;  implicit return map with one scalar unknown
```

Integrate with one point per beam element for a two-node shear-flexible beam, or shear locks. For end bearing add a
point spring with a limit at the tip.

**Design.** `EmbeddedBeamInterfaceElement` in SMA, with a law in CLA. Host elements come from the bin search, so
meshes need not match; code_aster needs the pile to run through hexahedra centres. The stiffness depends on the size
of the host elements: a line load in a solid gives a displacement that grows without bound as the mesh is refined.
Take host elements about as wide as the pile, or spread the coupling over the pile perimeter.

**Steps**

1. Elastic interface. *Check:* head stiffness below.
2. Law with slip, one-element test. *Check:* limit in each direction and in combination; dissipation per cycle.
3. Pull-out of one pile. *Check:* `s_yt L`; load curve starts with the elastic stiffness.
4. Lateral load with softening soil. *Check:* against a p-y calculation.
5. Mesh study with host elements from 0.25 to 4 pile diameters, line and perimeter coupling. *Check:* document the
   usable range.
6. Pile group and piled raft in Geo, with staged installation. *Check:* published case.

**Validation.** Pile with free tip in rigid ground: head stiffness `EA m tanh(m L)`, `m = sqrt(k_t/EA)`. `EA` = 5e8 N,
`k_t` = 2e8 N/m2, `L` = 20 m give 3.162e8 N/m. Code_Aster tests: `ssnx102`, `ssnx103`.

**Implementation.** `EmbeddedBeamInterfaceElement{2D,3D}{1N,2N}` and `embedded_beam_process` in SMA, and the laws `PileShaftInterface{2D,3D}Law` and `PileTipInterface{2D,3D}Law` in CLA. `EmbeddedEntityUtility` of EL-06 finds the hosts. Tests: `test_embedded_beams.py` (SMA), `TestPileInterfaceLaws` (CLA), `test_embedded_piles.py` (Geo).

- Head stiffness, pull-out limit, lateral load against an independent finite difference calculation with an elastoplastic reaction, and energy of the cycles: as in the steps. The law has a limit and kinematic hardening, not a softening p-y curve.
- Mesh study (ratio to the exact displacement of the ground, with elements of 0.25, 0.5, 1, 2 and 4 diameters): along the axis 1.39, 1.15, 0.90, 0.65, 0.39; with the perimeter 0.98, 0.93, 0.90, 0.65, 0.39. Use the perimeter, with elements of half a diameter or less.
- Single floating pile: 4 % from the solution of Randolph and Wroth (1978), and the settlement around it follows their logarithmic profile. Four piles with a stiff cap: 7 % less than the superposition, the same with a finer mesh.
- The piled raft in Geo, with consolidation and piles installed after the first load, has checks of consistency (no forces at the installation, limits, load transfer with time). **No published case of a piled raft was compared**: no source with all the data was accessible.
- Nodes with `ROTATION` in Geo also need `ANGULAR_VELOCITY` and `ANGULAR_ACCELERATION`. Without them its schemes write out of bounds.

<a id="el-13"></a>
### EL-13 · Shallow-footing macro-element

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, CLA | Medium | M | 2 | [EL-07](#el-07) | [DY-15](#dy-15) | none |

**Why.** Under earthquake a footing slides, sinks and lifts. A single nonlinear element at its centre captures this
with six unknowns, which makes many long transients affordable.

**Origin.** [Nova & Montrasio 1991](#ref-novamontrasio1991), [Grange 2009](#ref-grange2009). Code_Aster: law
`FONDATION` (R5.03.31).

**Kratos today.** Nothing. It is a law for the one-node version of the element of [EL-07](#el-07).

**Formulation.** `N > 0` in compression, footing `Lx` by `Ly`, moments `Mx`, `My`, horizontal force `H`:

```text
sliding:   |H - q| - N tan(phi) - c A' <= 0,                                        A': part of the area in contact
bearing:   N - (V_lim + R) (1 - |H|/N)^3 (1 - 2|Mx|/(Ly N)) (1 - 2|My|/(Lx N)) <= 0
           R: isotropic hardening up to V_ult;  H and M shifted by kinematic hardening
uplift:    elastic until M = N L / 6;  then secant stiffness  K = K_0 (27/4) m (1 - m)^2,     m = 2 M / (N L)
```

The uplift rule is exact for a strip on springs that take no tension: `M = (N L / 2) ( 1 - (2/3) sqrt(th_l / th) )`
with `th_l = N L / (6 K_0)`.

**Design.** A law of strain size 6 with three mechanisms. Solve both plastic multipliers together, drop one if it is
negative. The bearing surface has corners at zero moment and force: treat them as separate surfaces. Initial stiffness
from classical formulas of a rigid plate on a half-space, with a helper that computes them. Output: contact ratio,
permanent settlement and slip.

**Steps**

1. Uplift only. *Check:* curve above; no energy lost in a cycle.
2. Sliding with cohesion. *Check:* friction block; loop area.
3. Bearing. *Check:* vertical load limit `V_ult`; combined loads stay on the surface.
4. All together, with substeps. *Check:* result independent of the step size; quadratic convergence of the local
   solve.
5. Transient of a rocking oscillator. *Check:* against a plane strain model with contact and soil plasticity.
6. Added soil damping from [DY-15](#dy-15) as a separate damper. *Check:* free decay.

**Validation.** Formula above at `th = 2 th_l`: `M` = 0.5286 `N L / 2`. Code_Aster tests: `ssnl201d`, `sdnd127c`. Then
a published shaking-table or centrifuge test.

---

**Implementation.** In the CLA, component `"footing"` of `DiscreteLaw` (`custom_constitutive/discrete/footing_component.{h,cpp}`), for `DiscreteElement3D1N` of [EL-07](#el-07), and `python_scripts/footing.py` with the stiffnesses of a rectangular plate on a
half-space (Pais and Kausel), the uplift curve and the results (permanent displacements and contact ratio). Tests: `test_footing_law.py`.

- Uplift: the secant rule of this item is not a potential when `N` changes, so a cycle could create energy. The law uses a complementary energy whose rotation is the same rule, and its derivative with `N` gives the rise of the centre. It is exact
  for a strip on springs. `M` = 0.5286 `N L / 2` at twice the limit, and the work in closed paths of all the directions is zero.
- Bearing: with the associated flow of the surface, combined loads end in only one of them (its section in `H`, `M` is a diamond, and the corners attract the loads). The flow is now the one of a smooth potential, as in Nova and Montrasio, which is
  the associated one for a single load.
- The kinematic shifts are of `H / N` and `M / (N L)`, and not of `H` and `M`: a footing with a shift of the forces could not lift.
- The step has the forces, the two multipliers and the plastic displacements as unknowns, with substeps. The tangent is the exact one of all the substeps, and it was checked with differences. The absolute values are rounded: up to 0.6 % over the
  surface.
- If the contact ends with less than 1e-4 of the capacity and the step does not converge, the rest of the force is removed.
- Validation: rocking oscillator with uplift against the same mass on 60 springs without tension (3 %), and free decay with a dashpot. Not done: the plane strain model of step 5 with contact and plasticity of the soil, the Code_Aster tests
  `ssnl201d` and `sdnd127c`, and a shaking-table test. The damper of step 6 is a constant one, because [DY-15](#dy-15) does not exist yet.

<a id="track-ct"></a>
## 7.6 Contact (CT)

Kratos already has dual mortar contact with augmented Lagrangian, penalty and constraint forms, friction,
self-contact, and adaptive penalty. These items fill the gaps.

<a id="ct-01"></a>
### CT-01 · Friction-law interface in the mortar conditions

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CSMA | High | M | 1 | none | none | [CT-03](#ct-03) |

**Why.** CSMA has classes for friction laws, but its own README describes only Coulomb as connected. A clean interface
opens the way to pressure-dependent, velocity-dependent and thermal laws.

**Kratos today.** `applications/ContactStructuralMechanicsApplication/custom_frictional_laws/`: `FrictionalLaw` with
virtual `GetFrictionCoefficient` and `GetThresholdValue`, `FrictionalLawWithDerivative`, Coulomb and Tresca. The
frictional conditions are generated by symbolic scripts.

**Formulation**

```text
|t_T| <= g( p, |v|, T, w ),    slip along t_T
Coulomb g = mu p;   Tresca g = g0;   capped g = min(mu p, tau_max);   rate: mu(v) = mu_k + (mu_s - mu_k) exp(-|v|/v_c)
wear: history of  integral p |v| dt
tangent needs dg/dp and dg/dv, already in the interface with derivatives
```

**Steps**

1. Map where each generated condition reads the friction coefficient. *Check:* a list in the pull request.
2. Route all of them through the law object, Coulomb first. *Check:* existing tests unchanged to 1e-12.
3. Connect Tresca; add capped Coulomb. *Check:* block under constant shear slides at `g0 A`.
4. Rate-dependent law. *Check:* stick-slip of a spring-block system.
5. Read the law from JSON per contact pair. *Check:* two pairs with different laws in one model.
6. Penalty and augmented Lagrangian forms give the same result. *Check:* both on each test.

*Cycling.* When a point alternates between two states, first double the augmentation factor for that point, then halve
it, inside [1e-8, 1e8], and keep the value that settles it. For open-closed cycles mix the tangents of the last two
iterations. The result does not change, because the factor does not affect the solution of the augmented form.

**Validation.** Cylinder between plates with partial slip (Cattaneo-Mindlin): stick radius `c = a sqrt(1 - Q/(mu P))`
in 2D. Code_Aster test: `ssnv128a`.

**Implementation.** Done in CSMA, with changes in `kratos/includes/mortar_classes.h` and in the energy balance of SMA.

- Each pair has its law in `"frictional_laws"` of the contact processes: `Coulomb`, `Tresca`, `CappedCoulomb`, `RateDependentCoulomb` and `General`, with factors of temperature and wear. `GeneralFrictionalLaw` gives the limit `g(p, |v|, T, w)` and its derivatives, and the generated conditions receive it as the coefficient `mu = g/p` of each node. The augmented Lagrangian and the penalty forms use the same law. Without this setting, the coefficients are the ones of before.
- Cycling: `"cycling_control"` (active by default) treats the nodes that change of state more than once in a step with the factor of the penalty and the mix of tangents of the text. In a cylinder on a block with Coulomb friction, 18 of 18 combinations of mesh and step converge, and 7 of 18 without it.
- Defects found and corrected:
  - the slip was measured with the displacement of two steps before (`u1old`, `u2old`), so the friction had an error in every step that is not like the previous one;
  - the penalty stick traction started from zero in each step, and the friction force of the slip branch had the variation of the objective slip without the one of the mortar operators, which is zero when the operators do not change;
  - the explicit penalty friction stopped with an error, and its forces on the two sides were applied to the same side;
  - the axisymmetric contact gave NaN, and without the radius in one of the operators;
  - the active set of the augmented form could not invert the direction of the slip;
  - the contact work of the energy balance ignored the contact conditions created after the first step.
- Defaults changed: augmented Lagrangian `slip_augmentation_coefficient` 1, `slip_step_reset_frequency` 0 and `operator_threshold` 1e30 (the slip is always the relative displacement of the step); the same in penalty, with `tangent_factor` 0.1.
- References regenerated because of these corrections: `hyper_simple_patch_test`, `perfect_stick_hyper_simple_patch_test`, `hyper_simple_stick_patch_test` (augmented and penalty, without the first one in penalty), and `static_evolution_load_test_LM`.
- Checks: sliding force of every law in both forms, two pairs with different laws, rate-dependent stick-slip of a spring and a block, stick radius of Cattaneo-Mindlin, dissipated energy `mu P s` in the balance of energy (the check of PP-03 that was missing), consistent tangent, Hertz with a sphere in axisymmetric (pressure at the centre within 2 % of the theory) and the sliding of explicit penalty. Files `tests/test_frictional_laws.py` and `tests/frictional_blocks_utilities.py`. `hertz_sphere_plate_test` runs again for the augmented form. The components form does not have axisymmetric conditions, and its test is still disabled.
- The validation level of the contact tests could not run, because it includes the small level twice. Corrected, and compared with the previous commit: 13 tests already failed there and still fail (self contact in 3D, hexahedra with large displacement, dynamic search and mapper with quadrilaterals, `MeshTyingValidationTest`, `ALMEvolutionLoadFrictionTestContact`, `ALMBlockTestFrictionalContact`, two of pure slip with mesh motion, double curvature and `ComponentsALMHertzSimpleTestContact`). `ALMHertzTestFrictionalContact` failed and now passes. They are not studied yet.
- Limits: the MPC form has no friction force in the nodes that slip; the objective slip of the augmented form often does not converge; the pairs are searched at the start of the step, so the nodes that reach other element in a step lose part of the force in that step; the axisymmetric tangent ignores the derivative of the radius; a node of several pairs uses the law of the last one.

<a id="ct-02"></a>
### CT-02 · Local average contact (LAC)

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CSMA | Medium | L | 3 | none | none | none |

**Why.** Constant contact pressure per small group of elements satisfies the patch test and avoids oscillations,
without dual shape functions or special treatment of corners.

**Origin.** Local average contact [Abbas & Drouet & Hild 2018](#ref-abbasdrouethild2018), [Drouet & Hild
2017](#ref-drouethild2017). Code_Aster: `ALGO_CONT='LAC'` (R5.03.55); tests `ssnp170`, `ssnp173`.

**Formulation**

```text
macro-elements: groups M of slave faces such that every group has a node inside it
                linear faces are split to obtain them; 3-node edges and 9-node faces already qualify as they are
unknown p_M (one per group);   conditions:  p_M <= 0,  integral_M g dS >= 0 (separation),  p_M integral_M g dS = 0
solved as a non-smooth equation:   p_M + < - p_M - r avg_M(g) >+ = 0
```

**Steps**

1. Mesh preparation that splits linear slave faces and their parent solids. *Check:* the volume is unchanged;
   quadratic meshes are left alone.
2. Integration over the intersection of the two sides, reusing the mortar segmentation. *Check:* gap average for a
   known geometry.
3. 2D and 3D conditions, linear and quadratic. *Check:* patch test to solver precision.
4. Active set in the Newton loop. *Check:* same number of iterations as the present method.
5. Friction with one tangential vector per group. *Check:* partial slip problem.

**Validation.** Patch test with uniform pressure 25 on non-matching meshes. Hertz contact of two equal spheres `R` =
10 mm, 1000 N, steel: contact radius 0.3191 mm, peak pressure 4688 MPa.

<a id="ct-03"></a>
### CT-03 · Thickness offset, thermal contact, wear

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CSMA | Medium | M | 3 | [CT-01](#ct-01) | none | none |

**Why.** Shells need contact on their outer faces; hot forming and brakes need heat across the interface; wear matters
over many cycles.

**Origin.** Code_Aster: `DIST_MAIT`, `DIST_COQUE`; wear in `DYNA_VIBRA` and `POST_USURE` (R7.10.02).

**Kratos today.** A search found no thermal contact and no shell thickness in the gap of CSMA. Confirm at the start.

**Formulation**

```text
gap offset:       g = g_mid - (t1 + t2)/2                 or a user function
contact heat:     q = h_c(p) (T1 - T2),    h_c = h0 (p/H)^0.95;    radiation and gas conduction when open
friction heat:    q_f = f |t_T . v|,   shared by the effusivity ratio
wear depth:       dw/dt = k_w p |v|,      added to the gap or applied by moving the surface nodes;  k_w may fall with total wear
```

**Steps.** Offset in search and in the gap; thermal mortar condition for ConvDiff; coupling of the two in a staggered
solver; wear with cycle jump and surface update. *Checks:* sandwich plate pressure; temperature jump `q/h_c` between
two bars; total frictional work equals heat; wear volume `K F s`.

**Implementation.** Done in `ContactStructuralMechanicsApplication`. Tests: `test_contact_interface.py`.

- `contact_offset_process.py`: number, function, or part of the thickness of the elements. It is in the gap of the conditions, in
  the one of the active set and in the search. The search needed it in five places: the radius, the oriented boxes, the direct check,
  the gap between the surfaces and the distance threshold, which cuts the pairs at the mean size of the elements.
- Two blocks with a gap of 0.1, 2 and -0.05 (elements of 0.25) and the same offset give the forces of the blocks without them, within
  1e-4, with friction. Sandwich of two shells of different thickness: exact position and pressure.
- `ThermalContactCondition` (2D, and triangles and quadrilaterals in 3D, also mixed): contact, gas and radiation. Two bars with meshes
  that do not match have the exact jump `q / h`. The core segmentation in 2D uses the normals of the nodes, which a thermal model
  does not have, so the 2D common area is calculated apart.
- Heat of the friction: equal to the work of the force within 1 % when all the surface slides, and all of it is in the temperature
  of the blocks, with the parts of the effusivities. In the coupled solver the heat enters in the next step, because the thermal
  problem is the first one.
- `contact_wear_process.py`: volume `K F s` within 1 %, with the relaxation of the pressure by the wear, adding it to the gap or moving
  the nodes. Cycles by step, maximum increment of depth and factors of the coefficient.
- The augmented pressure of the penalty formulation is a sum over the pairs, and not the pressure. `ContactInterfaceUtility`
  calculates the real one, `CONTACT_PRESSURE`, and it is the one that the wear and the conductance use.
- Not included: axisymmetric heat, wear and heat with the MPC formulation, and the moment of the friction on the face of a shell.

<a id="ct-04"></a>
### CT-04 · Nitsche contact

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CSMA | Medium | M | 3 | none | none | none |

**Why.** Contact without multipliers and without the error of a pure penalty method. It keeps the number of unknowns
and gives a matrix that iterative solvers accept.

**Origin.** [Chouly 2015](#ref-chouly2015). Code_Aster: `ALGO_CONT='NITSCHE'` in `DEFI_CONT` (U4.44.13).

**Kratos today.** Not in the contact application. IGA has Nitsche support and coupling conditions
(`applications/IgaApplication/custom_conditions/coupling_nitsche_condition.h`), with a process that computes the
stabilisation factor.

**Formulation.** `sn(u)` is the normal stress of the slave solid at the surface, `g(u) = u_n - g_0` the closing
displacement minus the gap, `y = y_0 h / E`:

```text
P(u) = sn(u) - g(u)/y,       contact condition:  sn(u) = [ P(u) ]_-          [x]_- = min(x, 0)
a(u, v) - integral  t y sn(u) sn(v) dS  +  integral [ P(u) ]_-  ( t y sn(v) - v_n ) dS  =  l(v)

t = 1:   symmetric, needs y_0 small enough
t = 0:   simplest, few terms
t = -1:  not symmetric, stable for any y_0 > 0
friction (Tresca, Coulomb): same form with the projection on the disc given by the friction limit
```

The method is consistent: the exact solution satisfies it for any `y`, while a penalty method only approaches it.

**Design.** `NitscheMortarContactCondition` in CSMA. It needs the stress of the parent element, so the condition must
know its neighbour and all its nodes. Reuse the segmentation and search of the mortar conditions. With nonlinear laws
use the stress and tangent of the parent's law; the published implementation is limited to linear elasticity.

**Steps**

1. Access to parent stress and its derivative at surface points. *Check:* uniform stress state; finite differences.
2. Contact with a rigid plane, `t = 0`. *Check:* block pressed on a plane, exact to solver precision.
3. Two bodies, non-matching. *Check:* patch test; same result when master and slave are swapped, within the mesh
   error.
4. All three variants. *Check:* convergence rate; table of iterations against `y_0` over six decades.
5. Friction. *Check:* partial slip of [CT-01](#ct-01).
6. Large strain and plasticity. *Check:* quadratic convergence.

**Validation.** Hertz contact with the data of [CT-02](#ct-02).

**Risks.** Large matrix blocks, because all nodes of the parent element take part. For low-order elements the stress
is constant, so expect poorer pressure than with multipliers.

**Implementation.** Done in `ContactStructuralMechanicsApplication`. Tests: `test_nitsche_contact.py`.

- `NitscheContactCondition` and `nitsche_contact_process.py`. It is used with the normal structural solver, so there is no contact
  strategy, active set by nodes or multipliers: the state is the one of each integration point. Any law can be used, because the
  stress and the tangent are the ones of the integration points of the element, extrapolated with least squares.
- 2D and 3D, linear and quadratic faces, small displacements and total Lagrangian, frictionless, Tresca and Coulomb. The tangent
  agrees with the finite differences. Only the second derivative of the stress is neglected, and it is not in the variant `t = 0`.
- Patch test exact (1e-9) in seven elements, in the three variants and with the two bodies as slave. Order of convergence of the
  energy: 2 with linear elements, 4 or more with quadratic ones.
- Table of iterations over six decades of `y_0` in the README. `t = 1` fails over 1, `t = -1` converges up to 100, and all of them
  fail under 1e-3, like a penalty. By default `t = 0` and `y_0 = 0.3`.
- With friction Newton alternated forever between the two senses of the slip in some points. A point that changes its sense sticks
  in that iteration, and then it converges in 5 to 10 iterations.
- The softer body has to be the slave. With a stiff slave surface (100 times) the large displacement cases failed.
- Partial slip of CT-01 (traction of the slip zone within 5 %), Hertz within 1 %, hyperelastic punch and plastic punch with 6
  iterations for a tolerance of 1e-10, as the elements without contact.
- The pairs are fixed in the step: a slip of 0.1 elements in one step gives oscillations of 2 % of the pressure with quadratic
  elements, which disappear in the next one.
- Not included: axisymmetric and updated Lagrangian elements. A law that writes its state in `CalculateMaterialResponse` is not safe
  with several threads.

<a id="track-th"></a>
## 7.7 Thermo-hydro-mechanics (TH)

<a id="th-01"></a>
### TH-01 · Nonlinear heat with enthalpy, and concrete drying

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | ConvDiff | High | M | 2 | none | none | none |

**Why.** Solidification, freezing and fire need latent heat. Drying of concrete is the same kind of nonlinear
diffusion, and it feeds [CL-07](#cl-07).

**Origin.** Code_Aster: `THER_NON_LINE` with enthalpy, `SECH_GRANGER`, `SECH_MENSI`, `SECH_BAZANT`, `SECH_NAPPE`;
newer drying operator `SECH_NON_LINE` with law `SECH_RFT`, and steady moving sources (R5.02.02, R5.02.04, R7.01.12).
Tests: `ttnl02a`, `tpnl301a`, `tplv102a`, `hsna102a`.

**Kratos today.** Conductivity and capacity from tables, thermal faces with convection and radiation. A
change-of-phase element in 2D is in the source tree but not registered. Temperature-dependent properties are possible
through accessors.

**Formulation**

```text
heat:      d b(T)/dt = div( k(T) grad T ) + Q,     b(T) = enthalpy, piecewise linear with the latent heat step
           discrete:  ( b(T_n+1) - b(T_n) ) / dt,  not  c(T) dT, which can skip the latent heat
drying:    dC/dt = div( D(C, T) grad C ),    boundary: flux from the difference of humidity, or prescribed C
Granger:   D = a exp(b C) (T/T0) exp( -Q/R (1/T - 1/T0) )
Bazant:    D(h) = D1 [ al + (1 - al) / ( 1 + ((1-h)/(1-hc))^n ) ]
physical:  D = D_l + D_v   from saturation S = C / (n rho_w), porosity n, capillary pressure pc(S)
           D_l = k k_rl(S) / (n mu) |dpc/dS|          D_v = D_0(T) n^a (1-S)^b (P_v/n) ( M / (rho_w R T) )^2 |dpc/dS|
           P_v = P_vs(T) h,   h = exp( - pc M / (rho_w R T) )
surface:   outward flux  q = (B/2) (C - C_eq) (2 C_0 - C_eq - C) / (C_0 - C_eq)^2       zero at C_eq, B/2 at C_0
steady frame moving with the source at speed V:   - rho c V . grad T - div( k grad T ) = Q       needs upwind stabilisation
```

Newton on the enthalpy form needs a line search near the phase front. Lumped capacity avoids overshoots.

**Design.** `NonlinearHeatElement` with an `EnthalpyLaw` (table or solid-liquid interval), in 2D, 3D and axisymmetry.
The drying case uses the same element with other variables (`WATER_CONTENT`) and a diffusion law.
`coupled_structural_thermal_solver.py` passes temperature and water content.

**Steps**

1. Decide on the unregistered element: repair or remove. *Check:* a note in the pull request.
2. Enthalpy form. *Check:* below, with large and small time steps; heat balance closes to 1e-8.
3. Radiation and conduction in cavities: out of scope, note it.
4. Drying laws. *Check:* linear case against the error function; mass balance.
5. Humidity boundary with a desorption curve (van Genuchten), and the surface flux above. *Check:* weight loss of a
   cylinder; flux is zero at equilibrium and always outward while drying.
6. Coupling with mechanics. *Check:* shrinkage stress in a drying wall changes sign between skin and core.
7. Steady moving frame, for long welds. *Check:* Rosenthal below; it also gives the start state for [CL-10](#cl-10).

**Validation.** One-phase Stefan problem with Stefan number 1: front `s = 2 L sqrt(a t)` with `L exp(L^2) erf(L) =
1/sqrt(pi)`, `L` = 0.62006. Point source `q` on a half-space moving along `x`: `T - T0 = q / (2 pi k R) exp( -V (R +
x) / (2 a) )`, `x` positive ahead of the source, `a = k/(rho c)`.

**Implementation.** Done with `NonlinearHeatElement` and `AxisymmetricNonlinearHeatElement`, the conditions `DryingFace` and `AxisymmetricDryingFace`, `NonlinearDiffusionLaw` (the laws are the string property `DIFFUSION_LAW`) and `NonlinearHeatUtility`, all in the ConvectionDiffusionApplication, and `"drying_solver_settings"` in `coupled_structural_thermal_solver.py`. Its README has the equations and the parameters. Tests: `test_nonlinear_heat.py`.

- Step 1: the unregistered change-of-phase element was removed. It was not in the list of files to compile, it was 2D only, and the new element covers its use.
- Stefan problem with `L` = 0.62006, 60 elements until the front and a solidification interval of 2 % of the jump of temperature: the front has an error of 0.2 % with 400 steps, 0.4 % with 40 and 2 % with only 4, with 1 to 6 iterations by step. The heat balance closes to 1e-8 in all of them. The line search was enough, without other changes of the Newton method.
- Drying: 1 % from the error function and from the similarity solution of the law of Granger. The mean content of a cylinder is 0.03 % from an independent calculation by finite volumes, for both surface fluxes. The balance of water closes to 1e-7. No published weight loss curve was compared.
- Rosenthal: the largest error is 2 % of the largest temperature with 2 mm elements and 0.4 % with 1 mm, outside a box around the source, where the exact values are imposed.
- Wall that dries: the stresses are equal to the elastic solution in 4 digits, with compression in the core and tension in the skin.
- `WATER_CONTENT`, `INITIAL_WATER_CONTENT` and `RELATIVE_HUMIDITY` are now variables of the core, because two applications need them.
- The solvers of the application now set `STATIONARY`. Before, the old elements `ConvDiff2D` and `ConvDiff3D` kept the inertia in the stationary solver. The check of the orientation of the mesh is skipped without triangles or tetrahedra: it threw an error with any condition of a quadrilateral or hexahedral mesh.
- Step 3, radiation and conduction in cavities, is not done. The stabilisation does not have the derivative of its parameter in the tangent, which only changes the number of iterations.

<a id="th-02"></a>
### TH-02 · Thermo-hydro-mechanical coupling

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | Geo | High | XL | 3 | none | [CL-12](#cl-12), [TH-01](#th-01) | [TH-03](#th-03) |

**Why.** Nuclear waste storage, geothermal energy, energy piles. Geo has U-Pw and thermal elements, but not all three
fields together.

**Origin.** [Coussy 2004](#ref-coussy2004). Code_Aster: `KIT_THM` (R7.01.10, R7.01.11); tests `wtnl100a`, `wtnl102a`,
`wtnp117a`.

**Kratos today.** Geo: `U_Pw_small_strain_element.h`, `small_strain_U_Pw_diff_order_element.h`,
`transient_thermal_element.h`, staged analysis. First check how the existing thermal and U-Pw solvers can already be
chained.

**Formulation**

```text
momentum:  div( s' - b p I ) + rho g = 0,          s' = law( eps - a0 (T - T0) I )
mass:      b d(tr eps)/dt + (1/M) dp/dt - a_m dT/dt + div q = 0,     q = - (k / mu(T)) ( grad p - rho_w g )
energy:    (rho c)_eff dT/dt + rho_w c_w q . grad T - div( L grad T ) = Q
a_m = 3 (b - n) a_s + 3 n a_w,   a_s and a_w linear coefficients, a0 = a_s;   viscosity and density of water vary with T
```

*Order of work:* staggered first (temperature, then U-Pw, repeat), since both solvers exist; monolithic element next,
with displacement quadratic and `p`, `T` linear.

**Steps**

1. Thermal expansion of solid and water as sources in the U-Pw equations. *Check:* undrained heating at constant total
   mean stress gives `dp = 3 n (a_w - a_s) dT / (1/M + b^2/K)`.
2. Staggered solver. *Check:* converges to the same result with fewer or more passes; order of time accuracy.
3. Advection of heat with stabilisation. *Check:* 1D front at high Péclet number.
4. Temperature-dependent viscosity. *Check:* under a fixed gradient the flux varies as `1/mu(T)`; it about doubles
   from 20 to 55 °C.
5. Monolithic element. *Check:* equals the converged staggered result.
6. Unsaturated extension with retention laws. *Check:* reduces to the saturated case.
7. Boundary for ventilated galleries: vapour flux `al rho_vs(T) (h - h_air)` with `h` from Kelvin's law, and a Biot
   tensor for bedded rock. *Check:* the suction settles at the value in equilibrium with the air.

**Validation.** Terzaghi column: consolidation 50 % at time factor 0.197 and 90 % at 0.848. Point heat source in a
porous medium (Booker and Savvidou closed form [Booker & Savvidou 1985](#ref-bookersavvidou1985)).

**Implementation.** In Geo. Solver `"U_Pw_T"` (`geomechanics_U_Pw_T_solver.py`), `"coupling_type"` `"monolithic"` or `"staggered"`. The U-Pw elements
(equal order and quadratic-linear, plane, axisymmetric and 3D) have the thermal strain, the thermal source of water and the
viscosity of each temperature, all optional; `ThermalCouplingElement` adds the energy balance and the coupling terms of the
monolithic system, and holds the existing `TransientThermalElement`, which now has advection (SUPG, with the Darcy flow of the nodal
pressures) and the saturation of the nodal pressures. `ThermalCouplingUtilities` creates the auxiliary model parts.
`PwVapourFluxCondition` is the gallery wall, and `BIOT_COEFFICIENT_VECTOR` the Biot tensor (diagonal or not) of the coupling terms.
Checks (`test_thermo_hydro_mechanics.py`): undrained heating with the formula of step 1 to 1e-6, for two Biot coefficients; monolithic and
staggered equal to 1e-6; time order 1 (backward Euler) and 2 (theta = 0.5); stationary advection exact in the nodes for Péclet 1, 30 and
1000, and a front at Péclet 2000 with less than 3 % of overshoot; flow from 20 to 55 °C multiplied by 2.00; unsaturated equal to saturated
without suction; suction of the wall equal to Kelvin's; Terzaghi 50 % at 0.197 and 90 % at 0.848, within 0.5 %; Booker and Savvidou
within 2 % of the peak at 0.15 m, for temperature and pressure.
Learned: (1) the water pressure of Geo is negative in compression but `PORE_PRESSURE_SIGN_FACTOR` is +1. (2) The reference temperature is the
one of the beginning of each stage, as the displacements restart there. (3) The containers that a model part shares with
`SetNodes` or `SetElements` become empty when one of them is deleted: the auxiliary parts have copies.
Limits: the matrix of the monolithic system does not have the derivatives of the viscosity nor the ones of the advection
with respect to the pressure, so Newton converges linearly with them; the density of the water does not change with the
temperature (no natural convection); the Biot tensor is not used in the storage term beyond its mean; the FIC, interface and dynamic
variants have not been tested with temperature.

<a id="th-03"></a>
### TH-03 · Two-phase flow in deformable porous media

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | Geo | Medium | XL | 4 | [TH-02](#th-02), [CL-12](#cl-12) | none | none |

**Why.** Gas storage, desaturation, hydrogen migration. Specialised.

**Origin.** Code_Aster: `LIQU_GAZ`, `LIQU_VAPE_GAZ`, `LIQU_AD_GAZ`; tests `wtnp124` (Liakopoulos), `wtnp127a`. An
older choice of main unknowns handles gas appearance (R7.01.34).

**Kratos today.** The Geo solver wrapper accepts `"twophase"` but returns the ordinary U-Pw solver. Until this item is
done, that keyword should raise an error.

**Formulation.** Water and gas mass balances with capillary pressure `pc = pg - pw`, `S(pc)`, relative permeabilities,
vapour and dissolved gas. Effective stress has two forms, which differ when the saturation changes:

```text
total:          s = s' - b ( S pw + (1-S) pg ) I = s' - b ( pg - S pc ) I
incremental:    ds = ds' - b ( dpg - S dpc ) I             code_aster; follows from the free energy of the interfaces
difference:     the total form adds  + b pc dS
```

Use the incremental form for new laws, store the pore-pressure stress as a state variable, and say so in the
documentation. Laws fitted with the total form need new parameters. Choose unknowns that survive phase disappearance
(for example liquid pressure and total hydrogen density [Bourgeat 2009](#ref-bourgeat2009)).

**Steps.** Reject the keyword (do now); 1D two-phase flow with a rigid skeleton; deformation; vapour and dissolution;
phase appearance. *Checks:* Buckley-Leverett front; Liakopoulos drainage; MoMaS benchmark for gas appearance.

---

<a id="track-nu"></a>
## 7.8 Numerical methods (NU)

<a id="nu-01"></a>
### NU-01 · Null-space elimination of linear constraints

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | Core | Medium | M | 3 | none | none | none |

**Why.** Constraints by elimination of selected slave unknowns fail for redundant or chained relations. A null-space
basis handles any full or rank-deficient set and keeps the matrix positive definite.

**Origin.** Code_Aster: `ELIM_LAGR`; tests `zzzz307a`, `zzzz351a`, `zzzz352a`.

**Kratos today.** Master-slave constraints in the block and elimination builders, and Lagrange multiplier versions.
Null-space elimination was not found.

**Formulation**

```text
minimise 1/2 u^T K u - f^T u  with  C u = d
C^T P = Q R (sparse, rank revealing);   Z spans the null space of C;   u = u_p + Z y
Z^T K Z y = Z^T ( f - K u_p ),    multipliers:  C C^T l = C ( f - K u )
```

Build `Z` group by group: constraints that share no unknowns are independent, so each small block is factorised alone
and `Z` stays sparse.

**Steps.** Group detection; local QR with rank decision; reduced solve; multipliers; use by the RBE processes.
*Checks:* duplicate constraints accepted; contradictory ones reported with their list; same result as the multiplier
builder; iteration count of AMG on the reduced matrix.

<a id="nu-02"></a>
### NU-02 · Nonlinear preconditioning (RASPEN)

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | Core, Trilinos | Medium | L | 3 | [FND-12](#fnd-12) | none | none |

**Why.** Newton stalls when a small zone is strongly nonlinear. Solving that zone locally before each global step
removes the stall.

**Origin.** [Cai & Keyes 2002](#ref-caikeyes2002), RASPEN [Dolean 2016](#ref-dolean2016). Code_aster has it since
version 17.2, and since 17.4 with a coarse level and step cutting inside the local solves.

**Formulation**

```text
for each overlapping subdomain i:  find c_i with  R_i F( u + P_i c_i ) = 0        local Newton
global equation:  G(u) = sum_i P~_i c_i(u) = 0         same solution as F(u) = 0
exact Jacobian product:  G' v = - sum_i P~_i ( R_i J(u_i) P_i )^-1 R_i J(u_i) v     factors reused from the local solves
```

**Steps.** Serial prototype with a colouring of the mesh into subdomains; matrix-free Krylov solve using
`kratos/future/linear_operators/`; coarse level; MPI in TrilinosApplication; automatic switch on when Newton stalls.
Defaults to start from: local tolerance 1e-8, at most five local iterations; the local result need not be converged.
*Checks:* Bratu or p-Laplace problem from the paper; total linear work against Newton with line search on a localised
plastic problem.

**Risks.** Benefit depends on the problem. Stop after the prototype if fewer than half of five test problems improve.

<a id="nu-03"></a>
### NU-03 · Arlequin coupling

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | XL | 4 | none | none | none |

**Why.** Superpose a fine patch on a coarse model with a volume overlap: local detail without remeshing, or coupling
of different models.

**Origin.** [Ben Dhia & Rateau 2005](#ref-bendhiarateau2005). Code_Aster: tests `sslv159a`, `sslv160a`; beam in solid
(R3.03.09).

**Formulation.** `a1(x) + a2(x) = 1` weights for energy and mass in the overlap; coupling by multipliers in the H1
product `integral ( l . (u1 - u2) + ell^2 grad l : grad(u1 - u2) )`.

**Kratos today.** Chimera and mortar tools give intersection and search, not energy sharing.

**Cheap first version: beam in solid.** Keep the solid zone inside the length of whole beam elements, so that no
element is cut. Put the multiplier in the space of the beam motion and use the product of displacements only. A
multiplier in the solid space would lock the solid. This is a volume version of the junction of [EL-11](#el-11) and
could be done before the rest.

**Steps.** Beam in solid as above; weight fields and scaled integration; overlap quadrature by intersection; coupling
matrices; solver. *Checks:* patch test with constant strain; crack patch in a coarse plate against [FR-01](#fr-01); no
reflection of waves for well-chosen weights.

<a id="nu-04"></a>
### NU-04 · Low-rank direct solvers and robust domain decomposition

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | LinSolvers | Medium | M | 3 | none | none | none |

**Why.** Direct solvers limit 3D models. Low-rank compression cuts memory. Heterogeneous or constrained problems
defeat simple algebraic multigrid.

**Origin.** MUMPS block low-rank [Amestoy 2015](#ref-amestoy2015); GenEO-type methods in HPDDM; both used by newer
code_aster through PETSc.

**Kratos today.** Pardiso, Cholmod, UMFPACK and Eigen solvers in LinSolvers; Amesos2 through Trilinos may give access
to MUMPS; AMGCL.

**Steps**

1. Check what Amesos2 already exposes, including block low-rank options. *Check:* a table of options and versions.
2. MUMPS wrapper for serial and shared memory if needed (its licence, CeCILL-C, allows optional linking; confirm).
   *Check:* same solution, memory use reported.
3. Low-rank factorisation as a preconditioner with iterative refinement. *Check:* memory and time for tolerances from
   1e-10 to 1e-4 on three meshes.
4. Return inertia for the Sturm count of [FND-13](#fnd-13).
5. Near-null space (rigid modes) passed to AMGCL for all structural solvers where missing. *Check:* iteration counts
   for beams, shells and solids.
6. HPDDM through its C++ headers as an optional dependency, in MPI: one method for symmetric positive matrices, one
   for the others. Start with 30 local modes, or a threshold. *Check:* composite with high contrast; iterations stay
   flat as subdomains are added.

**Validation.** Three reference problems, kept as a benchmark set: a 3D solid, a stiffened shell, and a composite with
a stiffness contrast of 1e4. For each solver report time, peak memory and iterations at three mesh sizes.

<a id="nu-05"></a>
### NU-05 · Limit analysis by regularisation

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | Medium | S | 3 | [CL-02](#cl-02), [EL-03](#el-03) | none | none |

**Why.** Collapse load in one analysis, without following the whole load path.

**Origin.** Norton-Hoff regularisation [Friaa 1979](#ref-friaa1979). Code_Aster: `NORTON_HOFF` with `ANA_LIM` (theory
manual R7.07.01), test `ssnv124a`.

**Formulation**

```text
for m -> 1:   minimise  integral  (s_y / m) ( 2/3 e:e )^(m/2) dV     with  div u = 0  and  external power  F(u) = 1
upper bound: from the velocity field, valid because div u = 0 is imposed; decreases as m -> 1
lower value: stress field scaled to satisfy the criterion. In finite elements it is only an estimate:
             equilibrium holds in the weak sense and the criterion is tested at Gauss points only
```

**Design.** Purely viscous law from [CL-02](#cl-02) with incompressible element [EL-03](#el-03) and a constraint on
the external power.

The lower value also needs all loads to scale together; with a permanent load only the upper bound can be used.

**Second route.** Perfect plasticity with path-following ([FR-07](#fr-07)) and an elastic predictor. It costs more but
needs no new law, so use it to check the first.

**Steps.** Law and normalisation; continuation in `m` from 2 to 1.01; both bounds; Drucker-Prager extension. *Checks:*
upper bound decreases with `m`; the gap closes as `m` tends to 1; cylinder below; punch problem `(2 + pi) k`.

**Validation.** Thick cylinder: `2/sqrt(3) ln(b/a)` = 0.8004 `s_y` for `b/a = 2`. Code_Aster test `ssnv124a` stores
14.6837 and 11.547 as reference results.

**Implementation.** Module `limit_analysis.py` (SMA) with the laws `SmallStrainNortonHoff{3D,Axisymmetric2D,PlaneStrain2D}Law` (CLA, `norton_hoff_model.h`) and the elements of EL-03. Tests: `test_limit_analysis.py`, `test_norton_hoff_law.py`. What was learned:

- *Solver.* Newton's method with the external power as an additional equation and a line search. The reference rate of the law is set to the mean strain rate of the mechanism after the first solution.
- *The upper bound was not one.* The elements of EL-03 only impose the volume in a weak sense. Near `m` = 1 the mechanism of the punch concentrates in some elements and changes its volume inside them, and the bound fell to 0.89 of the exact load. `PENALTY_COEFFICIENT`, new in `SmallDisplacementMixedUPThetaElement`, adds `1/2 K (tr(e) - theta)^2`. With it the bound of the punch is 1.006 and 1.003 in two meshes.
- *Drucker-Prager.* The normality rule is imposed with a penalty, which has to grow in steps because the relation between the strains is nonlinear. So the upper value is also an estimate.
- *Results.* Thick cylinder: upper bound within 0.2 % of 0.8004 `s_y`, lower estimate within 2 %. Punch `(2 + pi) k`: upper bound +0.3 %, lower estimate -4 %. Drucker-Prager with 20 degrees: cylinder +0.1 %, bearing capacity of a strip +2 %.
- *Second route.* Plasticity with `PathFollowingStrategy` gives 0.7995 `s_y` in the cylinder. It needs a small hardening: with perfect plasticity the matrix is singular in the collapse.

Not done: models with master-slave constraints, and the comparison with the two reference values of `ssnv124a`, whose data are not available here.

<a id="nu-06"></a>
### NU-06 · Homogenised periodic cells and plates with local recovery

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | M | 2 | none | none | none |

**Why.** Perforated plates, composites, masonry and sandwich panels are too detailed to mesh in full. Compute
equivalent properties on one cell, solve the coarse model, then recover the local stress in chosen cells.

**Origin.** Periodic homogenisation [Caillerie 1984](#ref-caillerie1984), averages [Hill 1978](#ref-hill1978), thick
plates [Lebee & Sab 2012](#ref-lebeesab2012). Code_Aster: `CALC_MATE_HOMO`, `REST_HOMO_LOCAL` (R5.03.37).

**Kratos today.** `applications/StructuralMechanicsApplication/python_scripts/rve_analysis.py` imposes periodic strain
cases and returns the elastic tensor. It gives equal weight to all Gauss points of an element, which its own comment
marks as a limit, so meshes with distorted or quadratic elements are wrong. No conductivity, expansion, plates or
recovery.

**Formulation.** `<.>` is the integral over the material divided by the volume of the whole cell, voids included:

```text
corrector for a unit strain E_k:   <  e(v) : A : ( E_k + e(X_k) )  > = 0    for all periodic v
A_hom,kl = < E_k : A : E_l > - < e(X_k) : A : e(X_l) >
expansion:    X_T: same problem with al I in place of E_k;    al_hom = A_hom^-1 : ( < al A : I > - < e(X_k) : A : e(X_T) > )
conductivity: same with unit gradients
plates:       periodic in the plane, faces free;  loads  E_k  and  z E_k  give membrane and bending stiffness
recovery:     u = u0 + E0 . z + sum E0_k X_k - (T - T_ref) X_T + p X_p            p: pressure in the voids
```

*Transverse shear of plates.* Load the cell with body forces made from its own bending stress, not with an imposed
shear strain:

```text
f_1 = (2/3) s(M11) . e1 + (1/3) s(M12) . e2,       s(M): local stress for a unit moment
1 / G_11 = energy of the response x 2 / (area of the cell)
```

For a uniform plate this returns `5/6 mu h`. An imposed shear strain returns `mu h`, 20 % too stiff.

**Design.** Move the cell problem to a `PeriodicCellHomogenization` class in SMA with a list of load cases and one
factorisation. Output: a materials JSON for orthotropic solids or shells, with tables in temperature.
`LocalFieldRecoveryProcess` reads the coarse result at a point and writes the fields of the cell. Cells with three
planes of symmetry can use one eighth with simple supports.

**Steps**

1. Correct weights in `rve_analysis.py`. *Check:* quadratic distorted mesh of a uniform material returns the material.
2. Expansion and conductivity. *Check:* with one value of `al` in all phases, `al_hom = al` to solver precision, for
   any stiffness and any voids.
3. Coupling terms by energy as above. *Check:* equal to averaged stress; symmetric; between Voigt and Reuss bounds.
4. Plates. *Check:* laminate theory; shear as above.
5. Recovery. *Check:* the average of the recovered stress is the coarse stress; a panel of 10 cells solved in full
   agrees away from the edges.
6. Nonlinear cells for [CL-11](#cl-11): out of scope here, only keep the interface open.

**Validation.** Sandwich 1/8/1 mm with `E` = 70000, 1000, 70000 MPa and `nu` = 0.3: bending stiffness 3.1751e6 N mm.
Hexagonal arrays: isotropic in the plane. Code_Aster tests: `hplv101a`, `hplv106`, `hplv108`, `hplv109`, `hplv111`.

**Risks.** Recovery is not valid within about one cell of edges, supports and point loads.

**Implementation.** Done with `PeriodicCellHomogenizationUtility` (C++), the class `PeriodicCellHomogenization` and `local_field_recovery_process`, and the laws `HomogenizedElastic{2D,3D,Shell}Law`, all in the StructuralMechanicsApplication. Tests: `test_periodic_cell_homogenization.py`.

- Step 1: `rve_analysis.py` uses the weight of each integration point. In a distorted mesh with an inclusion the old result had an error of 5 %. Its periodicity still does not work with quadratic faces in 2D (`Line2D3` does not have the intersections that it needs); the new class does not have this limit.
- Steps 2 and 3: exact for a solid with layers (stiffness, expansion and conductivity). With one coefficient of expansion the result is this coefficient, for any stiffness and voids. The energy and the averaged stress are equal. The pressure in the voids gives the coefficient of Biot. One eighth of a symmetric cell gives the full cell. A hexagonal array is isotropic within 2 %, which comes from the stepped edge of the fibres in the mesh.
- Step 4: the theory of laminates is exact with quadratic elements, also with the coupling of membrane and bending: 3.1751e6 N mm in the sandwich. The transverse shear is within 0.1 % of the integral of the shear stresses, and 5/6 for the uniform plate. For cells without symmetry in Z the forces and moments of the shear problem are removed.
- Step 5: the average of the recovered stress is the coarse stress. In the centre of a panel of 10 x 6 cells in tension, solved in full, the largest difference of the local stresses is 0.4 %. With a gradient of 10 % by cell it grows to 6 %, because the recovery only knows the stress in the centre.
- Limits: the cells are linear. The opposite faces must have the same mesh. An anisotropic conductivity is calculated, but the elements of heat only accept an isotropic one. A temperature gradient in the thickness of a plate is not a load case. `LinearElastic3DLaw` does not read accessors, so the tables of temperature need a law that does, for example `ThermalElasticIsotropic3D`.

<a id="nu-07"></a>
### NU-07 · Stability check during nonlinear runs

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | M | 2 | none | [FND-12](#fnd-12), [FR-07](#fr-07), [NU-04](#nu-04) | none |

**Why.** A nonlinear run can pass a buckling load and go on along an unstable path without any warning. A check after
each step finds it.

**Origin.** Code_Aster: `CRIT_STAB` in the nonlinear operators (R7.05.01).

**Kratos today.**
`applications/StructuralMechanicsApplication/custom_strategies/custom_strategies/prebuckling_strategy.hpp` finds
buckling loads in its own analysis. The ordinary nonlinear solvers make no check.

**Formulation**

```text
small displacement:   ( K_T + m K_geo(s) ) v = 0        unstable at the present load if 0 < m < 1;  buckling load = m x load
large displacement:   ( K_T - m I ) v = 0               K_T already holds K_geo;  unstable when the lowest m passes zero
cheap test first:     number of negative pivots (inertia) of the factorised matrix, K_T + K_geo or K_T; solve for modes only if it changes
damage models:        minimise  v^T K v / v^T v  with  da >= 0  on the damage unknowns
```

With multipliers the matrix always has negative pivots, one for each independent constraint: subtract them, or remove
these unknowns. The same goes for pressure unknowns. The theory needs a symmetric matrix; for non-associated laws
report that the check does not apply.

**Design.** `StabilityCheckProcess`, called at the end of a converged step, every `n` steps, or on a time interval. It
reads the current matrix, asks the solver for the inertia ([NU-04](#nu-04)), and otherwise uses the eigenvalue solvers
of LinSolvers. It writes the mode and the critical factor, and may stop the run or cut the step through the events of
[FND-12](#fnd-12).

**Steps**

1. Inertia from one direct solver. *Check:* counts for matrices with known eigenvalues; constraints handled.
2. Small displacement. *Check:* elastic column; the factor falls as 1/load.
3. Plastic column. *Check:* below; the factor jumps down at yield.
4. Large displacement. *Check:* shallow arch: sign change at the limit point found by the arc-length run.
5. Switch of branch: add a small part of the mode to the predictor ([FR-07](#fr-07)). *Check:* perfect column follows
   the bent path.
6. Damage with irreversibility, by projected power iterations on a reduced basis. *Check:* bar in tension: long bars
   become unstable, short ones do not.

**Validation.** Cantilever of length `L` in compression: `pi^2 E I / (4 L^2)`, and `E_t` in place of `E` after yield.
With `E` = 210000, `E_t` = 70000, yield 4 MPa, radius 10 mm, `L` = 1 m the critical stress is 12.95 MPa before yield
and 4.318 MPa after. Code_Aster tests: `ssnl126a`, `ssll105d`.

**Implementation.** Done with `StabilityAnalysisUtility` (C++) and `stability_check_process` in the StructuralMechanicsApplication, and `CalculateSymmetricMatrixInertia` in the LinearSolversApplication. Without that application, a skyline factorisation is used.
Tests: `test_stability_check.py`.

- Step 1: the factorisation does not have pivoting, so the count is not reliable with a very small pivot, and there is a warning. The pressures and multipliers are subtracted from the count (checked with a mesh of elements with volumetric strain).
- Step 2: the elements with linear kinematics do not have the geometric stiffness, so the utility makes it for solids, bars, beams and shells. For solids (plane stress, axisymmetric and 3D) it is the same as the one of the total Lagrangian elements
  with an initial stress. The beams only have the axial force and the shells only the membrane forces. In the column the product of the factor and the load is constant within 1e-6. A compressed square plate has its coefficient 4 within 3 % and 4 % in a coarse mesh.
- Step 3: 12.95 MPa before the yield and 4.318 MPa after it, with fibre sections.
- Step 4: in a shallow truss the lowest value is the vertical stiffness of the theory and goes to zero near the limit point. The column becomes unstable at its critical load. The value is relative to the displacements only, so it has the units of a stiffness and depends on the mesh.
- Step 5: the column follows the bent path, with the deflection of the elastica within 0.01 L at 1.315 times the critical load.
- Step 6: projected iterations with a variable step (Barzilai and Borwein), and the other unknowns eliminated. It uses all the unknowns of damage and not a reduced basis. The check uses a matrix of a bar made in the test, because there are no elements with an unknown of damage yet
  (see [CL-06](#cl-06) and [FR-04](#fr-04)). The process has the option `irreversible_variables`, which no analysis has used.
- To cut the step, the processes can have the method `CheckSolutionStep`, and the controllers of the steps `Reject` and `Resume`. To stop, they have the attribute `must_stop`.
- The criterion needs a symmetric matrix. A pressure on a free face that moves gives a relative difference of only 1e-7 in the test, so the tolerance is 1e-8.
- The Code_Aster tests were not run. The plastic column uses the numbers of this item.

<a id="nu-08"></a>
### NU-08 · Manufactured-solution tests for solids and heat

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, ConvDiff | High | S | 1 | none | none | none |

**Why.** Choose a displacement field, compute the load that belongs to it, and compare. This tests any element and law
on any mesh, with a known rate of convergence.

**Origin.** [Salari & Knupp 2000](#ref-salariknupp2000). Code_Aster guide U2.08.08, test `tplp107a`.

**Kratos today.** Used in `applications/FluidDynamicsApplication/tests/manufactured_solution_test.py` and in
SwimmingDEM. Nothing for solids or heat.

**Formulation**

```text
choose u(x, y, z);   e = sym grad u;   s = law(e);   f = - div s;   t = s . n
|| u_h - u ||_L2 = C h^(p+1),    || u_h - u ||_H1 = C h^p,     observed order = log( E1/E2 ) / log( h1/h2 )
```

**Design.** A Python tool that derives `f` and `t` with SymPy (already used by Kratos to generate elements) and
applies them through `assign_vector_by_direction_process.py` style expressions, and a second-order norm utility that
integrates with a rule three orders higher than the element. A test case is a table: element, law, field, mesh family,
expected order.

**Steps**

1. Heat, linear and with `k(T)`. *Check:* error at rounding level if the field is in the finite element space; else
   the rates above.
2. Linear elasticity, all solid elements, regular and distorted meshes.
3. Nearly incompressible, with fields of zero divergence. *Check:* rates do not depend on `nu`; shows locking at once.
4. Finite strain with a hyperelastic law.
5. Time integrators, with fields that vary in time. *Check:* order in time with the mesh error removed.
6. Run small cases in the ordinary test suite, large ones at night.

**Validation.** The method validates itself. Insert a wrong factor in a scratch copy of one element and confirm that
the order drops.

---

**Implementation.** `kratos/python_scripts/manufactured_solutions.py` (loads from the exact field with SymPy, meshes of the unit square or cube for all the
solid elements, errors and orders) and `kratos/utilities/field_sampling_utility.{h,cpp}` (values and gradients of a nodal field in the
points of a high order rule). Tests in `tests/test_manufactured_solutions.py` of SMA and `tests/test_manufactured_heat.py` of
ConvectionDiffusion.

Defects found and corrected:

- `Prism3D15` had the functions of the prism of 18 nodes without the nodes of the faces. They do not contain `x^2` and `x y`, so the element was of first
  order, and the faces did not agree with `Quadrilateral3D8`. Now it has the serendipity functions. `IsInside` accepted points under the base.
- `LaplacianElement3D8N` and `3D27N` had only one integration point: the matrix had zero eigenvalues and the element of 27 nodes did not converge.
- `UpdatedLagrangianElement` integrated the body force in the current volume with the initial density, so the weight of the body changed with its
  volume. Now it has the same solution as `TotalLagrangianElement`.
- `SmallDisplacementBbarElement2D4N` gave wrong results without any message with laws of 3 strain components. Now `Check` stops.

Seen and not changed:

- `EulerianConvDiff` uses the source of the end of the step in all the step. With `theta` = 0.5 it is of second order only if the source
  is given at the instant `n + theta` (both cases in the tests). The gradient in the quadrilateral and the hexahedron is the one of the centre.
- `SmallDisplacementMixedVolumetricStrainElement` is dynamic if the nodes have `ACCELERATION`, and gives NaN if `DELTA_TIME` is zero.
- The points of the 4 point rule of the tetrahedron have 8 digits, which limits the precision to 1e-9. With more digits, 14 tests of
  FluidDynamics that compare with a tolerance of 1e-7 fail, so the values stay.
- The prism rules of more than 9 points have always the same 3 points in the triangle (exact to degree 2).
- `SmallDisplacementElement2D8N` loses one order in the gradients in meshes that are always trapezia, which is a known property of the serendipity
  elements (the one of 9 nodes does not). It is in the tests.
- The Kirchhoff law loses the stability with strong compression, and Newton does not converge with gradients of 0.3.

The wrong factor (5 % in the source) is a test. With it there is not convergence. Shells, beams and mixed conditions of convection are not done.

<a id="track-pp"></a>
## 7.9 Post-processing and tools (PP)

<a id="pp-01"></a>
### PP-01 · Reinforcement design for concrete shells

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | S | 1 | none | none | [EN-02](#en-02) |

**Why.** Engineers need steel areas, not stresses. A small, self-contained tool that makes shell results directly
useful for design.

**Origin.** [Capra & Maury 1978](#ref-capramaury1978); EN 1992-1-1. Code_Aster: `CALC_FERRAILLAGE` (R7.04.05); tests
`ssls134a`, `ssls135a`. Its own validation note says that the data in the original paper are limited, so check against
hand calculations.

**Formulation.** For a facet with normal at angle `t` in the plane of the shell:

```text
N(t) = Nx cos^2 t + Ny sin^2 t + 2 Nxy sin t cos t,     same for M(t)
A_low(t), A_up(t) = steel needed by the section in combined bending and axial force (N(t), M(t))
find Ax, Ay >= 0 with   Ax cos^2 t + Ay sin^2 t >= A(t)  for all t,   minimising Ax + Ay       (each face)
transverse shear:  V(t) = |Vx cos t + Vy sin t|,  same loop over t, with the code check; keep the largest steel area
                   some national rules use V = sqrt(Vx^2 + Vy^2) instead: offer both
```

With `t` sampled every 5 degrees or less this is a linear program in two variables, solved exactly by walking along
the convex boundary. An alternative is the three-layer (sandwich) model of EN 1992-2 Annex LL.

**Design.** `ReinforcementDesignProcess` in SMA: reads shell forces and moments in a chosen frame, loops over load
combinations, writes `STEEL_AREA_X_TOP`, `STEEL_AREA_Y_TOP`, the bottom ones, shear steel and a status code (concrete
crushing, section too thin). Limit states: ultimate with parabola-rectangle concrete, and service with stress limits.
Store which combination and which angle govern. Beam sections with biaxial bending, shear and torsion, and minimum
steel as a second step. Coefficients that national annexes change are inputs, not constants.

**Steps**

1. Section design under `(N, M)` for one direction. *Check:* a textbook rectangular section with single and double
   reinforcement.
2. Search over angles. *Check:* below; result unchanged when the frame rotates by 90 degrees.
3. Service state. *Check:* steel and concrete stresses recomputed from the result are at the limits.
4. Envelope over combinations. *Check:* never less than any single one.
5. Concrete compression check and shear. *Check:* flagged cases.
6. Process and visual output.

**Validation.** Pure membrane shear `v`: `Ax fyd = Ay fyd = |v|`. Pure bending without twist: independent design in
each direction. Checking given steel is a separate item, [EN-02](#en-02).

**Implementation.** In StructuralMechanicsApplication: `ConcreteSectionDesign` (one section), `ReinforcementDesignUtility` (shells) and `reinforcement_design_process`, with the not historical element values `STEEL_AREA_{X,Y}_{TOP,BOTTOM}`, `SHEAR_STEEL_RATIO`, `REINFORCEMENT_STATUS`, `REINFORCEMENT_COMBINATION` and `REINFORCEMENT_ANGLE`. Tests: `test_reinforcement_design.py`.

- The section has no list of cases. All the limit states of the strains are one closed line with one parameter, each state gives the two areas by equilibrium, and the smallest sum is taken. The smallest sum is usually where one layer has no force, and the valid part of the line next to it can be extremely short, so the roots of the forces of the layers are found, not only sampled. Checked with 1200 random pairs (N, M) against the interaction curve, in both limit states: enough steel, and not possible with 0.3 % less.
- The two-variable linear program walks along the limit exactly. With the facet at 45° governing, a whole segment has the same sum, and its middle is used; otherwise the result changes when the axes rotate 90°.
- The facet method does not see the inclined compression of the cracked concrete, so a check of the membrane part is added to it (`2 |v|` in pure shear). The sandwich one checks both layers, and makes them thicker if they are crushed.
- When transverse steel is needed, its tension `V cot(theta)` in the direction of the shear is added to the membrane forces in both methods.
- Combinations can be the steps of any analysis, or factors of load cases. About 1.5 ms per point and combination.
- Defects found in the shells and corrected: the triangle `CSDSG3ThickShellElement3D3N` had the two transverse shear strains in the opposite order to the one of the laws (component 6 is YZ), so laminates with `G_xz != G_yz` had the stiffness of the other direction (`test_composite_shell_shear.py`, ConstitutiveLawsApplication). The reference of `ThicknessIntegratedCompositeQ4ShellCL`, a laminate with these triangles, had the defect, and was made again: with the two moduli exchanged, the corrected element gives the old reference. The MITC and CSDSG3 shells returned zero for `SHELL_FORCE_GLOBAL` and `SHELL_MOMENT_GLOBAL`; now they give them like the other shells, with the transverse shear in the components with the normal.
- To know: `SHELL_FORCE` is in local axes in the old shells and in global axes in the new ones. The local axes of the old ones are not always `LOCAL_AXIS_1`. Use the variables with `_GLOBAL`. Thin shells have no transverse shear, so they get no transverse steel.
- Not done: beam sections with biaxial bending and torsion, left for EN-02, which needs the same interaction surface; crack width.

<a id="pp-02"></a>
### PP-02 · Residual and goal-oriented error estimators

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | M | 3 | none | none | none |

**Why.** Kratos adapts meshes with a recovered-stress estimator. Residual estimators work where recovery is poor
(interfaces, singular points), and goal-oriented ones refine for the quantity of interest.

**Origin.** [Becker & Rannacher 2001](#ref-beckerrannacher2001). Code_Aster: `ERME_ELEM`, `QIRE_ELEM` (R4.10.02,
R4.10.06); tests `sslv110a`, `sslv111a`, `sslp317a`.

**Kratos today.** `spr_error_process.h`, contact version in CSMA, adjoint elements in SMA, MMG and level-set tools.

**Formulation**

```text
eta_K^2 = h_K^2 | f + div sigma_h |^2_K + 1/2 sum_faces h_F | [sigma_h n] |^2_F + boundary terms
goal:   J(u) - J(u_h) = R( z - z_h ),    estimate  | J error | <= sum_K eta_K(u) eta_K(z)       z: adjoint solution
target size:  h_new = h ( tol_K / eta_K )^(1/(p + d/2))      energy norm, tol_K = tol / sqrt(new number of elements)
              h_new = h ( tol_K / eta_K )^(1/(2 p + d))      goal contributions eta_K = eta_K(u) eta_K(z), tol_K = tol / number
              at a singular point replace p by the order of the singularity, 1/2 at a crack tip
```

**Steps.** Residual estimator with neighbour search; effectivity index study; adjoint through the present response
functions; goal estimate; metric for MMG; time error for transient runs. *Checks:* effectivity bounded under
refinement for a smooth case and for an L-shaped domain; optimal rate recovered with adaptation; error in a point
stress or in the `K` of [FR-01](#fr-01).

<a id="pp-03"></a>
### PP-03 · Centrifugal load, energy balance, localisation indicator

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA, CLA | High | S | 1 | none | none | none |

**Why.** Three short tools that users miss: rotating loads, an energy check for nonlinear runs, and a sign that a law
has lost stability.

**Origin.** Code_Aster: `ROTATION`, `ENERGIE`, `INDL_ELGA`; load-path indicators (R4.20.01).

**Kratos today.** SMA elements return strain energy. A centrifugal force exists only in SwimmingDEM. No energy balance
and no localisation indicator were found.

**Formulation**

```text
rotation:      f = - rho [ W x (W x r) + dW/dt x r ],   follower stiffness  rho ( W W^T - |W|^2 I ) N^T N  for large displacement
energy:        E_kin + E_strain + D_plastic + D_damage + D_viscous + D_contact - W_ext = residual,  incremental trapezoidal sums
localisation:  min over n of det( n . D . n ) <= 0        n on the unit sphere; D: consistent or continuum tangent
```

**Design.** `RotatingBodyLoadProcess` sets `VOLUME_ACCELERATION` per node each step; a flag adds the stiffness.
`EnergyBalanceProcess` writes a table per step; the external work comes from reactions and loads. `CalculateValue`
with `LOCALIZATION_INDICATOR` in a CLA utility, searched on a coarse grid of normals and refined by Newton.

**Steps**

1. Rotating load. *Check:* disc and ring below.
2. Stiffness term. *Check:* quadratic convergence at high speed; critical speed.
3. Energy process. *Check:* closes to 1e-6 for elastic dynamics without damping, and plastic work equals the driver's
   value for one element.
4. Indicator. *Check:* angle of the band for von Mises in plane stress (54.7 degrees from the tension axis) and in
   plane strain (45 degrees).
5. Indicators of unloading and of a turning stress direction, `1 - s:ds / (|s| |ds|)`. They tell the user where a
   nonlinear elastic result such as `J` is not valid. *Check:* zero for proportional loading, 1 for a stress increment
   normal to the stress.

**Validation.** Thin ring: `rho W^2 r^2`. Solid disc in plane stress: centre stress `(3 + nu)/8 rho W^2 b^2` = 0.4125
`rho W^2 b^2` for `nu` = 0.3.

**Implementation.** Rotating load and energy balance in StructuralMechanicsApplication, indicators in ConstitutiveLawsApplication.

- `rotating_body_load_process`: in the initial position it writes `VOLUME_ACCELERATION` (any element), and in the current one it creates a `RotatingBodyLoadCondition` for each solid, with the matrix of the follower force. The condition also gives its matrix to the strategies for frequencies, so the spin softening is in the modes. The Coriolis forces are for DY-11. Not for axisymmetric elements, beams or shells in the current position.
- `energy_balance_process` (`EnergyBalanceUtility`): everything comes from the nodal forces that the elements and conditions give, so it works with any of them; only the split of the internal work in strain and dissipated energy needs `STRAIN_ENERGY` from the law. In elastic dynamics with Newmark it closes to 1e-6, also with damping, with body forces and with moving supports. What remains in the residual is the numerical dissipation of the scheme (Bossak), or a load that appears suddenly: the trapezoidal sum sees equilibrium at both ends of the step.
- New optional method of the processes, `ExecuteBeforeFinalizeSolutionStep`, called by `StructuralMechanicsAnalysis` when the step is solved and before it is finalized. After that moment a creep law gives the stress of another step, and a plastic law can give the tangent of the unloading. Other analyses work too, but with this limit.
- `STRAIN_ENERGY` was the one of the total strain in the generic plasticity and damage laws. Now it is the recoverable one, also in the laws made with `SmallStrainImplicitLaw` and `SmallStrainExplicitLaw`.
- `material_stability_process` (`MaterialStabilityUtility`): `LOCALIZATION_INDICATOR`, `LOCALIZATION_DIRECTION` and `STRESS_PATH_INDICATOR`. The determinant is divided by the one of the initial matrix, so 1 is elastic. The search is a grid and then smaller and smaller steps instead of Newton, because at the exact limit the minimum is a double zero. The bands are the expected ones: 54.7° in plane stress and 45° in plane strain. In large steps the consistent matrix is stiffer or softer than the continuum one, so the indicator has an error of the size of the step.
- Corrected: `BaseLoadCondition::GetDofList` did not give the rotations of the lines in 3D, which `EquationIdVector` does give.
- Tests: `test_rotating_body_and_energy.py` and `test_material_stability.py`.
- The contact column is checked with real contact in [CT-01](#ct-01).

<a id="pp-04"></a>
### PP-04 · Progressive excavation release

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | Geo | Medium | S | 2 | none | none | none |

**Why.** Tunnel design by the convergence-confinement method needs to release the ground pressure in parts. The
present excavation process removes the elements at once.

**Origin.** [Panet 1995](#ref-panet1995). Code_Aster has tunnel examples, among them `sslp105a`.

**Kratos today.** `applications/GeoMechanicsApplication/custom_processes/apply_excavation_process.h`, K0 procedure,
staged analysis.

**Formulation**

```text
1. store nodal forces F0 that the removed elements exert on the wall
2. wall load = (1 - l) F0,    l: release ratio, 0 to 1 over stages;    lining activated at l_d without initial stress
Panet:   l(x) = 0.25 + 0.75 [ 1 - ( 0.75 / (0.75 + x/R) )^2 ]           x: distance to the face
```

**Steps.** Store wall forces at deactivation; ramp them; activate the lining strain-free; pore pressure release;
report the ground reaction curve. *Checks:* `l = 0` gives no motion; `l = 1` equals the direct excavation in
elasticity; lining pressure against the closed form.

**Validation.** Elastic circular tunnel: `u_R = l s0 R / (2 G)`. Panet release at the face 0.25 and at one radius
0.862.

**Implementation.** `ExcavationUtilities::CalculateWallForces` (C++) and `progressive_excavation_process.py` in Geo, with the tests of
`test_progressive_excavation.py`. What was learned:

- The forces are the residuals of the removed elements in the nodes that they share with other active ones, so they have the stresses,
  the water pressure and the weight, and `l = 0` is exactly in equilibrium.
- The lining has its own nodes, tied to the displaced wall with a constant (`EmbeddedEntityUtility`, EL-12). With shared
  nodes it would start with the strains of the displacements before it.
- Checks: elastic tunnel within 0.2 % of the solution of Lame, also with the ratios of Panet; the one of a clay without
  drainage (`u = s_u R / (2 G) exp((s0 - p) / s_u - 1)`) within 3 % with the implicit Mohr-Coulomb law; pressure on the lining
  within 2 % of the closed form; drained and impermeable walls within 1 %; a cut with weight equal to the direct excavation.
- It works in several stages, if each one has the process.
- Panet's formula is refused ahead of the face. `sslp105a` was not compared.

<a id="pp-05"></a>
### PP-05 · Material parameter identification

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | CLA, SysId | Medium | S | 2 | [FND-07](#fnd-07) | none | none |

**Why.** The laws of this roadmap need parameters. Fitting curves with the point driver is fast and repeatable.

**Origin.** Code_Aster: `MACR_RECAL`, `CALC_ESSAI_GEOMECA`; tests `ssna110a`, `ssnv228b`.

**Kratos today.** SysId updates model parameters from static sensors with adjoints. Nothing for material points.

**Formulation**

```text
minimise  sum_tests w_k integral ( y_k(x) - y_k,exp )^2 / s_k^2   with bounds, in scaled variables log(x)
Levenberg-Marquardt with Jacobian by differences (parallel) or by the tangent of the local solver
quality:  covariance = s^2 (J^T J)^-1,  correlation matrix, confidence intervals
```

**Steps.** Residuals from driver runs with interpolation in the control variable; SciPy optimiser with multi-start;
report; presets for tension, cyclic, creep, triaxial and oedometer tests; optional fit on a full finite element model.
*Checks:* recovers Chaboche parameters from synthetic noisy curves within their confidence interval; reports
parameters that the data cannot determine.

---

**Implementation.** `material_identification.py` in CLA, with the tests of `test_material_identification.py`. What was learned:

- The simulation follows the measured path, with the measure as the end of each part, so no interpolation is needed and the cyclic tests
  and the noise of the control are not a problem. In place of the integral the sum is over the measures, with the noise of each
  column, which is what the covariance needs.
- The optimiser is a method of Levenberg and Marquardt with bounds in NumPy, and SciPy is not used. The Jacobian comes from differences. The other
  processes for it are started again ("spawn"), because a copy of one with the threads of Kratos is not safe.
- Checks: eight parameters of Chaboche from a tension and a cyclic test with 1 % of noise, all inside of their intervals;
  the intervals of 95 % have the exact value in 95 % of 800 cases; in one tension test the isotropic and the kinematic
  hardening are reported as not determined, and they are with a cycle; Lemaitre creep and Cam clay are recovered too.
- Any function can be a test (`FunctionExperiment`), for example a finite element model. It was only tested with simple functions.
  `ssna110a` and `ssnv228b` were not compared. `Plot` was not run, because there is no matplotlib here.

<a id="track-en"></a>
## 7.10 Engineering checks (EN)

These items turn results into answers that a code or a safety report asks for. They are Python tools on top of
existing fields, so they carry little risk and can be done in any order. Rules for all of them:

- The tool never hides a code value. Partial factors, allowable stresses and fatigue curves are inputs with a stated
  source. Tables of ASME, RCC-M and RCC-MRx are not free to copy, so Kratos ships none.
- Each result names the governing case, place and time, not only a number.
- Keep each tool a plain function on arrays, with a thin process around it. Then it can be tested without a model.

<a id="en-01"></a>
### EN-01 · Section-cut forces and moments

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | S | 1 | none | [DY-01](#dy-01) | [EN-04](#en-04) |

**Why.** Designers need the force and moment that cross a wall, a weld or a storey. Summing reactions gives it only at
supports.

**Origin.** Code_Aster: `CALC_COUPURE` (U4.81.24), test `zzzz115`.

**Kratos today.** `kratos/utilities/force_and_torque_utils.h` sums a nodal force and its moment about a point. It has
nothing that separates the forces of the elements on one side of a cut.

**Formulation.** Take the elements `S` on one side of the cut and the cut nodes `C`:

```text
f_i = sum over e in S of ( internal force of e at node i ),    m_i: same for rotational unknowns       i in C
R = sum_i f_i,      M(P) = sum_i [ (x_i - x_P) x f_i + m_i ],      then rotate to the local axes of the cut
```

Exact equilibrium, because nodal forces balance the loads on `S` to solver precision. Integrating stress over the cut
is less accurate. Loads and inertia on the elements next to the cut must be left out of `f_i`.

*Response spectrum:* compute `R` and `M` for each mode, then combine. Never add nodal forces that were already
combined, because the signs are lost. Include the static correction of [DY-01](#dy-01) as one more mode.

**Design.** `SectionForcesOutputProcess` in SMA with a list of cuts: name, element group, node group, point, axes.
Check on input that each cut node touches both sides, or lies on a support. Elements return internal force without
loads through `CalculateLocalSystem` with loads removed; list which elements support this, and test it.

**Steps**

1. Static solid. *Check:* cantilever with end load: force `P`, moment `P (L - x)` at any cut, to rounding error on any
   mesh.
2. Shells, beams and mixed cuts. *Check:* same case; result does not depend on which side is chosen, except for the
   sign.
3. Own weight and pressure. *Check:* sum of forces on both sides plus the loads is zero.
4. Transient, with inertia. *Check:* base force equals the sum of mass times acceleration.
5. Modes and spectrum. *Check:* all modes kept equals the direct combination of base shear.

**Validation.** As in the checks; they are exact.

**Implementation.** `SectionForcesUtility` and `section_forces_process` in StructuralMechanicsApplication.

- A section is a group of elements of one side and a group of nodes, or a plane that divides a model part. With a plane, the cut goes along the sides of the elements. The conditions of the side are in the balance too, so their loads do not have to be removed by hand.
- Nothing is asked of the elements: their right hand side, mass and damping are enough, so it works with any element. Checked with solids in 2D and 3D, MITC and old thick shells, thin shells, corotational and Timoshenko beams; the error is the one of the linear solver.
- `CalculateModes` gives the resultants of each mode, with their signs, and `CalculateFields` the ones of any displacement and acceleration, like the static correction of the spectrum ([DY-01](#dy-01) has to use them). With three modes and the correction, the static force for a uniform acceleration is exact.
- Two warnings: nodes where no force can cross, and nodes of the cut that are also supports, where the reaction goes to both sides and the result is not the force of the section.
- In a linear analysis that moves the mesh, a pressure that follows the surface is not the one that was solved, and the balance has an error of the size of the rotation. `"move_mesh_flag" : false` avoids it.
- Also added: `LinearTimoshenkoBeamElement` checks the strain size of its law.
- Not done: the nodal forces of the constraints between nodes (master and slave) are not in the balance if the constraint crosses the section.
- Tests: `test_section_forces.py`.

<a id="en-02"></a>
### EN-02 · Verification of existing reinforcement and load envelopes

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | High | S | 2 | [PP-01](#pp-01) | [EL-01](#el-01) | none |

**Why.** An existing wall has steel already. The question is not how much steel is needed, but how far the structure
is from its limit, for hundreds of load combinations.

**Origin.** Code_Aster: `VERI_FERRAILLAGE`, `POST_VERI_FERRAILLAGE`, `POST_COMBINAISON` (R7.04.05, U4.81.46); tests
`ssls142a`, `ssls150a`, `zzzz147`.

**Kratos today.**
`applications/StructuralMechanicsApplication/python_scripts/linear_load_combination_solution_analysis.py` solves
linear load combinations. No envelope and no check of sections.

**Formulation.** For each facet angle `t` of [PP-01](#pp-01):

```text
steel on the facet:      A(t) = Ax cos^2 t + Ay sin^2 t,  each face
interaction curve:       all (N, M) at the limit strain or stress state of the section with A(t)
load path:               from C0 (permanent load) to C (load to check); it meets the curve at C_Rd
utilisation:             u(t) = |C - C0| / |C_Rd - C0|,        margin = 1 - max over t of u(t)
```

If `C0` is already outside the curve, the ratio has no meaning. Report that state separately, never as a number.

Out-of-plane shear is not in this check. It needs its own, with the rules of [PP-01](#pp-01).

**Design.** `ReinforcementVerificationProcess` shares the section solver with PP-01. A `LoadCombinationEnvelope` tool
takes the results of unit cases, forms combinations in memory, and keeps for each element the worst value, its
combination and its facet. Do not combine maxima of separate components: `N`, `M` and shear must belong to the same
combination.

**Steps**

1. Interaction curve for a rectangular section. *Check:* pure tension, balanced point and pure compression by hand;
   curve is convex for a flat-topped steel law.
2. Margin for one point. *Check:* `C` on the curve gives 0, `C = C0` gives 1.
3. Facets. *Check:* steel designed by PP-01 for the same load gives a margin near zero, never clearly negative.
4. Envelope. *Check:* the same as checking each combination alone; report memory for 1e5 elements and 500
   combinations.
5. Beam and column sections with biaxial bending, by the fibre section of [EL-01](#el-01).

**Validation.** Closed loop with PP-01 (step 3) on the plates of that item.

**Implementation.** Shells: `ReinforcementVerificationUtility` (derived from the utility of PP-01) with
`reinforcement_verification_process.py`. Beams and columns with biaxial bending: `ConcreteSectionInteraction`, for any section of
fibres, with `concrete_beam_verification_process.py`. `load_combination_envelope.py` has `LoadCombinationEnvelope` for any function of
the results; the shells form their combinations in C++. Results: `REINFORCEMENT_MARGIN`, `REINFORCEMENT_COMBINATION`,
`REINFORCEMENT_ANGLE` and `REINFORCEMENT_STATUS`. Tests: `test_reinforcement_verification.py`. What was learned:

- The steel of PP-01 gives margins between -2e-13 and 0.026. They are positive when the facet that is the worst has more steel than
  it needs, because of other facets.
- The transverse shear is also checked with the rules of PP-01, and the tension of its struts is added to the path.
- The interaction curve is not exactly convex (1e-4) where the material that gives the limit changes.
- A path along the symmetry axis of a section goes exactly through corners of the curve or of the surface. The count of crossings
  that says if the permanent load is inside needs closed ends and consistent ties.
- Cost with 1e5 shells of 4 points and 4 threads: 3.2 s for each combination, so about 27 minutes for 500 (extrapolated from 4
  combinations). Memory: 64 bytes for each point and load case (0.2 GB with 8 cases), and it does not depend on the number of combinations.
- Defect fixed: `NonLinearTimoshenkoBeamElement3D2N` gave zeros for its section forces. `LinearTimoshenkoBeamElement3D2N`
  gives `BENDING_MOMENT_Y` with the opposite sign to the other beams. That sign was not changed; the process corrects it.

Not done: shear and torsion of the beams, and sections of beams that change in the same model part (each one needs its process).

<a id="en-03"></a>
### EN-03 · Slope stability by limit equilibrium

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | Geo | High | M | 2 | none | none | [EN-04](#en-04) |

**Why.** Slope checks in practice use slices, which take seconds. Geo has strength reduction only. With both in one
tool the engineer can compare them on the same mesh and pore pressure.

**Origin.** [Bishop 1955](#ref-bishop1955), [Spencer 1967](#ref-spencer1967), [Morgenstern & Price
1965](#ref-morgensternprice1965); compact algorithm [Zhu 2005](#ref-zhu2005). Code_Aster: `CALC_STAB_PENTE`
(R7.05.02).

**Kratos today.** `applications/GeoMechanicsApplication/python_scripts/apply_c_phi_reduction_process.py` reduces
strength in a finite element run [Griffiths & Lane 1999](#ref-griffithslane1999). No limit-equilibrium method was
found.

**Formulation.** Slices of width `b`, base angle `a`, base length `l = b / cos a`, weight `W`, pore pressure `u`,
horizontal seismic force `k W` at height `e` below the centre of the circle:

```text
Ordinary (Fellenius):  F = sum[ c l + ( W cos a - k W sin a - u l ) tan(phi) ] / sum[ W sin a + k W e / R ]
Bishop, circle:        F = sum[ ( c b + ( W - u b ) tan(phi) ) / m_a ] / sum[ W sin a + k W e / R ]
                       m_a = cos a + sin a tan(phi) / F            fixed-point iteration, 5 to 10 passes
Morgenstern-Price:     force between slices  X = l_0 f(x) E;   find F and l_0 so that forces and moments both balance
                       f = 1 is Spencer's method
critical k_c:          set F = 1 and solve for k; explicit for Bishop
```

Reject a trial surface if `m_a` falls below about 0.2 in any slice.

*Search.* Circles: scan entry point, exit point and radius, then refine around the lowest values. General surfaces:
vary the points of a polyline by a global optimiser from SciPy, starting from the best circle.

*Unsaturated soil.* Add `pc tan(phi_b)`, or `pc S_e tan(phi)` with the effective saturation of the retention law.

**Design.** `SlopeLimitEquilibrium` in Geo python scripts. It needs only the outline and layers, or takes them from
the mesh: weight by cutting elements into slices, strength from the element at the base, pore pressure by
interpolation from a seepage run.

**Steps**

1. Bishop with a given circle. *Check:* one published slice table.
2. Search. *Check:* first two rows below.
3. Pore pressure from a ratio, a water table and a field. *Check:* the three agree for hydrostatic water.
4. Spencer and Morgenstern-Price. *Check:* equal to Bishop on a circle within 1 %; row three.
5. Seismic coefficient and direct `k_c`. *Check:* running with `k = k_c` returns `F = 1`; last row.
6. Compare with strength reduction, and start that run from the slice result. *Check:* same `F` within 3 % on the
   first case.

**Validation**

| Case | Data | Reference |
|---|---|---|
| Homogeneous, 1:2, height 4.5 m | weight 16 kN/m3, c 5 kPa, phi 20° | F = 1.534 |
| Homogeneous, 36.87°, height 15 m, k = 0.025 | density 2000 kg/m3, c 35 kPa, phi 15° | F = 1.32 |
| Undrained, 1:2, on a base of depth H, with a thin weak layer parallel to the slope | c 0.25 rho g H, strength ratio of the layer 0.2 [Griffiths & Lane 1999](#ref-griffithslane1999) | F = 0.5, plain circles overestimate |
| Homogeneous, 1:3, height 25 m, pore pressure ratio 0.5 | density 2000 kg/m3, c 25 kPa, phi 30° [Loukidis 2003](#ref-loukidis2003) | k_c = 0.132 |

A 30-line Bishop script with a coarse search, written while preparing this item, gave 1.542 and 1.329 for the first
two and `k_c` = 0.127 for the last. The reference for the last comes from finite elements, so a gap of a few percent
with circles is expected. Code_Aster tests: `ssnp006a`, `ssnp007a`, `ssnp010a`, `ssnp011a`; `ssnp008a` and `ssnp009a`
for suction.

**Risks.** Slices ignore how stress builds up. A search can stop at a local minimum: always plot `F` over the scanned
range.

**Implementation.** Done in the GeoMechanicsApplication with `python_scripts/slope_limit_equilibrium.py`: `LayeredSlope` and `MeshSlope` for the data, and `SlopeLimitEquilibrium` for the methods (ordinary, Bishop, Spencer, Morgenstern-Price),
the searches and the plot of the scan. Tests: `tests/test_slope_limit_equilibrium.py`.

- Results, as circle with Bishop / circle with Morgenstern-Price / general surface: 1.542 / 1.539 / 1.525 for the case of 1.534, 1.329 / 1.328 / 1.300 for 1.32, and a critical coefficient of 0.129 / 0.135 / 0.130 for 0.132.
- The published table of slices of step 1 was replaced by exact solutions: the quotient of moments of a circle without friction, the number of Taylor (5.52), a rigid wedge, and the equilibrium of each slice.
- The equations of Spencer and Morgenstern-Price have other roots without physical sense, with tractions between the slices, and the searches went to them (a factor of 0.4 in the first case). Now these surfaces are discarded. The
  result of a given surface has `is_admissible`.
- Weak layer: the dimensions of the published slope were not available, so the test has a similar one. The circles give 1.35 and the general surface 0.50, as the published value. The search only finds a thin band if it starts
  from it, so the surfaces along the bottom of each layer are in the first population.
- The three ways to give the water pressure agree. The mesh is cut in 500 columns, and the pressure of the nodes has the opposite sign, as in the rest of the application.
- Step 6: the slices give 1.54 and the reduction of strength 1.550 in the same mesh. `apply_c_phi_reduction_process` has the new settings `initial_safety_factor` and `initial_increment`. The test uses the Mohr-Coulomb law with
  the consistent tangent and a line search. `GeoMohrCoulombLawPlaneStrain` uses the elastic stiffness, and with full Newton it did not reach a residual of 1e-4 in 60 iterations. Without the line search the other law diverged.
- Limits: 2D, and the free water over the ground is not considered (there is an error with layers, but not with a mesh). The Code_Aster tests were not run.

<a id="en-04"></a>
### EN-04 · Sliding displacement and liquefaction ratio

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | Geo | Medium | S | 2 | [EN-01](#en-01), [EN-03](#en-03) | [CL-14](#cl-14), [DY-04](#dy-04) | none |

**Why.** After an earthquake run two questions remain: how far did the slope move, and where did the soil liquefy.

**Origin.** [Newmark 1965](#ref-newmark1965). Code_Aster: `POST_NEWMARK`, `POST_LIQUEFACTION` (U4.84.45, U4.84.44);
tests `sslp119a`, `sdlp200a`, `zzzz402a`, `zzzz403a`.

**Kratos today.** Nothing found.

**Formulation**

```text
mean acceleration of the sliding mass:   a_m(t) = ( force across the slip line ) / mass         see EN-01
yield acceleration:                      a_y = k_c g   from EN-03, or from the regression of F(t) against a_m(t)
block:     dv/dt = a_m - a_y  while sliding,   v >= 0;    D = integral v dt
factor:    F(t) = sum ( c + s_n' tan(phi) ) dL / sum t_s dL         stress on the slip line: static plus dynamic
liquefaction ratio:   r_u = ( p - p_ref ) / s_v',ref     or with the mean effective stress;   warn above 0.8
```

The block may move down the slope only. Run both signs of the record and keep the larger displacement.

**Design.** Two processes in Geo. The slip line comes from EN-03 or from the user. Integrate the element stresses
along the line, not nodal averages.

**Steps**

1. Block integration on a signal. *Check:* rectangular pulse below; result independent of the time step below 0.005 s.
2. Static factor on a line. *Check:* agrees with EN-03 for the same circle within a few percent.
3. Mean acceleration of the mass. *Check:* rigid slope: equal to the base motion.
4. Ratio `r_u`. *Check:* undrained cyclic column of [CL-14](#cl-14); time history and maximum both saved.

**Validation.** Pulse of `A` = 3, `T` = 0.5, `a_y` = 1: `D = (A - a_y) A T^2 / (2 a_y)` = 0.75. Homogeneous embankment
of `sslp119a`: factor 1.82.

**Risks.** The sliding block assumes that the strength is constant. With liquefaction or softening the result is not
safe; use a full nonlinear run.

**Implementation.** In Geo: `newmark_sliding.py` with its process, and `LiquefactionUtility` (C++) with `liquefaction_ratio_process.py`. Tests: `test_newmark_sliding.py`. What was learned:

- The integration of the block is exact for an acceleration that is linear between the points of the record, so it does not depend on the step of the
  integration. The pulse gives 0.75.
- The mean acceleration is the one of the mass over the surface, from the accelerations of the nodes, and not the force across the line: both are equal by the balance of
  momentum (checked within 1 % of the weight) and the first one does not have the error of the stresses.
- The stresses on the line are a linear fit of the integration points of each element. In the same circle the static factor is 2.612, and 2.620 with Bishop.
- The yield acceleration can be estimated from the analysis. In place of a regression of the factor there are two, for the strength and for the shear force,
  because these ones are linear with the acceleration. It gives 0.629 g, and the slices 0.638 g.
- Ratio `r_u`: in a column with cyclic shear, and without drainage, it is equal to the loss of effective stress, for both definitions.
- Limits: the surface is in 2D. `sslp119a` (1.82) was not compared, because its data were not read.

<a id="en-05"></a>
### EN-05 · Seismic fragility curves

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | Medium | S | 2 | [DY-03](#dy-03) | none | none |

**Why.** Seismic risk studies need the probability of failure as a function of shaking, not one result.

**Origin.** [Zentner 2010](#ref-zentner2010), [Baker 2015](#ref-baker2015). Code_Aster: `POST_DYNA_ALEA` (U2.08.05),
test `zzzz233a`.

**Kratos today.** Nothing found.

**Formulation.** `a_i`: intensity of run `i`, `x_i`: 1 if it fails, `Y_i`: response, `Y_s`: limit:

```text
P_f(a) = Phi( ln(a / A_m) / b )
likelihood:  max over (A_m, b) of  sum_i [ x_i ln P_f(a_i) + (1 - x_i) ln(1 - P_f(a_i)) ]
regression:  ln Y = ln B + c ln a + error of standard deviation s;     A_m = (Y_s / B)^(1/c),   b = s / c
confidence:  bootstrap: resample runs, fit again, take 5 % and 95 % curves
```

**Design.** `FragilityCurve` in python: input is a table of runs. A driver starts the runs with motions from
[DY-03](#dy-03) and random material values, in parallel.

**Steps**

1. Likelihood fit with optimiser in `ln A_m`, `ln b`. *Check:* below; no failure or all failures gives a clear
   message, not a number.
2. Regression. *Check:* the same `A_m` as the likelihood on synthetic data.
3. Bootstrap. *Check:* the band contains the true curve in about 90 % of repeated trials.
4. Driver with restart after failed runs. *Check:* a run that did not converge is flagged; the user states whether it
   counts as failure.

**Validation.** Draw 200 runs from `A_m` = 0.68, `b` = 0.25 and recover both within the bootstrap band.

**Implementation.** `seismic/fragility.py` in SMA, with `FragilityCurve`, `FitLikelihood`, `FitRegression`, `SampleParameters` and `FragilityStudy`. Tests: `test_fragility.py`. What was learned:

- The likelihood is concave in `1/b` and `ln(A_m)/b`, so the fit uses these variables and the method of Newton, and not `ln A_m` and `ln b`.
- There is no curve either if the intensities with failure and without it do not overlap, and the message gives the interval of the median.
- The direct quantiles of the bootstrap have the exact curve less times than they should: 84 % in the tails with 200 runs (1000 trials). With the correction of the bias of Efron it is 85 to 91 %.
  So the band of 90 % is a little narrow far from the median.
- A study can stop and continue, and the runs without convergence stop the fit until the user chooses if they are failures.
- The test of the study has an elastoplastic oscillator in Python, not a finite element model. `FragilityStudy` only needs a function, so an analysis of Kratos is called in it.

<a id="en-06"></a>
### EN-06 · Seismic pressure on liquid tanks

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | Medium | S | 2 | none | [FND-13](#fnd-13), [DY-09](#dy-09) | none |

**Why.** Seismic design of tanks uses pressure formulas. Applying them by hand to a shell model is slow and
error-prone.

**Origin.** EN 1998-4, [Haroun & Housner 1981](#ref-harounhousner1981). Code_Aster: `DEFI_PRES_EC8` (U4.63.03).

**Kratos today.** `applications/DamApplication/custom_processes/dam_westergaard_condition_load_process.hpp` for dams.
Nothing for tanks.

**Formulation.** Radius `R`, liquid height `H`, `z` from the bottom, `th` from the direction of shaking:

```text
rigid impulsive:   p_ir = c0(z) rho H A_h cos(th)
   c0 = (8/pi^2) sum_n (-1)^n / (2n+1)^2  [ I1(x_n) / I1'(x_n) ] cos( (2n+1) pi z / (2H) ),    x_n = (2n+1) (pi/2) R/H
convective:        p_c = 0.837 rho R [ cosh(1.841 z/R) / cosh(1.841 H/R) ] cos(th) S_a(f_c, 0.5 %)
flexible impulsive: same mass times ( S_a(f_i) - A_h ), with the shape of the first shell mode
vertical:          p_v = rho (H - z) A_v   and a flexible part
total:             p = p_hydro + sign(cos th) sqrt( (p_ir + p_if)^2 + p_c^2 ) +- 0.4 (p_vr + p_vf)
bottom:            replace I1(x_n) by I1(x_n r/R), and multiply p_c by J1(1.841 r/R) / J1(1.841)
```

Use scaled Bessel functions, since `I1` overflows for large arguments.

**Design.** `TankSeismicPressureProcess` in SMA: sets `POSITIVE_FACE_PRESSURE` on the wet faces and writes the parts
in a table. The free-surface wave height is reported.

**Steps**

1. Rigid impulsive and convective. *Check:* integrate over the wall for the mass ratios below.
2. Flexible impulsive, with frequency from input or from [FND-13](#fnd-13). *Check:* zero for a rigid shell.
3. Vertical and combination. *Check:* symmetric fields; both signs written.
4. Bottom plate. *Check:* continuous with the wall at `r = R`.
5. Compare with [DY-09](#dy-09). *Check:* base shear and overturning moment for a rigid tank.

**Validation.** `c0(0)` = 0.0500 for `R/H` = 0.05, where the whole mass moves with the wall. Impulsive mass over total
mass: 0.300, 0.548 and 0.763 for `H/R` = 0.5, 1 and 2, as tabulated in EN 1998-4. First convective mass for the same
ratios: 0.660, 0.432, 0.227.

**Risks.** The formulas hold for anchored tanks with a flat bottom. Uplift needs [CT-01](#ct-01).

**Implementation.** `seismic/liquid_tank.py` (formulas) and `tank_seismic_pressure_process.py` in SMA. Tests: `test_tank_pressure.py`. What was learned:

- The pressures are also in the bottom, with the complete solution in `r`, and the flexible impulsive part has any shape of the wall, with its participation factor. They were compared with finite differences.
- The Bessel functions come from their integrals with an exponential scale, so SciPy is not needed.
- The masses (0.300, 0.548, 0.763) and the heights with the bottom (1.460, 0.721, 0.500) of EN 1998-4 are obtained. The heights without the bottom are 0.399, 0.404 and 0.423 and the ones that we remember of the table of the code are
  0.400, 0.419 and 0.448. Ours agree with the integral of the pressure, and with the balance of a rigid body, so the difference is in the simplified table.
- The pressure of the waves is not zero in the surface of the liquid. The nodal pressures go to zero in the next row of faces, which adds a force (4.6 % in the test), so the conditions have to end in the surface. There is a warning.
- The process finds the side of the normals and chooses `POSITIVE_FACE_PRESSURE` or `NEGATIVE_FACE_PRESSURE`.
- Limits: anchored tanks with a flat bottom. The frequencies of the tank with the liquid are data, and the inertia of the wall is not in the pressures.

<a id="en-07"></a>
### EN-07 · Stress linearisation, stress range and fatigue usage

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| DONE | SMA | Medium | M | 2 | none | [FR-09](#fr-09) | [EN-08](#en-08) |

**Why.** Pressure vessel codes do not use the peak stress directly. They split it into membrane, bending and peak
parts along a line through the wall, and count fatigue on stress ranges.

**Origin.** ASME III NB-3200 and RCC-M B3200 rules. Code_Aster: `POST_RCCM` (R7.04.03), test `rccm01a`.

**Kratos today.** `kratos/python_scripts/line_output_process.py` samples results on a line. Its check of `entity_type`
rejects `"condition"`, although the message allows it. No linearisation.

**Formulation.** Line of length `l` through the wall, coordinate `s`. Work on tensor components, then form the Tresca
norm:

```text
membrane:  s_m = (1/l) integral s_ij ds            bending: s_b = (6/l^2) integral (s - l/2) s_ij ds
linear part at the two faces:  s_m -+ s_b
primary:   |s_m| <= S_m,     |s_m -+ s_b| <= 1.5 S_m
range:     S_n = max over t1, t2 of | s_lin(t1) - s_lin(t2) | <= 3 S_m,        S_p: same with the total stress
fatigue:   S_alt = (1/2) (E_c / E) K_e(S_n) S_p,    usage U = sum n_k / N(S_alt,k) <= 1
K_e = 1 for S_n <= 3 S_m;   1 + (1-n)/(n(m-1)) (S_n/(3 S_m) - 1) up to 3 m S_m;   1/n above
```

*Combining events.* The worst range is often between two different events. Build the table of `S_alt` for all pairs
(p, q), take the pair with the highest usage, remove `min(n_p, n_q)` cycles from both, and repeat until no cycles are
left.

**Design.** `StressLinearization` (function on arrays), `StressCategorizationProcess` (lines, load categories,
limits), `FatigueUsageCalculator`. The user declares which load cases are primary; no tool can decide that.
Interpolate element stresses to the line inside one material only, never across an interface.

**Steps**

1. Linearisation. *Check:* below; a linear field is returned unchanged.
2. Limits and report per line. *Check:* cylinder under pressure by hand.
3. Ranges with principal directions that turn. *Check:* rotating stress state: components are subtracted before the
   norm.
4. Pairing of events and usage. *Check:* two events by hand; order of input does not matter.
5. Fatigue curve input with log interpolation, and correction for modulus. *Check:* points of the curve are returned
   exactly.
6. Thermal ratchet limit as a report line.

**Validation.** Thick cylinder `a` = 1, `b` = 2, inner pressure 1: hoop stress 1.6667 at the bore, membrane `p a /
(b - a)` = 1.0, linear part at the bore 1.4548.

**Risks.** The place and direction of the line change the result near corners. Report the lines with the result.

**Implementation.** In the SMA, Python: `stress_linearization.py` (`StressLinearization`, and `StressLine` for the stresses of a model in a line), `fatigue_usage.py` (`FatigueUsageCalculator`, ranges, `K_e` and the limit of Bree) and
`stress_categorization_process.py`. Tests: `test_stress_categorization.py`. The check of `"condition"` in `kratos/python_scripts/line_output_process.py` is fixed.

- The stresses are fitted with second order polynomials and moving least squares, only with the elements of the material of the line. In linear elements the means of the elements are used: with the integration points the radial stress in the bore
  had only order 1 (7 % with 32 elements), and with the means the error is 0.04 %.
- A line in two materials is an error, with the numbers of the properties in the message.
- Pairs of events with the same amplitude: first the events that have it by themselves. The comparison is without the round-off, which otherwise could choose the pairs.
- The curve is the one of `FatigueDamageModel` of [FR-09](#fr-09). The limits of the codes and the curves are input. In fatigue only the events of the process are paired: a state without stress is an event (or a time of one) too.
- Validation: cylinder by hand, 1.6667, 1.0 and 1.4548, and with an axisymmetric model. The Code_Aster test `rccm01a` was not run.

<a id="en-08"></a>
### EN-08 · Piping checks with stress indices and moment relaxation

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | M | 3 | [EN-07](#en-07) | [DY-01](#dy-01), [EL-10](#el-10), [EL-01](#el-01) | none |

**Why.** Piping is checked with beam models and stress indices for elbows and tees. Elastic seismic moments can be
reduced where yielding relaxes them, which avoids needless supports.

**Origin.** ASME III NB-3650, RCC-M B3600, RCC-MRx RB 3650. Code_Aster: `POST_RCCM` and `POST_ROCHE` (R7.10.04,
U4.84.46); tests `sdll154a`, `sdll155a`, `sdll156a`.

**Kratos today.** Nothing found. Beam elements give the moments; elbow flexibility comes with [EL-10](#el-10), or as a
factor on the bending stiffness.

**Formulation**

```text
indices:    B1 p D/(2 t) + B2 (D / 2I) M <= k S_m,     S_n = C1 p D/(2 t) + C2 (D / 2I) M + thermal terms <= 3 S_m
elbow:      B2 = max( 1.30 / f^(2/3), 1 ),    f = t R_c / r_m^2,    r_m = (D - t)/2

Relaxation of moments caused by imposed displacement (and the dynamic part of seismic inertia):
s_ref^2 = ( 0.79 B2 M_b / Z )^2 + ( 0.87 M_t / Z )^2             M_b: resultant bending,  M_t: torsion
local ratio     t = ( s_ref / E ) / e_p(s_ref),       e_p = K (s/E)^(1/n)
line ratio      T = integral s_ref^2 A ds / integral ( s_ref^2 A / t ) ds            between two fixed points
spring factor   r = max( T/t - 1, 0 ),   take the largest on the line
true stress s   where the tensile curve meets the line of slope -E/r through ( e(s_P) + s_ref/E,  s_P + s_ref )
reduction       g = ( s - s_P ) / s_ref,    M_reduced = g M                     s_P: stress from pressure
```

With `r = 0` the strain is imposed and the reduction is largest. With `r` infinite the load is a force and `g = 1`.

**Design.** `PipingCheck` tool in SMA. Input: line geometry with bends, tees and reducers, material curves, and
moments by load category from beam results. It uses the event pairing of EN-07. Tables of indices for tees and
reducers are user input; the elbow formula above is included.

**Steps**

1. Index equations. *Check:* straight pipe and elbow by hand.
2. Moment ranges per event, with sign-free seismic ranges. *Check:* signs that give the largest range are found.
3. Spring factor. *Check:* uniform bending on a straight line gives `T = t` and `r = 0`; one highly loaded section
   gives a large `r` there.
4. Reduction. *Check:* `g <= 1`; `g = 1` in the elastic range; two limits of `r`.
5. Verify the method. *Check:* against nonlinear pipe runs with [EL-01](#el-01) sections; the reduced elastic result
   must stay on the safe side.

**Validation.** Elbow of diameter 219.1 mm, wall 8.18 mm, bend radius 305 mm: `f` = 0.2243, `B2` = 3.521.

**Risks.** The reduction rules are code-specific and changed in recent editions. State the edition, and keep the
reduction off by default.

<a id="left-out"></a>
## 8. Considered and left out

**Already in Kratos.** Found during the survey, so not proposed again:

- Linear constraints by Lagrange and augmented Lagrange multipliers, rigid links and averaged links (RBE2, RBE3).
- Recovered-stress error estimation with MMG adaptation.
- Mixed strain-displacement solids and volumetric-strain elements with subscale stabilisation. These correspond to the
  stabilised mixed-strain elements that code_aster added recently.
- Dual mortar contact with augmented Lagrangian, penalty and constraint forms, self-contact, adaptive penalty.
- Reduced models by projection with empirical cubature.
- In Geo: excavation, K0 procedure, strength reduction, seepage, retention laws.
- Four-node thick shell with assumed shear (`mitc_thick_shell_element_3D4N.hpp`).
- In Dam: heat of hydration, joint grouting temperature, added mass.
- Staged analysis, initial state input, follower-load stiffness, output at integration points.

**Not proposed, with the reason**

| Feature | Reason |
|---|---|
| Fluid-elastic coupling correlations for tube bundles | Based on proprietary or narrow test data |
| Boundary element code for layered soil | Large separate project; tables can be read ([DY-15](#dy-15)) |
| CJS, LETK, LKR, Laigle and NLH_CSRM rock laws | Few users outside their authors' organisations; reachable through [FND-11](#fnd-11) |
| Law for irradiated pressure-vessel steel (`VISC_ISOT_PLAS`, R5.03.38) | Fitted to one steel grade; reachable through [FND-11](#fnd-11) |
| Moment-rotation law for bolted angles (`ASSE_CORN`) | One product type; a tabulated spring of [EL-07](#el-07) does the same |
| Solids with one integration point and a second-gradient-type stabilisation | [EL-03](#el-03) and [EL-04](#el-04) cover the same need |
| Older two-phase scheme with finite volumes (R7.01.34) | Better served by the choice of unknowns in [TH-03](#th-03) |
| Closed-form crack formulas of RSE-M | Code-specific tables; compute `J` directly with [FR-01](#fr-01) and [FR-13](#fr-13) |
| Parabola-rectangle concrete law in plane stress (`BETON_REGLE_PR`) | Design sections use the fibre laws of [CL-04](#cl-04) |
| Cable over a pulley (R3.08.05) | `applications/CableNetApplication/custom_elements/sliding_cable_element_3D.hpp` covers it |
| Own mesh generator or crack-block meshes | External tools and MMG are better |
| Translating the Code_Aster command language | No benefit for Kratos users |
| Older eigenvalue and nonlinear solver variants | Kratos already has equal or better ones |

---

<a id="done"></a>
## 9. Definition of done

An item is `DONE` when all of the following hold. The project rules are in `AGENTS.md` and `agents/instructions/`.

1. **Search repeated.** The feature is still missing, and the reusable parts listed are still there.
2. **Reproducer first** for defects: a test that fails before the change and passes after it.
3. **Tests.** C++ tests in `tests/cpp_tests/` with `KRATOS_TEST_CASE_IN_SUITE` and `KRATOS_EXPECT_*`; Python tests
   with `KratosUnittest`, listed in the application suite (`small` for seconds, `nightly` for structural cases,
   `validation` for long ones).
4. **Laws** pass the robustness suite of [FND-07](#fnd-07), including `Check` for missing parameters, `Clone`, and
   serialisation.
5. **Elements and conditions** pass a patch test, a rigid-motion test, a tangent test by differences and a restart
   test.
6. **Validation** cases of the item reproduce the quoted values within the stated tolerance, and the result is written
   in the pull request.
7. **Parallel.** Loops use `block_for_each`; results do not depend on the number of threads. State whether MPI works
   or raises a clear error.
8. **Compatibility.** Existing input files run. Changed results are listed with their reasons. Renamed keys keep a
   warning alias for one release.
9. **Documentation.** Application README or docs page with the formulation, a parameter table with units, a JSON
   example and the references.
10. **Sources.** The header names the publications used. No GPL source was opened for the implementation ([section
    2](#licensing)).
11. **This file** is updated: status, and anything learned that changes later items.

Work on a branch named `subject/short-description`. Keep each pull request to one item or one numbered group of steps.

---

<a id="references"></a>
## 10. References

*Checked* means that a web search for this document returned a matching record; the papers themselves were not read in
full, so formulas must be confirmed against the source before coding. *Unconfirmed* means that the entry was written
from memory. Confirm title, year and pages before citing it in code or documentation.

Abbreviations: CMAME = Computer Methods in Applied Mechanics and Engineering; IJNME = International Journal for
Numerical Methods in Engineering; JMPS = Journal of the Mechanics and Physics of Solids.

| Key | Reference | State |
|---|---|---|
| <a id="ref-abbasdrouethild2018"></a>Abbas & Drouet & Hild 2018 | M. Abbas, G. Drouet, P. Hild. The local average contact (LAC) method. CMAME, 2018. HAL hal-02483997. Journal volume and pages not confirmed. | checked |
| <a id="ref-abbasernpignet2019"></a>Abbas & Ern & Pignet 2019 | M. Abbas, A. Ern, N. Pignet. A hybrid high-order method for incremental associative plasticity with small deformations / finite deformations. IJNME 120(3), 2019. arXiv 1901.04480. Check which of the two papers is meant. | checked |
| <a id="ref-abbosloan1995"></a>Abbo & Sloan 1995 | A. J. Abbo, S. W. Sloan. A smooth hyperbolic approximation to the Mohr-Coulomb yield criterion. Computers & Structures 54(3), 427-441, 1995. doi 10.1016/0045-7949(94)00339-5 | checked |
| <a id="ref-abedmeraimcombescure2009"></a>Abed-Meraim & Combescure 2009 | F. Abed-Meraim, A. Combescure. An improved assumed strain solid-shell element formulation with physical stabilization. IJNME 80, 1640-1686, 2009. | checked |
| <a id="ref-allemangbrown1982"></a>Allemang & Brown 1982 | R. J. Allemang, D. L. Brown. A correlation coefficient for modal vector analysis. Proc. 1st International Modal Analysis Conference, 1982. | unconfirmed |
| <a id="ref-alonso1990"></a>Alonso 1990 | E. E. Alonso, A. Gens, A. Josa. A constitutive model for partially saturated soils. Géotechnique 40(3), 405-430, 1990. | checked |
| <a id="ref-amestoy2015"></a>Amestoy 2015 | P. Amestoy et al. Improving multifrontal methods by means of block low-rank representations. SIAM J. Sci. Comput. 37(3), 2015. | unconfirmed |
| <a id="ref-andrieuxvare2002"></a>Andrieux & Vare 2002 | S. Andrieux, C. Varé. A 3D cracked beam model with unilateral contact. Application to rotors. Eur. J. Mech. A/Solids 21, 2002. doi 10.1016/S0997-7538(02)01225-1 | checked |
| <a id="ref-baker2015"></a>Baker 2015 | J. W. Baker. Efficient analytical fragility function fitting using dynamic structural analysis. Earthquake Spectra 31(1), 579-599, 2015. | checked |
| <a id="ref-bandis1983"></a>Bandis 1983 | S. C. Bandis, A. C. Lumsden, N. R. Barton. Fundamentals of rock joint deformation. Int. J. Rock Mech. Min. Sci. 20(6), 249-268, 1983. | unconfirmed |
| <a id="ref-bank1985"></a>Bank 1985 | R. E. Bank, W. M. Coughran, W. Fichtner, E. H. Grosse, D. J. Rose, R. K. Smith. Transient simulation of silicon devices and circuits. IEEE Trans. Electron Devices 32, 1985. | unconfirmed |
| <a id="ref-barsoum1976"></a>Barsoum 1976 | R. S. Barsoum. On the use of isoparametric finite elements in linear fracture mechanics. IJNME 10(1), 25-37, 1976. doi 10.1002/nme.1620100103 | checked |
| <a id="ref-basuchopra2004"></a>Basu & Chopra 2004 | U. Basu, A. K. Chopra. Perfectly matched layers for transient elastodynamics of unbounded domains. IJNME 59(8), 1039-1074, 2004. doi 10.1002/nme.896. An erratum exists: IJNME 61(1), 156-157. | checked |
| <a id="ref-bathe2005"></a>Bathe 2005 | K.-J. Bathe, M. M. I. Baig. On a composite implicit time integration procedure for nonlinear dynamics. Computers & Structures 83, 2513-2524, 2005. | unconfirmed |
| <a id="ref-bazantbaweja2000"></a>Bazant & Baweja 2000 | Z. P. Bazant, S. Baweja. Creep and shrinkage prediction model for analysis and design of concrete structures: Model B3. ACI SP-194, 2000. For B4 see the RILEM TC-242-MDC recommendation, 2015. | unconfirmed |
| <a id="ref-beckerrannacher2001"></a>Becker & Rannacher 2001 | R. Becker, R. Rannacher. An optimal control approach to a posteriori error estimation in finite element methods. Acta Numerica 10, 1-102, 2001. | unconfirmed |
| <a id="ref-benboudjema2005"></a>Benboudjema 2005 | F. Benboudjema, F. Meftah, J.-M. Torrenti. Interaction between drying, shrinkage, creep and cracking phenomena in concrete. Engineering Structures 27, 239-250, 2005. | unconfirmed |
| <a id="ref-bendhiarateau2005"></a>Ben Dhia & Rateau 2005 | H. Ben Dhia, G. Rateau. The Arlequin method as a flexible engineering design tool. IJNME 62, 1442-1462, 2005. | unconfirmed |
| <a id="ref-benz2007"></a>Benz 2007 | T. Benz. Small-strain stiffness of soils and its numerical consequences. PhD thesis, University of Stuttgart, 2007. | unconfirmed |
| <a id="ref-beremin1983"></a>Beremin 1983 | F. M. Beremin. A local criterion for cleavage fracture of a nuclear pressure vessel steel. Metall. Trans. A 14, 2277-2287, 1983. | checked |
| <a id="ref-berveillerzaoui1979"></a>Berveiller & Zaoui 1979 | M. Berveiller, A. Zaoui. An extension of the self-consistent scheme to plastically-flowing polycrystals. JMPS 26, 325-344, 1979. | checked |
| <a id="ref-bielak2003"></a>Bielak 2003 | J. Bielak, K. Loukakis, Y. Hisada, C. Yoshimura. Domain reduction method for three-dimensional earthquake modeling in localized regions, Part I: Theory. Bull. Seism. Soc. Am. 93, 2003. Pages 817-824 not confirmed. | checked |
| <a id="ref-bishop1955"></a>Bishop 1955 | A. W. Bishop. The use of the slip circle in the stability analysis of slopes. Géotechnique 5, 7-17, 1955. | unconfirmed |
| <a id="ref-bookersavvidou1985"></a>Booker & Savvidou 1985 | J. R. Booker, C. Savvidou. Consolidation around a point heat source. Int. J. Numer. Anal. Methods Geomech. 9, 173-184, 1985. | unconfirmed |
| <a id="ref-boore2003"></a>Boore 2003 | D. M. Boore. Simulation of ground motion using the stochastic method. Pure and Applied Geophysics 160, 635-676, 2003. | unconfirmed |
| <a id="ref-bordet2005"></a>Bordet 2005 | S. R. Bordet, A. D. Karstensen, D. M. Knowles, C. S. Wiesner. A new statistical local criterion for cleavage fracture in steel. Eng. Fract. Mech. 72, 435-474, 2005. | unconfirmed |
| <a id="ref-borjalee1990"></a>Borja & Lee 1990 | R. I. Borja, S. R. Lee. Cam-Clay plasticity, Part I: Implicit integration of elasto-plastic constitutive relations. CMAME 78, 49-72, 1990. | unconfirmed |
| <a id="ref-boulangerziotopoulou2015"></a>Boulanger & Ziotopoulou 2015 | R. W. Boulanger, K. Ziotopoulou. PM4Sand: a sand plasticity model for earthquake engineering applications. Report UCD/CGM-15/01, UC Davis, 2015. Look for later versions. | checked |
| <a id="ref-bourdinfrancfortmarigo2000"></a>Bourdin & Francfort & Marigo 2000 | B. Bourdin, G. A. Francfort, J.-J. Marigo. Numerical experiments in revisited brittle fracture. JMPS 48(4), 797-826, 2000. doi 10.1016/S0022-5096(99)00028-9 | checked |
| <a id="ref-bourgeat2009"></a>Bourgeat 2009 | A. Bourgeat, M. Jurak, F. Smaï. Two-phase, partially miscible flow and transport modeling in porous media. Computational Geosciences 13, 29-42, 2009. | unconfirmed |
| <a id="ref-byrne1991"></a>Byrne 1991 | P. M. Byrne. A cyclic shear-volume coupling and pore pressure model for sand. 2nd Int. Conf. Recent Advances in Geotechnical Earthquake Engineering and Soil Dynamics, St. Louis, 1991. | checked |
| <a id="ref-caikeyes2002"></a>Cai & Keyes 2002 | X.-C. Cai, D. E. Keyes. Nonlinearly preconditioned inexact Newton algorithms. SIAM J. Sci. Comput. 24(1), 183-200, 2002. | unconfirmed |
| <a id="ref-caillerie1984"></a>Caillerie 1984 | D. Caillerie. Thin elastic and periodic plates. Math. Meth. Appl. Sci. 6(1), 159-191, 1984. doi 10.1002/mma.1670060112 | checked |
| <a id="ref-camanho2003"></a>Camanho 2003 | P. P. Camanho, C. G. Dávila, M. F. de Moura. Numerical simulation of mixed-mode progressive delamination in composite materials. J. Composite Materials 37, 1415-1438, 2003. | unconfirmed |
| <a id="ref-capramaury1978"></a>Capra & Maury 1978 | A. Capra, J.-F. Maury. Calcul automatique du ferraillage optimal des plaques et coques en béton armé. Annales de l'ITBTP 367, December 1978. | checked |
| <a id="ref-chaboche2008"></a>Chaboche 2008 | J.-L. Chaboche. A review of some plasticity and viscoplasticity constitutive theories. Int. J. Plasticity 24, 1642-1693, 2008. doi 10.1016/j.ijplas.2008.03.009 | checked |
| <a id="ref-chambon2001"></a>Chambon 2001 | R. Chambon, D. Caillerie, T. Matsuchima. Plastic continuum with microstructure, local second gradient theories for geomaterials. Int. J. Solids Struct. 38, 2001. | unconfirmed |
| <a id="ref-chouly2015"></a>Chouly 2015 | F. Chouly, P. Hild, Y. Renard. Symmetric and non-symmetric variants of Nitsche's method for contact problems in elasticity: theory and numerical experiments. Math. Comp. 84(293), 1089-1112, 2015. doi 10.1090/S0025-5718-2014-02913-X | checked |
| <a id="ref-chunghulbert1993"></a>Chung & Hulbert 1993 | J. Chung, G. M. Hulbert. A time integration algorithm for structural dynamics with improved numerical dissipation: the generalized-alpha method. J. Appl. Mech. 60, 371-375, 1993. | unconfirmed |
| <a id="ref-clausen2008"></a>Clausen 2008 | J. Clausen, L. Damkilde. An exact implementation of the Hoek-Brown criterion for elasto-plastic finite element calculations. Int. J. Rock Mech. Min. Sci. 45(6), 831-847, 2008. doi 10.1016/j.ijrmms.2007.10.004 | checked |
| <a id="ref-cochelinvergez2009"></a>Cochelin & Vergez 2009 | B. Cochelin, C. Vergez. A high order purely frequency-based harmonic balance formulation for continuation of periodic solutions. J. Sound Vib. 324, 243-262, 2009. arXiv 0808.3839 | checked |
| <a id="ref-combescure2013"></a>Combescure 2013 | C. Combescure, H. Dumontet, F. Voldoire. Homogenised constitutive model coupling damage and debonding for reinforced concrete structures under cyclic solicitations. Int. J. Solids Struct. 50, 3861-3874, 2013. | unconfirmed |
| <a id="ref-coussy2004"></a>Coussy 2004 | O. Coussy. Poromechanics. Wiley, 2004. | unconfirmed |
| <a id="ref-craigbampton1968"></a>Craig & Bampton 1968 | R. R. Craig, M. C. C. Bampton. Coupling of substructures for dynamic analyses. AIAA J. 6(7), 1313-1319, 1968. | checked |
| <a id="ref-crisfield1981"></a>Crisfield 1981 | M. A. Crisfield. A fast incremental/iterative solution procedure that handles snap-through. Computers & Structures 13, 55-62, 1981. | unconfirmed |
| <a id="ref-dafaliasmanzari2004"></a>Dafalias & Manzari 2004 | Y. F. Dafalias, M. T. Manzari. Simple plasticity sand model accounting for fabric change effects. J. Eng. Mech. 130(6), 622, 2004. doi 10.1061/(ASCE)0733-9399(2004)130:6(622) | checked |
| <a id="ref-dangvan1999"></a>Dang Van 1999 | K. Dang Van. Introduction to fatigue analysis in mechanical design by the multiscale approach. In: High-Cycle Metal Fatigue, CISM Courses 392, Springer, 1999. | unconfirmed |
| <a id="ref-deborst1991"></a>de Borst 1991 | R. de Borst. The zero-normal-stress condition in plane-stress and shell elastoplasticity. Commun. Appl. Numer. Methods 7, 29-33, 1991. | unconfirmed |
| <a id="ref-debuhansudret2000"></a>de Buhan & Sudret 2000 | P. de Buhan, B. Sudret. Micropolar multiphase model for materials reinforced by linear inclusions. Eur. J. Mech. A/Solids 19, 669-687, 2000. | checked |
| <a id="ref-deraemaeker2002"></a>Deraemaeker 2002 | A. Deraemaeker, P. Ladevèze, P. Leconte. Reduced bases for model updating in structural dynamics based on constitutive relation error. CMAME 191(21-22), 2427-2444, 2002. doi 10.1016/S0045-7825(01)00421-2 | checked |
| <a id="ref-derkiureghian1981"></a>Der Kiureghian 1981 | A. Der Kiureghian. A response spectrum method for random vibration analysis of MDF systems. Earthquake Eng. Struct. Dyn. 9, 419-435, 1981. doi 10.1002/eqe.4290090503 | checked |
| <a id="ref-destuynder1983"></a>Destuynder 1983 | P. Destuynder, M. Djaoua, S. Lescure. Quelques remarques sur la mécanique de la rupture élastique. J. de Mécanique Théorique et Appliquée 2, 113-135, 1983. | unconfirmed |
| <a id="ref-dia2020"></a>Dia 2020 | M. Dia, N. Hamila, M. Abbas, A. Gravouil. A nine nodes solid-shell finite element with enhanced pinching stress. Computational Mechanics, 2020. doi 10.1007/s00466-020-01825-1 | checked |
| <a id="ref-dipietroern2015"></a>Di Pietro & Ern 2015 | D. A. Di Pietro, A. Ern. A hybrid high-order locking-free method for linear elasticity on general meshes. CMAME 283, 1-21, 2015. | unconfirmed |
| <a id="ref-dirlik1985"></a>Dirlik 1985 | T. Dirlik. Application of computers in fatigue analysis. PhD thesis, University of Warwick, 1985. | unconfirmed |
| <a id="ref-dolean2016"></a>Dolean 2016 | V. Dolean, M. J. Gander, W. Kheriji, F. Kwok, R. Masson. Nonlinear preconditioning: how to use a nonlinear Schwarz method to precondition Newton's method. SIAM J. Sci. Comput. 38(6), A3357-A3380, 2016. doi 10.1137/15M102887X | checked |
| <a id="ref-drouethild2017"></a>Drouet & Hild 2017 | G. Drouet, P. Hild. An accurate local average contact method for nonmatching meshes. Numerische Mathematik, 2017. | checked |
| <a id="ref-eisenstat1996"></a>Eisenstat 1996 | S. C. Eisenstat, H. F. Walker. Choosing the forcing terms in an inexact Newton method. SIAM J. Sci. Comput. 17(1), 16-32, 1996. doi 10.1137/0917003 | checked |
| <a id="ref-erdogansih1963"></a>Erdogan & Sih 1963 | F. Erdogan, G. C. Sih. On the crack extension in plates under plane loading and transverse shear. J. Basic Eng. 85, 519-525, 1963. | unconfirmed |
| <a id="ref-fatemisocie1988"></a>Fatemi & Socie 1988 | A. Fatemi, D. F. Socie. A critical plane approach to multiaxial fatigue damage including out-of-phase loading. Fatigue Fract. Eng. Mater. Struct. 11(3), 149-165, 1988. | checked |
| <a id="ref-feng1995"></a>Feng 1995 | Y. T. Feng, D. Peric, D. R. J. Owen. Determination of travel directions in path-following methods. Mathematical and Computer Modelling 21, 43-59, 1995. | unconfirmed |
| <a id="ref-fernandes2008"></a>Fernandes 2008 | R. Fernandes, C. Chavant, R. Chambon. A simplified second gradient model for dilatant materials: theory and numerical implementation. Int. J. Solids Struct. 45(20), 5289-5307, 2008. doi 10.1016/j.ijsolstr.2008.05.032 | checked |
| <a id="ref-filippou1983"></a>Filippou 1983 | F. C. Filippou, E. P. Popov, V. V. Bertero. Effects of bond deterioration on hysteretic behavior of reinforced concrete joints. Report UCB/EERC-83/19, Berkeley, 1983. | checked |
| <a id="ref-friaa1979"></a>Friaa 1979 | A. Friaâ. La loi de Norton-Hoff généralisée en plasticité et viscoplasticité. Doctoral thesis, Université Paris VI, 1979. | unconfirmed |
| <a id="ref-gasparinivanmarcke1976"></a>Gasparini & Vanmarcke 1976 | D. A. Gasparini, E. H. Vanmarcke. Simulated earthquake motions compatible with prescribed response spectra. MIT report R76-4, 1976. | unconfirmed |
| <a id="ref-grange2009"></a>Grange 2009 | S. Grange, P. Kotronis, J. Mazars. A macro-element to simulate 3D soil-structure interaction considering plasticity and uplift. Int. J. Solids Struct. 46, 3651, 2009. | unconfirmed |
| <a id="ref-granger1995"></a>Granger 1995 | L. Granger. Comportement différé du béton dans les enceintes de centrales nucléaires. Doctoral thesis, ENPC, 1995. | unconfirmed |
| <a id="ref-grassljirasek2006"></a>Grassl & Jirasek 2006 | P. Grassl, M. Jirásek. Damage-plastic model for concrete failure. Int. J. Solids Struct. 43, 7166-7196, 2006. | checked |
| <a id="ref-gravouilmoes2002"></a>Gravouil & Moes 2002 | A. Gravouil, N. Moës, T. Belytschko. Non-planar 3D crack growth by the extended finite element and level sets, Parts I and II. IJNME 53, 2549-2568 and 2569-2586, 2002. | checked |
| <a id="ref-griffithslane1999"></a>Griffiths & Lane 1999 | D. V. Griffiths, P. A. Lane. Slope stability analysis by finite elements. Géotechnique 49(3), 387-403, 1999. doi 10.1680/geot.1999.49.3.387 | checked |
| <a id="ref-gupta1990"></a>Gupta 1990 | A. K. Gupta. Response Spectrum Method in Seismic Analysis and Design of Structures. Blackwell, 1990. | unconfirmed |
| <a id="ref-gurson1977"></a>Gurson 1977 | A. L. Gurson. Continuum theory of ductile rupture by void nucleation and growth, Part I. J. Eng. Mater. Technol. 99, 2-15, 1977. | unconfirmed |
| <a id="ref-gutierrez2004"></a>Gutierrez 2004 | M. A. Gutiérrez. Energy release control for numerical simulations of failure in quasi-brittle solids. Commun. Numer. Methods Eng. 20, 19-29, 2004. | unconfirmed |
| <a id="ref-harounhousner1981"></a>Haroun & Housner 1981 | M. A. Haroun, G. W. Housner. Seismic design of liquid storage tanks. J. Technical Councils ASCE 107(1), 191-207, 1981. Sources differ on the pages. | checked |
| <a id="ref-hayhurst1972"></a>Hayhurst 1972 | D. R. Hayhurst. Creep rupture under multi-axial states of stress. JMPS 20, 381-390, 1972. | unconfirmed |
| <a id="ref-hill1978"></a>Hill 1978 | R. Hill. Aspects of invariance in solid mechanics. Advances in Applied Mechanics 18, 1-75, 1978. doi 10.1016/S0065-2156(08)70264-3 | checked |
| <a id="ref-hillerborg1976"></a>Hillerborg 1976 | A. Hillerborg, M. Modéer, P.-E. Petersson. Analysis of crack formation and crack growth in concrete by means of fracture mechanics and finite elements. Cement and Concrete Research 6(6), 773-782, 1976. doi 10.1016/0008-8846(76)90007-7 | checked |
| <a id="ref-hoek2002"></a>Hoek 2002 | E. Hoek, C. Carranza-Torres, B. Corkum. Hoek-Brown failure criterion, 2002 edition. Proc. NARMS-TAC Conference, Toronto, 1, 267-273, 2002. | checked |
| <a id="ref-hujeux1985"></a>Hujeux 1985 | J.-C. Hujeux. Une loi de comportement pour le chargement cyclique des sols. In: Génie Parasismique, Presses ENPC, 1985. See also Aubry, Hujeux, Lassoudière, Meimon, 1982. | unconfirmed |
| <a id="ref-igusaderkiureghian1985"></a>Igusa & Der Kiureghian 1985 | T. Igusa, A. Der Kiureghian. Generation of floor response spectra including oscillator-structure interaction. Earthquake Eng. Struct. Dyn. 13(5), 661-676, 1985. doi 10.1002/eqe.4290130508 | checked |
| <a id="ref-iwan1967"></a>Iwan 1967 | W. D. Iwan. On a class of models for the yielding behavior of continuous and composite systems. J. Appl. Mech. 34, 612-617, 1967. | unconfirmed |
| <a id="ref-kichenin1996"></a>Kichenin 1996 | J. Kichenin, K. Dang Van, K. Boytard. Finite-element simulation of a new two-dissipative mechanisms model for bulk medium-density polyethylene. J. Mater. Sci. 31, 1653-1661, 1996. doi 10.1007/BF00357878 | checked |
| <a id="ref-koistinenmarburger1959"></a>Koistinen & Marburger 1959 | D. P. Koistinen, R. E. Marburger. A general equation prescribing the extent of the austenite-martensite transformation in pure iron-carbon alloys and plain carbon steels. Acta Metallurgica 7, 59-60, 1959. | unconfirmed |
| <a id="ref-kowalewski1994"></a>Kowalewski 1994 | Z. L. Kowalewski, D. R. Hayhurst, B. F. Dyson. Mechanisms-based creep constitutive equations for an aluminium alloy. J. Strain Analysis 29, 309-316, 1994. | unconfirmed |
| <a id="ref-krenk2006"></a>Krenk 2006 | S. Krenk. Energy conservation in Newmark based time integration algorithms. CMAME, 2006. doi 10.1016/j.cma.2005.12.001 | checked |
| <a id="ref-larive1998"></a>Larive 1998 | C. Larive. Apports combinés de l'expérimentation et de la modélisation à la compréhension de l'alcali-réaction et de ses effets mécaniques. Report OA 28, LCPC, 1998. | unconfirmed |
| <a id="ref-lebeesab2012"></a>Lebee & Sab 2012 | A. Lebée, K. Sab. Homogenization of thick periodic plates: application of the Bending-Gradient plate theory to a folded core sandwich panel. Int. J. Solids Struct. 49(19-20), 2778-2792, 2012. | checked |
| <a id="ref-leblond1989"></a>Leblond 1989 | J.-B. Leblond, J. Devaux, J.-C. Devaux. Mathematical modelling of transformation plasticity in steels, I: case of ideal-plastic phases. Int. J. Plasticity 5, 1989. Pages not confirmed. | checked |
| <a id="ref-leblonddevaux1984"></a>Leblond & Devaux 1984 | J.-B. Leblond, J. Devaux. A new kinetic model for anisothermal metallurgical transformations in steels including effect of austenite grain size. Acta Metallurgica 32, 137-146, 1984. | checked |
| <a id="ref-leefenves1998"></a>Lee & Fenves 1998 | J. Lee, G. L. Fenves. Plastic-damage model for cyclic loading of concrete structures. J. Eng. Mech. 124, 892-900, 1998. | checked |
| <a id="ref-lei2000"></a>Lei 2000 | Y. Lei, N. P. O'Dowd, G. A. Webster. Fracture mechanics analysis of a crack in a residual stress field. Int. J. Fracture 106(3), 195-216, 2000. doi 10.1023/A:1026574400858 | checked |
| <a id="ref-lemaitrechaboche1990"></a>Lemaitre & Chaboche 1990 | J. Lemaitre, J.-L. Chaboche. Mechanics of Solid Materials. Cambridge University Press, 1990. | unconfirmed |
| <a id="ref-lorentz2008"></a>Lorentz 2008 | E. Lorentz. A mixed interface finite element for cohesive zone models. CMAME 198, 302-317, 2008. doi 10.1016/j.cma.2008.08.006 | checked |
| <a id="ref-lorentz2017"></a>Lorentz 2017 | E. Lorentz. A nonlocal damage model for plain concrete consistent with cohesive fracture. Int. J. Fracture 207, 123-159, 2017. doi 10.1007/s10704-017-0225-z | checked |
| <a id="ref-lorentzbadel2004"></a>Lorentz & Badel 2004 | E. Lorentz, P. Badel. A new path-following constraint for strain-softening finite element simulations. IJNME, 2004. doi 10.1002/nme.971 | checked |
| <a id="ref-lorentzgodard2011"></a>Lorentz & Godard 2011 | E. Lorentz, V. Godard. Gradient damage models: toward full-scale computations. CMAME 200, 1927-1944, 2011. doi 10.1016/j.cma.2010.06.025 | checked |
| <a id="ref-loukidis2003"></a>Loukidis 2003 | D. Loukidis, P. Bandini, R. Salgado. Stability of seismically loaded slopes using limit analysis. Géotechnique 53(5), 463-479, 2003. doi 10.1680/geot.53.5.463.37509 | checked |
| <a id="ref-lubich1988"></a>Lubich 1988 | C. Lubich. Convolution quadrature and discretized operational calculus, I. Numer. Math. 52, 129-145, 1988. doi 10.1007/BF01398686 | checked |
| <a id="ref-lubliner1989"></a>Lubliner 1989 | J. Lubliner, J. Oliver, S. Oller, E. Oñate. A plastic-damage model for concrete. Int. J. Solids Struct. 25, 299-326, 1989. Authors and year seen in a search result; volume and pages from memory. | checked |
| <a id="ref-lucowong1986"></a>Luco & Wong 1986 | J. E. Luco, H. L. Wong. Response of a rigid foundation to a spatially random ground motion. Earthquake Eng. Struct. Dyn. 14, 891-908, 1986. | unconfirmed |
| <a id="ref-lysmer1969"></a>Lysmer 1969 | J. Lysmer, R. L. Kuhlemeyer. Finite dynamic model for infinite media. J. Eng. Mech. Div. ASCE 95(4), 859-877, 1969. doi 10.1061/JMCEA3.0001144 | checked |
| <a id="ref-mazars1986"></a>Mazars 1986 | J. Mazars. A description of micro- and macroscale damage of concrete structures. Eng. Fract. Mech. 25, 729-737, 1986. | unconfirmed |
| <a id="ref-mazars2015"></a>Mazars 2015 | J. Mazars, F. Hamon, S. Grange. A new 3D damage model for concrete under monotonic, cyclic and dynamic loadings. Materials and Structures 48, 3779-3793, 2015. doi 10.1617/s11527-014-0439-8 | checked |
| <a id="ref-menegottopinto1973"></a>Menegotto & Pinto 1973 | M. Menegotto, P. E. Pinto. Method of analysis for cyclically loaded R.C. plane frames including changes in geometry and non-elastic behaviour of elements under combined normal force and bending. IABSE Symposium, Lisbon, 1973. | unconfirmed |
| <a id="ref-meric1991"></a>Meric 1991 | L. Méric, P. Poubanne, G. Cailletaud. Single crystal modeling for structural calculations, Part 1. J. Eng. Mater. Technol. 113, 162-170, 1991. | unconfirmed |
| <a id="ref-miehe2002"></a>Miehe 2002 | C. Miehe, N. Apel, M. Lambrecht. Anisotropic additive plasticity in the logarithmic strain space. CMAME 191, 5383-5425, 2002. doi 10.1016/S0045-7825(02)00438-3 | checked |
| <a id="ref-miehehofacker2010"></a>Miehe & Hofacker 2010 | C. Miehe, M. Hofacker, F. Welschinger. A phase field model for rate-independent crack propagation. CMAME 199(45-48), 2765-2778, 2010. doi 10.1016/j.cma.2010.04.011 | checked |
| <a id="ref-moesdolbowbelytschko1999"></a>Moes & Dolbow & Belytschko 1999 | N. Moës, J. Dolbow, T. Belytschko. A finite element method for crack growth without remeshing. IJNME 46, 131-150, 1999. | checked |
| <a id="ref-morandohayon1995"></a>Morand & Ohayon 1995 | H. J.-P. Morand, R. Ohayon. Fluid Structure Interaction. Wiley, 1995. | unconfirmed |
| <a id="ref-morgensternprice1965"></a>Morgenstern & Price 1965 | N. R. Morgenstern, V. E. Price. The analysis of the stability of general slip surfaces. Géotechnique 15, 79-93, 1965. Pages not confirmed. | checked |
| <a id="ref-multon2006"></a>Multon 2006 | S. Multon, F. Toutlemonde. Effect of applied stresses on alkali-silica reaction-induced expansions. Cement and Concrete Research 36, 912-920, 2006. | unconfirmed |
| <a id="ref-newmark1965"></a>Newmark 1965 | N. M. Newmark. Effects of earthquakes on dams and embankments. Géotechnique 15(2), 139-160, 1965. | checked |
| <a id="ref-nietoferro2013"></a>Nieto Ferro 2013 | A. Nieto Ferro. Nonlinear dynamic soil-structure interaction in earthquake engineering. PhD thesis, École Centrale Paris, 2013. HAL tel-00944139 | checked |
| <a id="ref-nigamjennings1969"></a>Nigam & Jennings 1969 | N. C. Nigam, P. C. Jennings. Calculation of response spectra from strong-motion earthquake records. Bull. Seism. Soc. Am. 59, 909-922, 1969. | unconfirmed |
| <a id="ref-novamontrasio1991"></a>Nova & Montrasio 1991 | R. Nova, L. Montrasio. Settlements of shallow foundations on sand. Géotechnique 41, 243-256, 1991. | checked |
| <a id="ref-oliver2008"></a>Oliver 2008 | J. Oliver, A. E. Huespe, J. C. Cante. An implicit/explicit integration scheme to increase computability of non-linear material and contact/friction problems. CMAME 197, 1865-1889, 2008. doi 10.1016/j.cma.2007.11.027 | checked |
| <a id="ref-panet1995"></a>Panet 1995 | M. Panet. Le calcul des tunnels par la méthode convergence-confinement. Presses ENPC, 1995. | unconfirmed |
| <a id="ref-park2009"></a>Park 2009 | K. Park, G. H. Paulino, J. R. Roesler. A unified potential-based cohesive model of mixed-mode fracture. JMPS 57(6), 891-908, 2009. | checked |
| <a id="ref-peerlings1996"></a>Peerlings 1996 | R. H. J. Peerlings, R. de Borst, W. A. M. Brekelmans, J. H. P. de Vree. Gradient enhanced damage for quasi-brittle materials. IJNME 39(19), 3391-3403, 1996. | checked |
| <a id="ref-ricetracey1969"></a>Rice & Tracey 1969 | J. R. Rice, D. M. Tracey. On the ductile enlargement of voids in triaxial stress fields. JMPS 17, 201-217, 1969. | unconfirmed |
| <a id="ref-roscoeburland1968"></a>Roscoe & Burland 1968 | K. H. Roscoe, J. B. Burland. On the generalised stress-strain behaviour of wet clay. In: Engineering Plasticity, Cambridge University Press, 1968. | unconfirmed |
| <a id="ref-rousselier1987"></a>Rousselier 1987 | G. Rousselier. Ductile fracture models and their potential in local approach of fracture. Nuclear Eng. Design 105, 97-111, 1987. | checked |
| <a id="ref-salariknupp2000"></a>Salari & Knupp 2000 | K. Salari, P. Knupp. Code verification by the method of manufactured solutions. Report SAND2000-1444, Sandia National Laboratories, 2000. | checked |
| <a id="ref-saoumaperotti2006"></a>Saouma & Perotti 2006 | V. Saouma, L. Perotti. Constitutive model for alkali-aggregate reactions. ACI Materials J. 103, 194-202, 2006. | unconfirmed |
| <a id="ref-schnabel1972"></a>Schnabel 1972 | P. B. Schnabel, J. Lysmer, H. B. Seed. SHAKE: a computer program for earthquake response analysis of horizontally layered sites. Report EERC 72-12, Berkeley, 1972. | unconfirmed |
| <a id="ref-simo1987"></a>Simo 1987 | J. C. Simo. On a fully three-dimensional finite-strain viscoelastic damage model. CMAME 60, 153-173, 1987. | unconfirmed |
| <a id="ref-simohughes1998"></a>Simo & Hughes 1998 | J. C. Simo, T. J. R. Hughes. Computational Inelasticity. Springer, 1998. | unconfirmed |
| <a id="ref-simotaylorpister1985"></a>Simo & Taylor & Pister 1985 | J. C. Simo, R. L. Taylor, K. S. Pister. Variational and projection methods for the volume constraint in finite deformation elasto-plasticity. CMAME 51, 177-208, 1985. | checked |
| <a id="ref-soize2000"></a>Soize 2000 | C. Soize. A nonparametric model of random uncertainties for reduced matrix models in structural dynamics. Probabilistic Eng. Mech. 15, 277-294, 2000. HAL hal-00686293 | checked |
| <a id="ref-spacone1996"></a>Spacone 1996 | E. Spacone, F. C. Filippou, F. F. Taucer. Fibre beam-column model for non-linear analysis of R/C frames, Parts I and II. Earthquake Eng. Struct. Dyn. 25, 711-725 and 727-742, 1996. | checked |
| <a id="ref-spencer1967"></a>Spencer 1967 | E. Spencer. A method of analysis of the stability of embankments assuming parallel inter-slice forces. Géotechnique 17, 11-26, 1967. | unconfirmed |
| <a id="ref-taylor2000"></a>Taylor 2000 | R. L. Taylor. A mixed-enhanced formulation for tetrahedral finite elements. IJNME 47(1-3), 205-227, 2000. | checked |
| <a id="ref-tisseurmeerbergen2001"></a>Tisseur & Meerbergen 2001 | F. Tisseur, K. Meerbergen. The quadratic eigenvalue problem. SIAM Review 43, 235-286, 2001. | checked |
| <a id="ref-turon2006"></a>Turon 2006 | A. Turon, P. P. Camanho, J. Costa, C. G. Dávila. A damage model for the simulation of delamination in advanced composites under variable-mode loading. Mechanics of Materials 38(11), 1072-1089, 2006. doi 10.1016/j.mechmat.2005.10.003 | checked |
| <a id="ref-tvergaardneedleman1984"></a>Tvergaard & Needleman 1984 | V. Tvergaard, A. Needleman. Analysis of the cup-cone fracture in a round tensile bar. Acta Metallurgica 32, 157-169, 1984. | checked |
| <a id="ref-verhoosel2009"></a>Verhoosel 2009 | C. V. Verhoosel, J. J. C. Remmers, M. A. Gutiérrez. A dissipation-based arc-length method for robust simulation of brittle and ductile failure. IJNME 77, 1290-1321, 2009. | unconfirmed |
| <a id="ref-wilson1981"></a>Wilson 1981 | E. L. Wilson, A. Der Kiureghian, E. P. Bayo. A replacement for the SRSS method in seismic analysis. Earthquake Eng. Struct. Dyn. 9, 187-194, 1981. | checked |
| <a id="ref-wolf1988"></a>Wolf 1988 | J. P. Wolf. Soil-Structure-Interaction Analysis in Time Domain. Prentice-Hall, 1988. | unconfirmed |
| <a id="ref-wu2017"></a>Wu 2017 | J.-Y. Wu. A unified phase-field theory for the mechanics of damage and quasi-brittle failure. JMPS 103, 72-99, 2017. | checked |
| <a id="ref-yau1980"></a>Yau 1980 | J. F. Yau, S. S. Wang, H. T. Corten. A mixed-mode crack analysis of isotropic solids using conservation laws of elasticity. J. Appl. Mech. 47, 335-341, 1980. The title was found by search; the journal data are from memory. A paper by nearly the same authors on anisotropic solids is in Int. J. Fracture 16, 247-259, 1980. | unconfirmed |
| <a id="ref-yoshimura2003"></a>Yoshimura 2003 | C. Yoshimura, J. Bielak, Y. Hisada, A. Fernández. Domain reduction method for three-dimensional earthquake modeling in localized regions, Part II. Bull. Seism. Soc. Am. 93, 825-840, 2003. doi 10.1785/0120010251 | checked |
| <a id="ref-zentner2010"></a>Zentner 2010 | I. Zentner. Numerical computation of fragility curves for NPP equipment. Nuclear Eng. Design 240, 1614-1621, 2010. doi 10.1016/j.nucengdes.2010.02.030 | checked |
| <a id="ref-zhang2018"></a>Zhang 2018 | Y. Zhang, E. Lorentz, J. Besson. Ductile damage modelling with locking-free regularised GTN model. IJNME 113, 1871-1903, 2018. doi 10.1002/nme.5722 | checked |
| <a id="ref-zhu2005"></a>Zhu 2005 | D. Y. Zhu, C. F. Lee, Q. H. Qian, G. R. Chen. A concise algorithm for computing the factor of safety using the Morgenstern-Price method. Canadian Geotechnical J. 42, 272-278, 2005. | unconfirmed |
