# Roadmap: new mechanics features for Kratos

This document lists features worth adding to Kratos and specifies each one in enough detail to be implemented later,
one item at a time. The candidates come from a survey of Code_Aster, of its newer public releases, and of the open
literature. It covers constitutive laws, fracture and damage, dynamics and earthquake engineering, elements, contact,
thermo-hydro-mechanics and numerical methods.

It contains 86 items in five phases. [Phase 0](#phases) fixes defects found in Kratos during the survey and builds the
pieces that many later items share, so it comes first.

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
(version 13). The public release notes of code_aster 15.4, 16.5, 17.1, 17.2, 17.4 and 18.1, and the names in its
current behaviour catalogue, were used to see what was added, replaced or dropped since 2017.

**How "not in Kratos" was decided.** By searching all applications and the core for the feature's usual names and by
reading the lists of registered elements, conditions and laws. A feature that exists under an unusual name could have
been missed. Every item starts by repeating the search.

**What was not done.**

- Nothing was compiled or run. The defects in [section 4](#defects) were found by reading the source, so each one
  starts with a test that reproduces it. If the test passes, the defect report is wrong and the item is closed.
- Code_Aster was not run. Numbers quoted from its tests are reference values stored in the test files. Closed-form
  numbers were recomputed independently for this document.
- The formulations were written from general knowledge of the theory, not copied line by line from the papers. These
  were checked numerically for this document: the logarithmic-strain projection of FND-10, the consistent tangent of
  FND-08, the one-equation Chaboche update of CL-01, the Kelvin chain update of CL-07, the equivalent strains of the
  `mu` model in CL-05, the strengths in FR-05, the kink angle in FR-02, undrained heating in TH-02, and every number
  quoted as a closed form. **Check all other formulas against the cited source before coding.**
- The official Code_Aster documentation sites were not reachable, so theory manual numbers such as R7.02.01 come from
  the snapshot and are pointers only.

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

Smaller observations:

- The generalised Maxwell law returns the elastic matrix as its tangent, while the exact one is that matrix times a
  factor below one
  (`applications/ConstitutiveLawsApplication/custom_constitutive/small_strains/viscous/viscous_generalized_maxwell.cpp`).
  Results are right; convergence is slower. Handled in [CL-17](#cl-17).
- The registered name `SmallStrainKinematicPlasticitypePlaneStrainVonMisesVonMises` has a typing error
  (`applications/ConstitutiveLawsApplication/constitutive_laws_application.cpp:157`). Handled in [FND-04](#fnd-04).
- The Geo solver wrapper accepts `"twophase"` but builds the ordinary U-Pw solver
  (`applications/GeoMechanicsApplication/python_scripts/geomechanics_solvers_wrapper.py:17`). See [TH-03](#th-03).
- `applications/ConvectionDiffusionApplication/custom_elements/conv_diff_change_of_phase_2d.h` exists but no
  registration was found for it. See [TH-01](#th-01).

---

<a id="index"></a>
## 5. Index of items

**Foundations**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [FND-01](#fnd-01) | Cohesive laws: commit rule and serialisation | Poro | High | S | 0 | none | TODO |
| [FND-02](#fnd-02) | Arc-length predictor sign and post-peak test | Core | High | S | 0 | none | TODO |
| [FND-03](#fnd-03) | Kinematic hardening in shear | CLA | High | S | 0 | none | TODO |
| [FND-04](#fnd-04) | Correct plane-strain and axisymmetric inelastic laws | CLA | High | M | 0 | [FND-07](#fnd-07) | TODO |
| [FND-05](#fnd-05) | Objective finite-strain generic plasticity | CLA | Medium | S | 0 | [FND-07](#fnd-07), [FND-10](#fnd-10) | TODO |
| [FND-06](#fnd-06) | Damped direct harmonic analysis | SMA | High | S | 0 | none | TODO |
| [FND-07](#fnd-07) | Material-point driver and constitutive-law robustness suite | CLA | High | M | 0 | none | TODO |
| [FND-08](#fnd-08) | Shared local implicit integrator with consistent tangent | CLA | High | M | 0 | [FND-07](#fnd-07) | TODO |
| [FND-09](#fnd-09) | Generic plane-stress and 1D wrapper for 3D laws | CLA | High | M | 0 | [FND-07](#fnd-07) | TODO |
| [FND-10](#fnd-10) | Logarithmic-strain wrapper for small-strain laws | CLA | High | M | 0 | [FND-07](#fnd-07) | TODO |
| [FND-11](#fnd-11) | MGIS bridge (MFront behaviours) and general UMAT | CLA | High | L | 1 | [FND-07](#fnd-07) | TODO |
| [FND-12](#fnd-12) | Reference-based convergence, event-driven steps, inexact Newton | Core, SMA | High | M | 1 | none | TODO |
| [FND-13](#fnd-13) | `ModalBasis`: participation, effective mass, static modes | SMA | High | M | 0 | none | TODO |

**Constitutive laws**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [CL-01](#cl-01) | Chaboche family (multi back-stress, viscosity, memory) | CLA | High | M | 1 | [FND-03](#fnd-03), [FND-07](#fnd-07), [FND-08](#fnd-08) | TODO |
| [CL-02](#cl-02) | Norton and Lemaitre creep | CLA | High | S | 1 | [FND-07](#fnd-07), [FND-08](#fnd-08) | TODO |
| [CL-03](#cl-03) | Creep damage (Kachanov-Rabotnov, Hayhurst) | CLA | Medium | M | 2 | [CL-02](#cl-02) | TODO |
| [CL-04](#cl-04) | Cyclic uniaxial steel and concrete laws | CLA | High | S | 1 | [FND-07](#fnd-07) | TODO |
| [CL-05](#cl-05) | Mazars and mu damage for concrete | CLA | High | S | 1 | [FND-07](#fnd-07), [FND-04](#fnd-04) | TODO |
| [CL-06](#cl-06) | Lee-Fenves plastic damage | CLA | High | M | 2 | [FND-04](#fnd-04), [FND-08](#fnd-08), [FND-09](#fnd-09) | TODO |
| [CL-07](#cl-07) | Concrete creep and shrinkage | CLA | High | M | 2 | [FND-07](#fnd-07), [FND-08](#fnd-08) | TODO |
| [CL-08](#cl-08) | Alkali-aggregate reaction and delayed ettringite | CLA | Medium | M | 3 | [CL-07](#cl-07) | TODO |
| [CL-09](#cl-09) | Ductile damage: GTN and Rousselier | CLA | High | L | 3 | [FND-08](#fnd-08), [FND-10](#fnd-10) | TODO |
| [CL-10](#cl-10) | Metallurgical phases and transformation plasticity | CLA | High | L | 3 | [FND-08](#fnd-08), [CL-01](#cl-01) | TODO |
| [CL-11](#cl-11) | Crystal plasticity and polycrystals | CLA | Medium | L | 3 | [FND-08](#fnd-08) | TODO |
| [CL-12](#cl-12) | Modified Cam-Clay and Barcelona Basic Model | CLA, Geo | High | M | 2 | [FND-04](#fnd-04), [FND-08](#fnd-08) | TODO |
| [CL-13](#cl-13) | Hoek-Brown | CLA, Geo | High | M | 2 | [FND-04](#fnd-04), [FND-08](#fnd-08) | TODO |
| [CL-14](#cl-14) | Small-strain cyclic soil laws: Iwan, CSSM, HS-small | CLA, Geo | High | M | 2 | [FND-08](#fnd-08), [CL-12](#cl-12) | TODO |
| [CL-15](#cl-15) | Advanced cyclic soil: SANISAND, PM4Sand, Hujeux | CLA, Geo | Medium | XL | 4 | [CL-14](#cl-14) | TODO |
| [CL-16](#cl-16) | Global laws for reinforced-concrete plates | CLA, SMA | High | M | 2 | [FND-07](#fnd-07), [FND-08](#fnd-08) | TODO |
| [CL-17](#cl-17) | Visco-hyperelasticity | CLA | Medium | S | 2 | [FND-07](#fnd-07) | TODO |
| [CL-18](#cl-18) | Irradiation creep and swelling | CLA | Low | S | 4 | [CL-02](#cl-02) | TODO |

**Fracture, damage and fatigue**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [FR-01](#fr-01) | Energy release rate and stress intensity factors | SMA | High | M | 1 | none | TODO |
| [FR-02](#fr-02) | Fatigue crack growth with remeshing | SMA, Meshing | High | L | 2 | [FR-01](#fr-01) | TODO |
| [FR-03](#fr-03) | Interface elements in SMA and a shared cohesive library | SMA, CLA | High | M | 2 | [FND-01](#fnd-01) | TODO |
| [FR-04](#fr-04) | Mixed interface element with exact initial rigidity | SMA | Medium | L | 3 | [FR-03](#fr-03), [FR-07](#fr-07) | TODO |
| [FR-05](#fr-05) | Phase-field fracture (AT1, AT2, PF-CZM) | SMA, CLA | High | L | 2 | [FND-07](#fnd-07) | TODO |
| [FR-06](#fr-06) | Gradient damage | SMA, CLA | Medium | L | 3 | [FND-08](#fnd-08), [FR-05](#fr-05) | TODO |
| [FR-07](#fr-07) | Path-following framework and IMPL-EX | Core | High | M | 2 | [FND-02](#fnd-02) | TODO |
| [FR-08](#fr-08) | Local approach to fracture: Beremin, Rice-Tracey, Bordet | SMA | High | S | 1 | none | TODO |
| [FR-09](#fr-09) | Uniaxial fatigue post-processing | SMA, CLA | High | S | 1 | none | TODO |
| [FR-10](#fr-10) | Multiaxial and critical-plane fatigue | SMA, CLA | Medium | M | 2 | [FR-09](#fr-09) | TODO |
| [FR-11](#fr-11) | XFEM for solids | SMA | Medium | XL | 4 | [FR-01](#fr-01), [FR-03](#fr-03) | TODO |
| [FR-12](#fr-12) | Dam joints with hydro-mechanical coupling | Dam, Poro | Medium | M | 3 | [FR-03](#fr-03) | TODO |

**Dynamics and seismic**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [DY-01](#dy-01) | Response-spectrum analysis | SMA | High | M | 1 | [FND-13](#fnd-13) | TODO |
| [DY-02](#dy-02) | Transient analysis on a modal basis with local nonlinearities | SMA | High | M | 2 | [FND-13](#fnd-13) | TODO |
| [DY-03](#dy-03) | Accelerograms and signal tools | SMA | High | S | 1 | none | TODO |
| [DY-04](#dy-04) | Absorbing boundaries, incident waves, domain reduction | SMA, Geo | High | L | 2 | none | TODO |
| [DY-05](#dy-05) | Quadratic eigenproblem and complex modes | SMA, LinSolvers | Medium | M | 2 | [FND-13](#fnd-13) | TODO |
| [DY-06](#dy-06) | Craig-Bampton, superelements, cyclic symmetry | SMA | High | L | 3 | [FND-13](#fnd-13) | TODO |
| [DY-07](#dy-07) | Hysteretic and viscoelastic damping in frequency | SMA | Medium | M | 2 | [FND-06](#fnd-06) | TODO |
| [DY-08](#dy-08) | Random vibration | SMA | Medium | M | 2 | [FND-13](#fnd-13) | TODO |
| [DY-09](#dy-09) | Vibro-acoustics with the symmetric u-p-phi form | SMA | Medium | L | 3 | [FND-06](#fnd-06) | TODO |
| [DY-10](#dy-10) | Implicit integrators and modal damping | Core, SMA | Medium | M | 2 | [FND-13](#fnd-13) | TODO |
| [DY-11](#dy-11) | Rotordynamics | SMA | Medium | M | 3 | [DY-05](#dy-05) | TODO |
| [DY-12](#dy-12) | Equivalent-linear soil column | SMA, Geo | Medium | S | 2 | [DY-03](#dy-03) | TODO |
| [DY-13](#dy-13) | Test-analysis correlation: MAC and expansion | SMA, SysId | Medium | S | 2 | [FND-13](#fnd-13) | TODO |
| [DY-14](#dy-14) | Nonlinear normal modes | SMA | Low | L | 4 | [FR-07](#fr-07), [FND-13](#fnd-13) | TODO |
| [DY-15](#dy-15) | Soil impedance and soil-structure interaction | SMA | Low | XL | 4 | [DY-04](#dy-04), [DY-06](#dy-06) | TODO |
| [DY-16](#dy-16) | Reduced frequency sweeps with a greedy basis | ROM, SMA | Medium | M | 3 | [FND-06](#fnd-06) | TODO |

**Structural elements**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [EL-01](#el-01) | Fibre section and section solver for beams | SMA, CLA | High | M | 1 | [CL-04](#cl-04) | TODO |
| [EL-02](#el-02) | Beam with warping and general section properties | SMA | Medium | M | 3 | [EL-01](#el-01) | TODO |
| [EL-03](#el-03) | Three-field u-p-theta solid with log strain | SMA | High | L | 3 | [FND-10](#fnd-10) | TODO |
| [EL-04](#el-04) | Eight-node solid-shell | SMA | Medium | L | 3 | [FND-10](#fnd-10) | TODO |
| [EL-05](#el-05) | Reinforcement grids | SMA, CLA | Medium | M | 2 | [CL-04](#cl-04) | TODO |
| [EL-06](#el-06) | Prestressing tendons | SMA | High | M | 2 | none | TODO |
| [EL-07](#el-07) | General discrete element with nonlinear laws | SMA | Medium | M | 2 | none | TODO |
| [EL-08](#el-08) | Hybrid high-order elements | SMA (new app possible) | Medium | XL | 4 | [FND-08](#fnd-08), [FND-10](#fnd-10) | TODO |
| [EL-09](#el-09) | Axisymmetric shell and Fourier harmonics | SMA | Low | M | 4 | none | TODO |
| [EL-10](#el-10) | Pipe element with ovalisation | SMA | Low | XL | 4 | [EL-01](#el-01) | TODO |
| [EL-11](#el-11) | 3D-beam and shell-beam junctions | SMA | Medium | S | 2 | none | TODO |

**Contact**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [CT-01](#ct-01) | Friction-law interface in the mortar conditions | CSMA | High | M | 1 | none | TODO |
| [CT-02](#ct-02) | Local average contact (LAC) | CSMA | Medium | L | 3 | none | TODO |
| [CT-03](#ct-03) | Thickness offset, thermal contact, wear | CSMA | Medium | M | 3 | [CT-01](#ct-01) | TODO |

**Thermo-hydro-mechanics**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [TH-01](#th-01) | Nonlinear heat with enthalpy, and concrete drying | ConvDiff | High | M | 2 | none | TODO |
| [TH-02](#th-02) | Thermo-hydro-mechanical coupling | Geo | High | XL | 3 | none | TODO |
| [TH-03](#th-03) | Two-phase flow in deformable porous media | Geo | Medium | XL | 4 | [TH-02](#th-02), [CL-12](#cl-12) | TODO |

**Numerical methods**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [NU-01](#nu-01) | Null-space elimination of linear constraints | Core | Medium | M | 3 | none | TODO |
| [NU-02](#nu-02) | Nonlinear preconditioning (RASPEN) | Core, Trilinos | Medium | L | 3 | [FND-12](#fnd-12) | TODO |
| [NU-03](#nu-03) | Arlequin coupling | SMA | Medium | XL | 4 | none | TODO |
| [NU-04](#nu-04) | Low-rank direct solvers and robust domain decomposition | LinSolvers | Medium | M | 3 | none | TODO |
| [NU-05](#nu-05) | Limit analysis by regularisation | SMA | Medium | S | 3 | [CL-02](#cl-02), [EL-03](#el-03) | TODO |

**Post-processing and tools**

| ID | Title | Target | Value | Size | Phase | Depends on | Status |
|---|---|---|---|---|---|---|---|
| [PP-01](#pp-01) | Reinforcement design for concrete shells | SMA | High | S | 1 | none | TODO |
| [PP-02](#pp-02) | Residual and goal-oriented error estimators | SMA | Medium | M | 3 | none | TODO |
| [PP-03](#pp-03) | Centrifugal load, energy balance, localisation indicator | SMA, CLA | High | S | 1 | none | TODO |
| [PP-04](#pp-04) | Progressive excavation release | Geo | Medium | S | 2 | none | TODO |
| [PP-05](#pp-05) | Material parameter identification | CLA, SysId | Medium | S | 2 | [FND-07](#fnd-07) | TODO |

---

<a id="phases"></a>
## 6. Phases and dependencies

### Phase 0: Repairs and shared foundations

*Exit criterion.* The eight defects of [section 4](#defects) are confirmed or refuted, and the confirmed ones fixed. A
new 3D law gets a consistent tangent, plane strain, axisymmetry, plane stress, 1D and finite strain without extra
code. `ModalBasis` gives effective masses.

*Suggested order (11 items).* [FND-07](#fnd-07) → [FND-08](#fnd-08) → [FND-13](#fnd-13) → [FND-10](#fnd-10) →
[FND-04](#fnd-04) → [FND-06](#fnd-06) → [FND-01](#fnd-01) → [FND-02](#fnd-02) → [FND-03](#fnd-03) → [FND-09](#fnd-09)
→ [FND-05](#fnd-05)

### Phase 1: High value, limited size

*Exit criterion.* A user can run: a cyclic metal test, creep relaxation, a reinforced-concrete frame with fibre
sections, a response-spectrum check with steel design of shells, stress intensity factors of a crack, and a fatigue
count, all from project files.

*Suggested order (15 items).* [CL-02](#cl-02) → [CL-04](#cl-04) → [CL-05](#cl-05) → [FR-08](#fr-08) → [FR-09](#fr-09)
→ [DY-03](#dy-03) → [PP-01](#pp-01) → [PP-03](#pp-03) → [FND-12](#fnd-12) → [CL-01](#cl-01) → [FR-01](#fr-01) →
[DY-01](#dy-01) → [EL-01](#el-01) → [CT-01](#ct-01) → [FND-11](#fnd-11)

### Phase 2: Core methods

*Exit criterion.* Cracks can start and grow (cohesive, phase field, remeshing) with post-peak control. Seismic soil
and structure models have proper boundaries and soil laws. Prestress and concrete creep work together in one bridge
example.

*Suggested order (28 items).* [CL-06](#cl-06) → [CL-07](#cl-07) → [CL-12](#cl-12) → [CL-13](#cl-13) → [CL-14](#cl-14)
→ [CL-16](#cl-16) → [FR-03](#fr-03) → [FR-07](#fr-07) → [DY-02](#dy-02) → [EL-06](#el-06) → [TH-01](#th-01) →
[FR-02](#fr-02) → [FR-05](#fr-05) → [DY-04](#dy-04) → [CL-17](#cl-17) → [DY-12](#dy-12) → [DY-13](#dy-13) →
[EL-11](#el-11) → [PP-04](#pp-04) → [PP-05](#pp-05) → [CL-03](#cl-03) → [FR-10](#fr-10) → [DY-05](#dy-05) →
[DY-07](#dy-07) → [DY-08](#dy-08) → [DY-10](#dy-10) → [EL-05](#el-05) → [EL-07](#el-07)

### Phase 3: Large developments

*Exit criterion.* Ductile tearing, welding residual stress, gradient damage, substructuring and coupled
thermo-hydro-mechanics each have one validated structural example.

*Suggested order (22 items).* [CL-09](#cl-09) → [CL-10](#cl-10) → [DY-06](#dy-06) → [EL-03](#el-03) → [TH-02](#th-02)
→ [NU-05](#nu-05) → [CL-08](#cl-08) → [FR-12](#fr-12) → [DY-11](#dy-11) → [DY-16](#dy-16) → [EL-02](#el-02) →
[CT-03](#ct-03) → [NU-01](#nu-01) → [NU-04](#nu-04) → [PP-02](#pp-02) → [CL-11](#cl-11) → [FR-04](#fr-04) →
[FR-06](#fr-06) → [DY-09](#dy-09) → [EL-04](#el-04) → [CT-02](#ct-02) → [NU-02](#nu-02)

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
  EL01["EL-01"]:::p1
  EL02["EL-02"]:::p3
  EL03["EL-03"]:::p3
  EL04["EL-04"]:::p3
  EL05["EL-05"]:::p2
  EL08["EL-08"]:::p4
  EL10["EL-10"]:::p4
  CT01["CT-01"]:::p1
  CT03["CT-03"]:::p3
  TH02["TH-02"]:::p3
  TH03["TH-03"]:::p4
  NU02["NU-02"]:::p3
  NU05["NU-05"]:::p3
  PP05["PP-05"]:::p2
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
  FR01 --> FR02
  FND01 --> FR03
  FR03 & FR07 --> FR04
  FND07 --> FR05
  FND08 & FR05 --> FR06
  FND02 --> FR07
  FR09 --> FR10
  FR01 & FR03 --> FR11
  FR03 --> FR12
  FND13 --> DY01
  FND13 --> DY02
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
  CL04 --> EL01
  EL01 --> EL02
  FND10 --> EL03
  FND10 --> EL04
  CL04 --> EL05
  FND08 & FND10 --> EL08
  EL01 --> EL10
  CT01 --> CT03
  TH02 & CL12 --> TH03
  FND12 --> NU02
  CL02 & EL03 --> NU05
  FND07 --> PP05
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
| TODO | Poro | High | S | 0 | none | none | [FR-03](#fr-03) |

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

<a id="fnd-02"></a>
### FND-02 · Arc-length predictor sign and post-peak test

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | Core | High | S | 0 | none | none | [FR-07](#fr-07) |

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

<a id="fnd-03"></a>
### FND-03 · Kinematic hardening in shear

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | High | S | 0 | none | [FND-07](#fnd-07) | [CL-01](#cl-01) |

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

<a id="fnd-04"></a>
### FND-04 · Correct plane-strain and axisymmetric inelastic laws

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | High | M | 0 | [FND-07](#fnd-07) | none | [CL-05](#cl-05), [CL-06](#cl-06), [CL-12](#cl-12), [CL-13](#cl-13) |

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

<a id="fnd-05"></a>
### FND-05 · Objective finite-strain generic plasticity

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | Medium | S | 0 | [FND-07](#fnd-07), [FND-10](#fnd-10) | none | none |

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

<a id="fnd-06"></a>
### FND-06 · Damped direct harmonic analysis

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | High | S | 0 | none | none | [DY-07](#dy-07), [DY-09](#dy-09), [DY-16](#dy-16) |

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

<a id="fnd-07"></a>
### FND-07 · Material-point driver and constitutive-law robustness suite

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | High | M | 0 | none | none | [FND-04](#fnd-04), [FND-05](#fnd-05), [FND-08](#fnd-08), [FND-09](#fnd-09), [FND-10](#fnd-10), [FND-11](#fnd-11), [CL-01](#cl-01), [CL-02](#cl-02), [CL-04](#cl-04), [CL-05](#cl-05), [CL-07](#cl-07), [CL-16](#cl-16), [CL-17](#cl-17), [FR-05](#fr-05), [PP-05](#pp-05) |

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

<a id="fnd-08"></a>
### FND-08 · Shared local implicit integrator with consistent tangent

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | High | M | 0 | [FND-07](#fnd-07) | none | [CL-01](#cl-01), [CL-02](#cl-02), [CL-06](#cl-06), [CL-07](#cl-07), [CL-09](#cl-09), [CL-10](#cl-10), [CL-11](#cl-11), [CL-12](#cl-12), [CL-13](#cl-13), [CL-14](#cl-14), [CL-16](#cl-16), [FR-06](#fr-06), [EL-08](#el-08) |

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

<a id="fnd-09"></a>
### FND-09 · Generic plane-stress and 1D wrapper for 3D laws

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | High | M | 0 | [FND-07](#fnd-07) | [FND-08](#fnd-08) | [CL-06](#cl-06) |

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

<a id="fnd-10"></a>
### FND-10 · Logarithmic-strain wrapper for small-strain laws

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | High | M | 0 | [FND-07](#fnd-07) | none | [FND-05](#fnd-05), [CL-09](#cl-09), [EL-03](#el-03), [EL-04](#el-04), [EL-08](#el-08) |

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

<a id="fnd-11"></a>
### FND-11 · MGIS bridge (MFront behaviours) and general UMAT

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | High | L | 1 | [FND-07](#fnd-07) | [FND-10](#fnd-10) | none |

**Why.** MFront is a widely used way to write constitutive laws. Current code_aster has moved its Cam-Clay, Barcelona,
CSSM and several concrete laws there. A bridge lets Kratos users run compiled MFront libraries, and gives a second
implementation to compare ours with.

**Origin.** MFrontGenericInterfaceSupport (MGIS), a C++ library that loads behaviours at run time. Several finite
element codes use it. The general UMAT convention comes from Abaqus.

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

<a id="fnd-12"></a>
### FND-12 · Reference-based convergence, event-driven steps, inexact Newton

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | Core, SMA | High | M | 1 | none | [FND-08](#fnd-08) | [NU-02](#nu-02) |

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
F_ref,i = sum_elements integral |grad N_i| dV * sigma_ref            (solids)
converged if  max_i |R_i| / F_ref,i <= tol
```

*Events.* After each attempt evaluate a list: no convergence, local integration failure, an increment of a chosen
variable above a limit, a change of contact state. Each has an action: cut the step, continue, or stop. After success
the next step is `dt * min( (target / largest observed increment), growth limit )`.

*Inexact Newton.* The relative tolerance of the linear solver at iteration `k` is

```text
eta_k = 0.9 ( |R_k| / |R_(k-1)| )^2,   not below 0.9 eta_(k-1)^2 when that exceeds 0.1,   eta <= eta_max
```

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
3. Event controller with convergence and increment events. *Check:* a softening bar completes with fewer total
   iterations than geometric cutting.
4. Local failure flag from [FND-08](#fnd-08). *Check:* a law that fails on purpose leads to a cut, not to an exit.
5. Adaptive tolerance. *Check:* same converged solution, fewer total Krylov iterations on a 3D plastic problem.

**Validation.** One problem solved in N-m and in N-mm must take the same steps and the same iterations. A plastic
plate with a hole solved with the old and new settings must give the same curve within the tolerance; report the cost
of each.

<a id="fnd-13"></a>
### FND-13 · `ModalBasis`: participation, effective mass, static modes

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | High | M | 0 | none | none | [DY-01](#dy-01), [DY-02](#dy-02), [DY-05](#dy-05), [DY-06](#dy-06), [DY-08](#dy-08), [DY-10](#dy-10), [DY-13](#dy-13), [DY-14](#dy-14) |

**Why.** Response spectra, modal transient analysis, substructuring and random vibration all start from the same data:
modes, participation factors, effective masses and static corrections. Kratos computes modes but nothing after them.

**Kratos today.** `EigensolverStrategy` stores `EIGENVALUE_VECTOR` and `EIGENVECTOR_MATRIX`. Eigenvalue solvers are in
LinSolvers. `rayleigh_damping_coefficients_utilities.h` fits Rayleigh coefficients. The strategy applies Dirichlet
conditions to the mass matrix, while effective masses need the mass matrix before that.

**Formulation.** For direction `r` (a rigid unit motion of the supports):

```text
m_i = phi_i^T M phi_i                      generalised mass
Gamma_i = phi_i^T M r / m_i                participation factor
M_eff,i = ( phi_i^T M r )^2 / m_i          effective mass;   sum over all modes = r^T M r
psi_r = K^-1 M r                           static response to a unit acceleration
psi_f = K^-1 f                             attachment mode for a unit force
M_res = M r - sum_i Gamma_i M phi_i        inertia not carried by the kept modes
```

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

**Validation.** Uniform Bernoulli cantilever, transverse direction: effective mass fractions 0.6131, 0.1883 and 0.0647
for the first three bending modes; frequencies `w_i = (beta_i L)^2 sqrt(EI / (rho A L^4))` with `beta L` = 1.8751,
4.6941, 7.8548. Code_Aster tests for a comparison: `sdld27a`, `sdlx201a`.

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
| TODO | CLA | High | M | 1 | [FND-03](#fnd-03), [FND-07](#fnd-07), [FND-08](#fnd-08) | [FND-09](#fnd-09) | [CL-10](#cl-10) |

**Why.** It is the reference model for metals under cyclic load: ratcheting, mean-stress relaxation and hold-time
effects. Kratos has one back stress and hardens through dissipated energy, which cannot be fitted to a usual Chaboche
data set.

**Origin.** [Chaboche 2008](#ref-chaboche2008), [Lemaitre & Chaboche 1990](#ref-lemaitrechaboche1990). Code_Aster:
`VMIS_CIN1_CHAB`, `VMIS_CIN2_CHAB`, `VISC_CIN1_CHAB`, `VISC_CIN2_CHAB`, `VMIS_CIN2_MEMO`, `VISCOCHAB`.

**Kratos today.** `GenericSmallStrainKinematicPlasticity` with linear, Armstrong-Frederick and Araujo-Voyiadjis
hardening, one back stress, no rate effect, no `R(p)` curve. `PlasticityIsotropicKinematicJ2Law` combines isotropic
and linear kinematic hardening in 3D.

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
term `- (X_i / tau_i) (J(X_i)/ M_i)^(m_i - 1)` added to `dX_i/dt` for high temperature.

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
- Code_Aster tests: `hsnv124a`, `hsnv125c` to `g`, `ssna107b`, `ssnd105b`, `ssnd115a` (304L steel), `ssnv118a`.

**Risks.** Two conventions exist for `C` (with or without the factor 2/3). State the convention in the documentation
and give the uniaxial formula above.

<a id="cl-02"></a>
### CL-02 · Norton and Lemaitre creep

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | High | S | 1 | [FND-07](#fnd-07), [FND-08](#fnd-08) | none | [CL-03](#cl-03), [CL-18](#cl-18), [NU-05](#nu-05) |

**Why.** Creep and relaxation of metals at high temperature, bolts and pressure equipment. It is also the base of
[CL-03](#cl-03), [CL-18](#cl-18) and [NU-05](#nu-05).

**Origin.** [Lemaitre & Chaboche 1990](#ref-lemaitrechaboche1990). Code_Aster: `NORTON`, `LEMAITRE`, `LEMA_SEUIL`.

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

<a id="cl-03"></a>
### CL-03 · Creep damage (Kachanov-Rabotnov, Hayhurst)

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | Medium | M | 2 | [CL-02](#cl-02) | none | none |

**Why.** Remaining life of components in the creep range, including tertiary creep and rupture.

**Origin.** Kachanov and Rabotnov; Hayhurst and co-workers [Hayhurst 1972](#ref-hayhurst1972), [Kowalewski
1994](#ref-kowalewski1994). Code_Aster: `VENDOCHAB`, `VISC_ENDO_LEMA`, `HAYHURST`.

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

<a id="cl-04"></a>
### CL-04 · Cyclic uniaxial steel and concrete laws

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | High | S | 1 | [FND-07](#fnd-07) | none | [EL-01](#el-01), [EL-05](#el-05) |

**Why.** Fibre sections ([EL-01](#el-01)) and reinforcement ([EL-05](#el-05)) need cheap uniaxial cyclic laws. Kratos
trusses have only linear isotropic hardening, and Geo has a truss law with a tabulated backbone curve.

**Origin.** Steel: Menegotto and Pinto [Menegotto & Pinto 1973](#ref-menegottopinto1973), with the isotropic shift of
Filippou, Popov and Bertero [Filippou 1983](#ref-filippou1983). Concrete: Kent-Park or Mander envelope. Code_Aster had
`PINTO_MENEGOTTO` until it was removed in recent versions, and has `VMIS_CINE_GC`.

**Formulation**

*Steel.* Between two reversals, with asymptotes meeting at `(eps_0, sig_0)` and the last reversal at `(eps_r, sig_r)`:

```text
e* = (eps - eps_r)/(eps_0 - eps_r),   s* = (sig - sig_r)/(sig_0 - sig_r)
s* = b e* + (1-b) e* / (1 + |e*|^R)^(1/R),     R = R_0 - A_1 xi / (A_2 + xi)
xi = |eps_max - eps_0| / eps_y                  plastic excursion of the previous half cycle
```

The tangent is explicit. Bar buckling can be added as a softening compressive asymptote that depends on the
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
curves of [Filippou 1983](#ref-filippou1983). Code_Aster tests: `ssnl112c`, `ssnl112e`, `ssnl112k`, `ssns111a`.

<a id="cl-05"></a>
### CL-05 · Mazars and mu damage for concrete

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | High | S | 1 | [FND-07](#fnd-07), [FND-04](#fnd-04) | [FR-06](#fr-06) | none |

**Why.** A widely used damage model for concrete, robust and cheap. The newer `mu` version handles crack closure and
cyclic loading.

**Origin.** [Mazars 1986](#ref-mazars1986), [Mazars 2015](#ref-mazars2015). Code_Aster: `MAZARS`; its 1D version was
replaced by `MAZARS_UNIL`.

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
          r = sum <sig_i> / sum |sig_i|  (effective stress),   Y = r Y_t + (1-r) Y_c,   Y_0 likewise
          D = 1 - (1-A) Y_0 / Y - A exp( -B (Y - Y_0) ),   A(r), B(r) interpolated as in the paper
```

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
three-point bending with published data [Mazars 2015](#ref-mazars2015). Code_Aster tests: `ssnp113a`, `ssnl120b`.

**Risks.** Total secant models do not produce permanent strain. For that use [CL-06](#cl-06).

<a id="cl-06"></a>
### CL-06 · Lee-Fenves plastic damage

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | High | M | 2 | [FND-04](#fnd-04), [FND-08](#fnd-08), [FND-09](#fnd-09) | [FND-12](#fnd-12) | none |

**Why.** Concrete with permanent strain, stiffness loss in tension and compression, and stiffness recovery. It is the
basis of the plastic damage law in Abaqus, so users have parameter sets for it.

**Origin.** [Lee & Fenves 1998](#ref-leefenves1998), [Lubliner 1989](#ref-lubliner1989). Related: [Grassl & Jirasek
2006](#ref-grassljirasek2006), better in confined compression but with one damage variable. Code_Aster:
`BETON_DOUBLE_DP`, and newer `ENDO_LOCA_TC`.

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

**Risks.** Convergence after the peak depends on step control and on a path-following method ([FR-07](#fr-07)).

<a id="cl-07"></a>
### CL-07 · Concrete creep and shrinkage

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | High | M | 2 | [FND-07](#fnd-07), [FND-08](#fnd-08) | [TH-01](#th-01) | [CL-08](#cl-08) |

**Why.** Long-term deflection of bridges, prestress loss and containment vessels are governed by concrete creep and
shrinkage. Kratos has the hydration heat models in Dam but no creep model for ageing or drying concrete.

**Origin.** [Granger 1995](#ref-granger1995), [Benboudjema 2005](#ref-benboudjema2005), [Bazant & Baweja
2000](#ref-bazantbaweja2000). Code_Aster: `BETON_GRANGER`, `BETON_UMLV`, `BETON_BURGER`; newer `BETON_AGEING` and
`FLUA_ENDO_PORO`.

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
basic creep multiplied by h,        drying creep:  d eps_dc/dt = |dh/dt| sigma / eta_dc
drying shrinkage:  eps = - k_ds (C_0 - C) I,       autogenous:  eps = - b_en xi I     (xi: hydration degree)
Arrhenius factor on viscosities:  exp( Q/R (1/T - 1/T_ref) )
```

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
   creep and shrinkage.
7. Coupling with damage ([CL-05](#cl-05)) through effective stress. *Check:* tertiary creep appears at high stress.

**Validation.** Code_Aster tests: `ssnv142a` (Granger), `ssnv180a` and `ssnv180b`. Creep tests reported in [Granger
1995](#ref-granger1995).

<a id="cl-08"></a>
### CL-08 · Alkali-aggregate reaction and delayed ettringite

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | Medium | M | 3 | [CL-07](#cl-07) | [TH-01](#th-01), [CL-06](#cl-06) | none |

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

**Design.** `AlkaliAggregateReactionLaw`, which adds the expansion strain to a base law chosen in the material file
(creep, damage or both), as the generic thermal strain does. Reaction data are stored per integration point.

**Steps**

1. Kinetics with a temperature history. *Check:* the formula at constant temperature, and the value below.
2. Free expansion. *Check:* no stress.
3. Restrained and confined expansion. *Check:* transfer to the free directions.
4. Coupling with creep from [CL-07](#cl-07). *Check:* restrained stress relaxes to a realistic level.
5. Delayed ettringite with a precipitation threshold from the early temperature. *Check:* no expansion below the
   threshold.
6. Dam example with a seasonal temperature field.

**Validation.** `xi(tl) = (1 - exp(-tl/tc)) / 2` = 0.4371 for `tc` = 83 and `tl` = 172 days. Expansion tests under
axial and radial restraint in [Larive 1998](#ref-larive1998) and [Multon 2006](#ref-multon2006).

**Risks.** The full RGI model has too many parameters for most users. Implement it only if someone asks and has data.

<a id="cl-09"></a>
### CL-09 · Ductile damage: GTN and Rousselier

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | High | L | 3 | [FND-08](#fnd-08), [FND-10](#fnd-10) | [EL-03](#el-03), [FR-06](#fr-06) | none |

**Why.** Ductile tearing in metals: pipelines, pressure vessels, forming limits.

**Origin.** [Gurson 1977](#ref-gurson1977), [Tvergaard & Needleman 1984](#ref-tvergaardneedleman1984), [Rousselier
1987](#ref-rousselier1987), [Zhang 2018](#ref-zhang2018). Code_Aster: `ROUSSELIER`, `ROUSS_PR`, `ROUSS_VISC`; newer
built-in `GTN` and `VISC_GTN` with a gradient version.

**Formulation**

```text
GTN:   F = (q/s_y)^2 + 2 q1 f* cosh( 3 q2 s_m / (2 s_y) ) - 1 - (q1 f*)^2 = 0,     s_y = s_y(p)
       f* = f for f <= f_c,   f* = f_c + (1/q1 - f_c)/(f_F - f_c) (f - f_c) beyond
       df = (1 - f) tr(d_eps_p) + A_N dp,   A_N = f_N/(s_N sqrt(2 pi)) exp( -1/2 ((p - e_N)/s_N)^2 )
       matrix work:  sigma : d_eps_p = (1 - f) s_y dp

Rousselier:  F = J(sigma)/rho + D f s_1 exp( s_m / (rho s_1) ) - R(p) = 0,     rho = (1-f)/(1-f_0)
```

Unknowns of the local problem for the GTN law: `dp`, the volumetric plastic strain, `q`, `s_m` and `f`. A stable
method first extrapolates the porosity, solves the rest as a set of scalar equations, then corrects the porosity.

*Two numerical obstacles.* Volume locking, since plastic flow is dilatant and then nearly isochoric: needs
[EL-03](#el-03), or the existing mixed elements. Mesh dependence: use an element size as a material length at first,
then the gradient of `p` ([FR-06](#fr-06)) as in [Zhang 2018](#ref-zhang2018).

**Design.** `GTNPlasticity3D` and `RousselierPlasticity3D`, both used inside the logarithmic wrapper. A broken state
when `f*` reaches `1/q1`: stress goes to zero over a few steps.

**Steps**

1. GTN with fixed porosity. *Check:* hydrostatic limit below; `f = 0` gives von Mises.
2. Porosity growth and nucleation. *Check:* one element under constant triaxiality against a separate ODE solution.
3. Coalescence and failure. *Check:* smooth stress drop, no loss of convergence.
4. Rousselier law. *Check:* the exponential form at high triaxiality.
5. Notched round bars at three notch radii. *Check:* order of failure strains; load-diameter curves.
6. Compact specimen with the gradient version. *Check:* tearing curve independent of the mesh.

**Validation.** Hydrostatic tension: `s_m / s_y = 2/(3 q2) acosh( (1 + (q1 f)^2) / (2 q1 f) )` = 2.7998 for `q1 =
1.5`, `q2 = 1`, `f = 1 %`. Code_Aster tests: `ssnv103a`, `ssnv147i`, `ssnp117b`, `mfron05c`.

<a id="cl-10"></a>
### CL-10 · Metallurgical phases and transformation plasticity

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | High | L | 3 | [FND-08](#fnd-08), [CL-01](#cl-01) | [TH-01](#th-01) | none |

**Why.** Residual stress and distortion after welding, quenching and additive manufacturing. Kratos can solve the heat
problem but ignores phase changes in the solid.

**Origin.** [Leblond & Devaux 1984](#ref-leblonddevaux1984), [Leblond 1989](#ref-leblond1989), [Koistinen & Marburger
1959](#ref-koistinenmarburger1959). Code_Aster: `META_ACIER`, `META_ZIRC` and 24 mechanical laws; newer versions add
tempering and an annealing model that does not depend on the time step.

**Formulation**

```text
diffusive phases:   dz/dt = ( z_eq(T) - z ) / tau(T)                        heating (austenite) and cooling
martensite:         z_m = z_gamma ( 1 - exp( -0.011 (Ms - T) ) )
transformation strain:  eps_th = sum_k z_k ( alpha_k (T - T_ref) + d_eps_k )
transformation plasticity:  d eps_tp = 3/2 s sum_k K_k F'(z_k) <dz_k>,     F'(z) = 2 (1 - z)
mixture yield:      s_y = (1 - h(z)) s_y,gamma + h(z) sum_k (z_k/z) s_y,k     z = sum_k z_k, the non-austenitic share
hardening recovery: new phases start with p = 0 (or a share of the parent's), so p_k is stored per phase
annealing:          dp_k/dt = - p_k / tau_ann(T),  integrated exactly over the step
```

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
6. Welding benchmark: single bead on plate. *Check:* residual stress profile against published measurements.

**Validation.** `z_m` = 0.667 and 0.889 at 100 and 200 K below `Ms`. Constant stress during a full transformation
gives `eps_tp = K sigma`, since `integral F' dz = 1`. Code_Aster tests: `hsnv101b`, `hsnv102b`, `hsnv104a`,
`hsnv134a`, `mtlp103a`.

<a id="cl-11"></a>
### CL-11 · Crystal plasticity and polycrystals

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | Medium | L | 3 | [FND-08](#fnd-08) | [FND-10](#fnd-10), [CL-01](#cl-01) | none |

**Why.** Texture, grain-scale stress, and single-crystal turbine blades.

**Origin.** Méric, Poubanne and Cailletaud [Meric 1991](#ref-meric1991); polycrystal rule of Berveiller and Zaoui
[Berveiller & Zaoui 1979](#ref-berveillerzaoui1979). Code_Aster: `MONOCRISTAL`, `POLYCRISTAL` with several flow rules.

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
| TODO | CLA, Geo | High | M | 2 | [FND-04](#fnd-04), [FND-08](#fnd-08) | none | [CL-14](#cl-14), [TH-03](#th-03) |

**Why.** The basic model for clays, and its extension to unsaturated soils. Kratos has Cam-Clay laws only for finite
strain in MPM and the older PFEM solid application, where small-strain elements cannot use them.

**Origin.** Roscoe and Burland [Roscoe & Burland 1968](#ref-roscoeburland1968); [Alonso 1990](#ref-alonso1990);
implicit integration in [Borja & Lee 1990](#ref-borjalee1990). Code_Aster had `CAM_CLAY` and `BARCELONE`, now moved to
MFront, so [FND-11](#fnd-11) can supply comparison results.

**Formulation.** Pressure `p' > 0` in compression, `q = J(s)`:

```text
f = q^2 + M^2 p' (p' - p_c) = 0                         associated flow
p' = p'_0 exp( v (eps_v_e) / kappa )                    v: specific volume, compression positive
d p_c = p_c v / (lambda - kappa) d eps_v_p

Barcelona:  p_0(s) / p_ref = ( p_0*/p_ref )^( (lambda(0) - kappa) / (lambda(s) - kappa) )
            lambda(s) = lambda(0) [ (1 - r) exp(-beta s) + r ]
            f = q^2 - M^2 ( p + k_s s ) ( p_0(s) - p ),     s: suction, p: net stress
```

The nonlinear elasticity must keep `p' > 0`. Use the exponential form above, not a pressure-dependent modulus updated
explicitly. A small tensile offset avoids the singular point at `p' = 0`.

**Design.** `ModifiedCamClay3D` and `BarcelonaBasicModel3D` in CLA with an adapter for Geo elements. Suction comes
from the water pressure through the retention laws in `applications/GeoMechanicsApplication/custom_retention/`.
Initial `p_c` is set from the overconsolidation ratio by a process, after the K0 procedure.

**Steps**

1. Elastic law. *Check:* closed unload-reload loop in isotropic compression, no energy created.
2. Cam-Clay. *Check:* slopes `lambda` and `kappa` in the `v - ln p'` plane.
3. Triaxial tests, drained and undrained. *Check:* values below; both hardening and softening sides.
4. Barcelona model at constant suction. *Check:* reduces to Cam-Clay at `s = 0`.
5. Wetting under load. *Check:* collapse strain equals the closed-form value.
6. Footing on clay in Geo with U-Pw elements.

**Validation.** Undrained triaxial compression from isotropic normal consolidation at `p_0`:

```text
p'_f = p_0 (1/2)^((lambda - kappa)/lambda),    q_f = M p'_f,    u = p_0 + q_f/3 - p'_f
lambda = 0.2, kappa = 0.04, M = 1.2, p_0 = 100 kPa :   57.43,  68.92,  65.54 kPa
```

Code_Aster tests: `ssnv202a`, `ssnv160c`, `wtnv124a`, `wtnv126a`.

<a id="cl-13"></a>
### CL-13 · Hoek-Brown

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA, Geo | High | M | 2 | [FND-04](#fnd-04), [FND-08](#fnd-08) | none | none |

**Why.** The standard strength criterion for rock masses in tunnelling and slopes. Geo has Mohr-Coulomb only.

**Origin.** [Hoek 2002](#ref-hoek2002), [Clausen 2008](#ref-clausen2008). Code_Aster: `HOEK_BROWN`, `HOEK_BROWN_EFF`,
`HOEK_BROWN_TOT`.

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

**Validation.** `GSI = 50`, `mi = 10`, `D = 0` give `mb` = 1.6768, `s` = 0.003866, `a` = 0.50573. With `sci` = 50 MPa
and `s3` = 5 MPa, `s1` = 25.50 MPa. Circular tunnel under isotropic stress: published ground reaction curve.
Code_Aster test: `ssna116b`.

<a id="cl-14"></a>
### CL-14 · Small-strain cyclic soil laws: Iwan, CSSM, HS-small

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA, Geo | High | M | 2 | [FND-08](#fnd-08), [CL-12](#cl-12) | none | [CL-15](#cl-15) |

**Why.** Soil stiffness falls and damping grows with strain already at 0.01 %. Seismic response and settlement near
excavations depend on it.

**Origin.** Iwan and Mróz nested surfaces [Iwan 1967](#ref-iwan1967); HS-small [Benz 2007](#ref-benz2007). Code_Aster:
`Iwan` through MFront, and newer `CSSM`, which combines modified Cam-Clay with Iwan surfaces.

**Formulation**

```text
backbone:       tau = G0 g / ( 1 + (g/g_ref)^n )
Iwan:           N von Mises surfaces with radii R_i and Prager moduli C_i chosen so that the piecewise-linear shear
                curve passes through the backbone; sigma_dev = sum over elements in series or parallel
Masing damping: hyperbolic case n = 1, x = g/g_ref:
                xi = (4/pi)(1 + 1/x)[ 1 - ln(1+x)/x ] - 2/pi
HS-small:       tangent G = G0 / (1 + 0.385 g_hist/g_0.7)^2, with a strain-history tensor and a reversal rule, on top
                of a double-hardening model (shear and cap)
```

With the series arrangement each surface has its own plastic strain and the sum gives the total. Ten to twenty
surfaces are usually enough.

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

**Validation.** Masing damping for `x` = 0.1, 1 and 10: 2.02 %, 14.48 %, 42.81 %. Code_Aster test: `ssnv205b`.

<a id="cl-15"></a>
### CL-15 · Advanced cyclic soil: SANISAND, PM4Sand, Hujeux

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA, Geo | Medium | XL | 4 | [CL-14](#cl-14) | none | none |

**Why.** Liquefaction and cyclic mobility of sands under earthquakes.

**Origin.** [Dafalias & Manzari 2004](#ref-dafaliasmanzari2004), PM4Sand [Boulanger & Ziotopoulou
2015](#ref-boulangerziotopoulou2015), Hujeux [Hujeux 1985](#ref-hujeux1985). Code_Aster: `HUJEUX` (21 parameters, 50
internal variables).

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
| TODO | CLA, SMA | High | M | 2 | [FND-07](#fnd-07), [FND-08](#fnd-08) | none | none |

**Why.** Whole-building seismic analysis cannot afford layered concrete shells everywhere. Global laws relate membrane
forces and moments directly to membrane strain and curvature.

**Origin.** Code_Aster: `GLRC_DM` (damage), `GLRC_DAMAGE` (plasticity and damage), `DHRC` (homogenised). Theory:
[Combescure 2013](#ref-combescure2013) for the homogenised model.

**Kratos today.**
`applications/StructuralMechanicsApplication/custom_constitutive/reissner_mindlin_shell_elastic_constitutive_law.h`
shows the generalised 8-component shell law interface. No nonlinear global law exists.

**Formulation (GLRC_DM type).** `E` membrane strain, `K` curvature, `d1` and `d2` damage of the two faces:

```text
W(E, K, d1, d2) = W_m(E) xi_m(tr E, d) + W_b(K) xi_b(K, d)
xi(x, d) = 1/2 sum_j ( 1 + g_x d_j ) / ( 1 + d_j )           g depends on the sign of its argument
N = dW/dE,   M = dW/dK,    Y_j = - dW/dd_j,    criterion Y_j <= k_0
```

`g_mt`, `g_mc` and `g_f` are the ratios of cracked to elastic slope in tension, compression and bending. All are
identified from uniaxial curves of the section, which a layered shell or [EL-01](#el-01) can provide.

**Steps**

1. Law in generalised components. *Check:* slopes before and after cracking in tension and bending.
2. Tangent. *Check:* robustness suite adapted to 8 components.
3. Identification tool from concrete, steel and geometry. *Check:* recovers known parameters from a layered section.
4. Kinematic plasticity for the steel (sum with a Johansen-type criterion). *Check:* residual curvature.
5. Shear wall under cyclic load. *Check:* against a layered model, with the cost ratio.
6. `DHRC` as a separate later item: needs homogenisation tables from cell problems, which `rve_analysis.py` could
   provide.

**Validation.** Pure bending of a plate strip: cracking moment and post-cracking slope by hand. Code_Aster tests:
`ssns106a`, `sdnv114a`, `ssls118t`; for DHRC `sdnv114b`, `ssnl119d`.

<a id="cl-17"></a>
### CL-17 · Visco-hyperelasticity

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | Medium | S | 2 | [FND-07](#fnd-07) | none | none |

**Why.** Rubber bearings, seals and dampers need rate effects at large strain.

**Origin.** Simo [Simo 1987](#ref-simo1987); Holzapfel. Newer code_aster: `ELAS_HYPER_VISC`.

**Kratos today.** Several hyperelastic laws in CLA; linear generalised Maxwell and Kelvin laws for small strain, the
Maxwell law with an approximate tangent (see [section 4](#defects)).

**Formulation**

```text
S = S_vol(J) + S_iso + sum_i H_i,      H_i relaxes with time tau_i towards beta_i S_iso
H_i,n+1 = exp(-dt/tau_i) H_i,n + exp(-dt/(2 tau_i)) beta_i ( S_iso,n+1 - S_iso,n )
tangent = C_vol + ( 1 + sum_i beta_i exp(-dt/(2 tau_i)) ) C_iso
```

**Steps**

1. Correct the tangent of the existing Maxwell law by its known scalar factor. *Check:* one Newton iteration for a
   linear problem.
2. `ViscoHyperelasticWrapperLaw` over any hyperelastic law that can return its volumetric and isochoric parts.
   *Check:* infinitely fast and slow limits equal the elastic law with instantaneous and long-term moduli.
3. Relaxation in simple shear at 100 % strain. *Check:* the exponential decay is exact for a constant strain after a
   jump.
4. Time-temperature shift (WLF). *Check:* curves superpose.
5. Optional Mullins damage. *Check:* first loading differs from the second only.

**Validation.** Relaxation: `S(t)/S(0) = (1 + sum beta_i e^(-t/tau_i)) / (1 + sum beta_i)`. Dissipated energy per
cycle against `pi E'' eps^2` for small amplitude.

<a id="cl-18"></a>
### CL-18 · Irradiation creep and swelling

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA | Low | S | 4 | [CL-02](#cl-02) | none | none |

**Why.** Reactor internals and fuel assemblies. Specialised, but short to add after [CL-02](#cl-02).

**Origin.** Code_Aster: `LEMAITRE_IRRA`, `VISC_IRRA_LOG`, `GRAN_IRRA_LOG`, `IRRAD3M`; theory manuals R5.03.08,
R5.03.09, R5.03.13.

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

<a id="track-fr"></a>
## 7.3 Fracture, damage and fatigue (FR)

Kratos has no fracture-mechanics post-processing, no phase field and no fatigue counting tools. It does have cohesive
elements in Poro, a high-cycle fatigue law in CLA and good remeshing.

<a id="fr-01"></a>
### FR-01 · Energy release rate and stress intensity factors

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | High | M | 1 | none | none | [FR-02](#fr-02), [FR-11](#fr-11) |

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
7. Quarter-point tool. *Check:* error on a coarse mesh drops by about an order of magnitude.
8. Large strain and plasticity: provide `J` under monotonic load with the same integral, and warn about unloading.

**Validation**

| Case | Data | Reference |
|---|---|---|
| Penny crack, tension (`sslv134a`) | `E` = 2e11, `nu` = 0.3, `a` = 2, `sigma` = 1e6 | `G = 4 (1-nu^2) sigma^2 a / (pi E)` = 11.5865 |
| Inclined crack, 37 degrees (`sslp313a`) | `a` = 1e-3, `sigma` = 1e8, `E` = 2e11, plane stress | `K_I` = 3.57497e6, `K_II` = 2.69393e6, `G` = 100.188 |
| Centre crack | `a` = 100, width 1000 (mm), 100 MPa | `K_I = sigma sqrt(pi a / cos(pi a / W))` = 1817.5 MPa sqrt(mm) |
| Interface crack (`sslp314a`) | see literature | `G` = 85.46 |

<a id="fr-02"></a>
### FR-02 · Fatigue crack growth with remeshing

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA, Meshing | High | L | 2 | [FR-01](#fr-01) | [FR-09](#fr-09) | none |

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

<a id="fr-03"></a>
### FR-03 · Interface elements in SMA and a shared cohesive library

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA, CLA | High | M | 2 | [FND-01](#fnd-01) | [FR-07](#fr-07) | [FR-04](#fr-04), [FR-11](#fr-11), [FR-12](#fr-12) |

**Why.** Delamination, adhesive joints and discrete cracks need interface elements in SMA. Today a user must load a
poromechanics application, and its laws have the limits of [FND-01](#fnd-01).

**Origin.** [Hillerborg 1976](#ref-hillerborg1976), [Camanho 2003](#ref-camanho2003), [Turon 2006](#ref-turon2006),
[Park 2009](#ref-park2009). Code_Aster: elements `*_JOINT`, laws `CZM_EXP_REG`, `CZM_LIN_REG`, `CZM_OUV_MIX`,
`CZM_TAC_MIX`, `CZM_TRA_MIX`, `CZM_FAT_MIX`, newer `CZM_TURON` and `CZM_ELAS_MIX`.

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
fatigue:         extra damage rate linked to da/dN = C dG^m
```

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
   path give `G_Ic`, `G_IIc` and the mixed value.
5. PPR law. *Check:* symmetry of the tangent, limits of the exponent.
6. Insertion process. *Check:* no change of an elastic solution as `K` grows.
7. DCB, ENF and mixed-mode bending. *Check:* below, with at least three elements in the process zone.
8. Fatigue extension. *Check:* reproduces the input Paris line.

**Validation.** Double cantilever beam: `P_c = sqrt(b E I G_c) / a` and `delta = 2 P a^3 / (3 E I)`, so 140.3 N and
2.97 mm for `E` = 70 GPa, `b` = 25, arm height 3, `a` = 50 mm, `G_c` = 0.5 N/mm. Code_Aster tests: `ssnp118`
(one-element energies), `ssnp139a` (DCB), `ssna112a` (pull-out).

**Risks.** Snap-back at propagation: use [FR-07](#fr-07) or viscous regularisation, and report the viscous energy.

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

The solution for `delta` is unique when `r` exceeds the largest softening slope of `psi`.

**Steps**

1. 2D element. *Check:* the elastic problem has zero opening to solver precision, for any `r`.
2. Linear and exponential softening. *Check:* energy per area.
3. 3D elements. *Check:* inf-sup behaviour on refined meshes (no checkerboard in `lam`).
4. Solver: indefinite matrix. *Check:* works with the direct solvers and the block solver settings documented.
5. Crack path chosen among many interfaces. *Check:* independence from `r` over two decades.

**Validation.** DCB of [FR-03](#fr-03) without initial compliance error. Code_Aster tests: `ssnp118` (mixed versions),
`ssnp162`.

<a id="fr-05"></a>
### FR-05 · Phase-field fracture (AT1, AT2, PF-CZM)

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA, CLA | High | L | 2 | [FND-07](#fnd-07) | [FR-07](#fr-07) | [FR-06](#fr-06) |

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

**Risks.** Slow staggered convergence near unstable growth, and cost: `h <= l/2` is needed around the crack.

<a id="fr-06"></a>
### FR-06 · Gradient damage

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA, CLA | Medium | L | 3 | [FND-08](#fnd-08), [FR-05](#fr-05) | [FR-07](#fr-07) | none |

**Why.** Damage and softening plasticity need an internal length. Kratos has only an integral nonlocal model in Poro
and Dam. A gradient model fits the finite element structure better and is easier to parallelise.

**Origin.** [Peerlings 1996](#ref-peerlings1996); [Lorentz & Godard 2011](#ref-lorentzgodard2011), [Lorentz
2017](#ref-lorentz2017). Code_Aster: `GRAD_VARI`, `3D_GRAD_EPSI`, laws `ENDO_CARRE`, `ENDO_FISS_EXP`, newer
`ENDO_LOCA_EXP`, `ENDO_LOCA_TC` and an incompressible version with log strain.

**Formulation**

```text
Stage 1 (implicit gradient):   e - c lap e = eps_eq(eps),  natural boundary conditions;  D = D( max e )
Stage 2 (gradient of the internal variable a):
    min over u, a:  integral [ W(eps(u), a) + c/2 |grad a_h|^2 + lam (a_h - a) + r/2 (a_h - a)^2 ]
    a_h, lam: nodal fields;   a: local, solved at each integration point with driving term  lam + r a_h
```

Stage 2 keeps the local law nearly unchanged: it receives a modified driving force `phi = lam + r a_h` and adds `r a`
to its criterion. The same elements then serve damage, plasticity and the GTN law.

**Design.** Stage 1 reuses the scalar element of [FR-05](#fr-05). Stage 2 adds `SmallDisplacementGradientElement` with
displacement quadratic, `a_h` and `lam` linear, and an abstract `NonlocalLaw` interface with `phi` in and `a` out.

**Steps**

1. Stage 1 with [CL-05](#cl-05). *Check:* bar with a weak zone gives the same curve for four meshes.
2. Mixed-mode beam. *Check:* path independent of the mesh orientation.
3. Stage 2 with a scalar damage law. *Check:* closed-form 1D localisation profile of [Lorentz & Godard
   2011](#ref-lorentzgodard2011).
4. Behaviour at full damage. *Check:* band width does not keep growing; compare both stages.
5. Plasticity with a softening `R(p)`. *Check:* shear band width scales with `sqrt(c)`.
6. Interface for [CL-09](#cl-09).

**Validation.** Code_Aster test `ssnl125a` is the best first case (bar, `E` = 30000 MPa, strength 3 MPa, `G_f` = 0.1
N/mm, half band 50 mm). Others: `ssnv223`, `ssnv234`, `ssnp168`.

<a id="fr-07"></a>
### FR-07 · Path-following framework and IMPL-EX

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | Core | High | M | 2 | [FND-02](#fnd-02) | [FND-12](#fnd-12) | [FR-04](#fr-04), [DY-14](#dy-14) |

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
| Elastic predictor | value of the yield function of the trial state at the most loaded point, `max f_el(lam) = ds` |

`du_n` and `d_lam_n` are totals over the step. Switch from displacement to dissipation control when dissipation
starts.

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
6. IMPL-EX mix-in and step control. *Check:* error falls linearly with the step; no divergence.
7. JSON interface, restart and documentation.

**Validation.** Bar of length `L` with one cohesive crack and linear softening: snap-back occurs when `L > 2 E G_f /
f_t^2`, which is 666.7 mm for `E` = 30000, `G_f` = 0.1, `f_t` = 3 (N, mm). The computed branch must have slope
`d(elongation)/d(sigma) = L/E - w_c/f_t`, with `w_c = 2 G_f/f_t`. Code_Aster tests: `ssnv147a`, `ssnv168a`,
`ssls126b`, `ssnl134a`, `ssnl137a`.

<a id="fr-08"></a>
### FR-08 · Local approach to fracture: Beremin, Rice-Tracey, Bordet

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | High | S | 1 | none | [CL-01](#cl-01), [EL-03](#el-03) | none |

**Why.** Failure probability by cleavage and void growth from ordinary elastoplastic results. Short to write, useful
for pressure vessel steels, and needed to interpret [CL-09](#cl-09).

**Origin.** [Beremin 1983](#ref-beremin1983), [Rice & Tracey 1969](#ref-ricetracey1969), [Bordet
2005](#ref-bordet2005). Code_Aster: `POST_ELEM` options `WEIBULL` and `RICE_TRACEY`, `POST_BORDET`; newer
`POST_BEREMIN` with a threshold.

**Formulation**

```text
Weibull stress:   sw = [ sum over plastic points of  max_t(s1)^m V_i / V_0 ]^(1/m)
probability:      P = 1 - exp( -(sw / s_u)^m ),      threshold form replaces s1 by (s1 - s_th)
void growth:      ln(R/R0) = integral 0.283 exp( 1.5 s_m / J ) dp
Bordet:           couples nucleation and propagation; replaces the sum by a time integral of dp-weighted terms
```

**Design.** `LocalApproachFractureProcess` in SMA, on a sub model part, evaluated at each output time, with table
output. A second tool fits `m` and `s_u` to a set of tests by maximum likelihood with censored data.

**Steps**

1. Weibull stress with history maximum and plastic zone filter. *Check:* uniform stress case below; symmetric model
   factor.
2. Rice-Tracey. *Check:* constant triaxiality values below.
3. Bordet. *Check:* reduces to Beremin in the limit given in the paper.
4. Averaging over blocks of a fixed size. *Check:* less dependence on the mesh at a crack tip.
5. Parameter fit. *Check:* recovers parameters from synthetic samples within the confidence interval.

**Validation.** Uniform stress: `sw = s1 (V/V_0)^(1/m)`, so a factor 1.3689 for `V/V_0` = 1000, `m` = 22. Growth rate
`d ln R / dp` = 0.4666, 1.2683 and 25.475 for triaxiality 1/3, 1 and 3. Code_Aster tests: `ssnv148a`, `zzzz268a`.

<a id="fr-09"></a>
### FR-09 · Uniaxial fatigue post-processing

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA, CLA | High | S | 1 | none | none | [FR-10](#fr-10) |

**Why.** Every design office checks fatigue from stress histories. CLA has a fatigue law inside the material, but
Kratos has no cycle counting or damage sum for a computed history.

**Origin.** ASTM E1049 rainflow; Basquin, Coffin-Manson, Miner. Code_Aster: `POST_FATIGUE`, `CALC_FATIGUE`.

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
```

**Design.** `RainflowCounter` in C++ (streaming, so only turning points are stored); `FatiguePostProcess` that
collects a chosen scalar at integration points or nodes, or combines modal results from [DY-02](#dy-02) and unit load
cases with load histories. Output `FATIGUE_DAMAGE` and life. Allowable curves are given by the user.

**Steps**

1. Counting. *Check:* the ASTM example below; invariance to refining the history.
2. Damage with S-N and strain-N curves. *Check:* constant amplitude against the closed form.
3. Mean stress and notch corrections. *Check:* published worked examples.
4. Process on a finite element result. *Check:* memory use for 1e6 points; result equals offline counting.
5. Linear superposition of unit cases. *Check:* equals the direct transient.
6. Link with the CLA law: replace its three-point tracking by the counter as an option. *Check:* existing tests
   unchanged when off.

**Validation.** ASTM sequence `-2, 1, -3, 5, -1, 3, -4, 4, -2`: ranges 3, 4, 6, 8, 9 with counts 0.5, 1.5, 0.5, 1.0,
0.5. Code_Aster tests: `szlz101a`, `szlz105a`, `szlz106a`, `szlz108a`, `szlz109a`.

<a id="fr-10"></a>
### FR-10 · Multiaxial and critical-plane fatigue

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA, CLA | Medium | M | 2 | [FR-09](#fr-09) | [CL-01](#cl-01) | none |

**Why.** Combined bending and torsion, contact and rotating principal axes make uniaxial methods wrong.

**Origin.** [Dang Van 1999](#ref-dangvan1999), [Fatemi & Socie 1988](#ref-fatemisocie1988), Findley, Matake.
Code_Aster: criteria `MATAKE_MODI_AC`, `MATAKE_MODI_AV`, `DANG_VAN_MODI_AC`, `DANG_VAN_MODI_AV`, `FATESOCI_MODI_AV`.

**Formulation**

```text
Dang Van:      max_t [ tau(t) + a p(t) ] <= b,   a = 3 ( t_-1 / f_-1 - 1/2 ),  b = t_-1
               tau(t): shear of the deviator measured from the centre of the smallest enclosing hypersphere
Fatemi-Socie:  (d_gamma/2) (1 + k s_n,max / s_y) = (t_f'/G)(2N)^b + g_f'(2N)^c      on the worst plane
variable amplitude: rainflow on the shear in each plane, sum the damage, take the plane with the largest sum
```

The shear amplitude on a plane is the radius of the smallest circle that encloses the path of the shear vector
(Welzl's algorithm).

**Steps**

1. Smallest enclosing circle and hypersphere. *Check:* random point sets against a brute-force solution.
2. Plane search: coarse grid on the half sphere, then local refinement. *Check:* pure torsion and tension planes to
   0.5 degree.
3. Dang Van. *Check:* pure bending gives `f_-1`, pure torsion gives `t_-1`.
4. Fatemi-Socie with a cyclic law. *Check:* 90 degree out-of-phase life shorter than in-phase.
5. Variable amplitude per plane. *Check:* reduces to [FR-09](#fr-09) for uniaxial load.
6. Speed: skip points that a cheap bound shows harmless. *Check:* same critical point.

**Validation.** Out-of-phase tension-torsion data of [Fatemi & Socie 1988](#ref-fatemisocie1988). Code_Aster tests:
`sslv135`, `sdlv129a`, `szlz107a`.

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
| TODO | Dam, Poro | Medium | M | 3 | [FR-03](#fr-03) | none | none |

**Why.** Contraction and foundation joints control the safety of concrete dams. They open, slide, wear, and carry
water pressure.

**Origin.** Code_Aster: `JOINT_MECA_RUPT`, `JOINT_MECA_FROT`, `JOINT_BANDIS`, newer `JOINT_MECA_ENDO`; [Bandis
1983](#ref-bandis1983) for normal closure.

**Kratos today.** Poro has coupled interface elements and Mohr-Coulomb cohesive laws. Dam has interface elements
without pressure.

**Formulation**

```text
friction:      |t_s| <= c - t_n tan(phi), tension cut-off, sawing and grouting change the initial opening
closure:       s_n = K_ni w / (1 - w/w_max)                                      hyperbolic
flow:          q = - ( max(w, w_min)^3 / (12 mu) ) grad p,      uplift: t_total = t_eff - b p n
damage:        cohesion lost with normalised opening and slip
```

**Steps.** Law with closure and friction with consistent tangent; pressure coupling in one-way and two-way forms;
construction events (grouting, sawing) as processes; Dam example with uplift. *Checks:* cube law flow rate; closure
curve; no water flow through a closed grouted joint.

**Validation.** Code_Aster tests: `ssnp162`, `wtnp125a`. ICOLD benchmark cases for gravity dams.

<a id="track-dy"></a>
## 7.4 Dynamics and seismic (DY)

Kratos computes modes, direct and modal harmonic response, and transient response with several integrators. It has no
earthquake engineering tools: no response spectra, no accelerogram processing, no incident waves and no
substructuring.

<a id="dy-01"></a>
### DY-01 · Response-spectrum analysis

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | High | M | 1 | [FND-13](#fnd-13) | [DY-03](#dy-03) | none |

**Why.** It is the standard seismic design method, required by most codes. It is a post-processing of modes, so its
cost is small.

**Origin.** [Der Kiureghian 1981](#ref-derkiureghian1981), [Wilson 1981](#ref-wilson1981), [Gupta
1990](#ref-gupta1990). Code_Aster: `COMB_SISM_MODAL` (theory manual R4.05.03). Newer versions add the NRC grouping,
ten-percent and double-sum rules and a signed CQC.

**Kratos today.** Nothing. The data come from [FND-13](#fnd-13).

**Formulation.** For mode `i`, direction `k`, any linear response `R` (displacement, force, stress):

```text
R_ik = Gamma_ik  R(phi_i)  Sa_k(f_i, z_i) / w_i^2
CQC:  R_k^2 = sum_i sum_j rho_ij R_ik R_jk
      rho_ij = 8 sqrt(z_i z_j) (z_i + r z_j) r^(3/2) / [ (1-r^2)^2 + 4 z_i z_j r (1+r^2) + 4 (z_i^2 + z_j^2) r^2 ],  r = w_j/w_i
      equal damping:  rho = 8 z^2 (1+r) r^(3/2) / [ (1-r^2)^2 + 4 z^2 r (1+r)^2 ]
SRSS: rho = identity;   others: absolute sum, ten percent, double sum with duration, Gupta split
missing mass:  R_ps,k = R( psi_k - sum_i Gamma_ik phi_i / w_i^2 ) * ZPA_k         psi_k = K^-1 M r_k
directions:    sqrt(sum R_k^2),  or  max over permutations of  +-R_1 +-0.3 R_2 +-0.3 R_3  (0.4 in some codes)
multi-support: per support group, using the static modes psi_s of unit support motions, combined with or without correlation;
               the differential anchor motion is a separate static part
```

The Gupta rule splits each response into a damped-periodic and a rigid part between two key frequencies.

Combine **after** computing the requested quantity, never on displacements first: internal forces of a combined
displacement are wrong.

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
    "directional_combination": {"type": "newmark", "factor": 0.3},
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
6. Other rules. *Check:* identical results for well separated modes.
7. Multi-support excitation. *Check:* equal motion of all supports recovers the single-support result.
8. Signed results: sign of the dominant mode. *Check:* moment and axial force remain compatible in one test section.

**Validation.** CQC coefficients for 5 % damping and `r` = 0.95, 0.9, 0.8 and 0.5: 0.7914, 0.4730, 0.1656, 0.0185. A
response spectrum result must be close to the mean peak of transient runs with ten matching accelerograms from
[DY-03](#dy-03). Code_Aster tests: `sdld30a`, `sdld301a`, `sdld33a`, `sdll23a`. See the warning on version 13 in
[section 3](#method).

<a id="dy-02"></a>
### DY-02 · Transient analysis on a modal basis with local nonlinearities

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | High | M | 2 | [FND-13](#fnd-13) | [EL-07](#el-07) | none |

**Why.** Long transients of nearly linear structures with a few shocks, gaps, friction points or dampers run orders of
magnitude faster on a modal basis: pipework, spent-fuel racks, equipment, pounding.

**Origin.** Code_Aster: `DYNA_VIBRA` on a modal basis (theory manuals R5.06.01, R5.06.03, R5.06.04) with shock,
friction, buckling and wear.

**Formulation**

```text
m_i q_i'' + c_i q_i' + k_i q_i = phi_i^T [ f(t) + f_nl(u_loc, v_loc, t) ],    u_loc = sum_i phi_i(node) q_i
relative motion under support acceleration:  phi_i^T f = - m_i Gamma_i a_g(t)
shock:     g = gap - relative normal displacement;   Fn = < - k_n g - c_n g' >+ when g < 0
friction:  sticking spring k_t with memory, limited by mu Fn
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
6. Basis enrichment. *Check:* contact force error with and without static modes.
7. Event output: impact times, impulses, wear work (Archard).

**Validation.** Code_Aster tests: `sdld21a`, `sdld103a`, `sdld325a`, `sdnd104a` (wear), `sdnd105a`, `sdnd107a`.

<a id="dy-03"></a>
### DY-03 · Accelerograms and signal tools

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | High | S | 1 | none | none | [DY-12](#dy-12) |

**Why.** Every seismic transient starts with a ground motion that must be read, corrected, checked against a spectrum,
or generated.

**Origin.** Code_Aster: `CALC_FONCTION` (spectra, baseline, power density), `GENE_ACCE_SEISME`. Theory: [Nigam &
Jennings 1969](#ref-nigamjennings1969), [Gasparini & Vanmarcke 1976](#ref-gasparinivanmarcke1976), [Boore
2003](#ref-boore2003).

**Formulation**

```text
spectrum:      exact recurrence for a linear oscillator and piecewise-linear acceleration
Arias:         Ia = pi/(2g) integral a^2 dt;     CAV = integral |a| dt
baseline:      remove a fitted polynomial from velocity, then band-pass (zero-phase Butterworth)
generation:    a(t) = env(t) sum_k sqrt(2 S(w_k) dw) cos(w_k t + phase_k),  random phases
spectrum fit:  S(w) <- S(w) [ target(w) / computed(w) ]^2, iterate; or wavelet adjustment in time that keeps the record's character
stochastic:    evolutionary density with moving central frequency (Kanai-Tajimi filter with a low-frequency cut)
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
6. Three components with controlled correlation, and time lag for multi-support input.
7. Base acceleration process. *Check:* relative and absolute formulations give the same stress.

**Validation.** `a = a0 sin(2 pi f t)` over a whole number of cycles and duration `T`: `Ia = pi a0^2 T / (4 g)`,
`CAV = 2 a0 T / pi`. Code_Aster tests: `zzzz317a`, `zzzz317e`, `sdlv135a`.

<a id="dy-04"></a>
### DY-04 · Absorbing boundaries, incident waves, domain reduction

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA, Geo | High | L | 2 | none | [DY-03](#dy-03), [DY-12](#dy-12) | [DY-15](#dy-15) |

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
PML:                stretched coordinates in a layer; displacement form with extra history (stress and strain integrals)
```

`u0` is the free-field motion: analytical for plane waves in a layered half-space, or from [DY-12](#dy-12), or from a
larger regional model.

**Design.** `AbsorbingBoundaryCondition` in SMA (2D2N, 2D3N, 3D3N, 3D4N, 3D6N, 3D8N) with a damping matrix, properties
from the parent element, and an optional spring part. `ApplyIncidentWaveProcess`, `DomainReductionProcess` that loads
the element layer. Works with the Bossak and explicit schemes. Geo reuses the wave processes.

**Steps**

1. Viscous condition. *Check:* a pulse in a bar leaves with a reflected amplitude below 1 %.
2. Compliant base. *Check:* values below.
3. Oblique plane waves P and SV with the free-surface reflections. *Check:* field in a homogeneous half-space against
   the closed form.
4. Free-field sides. *Check:* a flat layered site behaves as a column at every point.
5. Domain reduction. *Check:* zero motion outside the layer for a model without structure.
6. PML in 2D frequency domain, then in time. *Check:* point load on a half-space against a large mesh; stable for long
   runs.
7. Reaction to static load: provide the static-to-dynamic change of boundary conditions between stages.

**Validation.** Elastic column, upward shear wave of amplitude `A`: surface amplitude `2A`, arrival time `H/Vs`.
Code_Aster tests: `sdlv120a`, `sdlv121a`, `wdnp102a`.

**Risks.** Split into two pull requests at least: steps 1 to 4, then 5 to 7.

<a id="dy-05"></a>
### DY-05 · Quadratic eigenproblem and complex modes

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA, LinSolvers | Medium | M | 2 | [FND-13](#fnd-13) | [DY-07](#dy-07) | [DY-11](#dy-11) |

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

<a id="dy-06"></a>
### DY-06 · Craig-Bampton, superelements, cyclic symmetry

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | High | L | 3 | [FND-13](#fnd-13) | none | [DY-15](#dy-15) |

**Why.** Large assemblies: compute each part once, reduce it, join the parts. It also gives reusable superelements and
cyclic symmetry for wheels and turbines.

**Origin.** [Craig & Bampton 1968](#ref-craigbampton1968), MacNeal. Code_Aster: `DEFI_BASE_MODALE`, `MACR_ELEM_DYNA`,
`ASSE_MAILLAGE`, `MODE_ITER_CYCL` (R4.06.02 to R4.06.04).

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

<a id="dy-07"></a>
### DY-07 · Hysteretic and viscoelastic damping in frequency

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | M | 2 | [FND-06](#fnd-06) | none | none |

**Why.** Rubber and constrained-layer damping cannot be represented by Rayleigh coefficients. In frequency response
their stiffness is complex and depends on frequency.

**Origin.** Code_Aster: `AMOR_HYST`, `DYNA_VISCO`; test `sdll151a`.

**Formulation**

```text
hysteretic:      K* = K (1 + i eta)                                   per material
viscoelastic:    K*(w) = sum_m ( E_m'(w) + i E_m''(w) ) K_m           K_m: matrix of part m for unit modulus
modal estimate:  eta_i = sum_m eta_m (phi_i^T K_m phi_i) / (phi_i^T K phi_i),   z = eta / 2
nonlinear eigenvalue: iterate on E(w_i) for each mode
master curve:    fractional or Prony model fitted to data, with temperature shift
```

**Design.** Property `LOSS_FACTOR` or a law with `STORAGE_MODULUS_TABLE` and `LOSS_FACTOR_TABLE`. The direct harmonic
strategy keeps one real matrix per viscoelastic part and combines them at each frequency, so assembly is done once.

**Steps**

1. Constant loss factor per property. *Check:* below.
2. Frequency-dependent moduli. *Check:* single oscillator with a Zener material against the closed form.
3. Modal strain energy estimate. *Check:* within a few percent for small damping.
4. Iterated modes. *Check:* sandwich beam from the literature.
5. Conversion to a time-domain Prony series ([CL-17](#cl-17)). *Check:* frequency and time results agree.

**Validation.** One degree of freedom at resonance: amplitude `F / (eta k)`, phase -90 degrees.

<a id="dy-08"></a>
### DY-08 · Random vibration

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | M | 2 | [FND-13](#fnd-13) | [DY-03](#dy-03), [FR-09](#fr-09) | none |

**Why.** Wind, traffic, launch and turbulence loads are known through their spectral density. Mean square stress and
fatigue follow directly in the frequency domain.

**Origin.** Code_Aster: `DYNA_ALEA_MODAL`, `POST_DYNA_ALEA`. Fatigue in the frequency domain: [Dirlik
1985](#ref-dirlik1985).

**Formulation**

```text
S_uu(w) = H(w) S_ff(w) H(w)^*,     H from modes;   S_ff may be a full matrix (correlated loads)
moments:  m_n = integral w^n S dw,   rms = sqrt(m_0),   zero up-crossing rate v = sqrt(m_2/m_0) / (2 pi)
peak:     g = sqrt(2 ln(v T)) + 0.5772 / sqrt(2 ln(v T))                 Davenport
fatigue, narrow band:  D = v T / A (sqrt(2) rms)^m Gamma(1 + m/2);   Dirlik formula for wide band
von Mises stress:      quadratic form of the covariance matrix of the stress components
```

**Steps**

1. Modal transfer functions and response density. *Check:* white noise below.
2. Correlated loads and base motion. *Check:* full correlation equals one load.
3. Moments, peak factors. *Check:* against long simulated histories from [DY-03](#dy-03).
4. Stress and von Mises rms. *Check:* uniaxial case.
5. Fatigue. *Check:* below; Dirlik against rainflow ([FR-09](#fr-09)) on simulated histories.
6. Wind and rough-road input tables.

**Validation**

- Base acceleration as white noise with two-sided density `S0` (per rad/s): `rms = sqrt( pi S0 / (2 z w0^3) )` =
  0.12582 for `S0` = 1, 2 Hz, 5 %.
- Narrow-band damage 0.0423 for `rms` = 50 MPa, `m` = 5, `A` = 1e15, `v` = 2 Hz, `T` = 3600 s.
- Code_Aster tests: `sdld101a`, `sdld23a`, `zzzz180a`.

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
6. Reuse in Dam: reservoir modes, and gravity from input.

**Validation.** Closed tube, `c` = 343 m/s, `L` = 1 m: 171.5, 343.0, 514.5 Hz. Code_Aster tests: `ahlv100a`,
`adlv100a` (13.8285 Hz), `fdlv101a` (1.696 and 4.128 Hz).

<a id="dy-10"></a>
### DY-10 · Implicit integrators and modal damping

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | Core, SMA | Medium | M | 2 | [FND-13](#fnd-13) | none | none |

**Why.** Kratos has Newmark, Bossak and BDF schemes. Problems with contact and long earthquakes gain from controlled
dissipation and from damping given mode by mode.

**Origin.** Generalised-alpha [Chung & Hulbert 1993](#ref-chunghulbert1993); TR-BDF2 [Bathe 2005](#ref-bathe2005);
energy-conserving form [Krenk 2006](#ref-krenk2006). Code_Aster: `NEWMARK`, `HHT`, `DIFF_CENT`, `TCHAMWA`, newer
`NOHHT` and TR-BDF2.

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

**Validation.** `r = 0.8` gives `am` = 0.3333, `af` = 0.4444, `g` = 0.6111, `b` = 0.3086. Measured numerical damping
and period error against the published curves.

<a id="dy-11"></a>
### DY-11 · Rotordynamics

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | M | 3 | [DY-05](#dy-05) | none | none |

**Why.** Shafts, turbines and machine tools: whirling frequencies change with speed.

**Origin.** Code_Aster: gyroscopic matrices, `CALC_MODE_ROTATION`, bearing laws; tests `sdll123a` to `sdll129a`.

**Formulation**

```text
fixed frame:   M q'' + ( C + W G ) q' + ( K + W' G ) q = f(t),     G skew-symmetric
disc:          G couples the two tilt rotations with the polar inertia Ip
rotating frame (any solid):  + 2 W integral rho N^T [e x] N  (Coriolis)  - W^2 integral rho N^T N  (spin softening) + centrifugal prestress
unbalance:     f = m e W^2 ( cos W t, sin W t )
bearings:      8 coefficients (k and c) as functions of speed
```

**Steps**

1. Gyroscopic matrix for beam sections and discs. *Check:* skew symmetry; values below.
2. Campbell diagram by a loop over speeds with mode tracking (uses the MAC of [DY-13](#dy-13)). *Check:* forward and
   backward branches.
3. Unbalance response and critical speeds. *Check:* Jeffcott rotor.
4. Bearing tables and stability. *Check:* onset speed of instability in a published case.
5. Rotating-frame solids with [PP-03](#pp-03) prestress. *Check:* same frequencies as the beam model, shifted by the
   rotation speed.

**Validation.** Disc tilting on a spring, thin disc `Ip = 2 Id`, 10 Hz at rest, spinning at 50 Hz: whirl frequencies
`A +- sqrt(A^2 + k/Id)` with `A = Ip W / (2 Id)`, so -0.990 Hz and 100.990 Hz.

<a id="dy-12"></a>
### DY-12 · Equivalent-linear soil column

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA, Geo | Medium | S | 2 | [DY-03](#dy-03) | [CL-14](#cl-14) | none |

**Why.** The usual first step for a site: filter the rock motion through soil layers and get strain-compatible
properties. Also feeds [DY-04](#dy-04).

**Origin.** Schnabel, Lysmer and Seed (SHAKE) [Schnabel 1972](#ref-schnabel1972). Code_Aster: `DEFI_SOL_EQUI`, tests
`sdnx100e`, `sdnx100h`.

**Formulation**

```text
each layer:  u = A exp(i k* z) + B exp(-i k* z),   k* = w / Vs*,   Vs* = sqrt( G (1 + 2 i xi) / rho )
transfer between layers by continuity of displacement and stress; outcrop or within motion at the base
iterate:  g_eff = 0.65 max |g(t)|  ->  G(g_eff), xi(g_eff)  until change < 5 %, about 10 iterations
```

**Design.** Pure Python and NumPy next to [DY-03](#dy-03). Curves by table, with a few published sets. Output: motion
at any depth, and `G`, `xi`, Rayleigh coefficients per layer as Kratos properties.

**Steps.** Linear transfer function; deconvolution; iteration; export to a model part. *Checks:* value below; surface
to base and back recovers the input; a published SHAKE example.

**Validation.** Uniform layer, `H` = 30 m, `Vs` = 200 m/s, 5 % damping, rigid base: peak amplification 12.77 near
`Vs/(4H)` = 1.667 Hz (approximation `2/(pi xi)` = 12.73).

<a id="dy-13"></a>
### DY-13 · Test-analysis correlation: MAC and expansion

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA, SysId | Medium | S | 2 | [FND-13](#fnd-13) | none | none |

**Why.** Comparing computed modes with measured ones is needed for model updating, which SysId now addresses only for
static measurements.

**Origin.** [Allemang & Brown 1982](#ref-allemangbrown1982). Code_Aster: `MAC_MODES`, `CALC_ESSAI`, `PROJ_MESU_MODAL`;
tests `sdls112a`, `sdll137a`, `sdld107a`.

**Formulation**

```text
MAC_ij = |a_i^H b_j|^2 / ( a_i^H a_i  b_j^H b_j ),   weighted form uses M
expansion:  q = argmin | P Phi q - y |^2 + reg |q|^2,     u = Phi q       P: sensors (position, direction)
frequency sensitivity:  d(w_i^2)/dp = phi_i^T ( dK/dp - w_i^2 dM/dp ) phi_i / m_i
```

**Steps**

1. MAC and pairing. *Check:* identity for a set with itself; tracks modes that swap order.
2. Sensor projection reusing the SysId sensor classes. *Check:* interpolated value inside an element.
3. Expansion. *Check:* recovers a full mode from a few sensors with noise; error estimate.
4. UNV import of measured modes. *Check:* a sample file.
5. Eigenfrequency response function for SysId with the sensitivity above. *Check:* finite differences; repeated
   eigenvalues raise a clear message.

**Validation.** Updating the stiffness of one part of a beam from three synthetic frequencies.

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
| TODO | SMA | Low | XL | 4 | [DY-04](#dy-04), [DY-06](#dy-06) | none | none |

**Why.** Frequency-dependent soil stiffness for nuclear and heavy foundations. Specialised, and overlaps with
[DY-04](#dy-04).

**Origin.** Code_Aster delegates it to the boundary element code MISS3D (`CALC_MISS`). Incoherent motion: [Luco & Wong
1986](#ref-lucowong1986).

**Formulation.** `[ K_s - w^2 M_s + Z(w) ] u_b = Z(w) u_free(w)`, with `Z` the impedance of the foundation, from an
external tool, tables, or a cone model. Incoherency: `exp( -(a w d / Vs)^2 )` between two points at distance `d`, then
decomposition in a few independent patterns.

**Steps.** Read impedance tables; solve with the superelement of [DY-06](#dy-06) in frequency; return to time by
Fourier transform; cone models for circular foundations; incoherency. *Checks:* rigid mass on a half-space; coherent
limit; coherency of 0.334 for `a` = 0.2, 5 Hz, `d` = 50 m, `Vs` = 300 m/s.

**Risks.** Writing a boundary element code for layered soil is out of scope.

<a id="dy-16"></a>
### DY-16 · Reduced frequency sweeps with a greedy basis

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | ROM, SMA | Medium | M | 3 | [FND-06](#fnd-06) | [DY-07](#dy-07), [DY-09](#dy-09) | none |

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

<a id="track-el"></a>
## 7.5 Structural elements (EL)

<a id="el-01"></a>
### EL-01 · Fibre section and section solver for beams

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA, CLA | High | M | 1 | [CL-04](#cl-04) | none | [EL-02](#el-02), [EL-10](#el-10) |

**Why.** Frames in reinforced concrete and steel under earthquake or fire need a section that yields point by point.
Kratos beams take a generalised law already, so the missing part is the section.

**Origin.** [Spacone 1996](#ref-spacone1996). Code_Aster: `POU_D_EM`, `POU_D_TGM`, `DEFI_GEOM_FIBRE`, and
`MACR_CARA_POUTRE` for section constants.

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

<a id="el-02"></a>
### EL-02 · Beam with warping and general section properties

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | M | 3 | [EL-01](#el-01) | none | none |

**Why.** Open thin-walled steel sections twist and warp; without warping, lateral buckling loads are wrong.

**Origin.** Vlasov theory. Code_Aster: `POU_D_TG`, `POU_D_TGM`; newer `POU_D_SQUE`.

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

<a id="el-03"></a>
### EL-03 · Three-field u-p-theta solid with log strain

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | High | L | 3 | [FND-10](#fnd-10) | none | [NU-05](#nu-05) |

**Why.** Metal plasticity at large strain, and soft tissue or rubber, lock with ordinary elements. Kratos has mixed
elements for this, but most are for small strain or not designed for laws written in log strain.

**Origin.** [Taylor 2000](#ref-taylor2000), [Simo & Taylor & Pister 1985](#ref-simotaylorpister1985). Code_Aster:
`3D_INCO_UPG` with `GDEF_LOG`; tests `ssnv231`, `ssnv112k`, `sslv130`.

**Kratos today.** `total_lagrangian_q1p0_mixed_element.h`, `total_lagrangian_mixed_volumetric_strain_element.h`, the
small-displacement mixed families, B-bar. Check which already cover quadratic simplices with an inf-sup stable pair.

**Formulation.** Fields `u`, pressure `p`, volumetric log strain `th`; `E` from [FND-10](#fnd-10):

```text
E* = E_dev + (th/3) I ,    (T, D) = law( E* ),    Tm = tr T / 3
u:   integral ( T_dev + p I ) : dE(du) dV = external work
p:   integral ( tr E - th ) dp dV = 0
th:  integral ( Tm - p ) dth dV = 0
spaces: P2 - P1 - P1 (nodal), or P2+ - P1 discontinuous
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

<a id="el-04"></a>
### EL-04 · Eight-node solid-shell

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | L | 3 | [FND-10](#fnd-10) | none | none |

**Why.** One element for thin and thick parts, with solid connections and 3D laws, no rotations. Useful for contact on
both faces.

**Origin.** [Abed & Meraim & Combescure 2009](#ref-abedmeraimcombescure2009). Code_Aster: the `SHB` family (6, 8, 15
and 20 nodes); newer `COQUE_SOLIDE` with a ninth node for pinching.

**Kratos today.**
`applications/StructuralMechanicsApplication/custom_elements/solid_elements/solid_shell_element_sprism_3D6N.h` (six
nodes, needs neighbours). Processes to make solid-shell meshes from shells exist.

**Formulation.** One integration point in the plane and `n >= 5` through the thickness; strain projected to remove
shear and membrane locking; six hourglass modes controlled with an assumed strain, in a corotational frame. Plasticity
works per point with the 3D law.

**Alternative.** Full in-plane integration with ANS and EAS terms: heavier, no hourglass parameters. Decide after
step 1.

**Steps**

1. Literature benchmark of both options in a small prototype. *Check:* patch tests, pinched cylinder, Scordelis-Lo
   roof, twisted beam.
2. Linear element. *Check:* eigenvalues: six zero modes only.
3. Corotational and total Lagrangian forms. *Check:* large bending of a cantilever; post-buckling of a cylinder.
4. Plasticity. *Check:* thickness points converge; springback of a bent strip.
5. Mass matrix and critical step for explicit use.
6. Pressure and contact on both faces. *Check:* thickness pinching.

**Validation.** Code_Aster tests: `ssls123a`, `ssls125a`, `ssls133a`, `ssns101a`.

<a id="el-05"></a>
### EL-05 · Reinforcement grids

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA, CLA | Medium | M | 2 | [CL-04](#cl-04) | [CL-16](#cl-16) | none |

**Why.** Reinforcement mats in shells and walls: one direction of steel per layer, at some offset.

**Origin.** Code_Aster: `GRILLE_EXCENTRE`, `GRILLE_MEMBRANE`.

**Kratos today.** Membranes and layered shells; serial-parallel mixture in solids. No unidirectional membrane.

**Formulation**

```text
strain along the bars:  e = d . ( E + h K ) . d      d: direction in the tangent plane, h: offset
N = As sig(e) d (x) d,   M = h N                     As: steel area per unit width
```

**Design.** Three ways to use it: `UnidirectionalMembraneLaw` in the existing membrane element (nodes shared with a
solid face); a layer in the shell section; an embedded version without shared nodes, tied by interpolation
(constraints) for surface meshes inside solids.

**Steps.** Law; shell layer with offset; embedded option; bond-slip as an extension with [FR-03](#fr-03). *Checks:*
two orthogonal mats at 45 degrees give the hand value of shear stiffness; bending of a doubly reinforced strip;
embedded and shared-node versions agree.

**Validation.** Cracked reinforced panel in tension: stiffness between bare steel and the uncracked section.

<a id="el-06"></a>
### EL-06 · Prestressing tendons

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | High | M | 2 | none | [CL-04](#cl-04), [CL-07](#cl-07) | none |

**Why.** Prestressed bridges, tanks and containment vessels. Users now impose the force by hand and must compute
losses outside Kratos.

**Origin.** EN 1992-1-1 section 5.10. Code_Aster: `DEFI_CABLE_BP`, `CALC_PRECONT`; tests `ssnv137a`, `ssnv164a` to
`d`, `sslv115a`, `ssls137`.

**Kratos today.**
`applications/ConstitutiveLawsApplication/python_scripts/set_up_pre_stressed_oriented_composite_materials.py` imposes
a prestrain in solids crossed by tendons, through the mixture law. No losses, no tensioning sequence.

**Formulation**

```text
friction:       P(x) = P0 exp( - mu ( th(x) + k x ) )       th: cumulated angle
anchorage slip: find w with  integral_0^w ( P - P_after ) / (E A) dx = slip;   P_after mirrors P about P(w)
relaxation:     EN 1992-1-1 3.3.2 classes 1 to 3
elastic, creep and shrinkage losses follow from the model once the tendon is bonded
coupling:       tendon nodes tied to the host element by its shape functions (linear constraints), eccentricity included for shells
```

*Tensioning in stages.* During jacking the tendon has no stiffness and pushes on the concrete with the known force
distribution; then it is anchored and becomes an active truss. This avoids the elastic loss that would appear if
stiffness were active during jacking.

**Design.** `PrestressingTendonProcess`: reads a polyline or spline, meshes trusses, finds host elements with
`kratos/utilities/binbased_fast_point_locator.h`, creates `MasterSlaveConstraint` objects, computes the force profile,
and handles the stages. Uses existing truss elements with an initial stress.

**Steps**

1. Geometry and angles. *Check:* circular arc.
2. Losses by friction and slip. *Check:* below, and equilibrium of slip.
3. Coupling. *Check:* force and moment resultants on the concrete are zero for a closed tendon system.
4. Two-stage tensioning. *Check:* final tendon force equals the computed one to 0.1 %.
5. Several tendons in sequence. *Check:* elastic shortening loss of the first tendons by hand.
6. Relaxation, creep and shrinkage with [CL-07](#cl-07). *Check:* long-term loss against the code formula.
7. Unbonded option: slip along the duct with one force unknown per tendon.

**Validation.** `mu` = 0.2, `k` = 0.01 per m, 20 m, 0.5 rad: `P/P0` = 0.8694. Simply supported beam with a parabolic
tendon: equivalent load `8 P e / L^2`.

<a id="el-07"></a>
### EL-07 · General discrete element with nonlinear laws

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | M | 2 | none | none | none |

**Why.** Connections, bearings, isolators, stops, soil springs. One element with a law per direction covers them all.

**Origin.** Code_Aster: `DIS_T`, `DIS_TR` with laws `DIS_CHOC`, `DIS_ECRO_TRAC`, `DIS_VISC`, `DIS_BILI_ELAS`,
`DIS_GOUJ2E_PLAS`; newer `CHOC_ENDO`, `FONDATION`, `DASHPOT`.

**Kratos today.** `BushingElement3D2N` and `SpringDamperElement` in
`applications/StructuralMechanicsApplication/custom_elements/nodal_elements/`; stiffness is linear or a table, with no
history.

**Formulation**

```text
local frame R;  d = R (u2 - u1) with rigid offsets;   F = law(d, v, history),   K = dF/dd,  C = dF/dv
laws: general 12x12 matrix · elastic-plastic with kinematic hardening · gap and friction · v^a damper · Zener ·
      bilinear isolator with coupled horizontal directions (Bouc-Wen) · friction pendulum: F = N u/R + mu(v) N sign(v) ·
      foundation macro-element with uplift and bearing capacity
```

**Design.** `DiscreteElement3D2N` and a one-node version, with a constitutive law of strain size 6 (relative
displacement and rotation). The laws are ordinary Kratos laws, so the driver of [FND-07](#fnd-07) tests them, and
[DY-02](#dy-02) reuses them.

**Steps**

1. Element with a full matrix and offsets. *Check:* equals the bushing element; rigid motion gives no force.
2. Gap and friction. *Check:* energy lost per friction cycle `4 mu N d`.
3. Plastic and Bouc-Wen. *Check:* loop area; circular path in the plane.
4. Rate laws. *Check:* tangent with respect to velocity in the Bossak scheme.
5. Friction pendulum. *Check:* period `2 pi sqrt(R/g)`.
6. Foundation macro-element. *Check:* uplift moment `N B / 6` for a strip on an elastic base.
7. Large rotation of the frame. *Check:* a rotating element keeps its force in the local frame.

**Validation.** One-dimensional impact of a mass on a gap spring against the exact solution. Isolated mass on four
pendulum bearings: base shear and residual displacement against a published test. Code_Aster tests: `sdnd105a`,
`sdnd107a`.

<a id="el-08"></a>
### EL-08 · Hybrid high-order elements

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA (new app possible) | Medium | XL | 4 | [FND-08](#fnd-08), [FND-10](#fnd-10) | none | none |

**Why.** Arbitrary order, any polygon, no volume locking, local equilibrium. Recent versions of code_aster offer it
for elasticity, plasticity and heat.

**Origin.** [Di Pietro & Ern 2015](#ref-dipietroern2015), [Abbas & Ern & Pignet 2019](#ref-abbasernpignet2019). Newer
code_aster: `3D_HHO`, `PLAN_HHO`, `AXIS_HHO`, `GRAD_HHO`.

**Formulation.** Unknowns are polynomials of order `k` on faces and on the cell. Cell unknowns are condensed. A
gradient is reconstructed in the cell:

```text
( G(v), tau )_T = ( grad v_T, tau )_T + ( v_F - v_T, tau n )_dT      for all tau of order k
energy = sum_T  integral W( I + G(u) ) + beta mu / h | S(u) |^2_dT
convergence: h^(k+1) in energy norm, h^(k+2) in displacement
```

**Kratos fit.** Degrees of freedom sit on faces, while Kratos stores them on nodes. Two ways: an auxiliary mesh whose
nodes are the faces, holding several scalar unknowns each; or the master entity feature if it becomes available. This
is the main design question.

**Steps.** Feasibility note on face unknowns; Poisson equation in 2D; elasticity with condensation; plasticity with
the integrator; log strain; tools for loads, output and contact. *Checks:* convergence rates; quasi-incompressible
Cook's membrane; iteration counts as in [Abbas & Ern & Pignet 2019](#ref-abbasernpignet2019).

**Risks.** Processes that read nodal displacement will not work on face unknowns. Decide on a stand-alone application
before starting.

<a id="el-09"></a>
### EL-09 · Axisymmetric shell and Fourier harmonics

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Low | M | 4 | none | none | none |

**Why.** Tanks, pipes and cooling towers can be solved as lines, and non-axisymmetric loads as a sum of harmonics.

**Origin.** Code_Aster: `COQUE_AXIS`, `AXIS_FOURIER`.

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

**Origin.** Code_Aster: `TUYAU_3M`, `TUYAU_6M`; tests `ssll106a`, `ssnl117a`.

**Formulation.** Beam kinematics plus Fourier modes of the wall displacement around the section, up to order 3 or 6;
integration through the wall and around the circumference with 2D laws.

**Steps.** First provide elbow flexibility and stress factors for ordinary beams (quick win): `k = 1.65/h`, `h = t R /
r^2`, with the code limits. Only then the full element. *Checks:* published elbow flexibility; shell model of a 90
degree elbow.

<a id="el-11"></a>
### EL-11 · 3D-beam and shell-beam junctions

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | S | 2 | none | none | none |

**Why.** Local 3D detail joined to beams, or columns joined to slabs, without artificial stress.

**Origin.** Code_Aster: `LIAISON_ELEM` options `3D_POU`, `COQ_POU`, `COQ_TUYAU`; tests `sslv159c`, `sslx100b`.

**Kratos today.** `RBE2_process.py` and `RBE3_process.py` in SMA. The second already gives an averaged coupling with
nodal weights.

**Formulation.** Six conditions that make the beam motion equal to the mean motion of the section `S`, with area
weights:

```text
U = (1/A) integral_S u dS,     Theta = I^-1 integral_S x (cross) u dS,     x measured from the centroid
shell edge:  same with line integrals over edge and thickness, including the shell rotations
```

Warping and Poisson contraction remain free, so a beam in tension gives a uniform stress in the solid.

**Steps**

1. Compare with the present RBE3 using consistent area weights. *Check:* decide between an option of that process and
   a new one.
2. Solid-beam junction. *Check:* tension, bending and torsion patch tests with no local stress.
3. Shell-beam junction. *Check:* I-section web and flange.
4. Large rotation: update the constraint each step. *Check:* a rotated cantilever gives the rotated solution.

**Validation.** Cantilever, half solid and half beam: tip deflection equal to the full beam within the mesh error of
the solid, and no stress peak at the junction. Code_Aster tests: `sslv159c`, `sslx100b`.

---

<a id="track-ct"></a>
## 7.6 Contact (CT)

Kratos already has dual mortar contact with augmented Lagrangian, penalty and constraint forms, friction,
self-contact, and adaptive penalty. These items fill the gaps.

<a id="ct-01"></a>
### CT-01 · Friction-law interface in the mortar conditions

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CSMA | High | M | 1 | none | none | [CT-03](#ct-03) |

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

**Validation.** Cylinder between plates with partial slip (Cattaneo-Mindlin): stick radius `c = a sqrt(1 - Q/(mu P))`
in 2D. Code_Aster test: `ssnv128a`.

<a id="ct-02"></a>
### CT-02 · Local average contact (LAC)

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CSMA | Medium | L | 3 | none | none | none |

**Why.** Constant contact pressure per small group of elements satisfies the patch test and avoids oscillations,
without dual shape functions or special treatment of corners.

**Origin.** Local average contact [Abbas & Drouet & Hild 2018](#ref-abbasdrouethild2018), [Drouet & Hild
2017](#ref-drouethild2017). Code_Aster: `ALGO_CONT='LAC'`; tests `ssnp170`, `ssnp173`.

**Formulation**

```text
macro-elements: each slave face is split so that every group M has an interior node
unknown p_M (one per group);   conditions:  p_M <= 0,  integral_M g dS >= 0 (separation),  p_M integral_M g dS = 0
solved as a non-smooth equation:   p_M + < - p_M - r avg_M(g) >+ = 0
```

**Steps**

1. Mesh preparation that splits the slave faces and parent solids. *Check:* the volume is unchanged.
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
| TODO | CSMA | Medium | M | 3 | [CT-01](#ct-01) | none | none |

**Why.** Shells need contact on their outer faces; hot forming and brakes need heat across the interface; wear matters
over many cycles.

**Origin.** Code_Aster: `DIST_MAIT`, `DIST_COQUE`; wear in `DYNA_VIBRA`.

**Kratos today.** A search found no thermal contact and no shell thickness in the gap of CSMA. Confirm at the start.

**Formulation**

```text
gap offset:       g = g_mid - (t1 + t2)/2                 or a user function
contact heat:     q = h_c(p) (T1 - T2),    h_c = h0 (p/H)^0.95;    radiation and gas conduction when open
friction heat:    q_f = f |t_T . v|,   shared by the effusivity ratio
wear depth:       dw/dt = k_w p |v|,      added to the gap or applied by moving the surface nodes
```

**Steps.** Offset in search and in the gap; thermal mortar condition for ConvDiff; coupling of the two in a staggered
solver; wear with cycle jump and surface update. *Checks:* sandwich plate pressure; temperature jump `q/h_c` between
two bars; total frictional work equals heat; wear volume `K F s`.

<a id="track-th"></a>
## 7.7 Thermo-hydro-mechanics (TH)

<a id="th-01"></a>
### TH-01 · Nonlinear heat with enthalpy, and concrete drying

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | ConvDiff | High | M | 2 | none | none | none |

**Why.** Solidification, freezing and fire need latent heat. Drying of concrete is the same kind of nonlinear
diffusion, and it feeds [CL-07](#cl-07).

**Origin.** Code_Aster: `THER_NON_LINE` with enthalpy, `SECH_GRANGER`, `SECH_MENSI`, `SECH_BAZANT`, `SECH_NAPPE`;
newer `SECH_NON_LINE` and `SECH_RFT`. Tests: `ttnl02a`, `tpnl301a`, `tplv102a`, `hsna102a`.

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
5. Humidity boundary with a desorption curve (van Genuchten). *Check:* weight loss of a cylinder.
6. Coupling with mechanics. *Check:* shrinkage stress in a drying wall changes sign between skin and core.

**Validation.** One-phase Stefan problem with Stefan number 1: front `s = 2 L sqrt(a t)` with `L exp(L^2) erf(L) =
1/sqrt(pi)`, `L` = 0.62006.

<a id="th-02"></a>
### TH-02 · Thermo-hydro-mechanical coupling

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | Geo | High | XL | 3 | none | [CL-12](#cl-12), [TH-01](#th-01) | [TH-03](#th-03) |

**Why.** Nuclear waste storage, geothermal energy, energy piles. Geo has U-Pw and thermal elements, but not all three
fields together.

**Origin.** [Coussy 2004](#ref-coussy2004). Code_Aster: `KIT_THM`; tests `wtnl100a`, `wtnl102a`, `wtnp117a`.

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

**Validation.** Terzaghi column: consolidation 50 % at time factor 0.197 and 90 % at 0.848. Point heat source in a
porous medium (Booker and Savvidou closed form [Booker & Savvidou 1985](#ref-bookersavvidou1985)).

<a id="th-03"></a>
### TH-03 · Two-phase flow in deformable porous media

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | Geo | Medium | XL | 4 | [TH-02](#th-02), [CL-12](#cl-12) | none | none |

**Why.** Gas storage, desaturation, hydrogen migration. Specialised.

**Origin.** Code_Aster: `LIQU_GAZ`, `LIQU_VAPE_GAZ`, `LIQU_AD_GAZ`; tests `wtnp124` (Liakopoulos), `wtnp127a`.

**Kratos today.** The Geo solver wrapper accepts `"twophase"` but returns the ordinary U-Pw solver. Until this item is
done, that keyword should raise an error.

**Formulation.** Water and gas mass balances with capillary pressure `pc = pg - pw`, `S(pc)`, relative permeabilities,
vapour and dissolved gas; effective stress `s + b ( S pw + (1-S) pg ) I`. Choose unknowns that survive phase
disappearance (for example liquid pressure and total hydrogen density [Bourgeat 2009](#ref-bourgeat2009)).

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

**Origin.** [Cai & Keyes 2002](#ref-caikeyes2002), RASPEN [Dolean 2016](#ref-dolean2016). Newer code_aster includes
it.

**Formulation**

```text
for each overlapping subdomain i:  find c_i with  R_i F( u + P_i c_i ) = 0        local Newton
global equation:  G(u) = sum_i P~_i c_i(u) = 0         same solution as F(u) = 0
exact Jacobian product:  G' v = - sum_i P~_i ( R_i J(u_i) P_i )^-1 R_i J(u_i) v     factors reused from the local solves
```

**Steps.** Serial prototype with a colouring of the mesh into subdomains; matrix-free Krylov solve using
`kratos/future/linear_operators/`; coarse level; MPI in TrilinosApplication; automatic switch on when Newton stalls.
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

**Origin.** [Ben Dhia & Rateau 2005](#ref-bendhiarateau2005). Code_Aster: tests `sslv159a`, `sslv160a`.

**Formulation.** `a1(x) + a2(x) = 1` weights for energy and mass in the overlap; coupling by multipliers in the H1
product `integral ( l . (u1 - u2) + ell^2 grad l : grad(u1 - u2) )`.

**Kratos today.** Chimera and mortar tools give intersection and search, not energy sharing.

**Steps.** Weight fields and scaled integration; overlap quadrature by intersection; coupling matrices; solver; beam
in solid. *Checks:* patch test with constant strain; crack patch in a coarse plate against [FR-01](#fr-01); no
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
6. HPDDM through its C++ headers as an optional dependency, in MPI. *Check:* composite with high contrast.

**Validation.** Three reference problems, kept as a benchmark set: a 3D solid, a stiffened shell, and a composite with
a stiffness contrast of 1e4. For each solver report time, peak memory and iterations at three mesh sizes.

<a id="nu-05"></a>
### NU-05 · Limit analysis by regularisation

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | S | 3 | [CL-02](#cl-02), [EL-03](#el-03) | none | none |

**Why.** Collapse load in one analysis, without following the whole load path.

**Origin.** Norton-Hoff regularisation [Friaa 1979](#ref-friaa1979). Code_Aster: `NORTON_HOFF` with `ANA_LIM` (theory
manual R7.07.01), test `ssnv124a`.

**Formulation**

```text
for m -> 1:   minimise  integral  (s_y / m) ( 2/3 e:e )^(m/2) dV     with  div u = 0  and  external power  F(u) = 1
upper bound from the velocity field, lower bound from the stress field scaled to satisfy the criterion everywhere
```

**Design.** Purely viscous law from [CL-02](#cl-02) with incompressible element [EL-03](#el-03) and a constraint on
the external power.

**Steps.** Law and normalisation; continuation in `m` from 2 to 1.01; both bounds; Drucker-Prager extension. *Checks:*
bounds close as `m` tends to 1; cylinder below; punch problem `(2 + pi) k`.

**Validation.** Thick cylinder: `2/sqrt(3) ln(b/a)` = 0.8004 `s_y` for `b/a = 2`. Code_Aster test `ssnv124a` stores
14.6837 and 11.547 as reference results.

---

<a id="track-pp"></a>
## 7.9 Post-processing and tools (PP)

<a id="pp-01"></a>
### PP-01 · Reinforcement design for concrete shells

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | High | S | 1 | none | none | none |

**Why.** Engineers need steel areas, not stresses. A small, self-contained tool that makes shell results directly
useful for design.

**Origin.** [Capra & Maury 1978](#ref-capramaury1978); EN 1992-1-1. Code_Aster: `CALC_FERRAILLAGE`; tests `ssls134a`,
`ssls135a`. Its own validation note says that the data in the original paper are limited, so check against hand
calculations.

**Formulation.** For a facet with normal at angle `t` in the plane of the shell:

```text
N(t) = Nx cos^2 t + Ny sin^2 t + 2 Nxy sin t cos t,     same for M(t)
A_low(t), A_up(t) = steel needed by the section in combined bending and axial force (N(t), M(t))
find Ax, Ay >= 0 with   Ax cos^2 t + Ay sin^2 t >= A(t)  for all t,   minimising Ax + Ay       (each face)
transverse shear:  V = sqrt(Vx^2 + Vy^2)  on its principal direction, with the code check
```

With `t` sampled every 5 degrees or less this is a linear program in two variables, solved exactly by walking along
the convex boundary. An alternative is the three-layer (sandwich) model of EN 1992-2 Annex LL.

**Design.** `ReinforcementDesignProcess` in SMA: reads shell forces and moments in a chosen frame, loops over load
combinations, writes `STEEL_AREA_X_TOP`, `STEEL_AREA_Y_TOP`, the bottom ones, shear steel and a status code (concrete
crushing, section too thin). Limit states: ultimate with parabola-rectangle concrete, and service with stress limits.
Beam sections and minimum steel as a second step.

**Steps**

1. Section design under `(N, M)` for one direction. *Check:* a textbook rectangular section with single and double
   reinforcement.
2. Search over angles. *Check:* below; result unchanged when the frame rotates by 90 degrees.
3. Service state. *Check:* steel and concrete stresses recomputed from the result are at the limits.
4. Envelope over combinations. *Check:* never less than any single one.
5. Concrete compression check and shear. *Check:* flagged cases.
6. Process and visual output.

**Validation.** Pure membrane shear `v`: `Ax fyd = Ay fyd = |v|`. Pure bending without twist: independent design in
each direction.

<a id="pp-02"></a>
### PP-02 · Residual and goal-oriented error estimators

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA | Medium | M | 3 | none | none | none |

**Why.** Kratos adapts meshes with a recovered-stress estimator. Residual estimators work where recovery is poor
(interfaces, singular points), and goal-oriented ones refine for the quantity of interest.

**Origin.** [Becker & Rannacher 2001](#ref-beckerrannacher2001). Code_Aster: `ERME_ELEM`, `QIRE_ELEM`; tests
`sslv110a`, `sslv111a`, `sslp317a`.

**Kratos today.** `spr_error_process.h`, contact version in CSMA, adjoint elements in SMA, MMG and level-set tools.

**Formulation**

```text
eta_K^2 = h_K^2 | f + div sigma_h |^2_K + 1/2 sum_faces h_F | [sigma_h n] |^2_F + boundary terms
goal:   J(u) - J(u_h) = R( z - z_h ),    estimate  | J error | <= sum_K eta_K(u) eta_K(z)       z: adjoint solution
target size:  h_new = h ( tol_K / eta_K )^(1/(p + d/2))
```

**Steps.** Residual estimator with neighbour search; effectivity index study; adjoint through the present response
functions; goal estimate; metric for MMG; time error for transient runs. *Checks:* effectivity bounded under
refinement for a smooth case and for an L-shaped domain; optimal rate recovered with adaptation; error in a point
stress or in the `K` of [FR-01](#fr-01).

<a id="pp-03"></a>
### PP-03 · Centrifugal load, energy balance, localisation indicator

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | SMA, CLA | High | S | 1 | none | none | none |

**Why.** Three short tools that users miss: rotating loads, an energy check for nonlinear runs, and a sign that a law
has lost stability.

**Origin.** Code_Aster: `ROTATION`, `ENERGIE`, `INDL_ELGA`.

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

**Validation.** Thin ring: `rho W^2 r^2`. Solid disc in plane stress: centre stress `(3 + nu)/8 rho W^2 b^2` = 0.4125
`rho W^2 b^2` for `nu` = 0.3.

<a id="pp-04"></a>
### PP-04 · Progressive excavation release

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | Geo | Medium | S | 2 | none | none | none |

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

<a id="pp-05"></a>
### PP-05 · Material parameter identification

| Status | Target | Value | Size | Phase | Depends on | Benefits from | Needed by |
|---|---|---|---|---|---|---|---|
| TODO | CLA, SysId | Medium | S | 2 | [FND-07](#fnd-07) | none | none |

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
- In Dam: heat of hydration, joint grouting temperature, added mass.
- Staged analysis, initial state input, follower-load stiffness, output at integration points.

**Not proposed, with the reason**

| Feature | Reason |
|---|---|
| Fluid-elastic coupling correlations for tube bundles | Based on proprietary or narrow test data |
| Boundary element code for layered soil | Large separate project; tables can be read ([DY-15](#dy-15)) |
| Homogenisation command macros | `rve_analysis.py` in SMA already covers the need |
| CJS, LETK, LKR, Laigle rock laws | Few users outside their authors' organisations; reachable through [FND-11](#fnd-11) |
| Discrete reinforcement bond law with corrosion | Add to [EL-05](#el-05) if a user needs it |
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
| <a id="ref-abedmeraimcombescure2009"></a>Abed & Meraim & Combescure 2009 | F. Abed-Meraim, A. Combescure. An improved assumed strain solid-shell element formulation with physical stabilization. IJNME 80, 1640-1686, 2009. | checked |
| <a id="ref-allemangbrown1982"></a>Allemang & Brown 1982 | R. J. Allemang, D. L. Brown. A correlation coefficient for modal vector analysis. Proc. 1st International Modal Analysis Conference, 1982. | unconfirmed |
| <a id="ref-alonso1990"></a>Alonso 1990 | E. E. Alonso, A. Gens, A. Josa. A constitutive model for partially saturated soils. Géotechnique 40(3), 405-430, 1990. | checked |
| <a id="ref-amestoy2015"></a>Amestoy 2015 | P. Amestoy et al. Improving multifrontal methods by means of block low-rank representations. SIAM J. Sci. Comput. 37(3), 2015. | unconfirmed |
| <a id="ref-bandis1983"></a>Bandis 1983 | S. C. Bandis, A. C. Lumsden, N. R. Barton. Fundamentals of rock joint deformation. Int. J. Rock Mech. Min. Sci. 20(6), 249-268, 1983. | unconfirmed |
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
| <a id="ref-bookersavvidou1985"></a>Booker & Savvidou 1985 | J. R. Booker, C. Savvidou. Consolidation around a point heat source. Int. J. Numer. Anal. Methods Geomech. 9, 173-184, 1985. | unconfirmed |
| <a id="ref-boore2003"></a>Boore 2003 | D. M. Boore. Simulation of ground motion using the stochastic method. Pure and Applied Geophysics 160, 635-676, 2003. | unconfirmed |
| <a id="ref-bordet2005"></a>Bordet 2005 | S. R. Bordet, A. D. Karstensen, D. M. Knowles, C. S. Wiesner. A new statistical local criterion for cleavage fracture in steel. Eng. Fract. Mech. 72, 435-474, 2005. | unconfirmed |
| <a id="ref-borjalee1990"></a>Borja & Lee 1990 | R. I. Borja, S. R. Lee. Cam-Clay plasticity, Part I: Implicit integration of elasto-plastic constitutive relations. CMAME 78, 49-72, 1990. | unconfirmed |
| <a id="ref-boulangerziotopoulou2015"></a>Boulanger & Ziotopoulou 2015 | R. W. Boulanger, K. Ziotopoulou. PM4Sand: a sand plasticity model for earthquake engineering applications. Report UCD/CGM-15/01, UC Davis, 2015. Look for later versions. | checked |
| <a id="ref-bourdinfrancfortmarigo2000"></a>Bourdin & Francfort & Marigo 2000 | B. Bourdin, G. A. Francfort, J.-J. Marigo. Numerical experiments in revisited brittle fracture. JMPS 48(4), 797-826, 2000. doi 10.1016/S0022-5096(99)00028-9 | checked |
| <a id="ref-bourgeat2009"></a>Bourgeat 2009 | A. Bourgeat, M. Jurak, F. Smaï. Two-phase, partially miscible flow and transport modeling in porous media. Computational Geosciences 13, 29-42, 2009. | unconfirmed |
| <a id="ref-caikeyes2002"></a>Cai & Keyes 2002 | X.-C. Cai, D. E. Keyes. Nonlinearly preconditioned inexact Newton algorithms. SIAM J. Sci. Comput. 24(1), 183-200, 2002. | unconfirmed |
| <a id="ref-camanho2003"></a>Camanho 2003 | P. P. Camanho, C. G. Dávila, M. F. de Moura. Numerical simulation of mixed-mode progressive delamination in composite materials. J. Composite Materials 37, 1415-1438, 2003. | unconfirmed |
| <a id="ref-capramaury1978"></a>Capra & Maury 1978 | A. Capra, J.-F. Maury. Calcul automatique du ferraillage optimal des plaques et coques en béton armé. Annales de l'ITBTP 367, December 1978. | checked |
| <a id="ref-chaboche2008"></a>Chaboche 2008 | J.-L. Chaboche. A review of some plasticity and viscoplasticity constitutive theories. Int. J. Plasticity 24, 1642-1693, 2008. doi 10.1016/j.ijplas.2008.03.009 | checked |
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
| <a id="ref-derkiureghian1981"></a>Der Kiureghian 1981 | A. Der Kiureghian. A response spectrum method for random vibration analysis of MDF systems. Earthquake Eng. Struct. Dyn. 9, 419-435, 1981. doi 10.1002/eqe.4290090503 | checked |
| <a id="ref-destuynder1983"></a>Destuynder 1983 | P. Destuynder, M. Djaoua, S. Lescure. Quelques remarques sur la mécanique de la rupture élastique. J. de Mécanique Théorique et Appliquée 2, 113-135, 1983. | unconfirmed |
| <a id="ref-dipietroern2015"></a>Di Pietro & Ern 2015 | D. A. Di Pietro, A. Ern. A hybrid high-order locking-free method for linear elasticity on general meshes. CMAME 283, 1-21, 2015. | unconfirmed |
| <a id="ref-dirlik1985"></a>Dirlik 1985 | T. Dirlik. Application of computers in fatigue analysis. PhD thesis, University of Warwick, 1985. | unconfirmed |
| <a id="ref-dolean2016"></a>Dolean 2016 | V. Dolean, M. J. Gander, W. Kheriji, F. Kwok, R. Masson. Nonlinear preconditioning: how to use a nonlinear Schwarz method to precondition Newton's method. SIAM J. Sci. Comput. 38(6), A3357-A3380, 2016. doi 10.1137/15M102887X | checked |
| <a id="ref-drouethild2017"></a>Drouet & Hild 2017 | G. Drouet, P. Hild. An accurate local average contact method for nonmatching meshes. Numerische Mathematik, 2017. | checked |
| <a id="ref-eisenstat1996"></a>Eisenstat 1996 | S. C. Eisenstat, H. F. Walker. Choosing the forcing terms in an inexact Newton method. SIAM J. Sci. Comput. 17(1), 16-32, 1996. doi 10.1137/0917003 | checked |
| <a id="ref-erdogansih1963"></a>Erdogan & Sih 1963 | F. Erdogan, G. C. Sih. On the crack extension in plates under plane loading and transverse shear. J. Basic Eng. 85, 519-525, 1963. | unconfirmed |
| <a id="ref-fatemisocie1988"></a>Fatemi & Socie 1988 | A. Fatemi, D. F. Socie. A critical plane approach to multiaxial fatigue damage including out-of-phase loading. Fatigue Fract. Eng. Mater. Struct. 11(3), 149-165, 1988. | checked |
| <a id="ref-feng1995"></a>Feng 1995 | Y. T. Feng, D. Peric, D. R. J. Owen. Determination of travel directions in path-following methods. Mathematical and Computer Modelling 21, 43-59, 1995. | unconfirmed |
| <a id="ref-filippou1983"></a>Filippou 1983 | F. C. Filippou, E. P. Popov, V. V. Bertero. Effects of bond deterioration on hysteretic behavior of reinforced concrete joints. Report UCB/EERC-83/19, Berkeley, 1983. | checked |
| <a id="ref-friaa1979"></a>Friaa 1979 | A. Friaâ. La loi de Norton-Hoff généralisée en plasticité et viscoplasticité. Doctoral thesis, Université Paris VI, 1979. | unconfirmed |
| <a id="ref-gasparinivanmarcke1976"></a>Gasparini & Vanmarcke 1976 | D. A. Gasparini, E. H. Vanmarcke. Simulated earthquake motions compatible with prescribed response spectra. MIT report R76-4, 1976. | unconfirmed |
| <a id="ref-granger1995"></a>Granger 1995 | L. Granger. Comportement différé du béton dans les enceintes de centrales nucléaires. Doctoral thesis, ENPC, 1995. | unconfirmed |
| <a id="ref-grassljirasek2006"></a>Grassl & Jirasek 2006 | P. Grassl, M. Jirásek. Damage-plastic model for concrete failure. Int. J. Solids Struct. 43, 7166-7196, 2006. | checked |
| <a id="ref-gravouilmoes2002"></a>Gravouil & Moes 2002 | A. Gravouil, N. Moës, T. Belytschko. Non-planar 3D crack growth by the extended finite element and level sets, Parts I and II. IJNME 53, 2549-2568 and 2569-2586, 2002. | checked |
| <a id="ref-gupta1990"></a>Gupta 1990 | A. K. Gupta. Response Spectrum Method in Seismic Analysis and Design of Structures. Blackwell, 1990. | unconfirmed |
| <a id="ref-gurson1977"></a>Gurson 1977 | A. L. Gurson. Continuum theory of ductile rupture by void nucleation and growth, Part I. J. Eng. Mater. Technol. 99, 2-15, 1977. | unconfirmed |
| <a id="ref-gutierrez2004"></a>Gutierrez 2004 | M. A. Gutiérrez. Energy release control for numerical simulations of failure in quasi-brittle solids. Commun. Numer. Methods Eng. 20, 19-29, 2004. | unconfirmed |
| <a id="ref-hayhurst1972"></a>Hayhurst 1972 | D. R. Hayhurst. Creep rupture under multi-axial states of stress. JMPS 20, 381-390, 1972. | unconfirmed |
| <a id="ref-hillerborg1976"></a>Hillerborg 1976 | A. Hillerborg, M. Modéer, P.-E. Petersson. Analysis of crack formation and crack growth in concrete by means of fracture mechanics and finite elements. Cement and Concrete Research 6(6), 773-782, 1976. doi 10.1016/0008-8846(76)90007-7 | checked |
| <a id="ref-hoek2002"></a>Hoek 2002 | E. Hoek, C. Carranza-Torres, B. Corkum. Hoek-Brown failure criterion, 2002 edition. Proc. NARMS-TAC Conference, Toronto, 1, 267-273, 2002. | checked |
| <a id="ref-hujeux1985"></a>Hujeux 1985 | J.-C. Hujeux. Une loi de comportement pour le chargement cyclique des sols. In: Génie Parasismique, Presses ENPC, 1985. See also Aubry, Hujeux, Lassoudière, Meimon, 1982. | unconfirmed |
| <a id="ref-iwan1967"></a>Iwan 1967 | W. D. Iwan. On a class of models for the yielding behavior of continuous and composite systems. J. Appl. Mech. 34, 612-617, 1967. | unconfirmed |
| <a id="ref-koistinenmarburger1959"></a>Koistinen & Marburger 1959 | D. P. Koistinen, R. E. Marburger. A general equation prescribing the extent of the austenite-martensite transformation in pure iron-carbon alloys and plain carbon steels. Acta Metallurgica 7, 59-60, 1959. | unconfirmed |
| <a id="ref-kowalewski1994"></a>Kowalewski 1994 | Z. L. Kowalewski, D. R. Hayhurst, B. F. Dyson. Mechanisms-based creep constitutive equations for an aluminium alloy. J. Strain Analysis 29, 309-316, 1994. | unconfirmed |
| <a id="ref-krenk2006"></a>Krenk 2006 | S. Krenk. Energy conservation in Newmark based time integration algorithms. CMAME, 2006. doi 10.1016/j.cma.2005.12.001 | checked |
| <a id="ref-larive1998"></a>Larive 1998 | C. Larive. Apports combinés de l'expérimentation et de la modélisation à la compréhension de l'alcali-réaction et de ses effets mécaniques. Report OA 28, LCPC, 1998. | unconfirmed |
| <a id="ref-leblond1989"></a>Leblond 1989 | J.-B. Leblond, J. Devaux, J.-C. Devaux. Mathematical modelling of transformation plasticity in steels, I: case of ideal-plastic phases. Int. J. Plasticity 5, 1989. Pages not confirmed. | checked |
| <a id="ref-leblonddevaux1984"></a>Leblond & Devaux 1984 | J.-B. Leblond, J. Devaux. A new kinetic model for anisothermal metallurgical transformations in steels including effect of austenite grain size. Acta Metallurgica 32, 137-146, 1984. | checked |
| <a id="ref-leefenves1998"></a>Lee & Fenves 1998 | J. Lee, G. L. Fenves. Plastic-damage model for cyclic loading of concrete structures. J. Eng. Mech. 124, 892-900, 1998. | checked |
| <a id="ref-lemaitrechaboche1990"></a>Lemaitre & Chaboche 1990 | J. Lemaitre, J.-L. Chaboche. Mechanics of Solid Materials. Cambridge University Press, 1990. | unconfirmed |
| <a id="ref-lorentz2008"></a>Lorentz 2008 | E. Lorentz. A mixed interface finite element for cohesive zone models. CMAME 198, 302-317, 2008. doi 10.1016/j.cma.2008.08.006 | checked |
| <a id="ref-lorentz2017"></a>Lorentz 2017 | E. Lorentz. A nonlocal damage model for plain concrete consistent with cohesive fracture. Int. J. Fracture 207, 123-159, 2017. doi 10.1007/s10704-017-0225-z | checked |
| <a id="ref-lorentzbadel2004"></a>Lorentz & Badel 2004 | E. Lorentz, P. Badel. A new path-following constraint for strain-softening finite element simulations. IJNME, 2004. doi 10.1002/nme.971 | checked |
| <a id="ref-lorentzgodard2011"></a>Lorentz & Godard 2011 | E. Lorentz, V. Godard. Gradient damage models: toward full-scale computations. CMAME 200, 1927-1944, 2011. doi 10.1016/j.cma.2010.06.025 | checked |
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
| <a id="ref-multon2006"></a>Multon 2006 | S. Multon, F. Toutlemonde. Effect of applied stresses on alkali-silica reaction-induced expansions. Cement and Concrete Research 36, 912-920, 2006. | unconfirmed |
| <a id="ref-nigamjennings1969"></a>Nigam & Jennings 1969 | N. C. Nigam, P. C. Jennings. Calculation of response spectra from strong-motion earthquake records. Bull. Seism. Soc. Am. 59, 909-922, 1969. | unconfirmed |
| <a id="ref-oliver2008"></a>Oliver 2008 | J. Oliver, A. E. Huespe, J. C. Cante. An implicit/explicit integration scheme to increase computability of non-linear material and contact/friction problems. CMAME 197, 1865-1889, 2008. doi 10.1016/j.cma.2007.11.027 | checked |
| <a id="ref-panet1995"></a>Panet 1995 | M. Panet. Le calcul des tunnels par la méthode convergence-confinement. Presses ENPC, 1995. | unconfirmed |
| <a id="ref-park2009"></a>Park 2009 | K. Park, G. H. Paulino, J. R. Roesler. A unified potential-based cohesive model of mixed-mode fracture. JMPS 57(6), 891-908, 2009. | checked |
| <a id="ref-peerlings1996"></a>Peerlings 1996 | R. H. J. Peerlings, R. de Borst, W. A. M. Brekelmans, J. H. P. de Vree. Gradient enhanced damage for quasi-brittle materials. IJNME 39(19), 3391-3403, 1996. | checked |
| <a id="ref-ricetracey1969"></a>Rice & Tracey 1969 | J. R. Rice, D. M. Tracey. On the ductile enlargement of voids in triaxial stress fields. JMPS 17, 201-217, 1969. | unconfirmed |
| <a id="ref-roscoeburland1968"></a>Roscoe & Burland 1968 | K. H. Roscoe, J. B. Burland. On the generalised stress-strain behaviour of wet clay. In: Engineering Plasticity, Cambridge University Press, 1968. | unconfirmed |
| <a id="ref-rousselier1987"></a>Rousselier 1987 | G. Rousselier. Ductile fracture models and their potential in local approach of fracture. Nuclear Eng. Design 105, 97-111, 1987. | checked |
| <a id="ref-saoumaperotti2006"></a>Saouma & Perotti 2006 | V. Saouma, L. Perotti. Constitutive model for alkali-aggregate reactions. ACI Materials J. 103, 194-202, 2006. | unconfirmed |
| <a id="ref-schnabel1972"></a>Schnabel 1972 | P. B. Schnabel, J. Lysmer, H. B. Seed. SHAKE: a computer program for earthquake response analysis of horizontally layered sites. Report EERC 72-12, Berkeley, 1972. | unconfirmed |
| <a id="ref-simo1987"></a>Simo 1987 | J. C. Simo. On a fully three-dimensional finite-strain viscoelastic damage model. CMAME 60, 153-173, 1987. | unconfirmed |
| <a id="ref-simohughes1998"></a>Simo & Hughes 1998 | J. C. Simo, T. J. R. Hughes. Computational Inelasticity. Springer, 1998. | unconfirmed |
| <a id="ref-simotaylorpister1985"></a>Simo & Taylor & Pister 1985 | J. C. Simo, R. L. Taylor, K. S. Pister. Variational and projection methods for the volume constraint in finite deformation elasto-plasticity. CMAME 51, 177-208, 1985. | checked |
| <a id="ref-spacone1996"></a>Spacone 1996 | E. Spacone, F. C. Filippou, F. F. Taucer. Fibre beam-column model for non-linear analysis of R/C frames, Parts I and II. Earthquake Eng. Struct. Dyn. 25, 711-725 and 727-742, 1996. | checked |
| <a id="ref-taylor2000"></a>Taylor 2000 | R. L. Taylor. A mixed-enhanced formulation for tetrahedral finite elements. IJNME 47(1-3), 205-227, 2000. | checked |
| <a id="ref-tisseurmeerbergen2001"></a>Tisseur & Meerbergen 2001 | F. Tisseur, K. Meerbergen. The quadratic eigenvalue problem. SIAM Review 43, 235-286, 2001. | checked |
| <a id="ref-turon2006"></a>Turon 2006 | A. Turon, P. P. Camanho, J. Costa, C. G. Dávila. A damage model for the simulation of delamination in advanced composites under variable-mode loading. Mechanics of Materials 38(11), 1072-1089, 2006. doi 10.1016/j.mechmat.2005.10.003 | checked |
| <a id="ref-tvergaardneedleman1984"></a>Tvergaard & Needleman 1984 | V. Tvergaard, A. Needleman. Analysis of the cup-cone fracture in a round tensile bar. Acta Metallurgica 32, 157-169, 1984. | checked |
| <a id="ref-verhoosel2009"></a>Verhoosel 2009 | C. V. Verhoosel, J. J. C. Remmers, M. A. Gutiérrez. A dissipation-based arc-length method for robust simulation of brittle and ductile failure. IJNME 77, 1290-1321, 2009. | unconfirmed |
| <a id="ref-wilson1981"></a>Wilson 1981 | E. L. Wilson, A. Der Kiureghian, E. P. Bayo. A replacement for the SRSS method in seismic analysis. Earthquake Eng. Struct. Dyn. 9, 187-194, 1981. | checked |
| <a id="ref-wu2017"></a>Wu 2017 | J.-Y. Wu. A unified phase-field theory for the mechanics of damage and quasi-brittle failure. JMPS 103, 72-99, 2017. | checked |
| <a id="ref-yau1980"></a>Yau 1980 | J. F. Yau, S. S. Wang, H. T. Corten. A mixed-mode crack analysis of isotropic solids using conservation laws of elasticity. J. Appl. Mech. 47, 335-341, 1980. The title was found by search; the journal data are from memory. A paper by nearly the same authors on anisotropic solids is in Int. J. Fracture 16, 247-259, 1980. | unconfirmed |
| <a id="ref-yoshimura2003"></a>Yoshimura 2003 | C. Yoshimura, J. Bielak, Y. Hisada, A. Fernández. Domain reduction method for three-dimensional earthquake modeling in localized regions, Part II. Bull. Seism. Soc. Am. 93, 825-840, 2003. doi 10.1785/0120010251 | checked |
| <a id="ref-zhang2018"></a>Zhang 2018 | Y. Zhang, E. Lorentz, J. Besson. Ductile damage modelling with locking-free regularised GTN model. IJNME 113, 1871-1903, 2018. doi 10.1002/nme.5722 | checked |
