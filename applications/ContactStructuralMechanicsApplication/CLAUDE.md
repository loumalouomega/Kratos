# ContactStructuralMechanicsApplication

Read `/AGENTS.md` first. Each folder has a `README.md`.

- **Generated code.** Five files of `custom_conditions/` (the `*_mortar_contact_condition.cpp` listed in `automatic_differentiation/README.md`) are generated. Never edit them: change the generator or the `*_template.cpp`, regenerate and check the diff. Compare two versions with `automatic_differentiation/compare_generated_conditions.py`.
- **Frictional laws.** The conditions, the active set and the criteria do not know the law, they call `FrictionalLaw`. Do not write `mu * pressure` anywhere else. To add a law see `custom_frictional_laws/README.md`.
- **Friction between materials.** With `tribology`, `AssignTribologicalPropertiesProcess` stores the law and its parameters in the slave nodes after each search. Read them always with `FrictionalLaw::GetLaw` and `GetParameter`, never from the properties of the pair.
- **Signs.** Pressures and gaps in penetration are negative. The threshold of a law is positive.
- **Scale factor.** The laws work with tractions. In the ALM the traction is the augmented pressure (`SCALE_FACTOR` times the Lagrange multiplier, plus the penalty term), not the Lagrange multiplier.
- **Tests.** `KratosContactStructuralMechanicsCoreTest` and `python3 tests/test_ContactStructuralMechanicsApplication.py -l small|nightly|validation`, with `OMP_NUM_THREADS=1`: some references depend on the number of threads. Do not regenerate references without approval.
