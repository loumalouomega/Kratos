import numpy as np

import KratosMultiphysics
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication


class DirectHarmonicAnalysisTests(KratosUnittest.TestCase):

    def _new_model(self):
        self.model = KratosMultiphysics.Model() # Kept alive as long as its model parts are used
        return self.model

    def _add_variables(self, mp):
        mp.AddNodalSolutionStepVariable(KratosMultiphysics.DISPLACEMENT)
        mp.AddNodalSolutionStepVariable(KratosMultiphysics.REACTION)
        mp.AddNodalSolutionStepVariable(KratosMultiphysics.NODAL_MASS)
        mp.AddNodalSolutionStepVariable(StructuralMechanicsApplication.POINT_LOAD)
        mp.AddNodalSolutionStepVariable(StructuralMechanicsApplication.POINT_LOAD_IMAGINARY)
        mp.AddNodalSolutionStepVariable(StructuralMechanicsApplication.DISPLACEMENT_IMAGINARY)
        mp.AddNodalSolutionStepVariable(StructuralMechanicsApplication.ROTATION_IMAGINARY)


    def _add_dofs(self, mp):
        vu = KratosMultiphysics.VariableUtils()
        vu.AddDof(KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.REACTION_X, mp)
        vu.AddDof(KratosMultiphysics.DISPLACEMENT_Y, KratosMultiphysics.REACTION_Y, mp)
        vu.AddDof(KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.REACTION_Z, mp)

    def _create_3dof_geometry(self, current_model, stiffness, mass):
        mp = current_model.CreateModelPart("mdof_direct")
        self._add_variables(mp)

        # Nodes
        base  = mp.CreateNewNode(3, 0.0, 0.0, 0.0)
        node1 = mp.CreateNewNode(1, 1.0, 0.0, 0.0)
        node2 = mp.CreateNewNode(2, 2.0, 0.0, 0.0)

        self._add_dofs(mp)

        # Constrain transverse motion
        for node in mp.Nodes:
            node.Fix(KratosMultiphysics.DISPLACEMENT_Y)
            node.Fix(KratosMultiphysics.DISPLACEMENT_Z)

        # Fix base in x
        base.Fix(KratosMultiphysics.DISPLACEMENT_X)

        # Properties
        prop1 = mp.GetProperties()[1]
        prop2 = mp.CreateNewProperties(2)

        prop1.SetValue(KratosMultiphysics.YOUNG_MODULUS, stiffness)
        prop1.SetValue(StructuralMechanicsApplication.CROSS_AREA, 1.0)
        prop1.SetValue(KratosMultiphysics.DENSITY, 0.0)
        prop1.SetValue(
            KratosMultiphysics.CONSTITUTIVE_LAW,
            StructuralMechanicsApplication.TrussConstitutiveLaw()
        )

        prop2.SetValue(KratosMultiphysics.YOUNG_MODULUS, stiffness / 2.0)
        prop2.SetValue(StructuralMechanicsApplication.CROSS_AREA, 1.0)
        prop2.SetValue(KratosMultiphysics.DENSITY, 0.0)
        prop2.SetValue(
            KratosMultiphysics.CONSTITUTIVE_LAW,
            StructuralMechanicsApplication.TrussConstitutiveLaw()
        )

        # Elements
        mp.CreateNewElement("LinearTrussElement3D2N", 1, [3, 1], prop1)
        mp.CreateNewElement("LinearTrussElement3D2N", 2, [1, 2], prop2)
        mp.CreateNewElement("NodalConcentratedElement3D1N", 3, [1], prop1)
        mp.CreateNewElement("NodalConcentratedElement3D1N", 4, [2], prop1)

        # Conditions
        cond_real_1 = mp.CreateNewCondition("PointLoadCondition3D1N", 1, [1], prop1)
        cond_real_2 = mp.CreateNewCondition("PointLoadCondition3D1N", 2, [2], prop1)

        cond_imag_1 = mp.CreateNewCondition("ImaginaryPointLoadCondition3D1N", 3, [1], prop1)
        cond_imag_2 = mp.CreateNewCondition("ImaginaryPointLoadCondition3D1N", 4, [2], prop1)

        # Submodelparts for RHS assembly
        real_loads_1_smp = mp.CreateSubModelPart("RealLoads1")
        real_loads_2_smp = mp.CreateSubModelPart("RealLoads2")
        imag_loads_smp = mp.CreateSubModelPart("ImaginaryLoads")

        # Add nodes used by the conditions
        real_loads_1_smp.AddNode(node1, 0)
        real_loads_2_smp.AddNode(node2, 0)
        imag_loads_smp.AddNode(node1, 0)
        imag_loads_smp.AddNode(node2, 0)

        # Add conditions
        real_loads_1_smp.AddCondition(cond_real_1, 0)
        real_loads_2_smp.AddCondition(cond_real_2, 0)
        imag_loads_smp.AddCondition(cond_imag_1, 0)
        imag_loads_smp.AddCondition(cond_imag_2, 0)

        # Lumped masses
        mp.Elements[3].SetValue(KratosMultiphysics.NODAL_MASS, mass)
        mp.Elements[4].SetValue(KratosMultiphysics.NODAL_MASS, mass / 2.0)

        # Real load: node1 only
        node1.SetSolutionStepValue(
            StructuralMechanicsApplication.POINT_LOAD, 0, [1.0, 0.0, 0.0]
        )
        node2.SetSolutionStepValue(
            StructuralMechanicsApplication.POINT_LOAD, 0, [2.0, 0.0, 0.0]
        )

        # Imaginary load: node1 only
        node1.SetSolutionStepValue(
            StructuralMechanicsApplication.POINT_LOAD_IMAGINARY, 0, [1.0, 0.0, 0.0]
        )
        node2.SetSolutionStepValue(
            StructuralMechanicsApplication.POINT_LOAD_IMAGINARY, 0, [0.0, 0.0, 0.0]
        )

        return mp

    def _setup_direct_harmonic_solver(self, mp, echo=0):
        builder_and_solver = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(
            KratosMultiphysics.LinearSolver()
        )

        scheme = StructuralMechanicsApplication.EigensolverDynamicScheme()

        complex_solver_settings = KratosMultiphysics.Parameters(r'''{
            "solver_type" : "skyline_lu_complex"
        }''')

        factory = KratosMultiphysics.ComplexLinearSolverFactory()
        complex_linear_solver = factory.Create(complex_solver_settings)

        direct_harmonic_settings = KratosMultiphysics.Parameters(r'''{
            "assemble_damping_matrix"            : false,
            "real_load_sub_model_part_list"      : [
                "RealLoads1",
                "RealLoads2"
            ],
            "imaginary_load_sub_model_part_list" : [
                "ImaginaryLoads"
            ]
        }''')

        direct_strategy = StructuralMechanicsApplication.DirectHarmonicAnalysisStrategy(
            mp,
            scheme,
            builder_and_solver,
            complex_linear_solver,
            direct_harmonic_settings
        )
        direct_strategy.SetEchoLevel(echo)
        return direct_strategy

    def _compute_reference_solution(self, stiffness, mass, omega):
        k1 = stiffness
        k2 = stiffness / 2.0
        m1 = mass
        m2 = mass / 2.0

        K = np.array([
            [k1 + k2, -k2],
            [-k2,      k2]
        ], dtype=float)

        M = np.array([
            [m1, 0.0],
            [0.0, m2]
        ], dtype=float)

        A = K - (omega ** 2) * M
        f = np.array([1.0 + 1.0j, 2.0 + 0.0j], dtype=complex)

        return np.linalg.solve(A.astype(complex), f)

    def test_direct_mdof_harmonic_undamped(self):
        current_model = KratosMultiphysics.Model()

        stiffness = 10.0
        mass = 2.0

        mp = self._create_3dof_geometry(current_model, stiffness, mass)

        test_frequencies = [1.0, 1.2, 1.4]

        for omega in test_frequencies:
            direct_solver = self._setup_direct_harmonic_solver(mp)
            mp.CloneTimeStep(omega)
            direct_solver.Solve()

            u_ref = self._compute_reference_solution(stiffness, mass, omega)

            self.assertAlmostEqual(
                mp.Nodes[1].GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_X, 0),
                u_ref[0].real,
                delta=1e-8
            )
            self.assertAlmostEqual(
                mp.Nodes[2].GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_X, 0),
                u_ref[1].real,
                delta=1e-8
            )

            self.assertAlmostEqual(
                mp.Nodes[1].GetSolutionStepValue(
                    StructuralMechanicsApplication.DISPLACEMENT_IMAGINARY
                )[0],
                u_ref[0].imag,
                delta=1e-8
            )
            self.assertAlmostEqual(
                mp.Nodes[2].GetSolutionStepValue(
                    StructuralMechanicsApplication.DISPLACEMENT_IMAGINARY
                )[0],
                u_ref[1].imag,
                delta=1e-8
            )

    def _solve_direct(self, mp, omega, real_loads, assemble_damping):
        """Solves one frequency and returns the complex displacement of each node."""
        settings = KratosMultiphysics.Parameters("""{
            "assemble_damping_matrix"            : false,
            "real_load_sub_model_part_list"      : [],
            "imaginary_load_sub_model_part_list" : []
        }""")
        settings["assemble_damping_matrix"].SetBool(assemble_damping)
        settings["real_load_sub_model_part_list"].SetStringArray(real_loads)
        strategy = StructuralMechanicsApplication.DirectHarmonicAnalysisStrategy(
            mp,
            StructuralMechanicsApplication.EigensolverDynamicScheme(),
            KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(KratosMultiphysics.LinearSolver()),
            KratosMultiphysics.ComplexLinearSolverFactory().Create(KratosMultiphysics.Parameters("""{"solver_type" : "skyline_lu_complex"}""")),
            settings)
        mp.CloneTimeStep(omega)
        strategy.Solve()
        return {node.Id : np.array(node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT))
            + 1j * np.array(node.GetSolutionStepValue(StructuralMechanicsApplication.DISPLACEMENT_IMAGINARY)) for node in mp.Nodes}

    def test_direct_spring_damper(self):
        """One mass on a spring and damper element. The base is fixed, so its rows are Dirichlet ones."""
        stiffness = 1.0e4
        mass = 1.0
        damping_ratio = 0.02
        damping = 2.0 * damping_ratio * np.sqrt(stiffness * mass)

        mp = self._new_model().CreateModelPart("spring_damper")
        self._add_variables(mp)
        mp.AddNodalSolutionStepVariable(KratosMultiphysics.ROTATION)
        mp.AddNodalSolutionStepVariable(KratosMultiphysics.REACTION_MOMENT)
        base = mp.CreateNewNode(1, 0.0, 0.0, 0.0)
        node = mp.CreateNewNode(2, 1.0, 0.0, 0.0)
        self._add_dofs(mp)
        for component in ("X", "Y", "Z"):
            KratosMultiphysics.VariableUtils().AddDof(
                KratosMultiphysics.KratosGlobals.GetVariable("ROTATION_" + component),
                KratosMultiphysics.KratosGlobals.GetVariable("REACTION_MOMENT_" + component), mp)
        for fixed_node in (base, node):
            for component in ("DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z", "ROTATION_X", "ROTATION_Y", "ROTATION_Z"):
                fixed_node.Fix(KratosMultiphysics.KratosGlobals.GetVariable(component))
        node.Free(KratosMultiphysics.DISPLACEMENT_X)

        properties = mp.CreateNewProperties(1)
        spring = mp.CreateNewElement("SpringDamperElement3D", 1, [1, 2], properties)
        spring.SetValue(StructuralMechanicsApplication.NODAL_DISPLACEMENT_STIFFNESS, [stiffness, stiffness, stiffness])
        spring.SetValue(StructuralMechanicsApplication.NODAL_DAMPING_RATIO, [damping, damping, damping])
        mass_element = mp.CreateNewElement("NodalConcentratedElement3D1N", 2, [2], properties)
        mass_element.SetValue(KratosMultiphysics.NODAL_MASS, mass)
        load_model_part = mp.CreateSubModelPart("Load")
        load_model_part.AddNode(node, 0)
        load_model_part.AddCondition(mp.CreateNewCondition("PointLoadCondition3D1N", 1, [2], properties), 0)
        node.SetSolutionStepValue(StructuralMechanicsApplication.POINT_LOAD, 0, [1.0, 0.0, 0.0])

        natural_frequency = np.sqrt(stiffness / mass)
        for omega in (0.5 * natural_frequency, natural_frequency, 1.3 * natural_frequency):
            solution = self._solve_direct(mp, omega, ["Load"], True)
            reference = 1.0 / (stiffness - omega**2 * mass + 1j * omega * damping)
            self.assertAlmostEqual(solution[2][0], reference, delta=1.0e-14)
            self.assertAlmostEqual(abs(solution[1]).max(), 0.0, delta=1.0e-16)

        # At resonance the amplitude is F / (2 zeta k) and the phase is -90 degrees
        solution = self._solve_direct(mp, natural_frequency, ["Load"], True)
        self.assertAlmostEqual(abs(solution[2][0]), 1.0 / (2.0 * damping_ratio * stiffness), delta=1.0e-14)
        self.assertAlmostEqual(np.degrees(np.angle(solution[2][0])), -90.0, delta=1.0e-8)

    def _rayleigh_model(self, alpha, beta):
        """Clamped-free bar with distributed mass and Rayleigh damping."""
        mp = self._new_model().CreateModelPart("rayleigh")
        self._add_variables(mp)
        mp.AddNodalSolutionStepVariable(KratosMultiphysics.VOLUME_ACCELERATION)
        for i in range(4):
            mp.CreateNewNode(i + 1, float(i), 0.0, 0.0)
        self._add_dofs(mp)
        for node in mp.Nodes:
            node.Fix(KratosMultiphysics.DISPLACEMENT_Y)
            node.Fix(KratosMultiphysics.DISPLACEMENT_Z)
        mp.Nodes[1].Fix(KratosMultiphysics.DISPLACEMENT_X)

        properties = mp.CreateNewProperties(1)
        properties.SetValue(KratosMultiphysics.YOUNG_MODULUS, 100.0)
        properties.SetValue(StructuralMechanicsApplication.CROSS_AREA, 1.0)
        properties.SetValue(KratosMultiphysics.DENSITY, 2.0)
        properties.SetValue(KratosMultiphysics.COMPUTE_LUMPED_MASS_MATRIX, True)
        properties.SetValue(StructuralMechanicsApplication.TRUSS_PRESTRESS_PK2, 0.0)
        properties.SetValue(StructuralMechanicsApplication.RAYLEIGH_ALPHA, alpha)
        properties.SetValue(StructuralMechanicsApplication.RAYLEIGH_BETA, beta)
        properties.SetValue(KratosMultiphysics.CONSTITUTIVE_LAW, StructuralMechanicsApplication.TrussConstitutiveLaw())
        for i in range(3):
            mp.CreateNewElement("TrussLinearElement3D2N", i + 1, [i + 1, i + 2], properties)
        load_model_part = mp.CreateSubModelPart("Load")
        load_model_part.AddNode(mp.Nodes[4], 0)
        load_model_part.AddCondition(mp.CreateNewCondition("PointLoadCondition3D1N", 1, [4], properties), 0)
        mp.Nodes[4].SetSolutionStepValue(StructuralMechanicsApplication.POINT_LOAD, 0, [1.0, 0.0, 0.0])
        return mp

    def test_direct_rayleigh_damping(self):
        """The Rayleigh damping is the same with and without the damping matrix, and equal to the modal solution."""
        alpha, beta = 0.3, 0.02
        # Lumped masses
        stiffness = 100.0 * np.array([[2.0, -1.0, 0.0], [-1.0, 2.0, -1.0], [0.0, -1.0, 1.0]])
        mass = np.diag([2.0, 2.0, 1.0])
        force = np.array([0.0, 0.0, 1.0])

        # Superposition of all the modes, each one with its own damping ratio
        scaling = np.diag(np.diag(mass)**-0.5)
        eigenvalues, vectors = np.linalg.eigh(scaling @ stiffness @ scaling)
        modes = scaling @ vectors

        for omega in (1.0, 4.0, 9.0):
            reference = np.zeros(3, dtype=complex)
            for eigenvalue, mode in zip(eigenvalues, modes.T):
                frequency = np.sqrt(eigenvalue)
                damping_ratio = 0.5 * (alpha / frequency + beta * frequency)
                reference += mode * (mode @ force) / (eigenvalue - omega**2 + 2.0j * damping_ratio * frequency * omega)
            for assemble_damping in (True, False):
                solution = self._solve_direct(self._rayleigh_model(alpha, beta), omega, ["Load"], assemble_damping)
                for i in range(3):
                    self.assertAlmostEqual(solution[i + 2][0], reference[i], delta=1.0e-10)


if __name__ == "__main__":
    KratosUnittest.main()