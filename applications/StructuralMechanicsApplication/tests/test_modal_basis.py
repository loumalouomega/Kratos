import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utils
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis

length, density, area, young_modulus, inertia_y, inertia_z = 10.0, 7850.0, 0.01, 210.0e9, 2.0e-5, 2.0e-5
beam_mass = density * area * length


def _create_beam(model, number_of_elements=20, fixed_nodes=(1,), inertia_ratio=1.0, split_node=None, variables=()):
    """Beam along X. If split_node is given, that node is duplicated and both nodes are joined with constraints."""
    mp = model.CreateModelPart("beam_{}".format(len(list(model.GetModelPartNames()))))
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.ROTATION, KM.REACTION_MOMENT, KM.VOLUME_ACCELERATION) + tuple(variables):
        mp.AddNodalSolutionStepVariable(variable)
    mp.ProcessInfo[KM.DOMAIN_SIZE] = 3
    for i in range(number_of_elements + 1):
        mp.CreateNewNode(i + 1, length * i / number_of_elements, 0.0, 0.0)
    if split_node is not None:
        mp.CreateNewNode(number_of_elements + 2, mp.Nodes[split_node].X, 0.0, 0.0)
    for axis in "XYZ":
        for variable, reaction in (("DISPLACEMENT_", "REACTION_"), ("ROTATION_", "REACTION_MOMENT_")):
            KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable(variable + axis), KM.KratosGlobals.GetVariable(reaction + axis), mp)

    properties = mp.CreateNewProperties(1)
    properties.SetValue(KM.YOUNG_MODULUS, young_modulus)
    properties.SetValue(KM.POISSON_RATIO, 0.3)
    properties.SetValue(KM.DENSITY, density)
    properties.SetValue(SMA.CROSS_AREA, area)
    properties.SetValue(SMA.TORSIONAL_INERTIA, 3.0e-5)
    properties.SetValue(SMA.I22, inertia_y * inertia_ratio)
    properties.SetValue(SMA.I33, inertia_z)
    properties.SetValue(KM.CONSTITUTIVE_LAW, SMA.LinearElastic3DLaw())
    for i in range(number_of_elements):
        first_node = i + 1 if i + 1 != split_node else number_of_elements + 2
        element = mp.CreateNewElement("CrLinearBeamElement3D2N", i + 1, [first_node, i + 2], properties)
        element.Initialize(mp.ProcessInfo)
    if split_node is not None:
        for i, name in enumerate(["DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z", "ROTATION_X", "ROTATION_Y", "ROTATION_Z"]):
            variable = KM.KratosGlobals.GetVariable(name)
            mp.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", i + 1, mp.Nodes[split_node], variable, mp.Nodes[number_of_elements + 2], variable, 1.0, 0.0)
    for node_id in fixed_nodes:
        for name in ("DISPLACEMENT_", "ROTATION_"):
            for axis in "XYZ":
                mp.Nodes[node_id].Fix(KM.KratosGlobals.GetVariable(name + axis))
    return mp


def _solve_eigenvalue_problem(mp, number_of_modes=None):
    """Dense solution that saves the modes in the nodes, with the same format as the EigensolverStrategy."""
    utility = SMA.ModalBasisUtility(mp)
    size = utility.GetNumberOfDofs()
    names, ids = utility.GetDofVariableNames(), utility.GetDofNodeIds()
    mass, stiffness = np.zeros((size, size)), np.zeros((size, size))
    for i in range(size):
        unit = KM.Vector(size, 0.0)
        unit[i] = 1.0
        mass[:, i] = np.array(utility.MultiplyMass(unit))
        stiffness[:, i] = np.array(utility.MultiplyStiffness(unit))
    transformation = np.eye(size)
    if mp.NumberOfMasterSlaveConstraints() > 0: # The last node follows the one with the same coordinates
        slave_id = max(ids)
        master_id = [node.Id for node in mp.Nodes if node.X == mp.Nodes[slave_id].X and node.Id != slave_id][0]
        for i in range(size):
            if ids[i] == slave_id:
                transformation[i, i] = 0.0
                transformation[i, [j for j in range(size) if ids[j] == master_id and names[j] == names[i]][0]] = 1.0
    keep = [i for i in range(size) if utility.GetFixedDofs()[i] == 0.0 and np.abs(transformation[:, i]).max() > 0.0]
    transformation = transformation[:, keep]
    factor = np.linalg.cholesky(transformation.T @ mass @ transformation)
    inverse = np.linalg.inv(factor)
    eigenvalues, vectors = np.linalg.eigh(inverse @ transformation.T @ stiffness @ transformation @ inverse.T)
    modes = (transformation @ inverse.T @ vectors).T
    _save_modes(mp, eigenvalues[:number_of_modes], modes[:number_of_modes], ids, names)
    return utility, eigenvalues[:number_of_modes], modes[:number_of_modes]


def _save_modes(mp, eigenvalues, modes, ids, names):
    mp.ProcessInfo[SMA.EIGENVALUE_VECTOR] = KM.Vector(eigenvalues)
    position = {key : i for i, key in enumerate(zip(ids, names))}
    # The order of the dofs in a node is the one of the keys of their variables
    variables = sorted({name for name in names}, key=lambda name : KM.KratosGlobals.GetVariable(name).Key())
    for node in mp.Nodes:
        matrix = KM.Matrix(len(eigenvalues), len(variables), 0.0)
        for i in range(len(eigenvalues)):
            for j, name in enumerate(variables):
                matrix[i, j] = modes[i, position[(node.Id, name)]]
        node.SetValue(SMA.EIGENVECTOR_MATRIX, matrix)


class TestModalBasis(KratosUnittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.model = KM.Model()
        # Different stiffness in each direction, so there are no repeated eigenvalues
        cls.beam = _create_beam(cls.model, inertia_ratio=1.7)
        _solve_eigenvalue_problem(cls.beam)
        cls.basis = ModalBasis(cls.beam)

    def test_modes(self):
        """The modes read from the nodes are the eigenvectors of the matrices."""
        basis = self.basis
        fixed = np.array(basis.utility.GetFixedDofs()) > 0.5
        for eigenvalue, mode in list(zip(basis.eigenvalues, basis.modes))[:10]:
            residual = basis.MultiplyStiffness(mode) - eigenvalue * basis.MultiplyMass(mode)
            self.assertLess(np.abs(residual[~fixed]).max(), 1.0e-6 * np.abs(basis.MultiplyStiffness(mode)).max())

    def test_total_mass(self):
        SMA.TotalStructuralMassProcess(self.beam).Execute()
        for direction in "XYZ":
            self.assertAlmostEqual(self.basis.GetTotalMass(direction) / self.beam[KM.NODAL_MASS], 1.0, 10)
        # The rotation around Z of the axis of the bar
        self.assertAlmostEqual(self.basis.GetTotalMass("ROTATION_Z") / (beam_mass * length**2 / 3.0), 1.0, 2)

    def test_cantilever(self):
        """Effective masses and frequencies of the Bernoulli cantilever."""
        effective_masses = self.basis.GetEffectiveMasses("Y") / beam_mass
        modes = [i for i in range(self.basis.number_of_modes) if effective_masses[i] > 1.0e-6][:3]
        for i, mass, beta in zip(modes, [0.6131, 0.1883, 0.0647], [1.8751, 4.6941, 7.8548]):
            self.assertAlmostEqual(effective_masses[i], mass, delta=2.0e-3 * mass)
            reference = (beta / length)**2 * math.sqrt(young_modulus * inertia_z / (density * area))
            self.assertAlmostEqual(self.basis.angular_frequencies[i] / reference, 1.0, delta=2.0e-3)

    def test_all_the_mass(self):
        """With all the modes, the effective masses and the mass of the supports are the total mass."""
        for direction in ModalBasis.directions:
            modal_mass = self.basis.GetEffectiveMasses(direction).sum()
            self.assertAlmostEqual(modal_mass / self.basis.GetModalMass(direction), 1.0, 8)
            self.assertGreater(self.basis.GetSupportMass(direction), -1.0e-10 * self.basis.GetTotalMass(direction))
        for direction in "XYZ":
            self.assertGreater(self.basis.GetSupportMass(direction), 1.0e-4 * beam_mass)
            self.assertLess(self.basis.GetSupportMass(direction), beam_mass / 40.0)

    def test_static_modes(self):
        # A uniform load
        tip = self.basis.utility.GetDofIndex(21, KM.DISPLACEMENT_Y)
        reference = density * area * length**4 / (8.0 * young_modulus * inertia_z)
        self.assertAlmostEqual(self.basis.GetStaticMode("Y")[tip] / reference, 1.0, 6)
        # A force in the tip
        reference = length**3 / (3.0 * young_modulus * inertia_z)
        self.assertAlmostEqual(self.basis.GetAttachmentMode(21, KM.DISPLACEMENT_Y)[tip] / reference, 1.0, 8)
        # The static mode is the sum of the ones of all the modes
        static_mode = (self.basis.GetParticipationFactors("Y") / self.basis.eigenvalues) @ self.basis.modes
        self.assertLess(np.abs(static_mode - self.basis.GetStaticMode("Y")).max(), 1.0e-8 * np.abs(static_mode).max())

    def test_residual_inertia(self):
        inertia = np.abs(self.basis.MultiplyMass(self.basis.GetUnitMotion("Y"))).max()
        self.assertLess(np.abs(self.basis.GetResidualInertia("Y")).max(), 1.0e-8 * inertia)
        self.assertGreater(np.abs(self.basis.GetResidualInertia("Y", 4)).max(), 1.0e-2 * inertia)

    def test_missing_modes(self):
        self.assertEqual(self.basis.CheckMissingModes(), 0)
        ids, names = self.basis.utility.GetDofNodeIds(), self.basis.utility.GetDofVariableNames()
        model = KM.Model()
        beam = _create_beam(model, inertia_ratio=1.7)
        selection = [0, 1, 2, 3, 5, 6, 7, 8, 9] # The fifth mode is not there
        _save_modes(beam, self.basis.eigenvalues[selection], self.basis.modes[selection], ids, names)
        self.assertEqual(ModalBasis(beam).CheckMissingModes(), 1)
        # The count is right between any pair of eigenvalues
        for i in range(12):
            shift = 0.5 * (self.basis.eigenvalues[i] + self.basis.eigenvalues[i + 1])
            self.assertEqual(self.basis.utility.CountEigenvaluesBelow(float(shift)), i + 1)

    def test_save_and_load(self):
        file_name = "test_modal_basis.npz"
        self.addCleanup(kratos_utils.DeleteFileIfExisting, os.path.join(os.getcwd(), file_name))
        self.basis.Save(file_name)
        loaded = ModalBasis.Load(file_name, self.beam)
        self.assertTrue(np.array_equal(loaded.eigenvalues, self.basis.eigenvalues))
        self.assertTrue(np.array_equal(loaded.modes, self.basis.modes))

        model = KM.Model()
        with self.assertRaisesRegex(Exception, "the dofs are not the same"):
            ModalBasis.Load(file_name, _create_beam(model, 10))
        with self.assertRaisesRegex(Exception, "other supports"):
            ModalBasis.Load(file_name, _create_beam(model, 20, (1, 21)))
        moved_beam = _create_beam(model, 20)
        moved_beam.Nodes[7].X0 += 1.0e-3
        with self.assertRaisesRegex(Exception, "the coordinates have changed"):
            ModalBasis.Load(file_name, moved_beam)

    def test_repeated_eigenvalues(self):
        """The bending modes in Y and Z have the same frequency, so any pair of combinations of them is a valid solution."""
        model = KM.Model()
        beam = _create_beam(model, 8)
        _solve_eigenvalue_problem(beam, 10)
        basis = ModalBasis(beam)
        group = basis.GetGroups()[0]
        self.assertEqual(group, [0, 1])
        angle = 0.7
        rotated = basis.modes.copy()
        rotated[0] = math.cos(angle) * basis.modes[0] + math.sin(angle) * basis.modes[1]
        rotated[1] = -math.sin(angle) * basis.modes[0] + math.cos(angle) * basis.modes[1]
        reference = basis.GetEffectiveMasses("Y")[group]
        _save_modes(beam, basis.eigenvalues, rotated, basis.utility.GetDofNodeIds(), basis.utility.GetDofVariableNames())
        masses = ModalBasis(beam).GetEffectiveMasses("Y")[group]
        self.assertGreater(abs(masses[0] - reference[0]), 0.1 * beam_mass)
        self.assertAlmostEqual(masses.sum() / reference.sum(), 1.0, 10)

    def test_participation_from_reactions(self):
        for direction in ("X", "Y", "Z", "ROTATION_Z"):
            factors = self.basis.GetParticipationFactors(direction)
            from_reactions = self.basis.GetParticipationFactorsFromReactions(direction)
            self.assertLess(np.abs(factors - from_reactions).max(), 1.0e-6 * np.abs(factors).max())

    def test_groups_of_supports(self):
        """The motions of both ends of a clamped beam add up to the rigid motion."""
        model = KM.Model()
        beam = _create_beam(model, 10, (1, 11), 1.3)
        _solve_eigenvalue_problem(beam)
        basis = ModalBasis(beam)
        first, second = basis.GetSupportMotion([1], "Y"), basis.GetSupportMotion([11], "Y")
        self.assertLess(np.abs(first + second - basis.GetUnitMotion("Y")).max(), 1.0e-8)
        middle = basis.utility.GetDofIndex(6, KM.DISPLACEMENT_Y)
        self.assertAlmostEqual(first[middle], 0.5, 8)
        factors = basis.GetParticipationFactors(first)
        from_reactions = basis.GetParticipationFactorsFromReactions(first)
        self.assertLess(np.abs(factors - from_reactions).max(), 1.0e-6 * np.abs(factors).max())
        self.assertLess(np.abs(factors + basis.GetParticipationFactors(second) - basis.GetParticipationFactors("Y")).max(), 1.0e-8 * np.abs(factors).max())

    def test_constraints(self):
        """A beam cut in two parts joined with constraints has the same modal properties."""
        model = KM.Model()
        beam = _create_beam(model, 20, (1,), 1.7, 8)
        _solve_eigenvalue_problem(beam)
        basis = ModalBasis(beam)
        self.assertLess(np.abs(basis.eigenvalues[:10] / self.basis.eigenvalues[:10] - 1.0).max(), 1.0e-6)
        self.assertLess(np.abs(basis.GetEffectiveMasses("Y")[:10] - self.basis.GetEffectiveMasses("Y")[:10]).max(), 1.0e-6 * beam_mass)
        self.assertAlmostEqual(basis.GetModalMass("Y") / self.basis.GetModalMass("Y"), 1.0, 8)
        tip, tip_reference = basis.utility.GetDofIndex(21, KM.DISPLACEMENT_Y), self.basis.utility.GetDofIndex(21, KM.DISPLACEMENT_Y)
        self.assertAlmostEqual(basis.GetStaticMode("Y")[tip] / self.basis.GetStaticMode("Y")[tip_reference], 1.0, 8)
        self.assertEqual(basis.CheckMissingModes(), 0)

    def test_equation_ids_are_kept(self):
        """The utility must not change the state used by the strategies."""
        dofs = [node.GetDof(KM.DISPLACEMENT_Y) for node in self.beam.Nodes]
        for i, dof in enumerate(dofs):
            dof.EquationId = 1000 + i
        self.beam.ProcessInfo[SMA.BUILD_LEVEL] = 7
        SMA.ModalBasisUtility(self.beam)
        self.assertEqual([dof.EquationId for dof in dofs], [1000 + i for i in range(len(dofs))])
        self.assertEqual(self.beam.ProcessInfo[SMA.BUILD_LEVEL], 7)

    def test_table(self):
        table = self.basis.GetTable().split("\n")
        self.assertEqual(len(table), self.basis.number_of_modes + 2)
        self.assertIn("M_Y", table[0])


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestModalBasisProcess(KratosUnittest.TestCase):

    def test_eigenvalue_analysis(self):
        """The basis is computed after an eigenvalue analysis of Kratos."""
        from KratosMultiphysics import eigen_solver_factory
        from KratosMultiphysics.StructuralMechanicsApplication import modal_basis_process
        model = KM.Model()
        beam = _create_beam(model, 20, (1,), 1.7)
        solver = eigen_solver_factory.ConstructSolver(KM.Parameters("""{
            "solver_type" : "spectra_sym_g_eigs_shift", "number_of_eigenvalues" : 6, "max_iteration" : 1000, "echo_level" : 0}"""))
        strategy = SMA.EigensolverStrategy(beam, SMA.EigensolverDynamicScheme(), KM.ResidualBasedBlockBuilderAndSolver(solver), 0.0, 1.0)
        strategy.Solve()
        settings = KM.Parameters("""{"Parameters" : {"check_missing_modes" : true, "print_table" : false}}""")
        settings["Parameters"].AddString("model_part_name", beam.Name)
        process = modal_basis_process.Factory(settings, model)
        process.ExecuteFinalizeSolutionStep()
        basis = process.modal_basis
        self.assertEqual(basis.CheckMissingModes(), 0)
        effective_masses = basis.GetEffectiveMasses("Y") / beam_mass
        self.assertAlmostEqual(effective_masses.max(), 0.6131, delta=2.0e-3)
        strategy.Solve() # The strategy still works after using the utility
        self.assertAlmostEqual(beam.ProcessInfo[SMA.EIGENVALUE_VECTOR][0] / basis.eigenvalues[0], 1.0, 8)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
