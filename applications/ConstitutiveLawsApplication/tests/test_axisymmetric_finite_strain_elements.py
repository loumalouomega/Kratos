import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import CreateMaterial


class TestAxisymmetricFiniteStrainElements(KratosUnittest.TestCase):
    """Total and updated Lagrangian axisymmetric elements with the logarithmic strain law, which has an exact tangent and known solutions."""

    element_names = ("AxisymTotalLagrangianElement2D4N", "AxisymUpdatedLagrangianElement2D4N")
    young_modulus = 1000.0
    poisson_ratio = 0.3

    def _create_element(self, element_name, coordinates):
        self.model = KM.Model()
        model_part = self.model.CreateModelPart("Main")
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        model_part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        model_part.AddNodalSolutionStepVariable(KM.VOLUME_ACCELERATION)
        model_part.SetBufferSize(2)
        law = KM.Parameters("""{"law" : {"name" : "LogarithmicStrainAxisymmetric2DLaw", "base_law" : "LinearElastic3DLaw"}}""")["law"]
        parameters = KM.Parameters("""{}""")
        parameters.AddDouble("YOUNG_MODULUS", self.young_modulus)
        parameters.AddDouble("POISSON_RATIO", self.poisson_ratio)
        constitutive_law, properties = CreateMaterial(law, parameters)
        properties[KM.CONSTITUTIVE_LAW] = constitutive_law
        model_part.AddProperties(properties)
        for i, (x, y) in enumerate(coordinates):
            model_part.CreateNewNode(i + 1, x, y, 0.0)
        element = model_part.CreateNewElement(element_name, 1, [1, 2, 3, 4], properties)
        element.Initialize(model_part.ProcessInfo)
        return model_part, element

    @staticmethod
    def _set_displacements(model_part, displacements):
        for node, displacement in zip(model_part.Nodes, np.reshape(displacements, (-1, 2))):
            node.SetSolutionStepValue(KM.DISPLACEMENT, [displacement[0], displacement[1], 0.0])
            node.X = node.X0 + displacement[0]
            node.Y = node.Y0 + displacement[1]

    @staticmethod
    def _calculate_local_system(model_part, element):
        lhs, rhs = KM.Matrix(), KM.Vector()
        element.CalculateLocalSystem(lhs, rhs, model_part.ProcessInfo)
        return np.array([[lhs[i, j] for j in range(lhs.Size2())] for i in range(lhs.Size1())]), np.array(rhs)

    @staticmethod
    def _scheme_step(name, model_part):
        """The scheme calls the function of the elements with the same name."""
        scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
        getattr(scheme, name)(model_part, KM.CompressedMatrix(), KM.Vector(), KM.Vector())

    def _advance(self, model_part, element, displacements, step):
        model_part.CloneTimeStep(float(step))
        self._set_displacements(model_part, displacements)
        self._scheme_step("InitializeSolutionStep", model_part)
        self._calculate_local_system(model_part, element)
        self._scheme_step("FinalizeSolutionStep", model_part)

    def test_tangent(self):
        """The stiffness is the derivative of the internal forces, also in the second step."""
        coordinates = ((0.5, 0.0), (1.6, 0.1), (1.4, 1.1), (0.4, 0.9))
        displacements = np.array([0.1, -0.05, 0.3, 0.1, 0.25, 0.35, 0.05, 0.2])
        for element_name in self.element_names:
            with self.subTest(element_name=element_name):
                model_part, element = self._create_element(element_name, coordinates)
                self._advance(model_part, element, 0.5 * displacements, 1)
                model_part.CloneTimeStep(2.0)
                self._set_displacements(model_part, displacements)
                self._scheme_step("InitializeSolutionStep", model_part)
                stiffness, _ = self._calculate_local_system(model_part, element)
                numerical_stiffness = np.zeros_like(stiffness)
                perturbation = 1.0e-6
                for j in range(8):
                    increment = np.zeros(8)
                    increment[j] = perturbation
                    self._set_displacements(model_part, displacements + increment)
                    upper = self._calculate_local_system(model_part, element)[1]
                    self._set_displacements(model_part, displacements - increment)
                    lower = self._calculate_local_system(model_part, element)[1]
                    numerical_stiffness[:, j] = -(upper - lower) / (2.0 * perturbation)
                np.testing.assert_allclose(stiffness, numerical_stiffness, atol=1.0e-7 * np.abs(stiffness).max())

    def test_uniaxial_tension(self):
        """A cylinder with a force P = A0 E ln(lambda) / lambda. The forces in the radial direction are zero."""
        radius, height, stretch, number_of_steps = 2.0, 1.0, 1.8, 3
        for element_name in self.element_names:
            with self.subTest(element_name=element_name):
                model_part, element = self._create_element(element_name, ((0.0, 0.0), (radius, 0.0), (radius, height), (0.0, height)))
                for step in range(1, number_of_steps + 1):
                    logarithmic_strain = math.log(stretch) * step / number_of_steps
                    radial, axial = math.exp(-self.poisson_ratio * logarithmic_strain) - 1.0, math.exp(logarithmic_strain) - 1.0
                    displacements = [component for node in model_part.Nodes for component in (radial * node.X0, axial * node.Y0)]
                    self._advance(model_part, element, displacements, step)
                    _, rhs = self._calculate_local_system(model_part, element)
                    force = math.pi * radius**2 * self.young_modulus * logarithmic_strain / math.exp(logarithmic_strain)
                    self.assertAlmostEqual(-(rhs[5] + rhs[7]) / force, 1.0, 10)
                    self.assertLess(np.abs(rhs[::2]).max(), 1.0e-10 * force)

    def test_thick_tube_expansion(self):
        """Both descriptions give the same forces after several steps without a homogeneous deformation."""
        coordinates = ((1.0, 0.0), (1.5, 0.0), (1.5, 0.5), (1.0, 0.5))
        displacements = np.array([0.6, 0.0, 0.5, 0.0, 0.5, 0.1, 0.6, 0.1])
        forces = []
        for element_name in self.element_names:
            model_part, element = self._create_element(element_name, coordinates)
            for step in range(1, 5):
                self._advance(model_part, element, 0.25 * step * displacements, step)
            forces.append(self._calculate_local_system(model_part, element)[1])
        np.testing.assert_allclose(forces[1], forces[0], atol=1.0e-10 * np.abs(forces[0]).max())


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
