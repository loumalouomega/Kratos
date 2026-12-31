import KratosMultiphysics
import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.ConstitutiveLawsApplication as ConstitutiveLawsApplication
import KratosMultiphysics.FemToDemApplication as FemToDemApplication
import KratosMultiphysics.KratosUnittest as KratosUnittest

class TestHyperElasticLaws(KratosUnittest.TestCase):
    """The Neo-Hookean laws of this application must give the same results as the ones of the ConstitutiveLawsApplication"""

    def _calculate_values(self, law, deformation_gradient):
        model_part = KratosMultiphysics.Model().CreateModelPart("Main")
        model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        model_part.CreateNewNode(2, 1.0, 0.0, 0.0)
        model_part.CreateNewNode(3, 0.0, 1.0, 0.0)
        geometry = KratosMultiphysics.Triangle2D3(*model_part.Nodes)
        properties = model_part.CreateNewProperties(1)
        properties.SetValue(KratosMultiphysics.YOUNG_MODULUS, 200.0)
        properties.SetValue(KratosMultiphysics.POISSON_RATIO, 0.3)

        dimension = deformation_gradient.Size1()
        strain_size = law.GetStrainSize()
        determinant = KratosMultiphysics.MathUtils().Det(deformation_gradient)
        strain = KratosMultiphysics.Vector(strain_size, 0.0)
        stress = KratosMultiphysics.Vector(strain_size, 0.0)
        constitutive_matrix = KratosMultiphysics.Matrix(strain_size, strain_size, 0.0)

        parameters = KratosMultiphysics.ConstitutiveLawParameters()
        parameters.SetDeformationGradientF(deformation_gradient)
        parameters.SetDeterminantF(determinant)
        parameters.SetStrainVector(strain)
        parameters.SetStressVector(stress)
        parameters.SetConstitutiveMatrix(constitutive_matrix)
        parameters.SetProcessInfo(model_part.ProcessInfo)
        parameters.SetMaterialProperties(properties)
        parameters.SetElementGeometry(geometry)

        energy = law.CalculateValue(parameters, KratosMultiphysics.STRAIN_ENERGY)
        almansi_strain = law.CalculateValue(parameters, KratosMultiphysics.ALMANSI_STRAIN_VECTOR)
        kirchhoff_matrix = law.CalculateValue(parameters, KratosMultiphysics.CONSTITUTIVE_MATRIX_KIRCHHOFF)
        return energy, almansi_strain, kirchhoff_matrix

    def _compare(self, law, reference_law, deformation_gradient):
        energy, almansi_strain, kirchhoff_matrix = self._calculate_values(law, deformation_gradient)
        reference_energy, reference_strain, reference_matrix = self._calculate_values(reference_law, deformation_gradient)
        with self.subTest("STRAIN_ENERGY"):
            self.assertAlmostEqual(energy, reference_energy, 10)
        with self.subTest("ALMANSI_STRAIN_VECTOR"):
            self.assertVectorAlmostEqual(almansi_strain, reference_strain, 10)
        with self.subTest("CONSTITUTIVE_MATRIX_KIRCHHOFF"):
            self.assertMatrixAlmostEqual(kirchhoff_matrix, reference_matrix, 10)

    def test_3d(self):
        self._compare(
            FemToDemApplication.HyperElasticIsotropicNeoHookean3DFEMDEM(),
            ConstitutiveLawsApplication.HyperElastic3DLaw(),
            KratosMultiphysics.Matrix([[1.2, 0.15, 0.0], [0.0, 0.9, -0.1], [0.05, 0.0, 1.05]]))

    def test_plane_strain(self):
        self._compare(
            FemToDemApplication.HyperElasticIsotropicNeoHookeanPlaneStrain2DFEMDEM(),
            ConstitutiveLawsApplication.HyperElasticPlaneStrain2DLaw(),
            KratosMultiphysics.Matrix([[1.2, 0.15], [-0.05, 0.9]]))

if __name__ == '__main__':
    KratosUnittest.main()
