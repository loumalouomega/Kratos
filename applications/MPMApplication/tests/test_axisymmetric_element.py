import KratosMultiphysics
import KratosMultiphysics.MPMApplication as KratosMPM
import KratosMultiphysics.KratosUnittest as KratosUnittest

class TestAxisymmetricElement(KratosUnittest.TestCase):

    def test_tangent_matrix(self):
        """The stiffness matrix must be the derivative of the internal forces, given by finite differences"""
        model = KratosMultiphysics.Model()
        initial_mesh_model_part = model.CreateModelPart("InitialMesh")
        grid_model_part = model.CreateModelPart("Background_Grid")
        mpm_model_part = model.CreateModelPart("MPMModelPart")

        # Material points
        initial_mesh_model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] = 2
        material = initial_mesh_model_part.CreateSubModelPart("Material")
        properties = material.GetProperties()[1]
        properties.SetValue(KratosMPM.MATERIAL_POINTS_PER_ELEMENT, 1)
        properties.SetValue(KratosMultiphysics.DENSITY, 1.0)
        properties.SetValue(KratosMultiphysics.YOUNG_MODULUS, 100.0)
        properties.SetValue(KratosMultiphysics.POISSON_RATIO, 0.3)
        properties.SetValue(KratosMultiphysics.CONSTITUTIVE_LAW, KratosMPM.HyperElasticNeoHookeanAxisym2DLaw())

        # The radius is far from 1.0
        coordinates = [(0.2, 0.0), (0.4, 0.0), (0.4, 0.2), (0.2, 0.2)]
        for i, (x, y) in enumerate(coordinates):
            material.CreateNewNode(i + 1, x, y, 0.0)
        material.CreateNewElement("Element2D4N", 1, [1, 2, 3, 4], properties)

        # Background grid
        grid_model_part.AddNodalSolutionStepVariable(KratosMultiphysics.DISPLACEMENT)
        grid_model_part.SetBufferSize(2)
        grid_model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] = 2
        grid = grid_model_part.CreateSubModelPart("Grid")
        for i, (x, y) in enumerate(coordinates):
            grid.CreateNewNode(i + 1, x, y, 0.0)
        grid.CreateNewElement("Element2D4N", 1, [1, 2, 3, 4], grid.GetProperties()[1])

        process_info = mpm_model_part.ProcessInfo
        process_info[KratosMultiphysics.DOMAIN_SIZE] = 2
        process_info[KratosMPM.IS_AXISYMMETRIC] = True
        mpm_model_part.SetNodes(grid_model_part.GetNodes())
        KratosMultiphysics.VariableUtils().SetFlag(KratosMultiphysics.ACTIVE, True, initial_mesh_model_part.Elements)
        KratosMPM.GenerateMaterialPointElement(grid_model_part, initial_mesh_model_part, mpm_model_part, False)
        element, = mpm_model_part.Elements
        element.Initialize(process_info)

        def calculate_local_system(displacements):
            for i, node in enumerate(grid_model_part.Nodes):
                node.SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT, [displacements[2 * i], displacements[2 * i + 1], 0.0])
            lhs = KratosMultiphysics.Matrix()
            rhs = KratosMultiphysics.Vector()
            element.CalculateLocalSystem(lhs, rhs, process_info)
            return lhs, rhs

        displacements = [0.05, 0.01, 0.07, -0.01, 0.06, 0.02, 0.04, 0.03]
        delta = 1.0e-7
        lhs, _ = calculate_local_system(displacements)
        maximum = max(abs(lhs[i, j]) for i in range(8) for j in range(8))
        self.assertGreater(maximum, 0.0)
        for j in range(8):
            residuals = []
            for sign in (1.0, -1.0):
                perturbed = list(displacements)
                perturbed[j] += sign * delta
                residuals.append(calculate_local_system(perturbed)[1])
            for i in range(8):
                derivative = -(residuals[0][i] - residuals[1][i]) / (2.0 * delta)
                self.assertAlmostEqual(lhs[i, j], derivative, delta=1.0e-6 * maximum)

if __name__ == '__main__':
    KratosUnittest.main()
