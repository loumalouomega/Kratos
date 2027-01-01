import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA


class TestFollowerPressure(KratosUnittest.TestCase):
    """The matrix of the load conditions is the derivative of the force of a pressure that follows the surface."""

    def _CheckTangent(self, condition_name, coordinates, dimension, thickness=None):
        model = KM.Model()
        model_part = model.CreateModelPart("Main")
        for variable in (KM.DISPLACEMENT, KM.REACTION, KM.POSITIVE_FACE_PRESSURE): model_part.AddNodalSolutionStepVariable(variable)
        for i, x in enumerate(coordinates):
            model_part.CreateNewNode(i + 1, *map(float, x)).SetSolutionStepValue(KM.POSITIVE_FACE_PRESSURE, 1.0e3 * i)
        properties = model_part.CreateNewProperties(1)
        if thickness is not None: properties[KM.THICKNESS] = thickness
        condition = model_part.CreateNewCondition(condition_name, 1, list(range(1, len(coordinates) + 1)), properties)
        condition.SetValue(KM.NEGATIVE_FACE_PRESSURE, 1.0e4)
        condition.Initialize(model_part.ProcessInfo)
        size = dimension * len(coordinates)

        def Calculate(displacements):
            for i, node in enumerate(model_part.Nodes):
                u = np.zeros(3)
                u[:dimension] = displacements[dimension * i : dimension * (i + 1)]
                node.X, node.Y, node.Z = node.X0 + u[0], node.Y0 + u[1], node.Z0 + u[2]
            matrix, vector = KM.Matrix(), KM.Vector()
            condition.CalculateLocalSystem(matrix, vector, model_part.ProcessInfo)
            return np.array(matrix), np.array(vector)

        displacements = np.array([0.1 * np.sin(3.0 * i + 1.0) for i in range(size)])
        tangent, _ = Calculate(displacements)
        numerical, h = np.empty((size, size)), 1.0e-5
        for i in range(size):
            increment = np.zeros(size)
            increment[i] = h
            numerical[:, i] = (Calculate(displacements - increment)[1] - Calculate(displacements + increment)[1]) / (2.0 * h)
        np.testing.assert_allclose(tangent, numerical, atol=1.0e-7 * np.abs(numerical).max(), err_msg=condition_name)

    def test_tangent_of_surfaces(self):
        quadrilateral = np.array([(0.0, 0.0, 0.0), (3.0, 0.0, 0.1), (3.1, 2.0, 0.0), (0.0, 2.0, 0.2)])
        triangle = quadrilateral[:3]
        middle = lambda points: np.array([0.5 * (points[i] + points[(i + 1) % len(points)]) for i in range(len(points))])
        self._CheckTangent("SurfaceLoadCondition3D3N", triangle, 3)
        self._CheckTangent("SurfaceLoadCondition3D4N", quadrilateral, 3)
        self._CheckTangent("SurfaceLoadCondition3D6N", np.vstack((triangle, middle(triangle))), 3)
        self._CheckTangent("SurfaceLoadCondition3D8N", np.vstack((quadrilateral, middle(quadrilateral))), 3)

    def test_tangent_of_lines(self):
        line = np.array([(1.0, 0.0, 0.0), (4.0, 0.5, 0.0), (2.5, 0.3, 0.0)])
        for prefix in ("", "Axisym"):
            for thickness in (None, 0.1):
                self._CheckTangent(prefix + "LineLoadCondition2D2N", line[:2], 2, thickness)
                self._CheckTangent(prefix + "LineLoadCondition2D3N", line, 2, thickness)


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
