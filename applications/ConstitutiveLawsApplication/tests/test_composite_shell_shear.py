import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication  # noqa: F401


class TestCompositeShellShear(KratosUnittest.TestCase):
    """The transverse shear of an orthotropic laminate has a different stiffness in each direction, and all the thick shells must agree in which one is which."""

    def _calculate_ratio(self, element):
        model = KM.Model()
        model_part = model.CreateModelPart("Structure")
        for variable in (KM.DISPLACEMENT, KM.ROTATION, KM.VOLUME_ACCELERATION):
            model_part.AddNodalSolutionStepVariable(variable)
        points = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] if "4N" in element else [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)]
        for i, (x, y) in enumerate(points):
            model_part.CreateNewNode(i + 1, x, y, 0.0)
        shell_part = model_part.CreateSubModelPart("shell")
        shell_part.AddNodes(list(range(1, len(points) + 1)))
        shell = shell_part.CreateNewElement(element, 1, list(range(1, len(points) + 1)), model_part.CreateNewProperties(1))
        with KratosUnittest.WorkFolderScope("ThicknessIntegratedCompositeQ4ShellCL", __file__):
            KM.ReadMaterialsUtility(KM.Parameters("""{"Parameters" : {"materials_filename" : "thickness_integrated_composite_cl_test_materials.json"}}"""), model)
        shell.Initialize(model_part.ProcessInfo)
        forces = []
        for slope in ((1.0e-4, 0.0), (0.0, 1.0e-4)):
            for node in model_part.Nodes:
                node.SetSolutionStepValue(KM.DISPLACEMENT_Z, slope[0] * node.X0 + slope[1] * node.Y0)
            shell.CalculateLocalSystem(KM.Matrix(), KM.Vector(), model_part.ProcessInfo)
            force = shell.CalculateOnIntegrationPoints(SMA.SHELL_FORCE_GLOBAL, model_part.ProcessInfo)[0]
            forces.append((force[0, 2], force[1, 2]))
        self.assertLess(abs(forces[0][1]), 1.0e-6 * forces[0][0])
        self.assertLess(abs(forces[1][0]), 1.0e-6 * forces[1][1])
        return forces[0][0] / forces[1][1]

    def test_ratio_of_the_shear_stiffness(self):
        quadrilateral = self._calculate_ratio("MITCThickShellElement3D4N")
        # G_xz is smaller than G_yz
        self.assertLess(quadrilateral, 0.95)
        # The corotational one sees the rotation of the element, that is of 1.0e-4
        for element, tolerance in (("CSDSG3ThickShellLinearElement3D3N", 1.0e-9), ("CSDSG3ThickShellCorotationalElement3D3N", 1.0e-5)):
            self.assertLess(abs(self._calculate_ratio(element) / quadrilateral - 1.0), tolerance)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
