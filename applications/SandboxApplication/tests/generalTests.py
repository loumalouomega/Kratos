import KratosMultiphysics
import KratosMultiphysics.SandboxApplication as Sandbox
import KratosMultiphysics.KratosUnittest as KratosUnittest


class TestSandboxApplicationImport(KratosUnittest.TestCase):

    def test_application_variables_registered(self):
        self.assertTrue(KratosMultiphysics.KratosGlobals.HasVariable("SANDBOX_KERNEL_ID"))
        self.assertTrue(KratosMultiphysics.KratosGlobals.HasVariable("SANDBOX_KERNEL_KEY"))
        self.assertEqual(Sandbox.SANDBOX_KERNEL_ID.Name(), "SANDBOX_KERNEL_ID")
        self.assertEqual(Sandbox.SANDBOX_KERNEL_KEY.Name(), "SANDBOX_KERNEL_KEY")


if __name__ == "__main__":
    KratosUnittest.main()
