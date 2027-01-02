import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utilities

THICKNESS, HEIGHT, NX, NY = 0.01, 0.04, 12, 16 # Half of a plate, in meters
MARTENSITE_START, HEAT_CAPACITY = 400.0, 7800.0 * 600.0


def _node(i, j): return 1 + i + j * (NX + 1)


def _write_mesh():
    x = THICKNESS * (1.0 - np.linspace(1.0, 0.0, NX + 1)**1.3)
    blocks = {
        "ModelPartData" : [], "Properties 0" : [],
        "Nodes" : ["{} {} {} 0.0".format(_node(i, j), x[i], HEIGHT * j / NY) for j in range(NY + 1) for i in range(NX + 1)],
        "Elements SmallDisplacementElement2D4N" : ["{} 0 {} {} {} {}".format(1 + i + j * NX, _node(i, j), _node(i + 1, j), _node(i + 1, j + 1), _node(i, j + 1)) for j in range(NY) for i in range(NX)],
        "Conditions LineLoadCondition2D2N" : ["{} 0 {} {}".format(1 + j, _node(NX, j), _node(NX, j + 1)) for j in range(NY)]}
    text = "".join("Begin {}\n{}\nEnd {}\n\n".format(name, "\n".join(lines), name.split()[0]) for name, lines in blocks.items())
    for name, nodes, elements, conditions in (("Plate", range(1, (NX + 1) * (NY + 1) + 1), NX * NY, 0), ("Skin", [_node(NX, j) for j in range(NY + 1)], 0, NY), ("Axis", [_node(0, j) for j in range(NY + 1)], 0, 0), ("Base", [_node(i, 0) for i in range(NX + 1)], 0, 0)):
        text += "Begin SubModelPart {}\n".format(name)
        for entity, ids in (("Nodes", nodes), ("Elements", range(1, elements + 1)), ("Conditions", range(1, conditions + 1))):
            text += "Begin SubModelPart{0}\n{1}\nEnd SubModelPart{0}\n".format(entity, "\n".join(map(str, ids)))
        text += "End SubModelPart\n\n"
    return text, x


@KratosUnittest.skipIfApplicationsNotAvailable("StructuralMechanicsApplication", "ConstitutiveLawsApplication", "LinearSolversApplication")
class TestSteelQuenching(KratosUnittest.TestCase):

    def _quench(self, martensite_start, latent_heat=0.0, end_time=360.0, time_step=1.0):
        """Returns the coordinates, the temperature and the martensite of the base, and the vertical stresses of its elements"""
        from KratosMultiphysics.ConvectionDiffusionApplication.convection_diffusion_analysis import ConvectionDiffusionAnalysis
        mesh, x = _write_mesh()
        materials = {
            "structure" : """{"properties" : [{"model_part_name" : "Structure.Plate", "properties_id" : 1, "Material" : {"constitutive_law" : {"name" : "SmallStrainImplicitMultiphaseSteelPlaneStrain2DLaw"}, "Variables" : {
                "DENSITY" : 7800.0, "THICKNESS" : 1.0, "YOUNG_MODULUS" : 2.0e11, "POISSON_RATIO" : 0.3, "THERMAL_EXPANSION_COEFFICIENT" : 1.5e-5, "AUSTENITE_THERMAL_EXPANSION" : 2.0e-5, "AUSTENITE_COMPACTNESS_STRAIN" : 0.008,
                "REFERENCE_TEMPERATURE" : 20.0, "FERRITE_YIELD_STRESS" : 3.0e8, "PEARLITE_YIELD_STRESS" : 4.0e8, "BAINITE_YIELD_STRESS" : 6.0e8, "MARTENSITE_YIELD_STRESS" : 1.2e9, "AUSTENITE_YIELD_STRESS" : 1.5e8,
                "MARTENSITE_TRANSFORMATION_PLASTICITY" : 5.0e-11}, "Tables" : {}}}]}""",
            "heat" : """{"properties" : [{"model_part_name" : "Heat.Plate", "properties_id" : 2, "Material" : {"Variables" : {"DENSITY" : 7800.0, "SPECIFIC_HEAT" : 600.0, "CONDUCTIVITY" : 30.0}, "Tables" : {}}},
                {"model_part_name" : "Heat.Skin", "properties_id" : 3, "Material" : {"Variables" : {"AMBIENT_TEMPERATURE" : 20.0, "CONVECTION_COEFFICIENT" : 1500.0, "EMISSIVITY" : 0.0}, "Tables" : {}}}]}"""}
        parameters = KM.Parameters("""{
            "problem_data" : {"problem_name" : "steel_quenching", "parallel_type" : "OpenMP", "start_time" : 0.0, "echo_level" : 0},
            "solver_settings" : {
                "solver_type" : "ThermoMechanicallyCoupled", "domain_size" : 2, "echo_level" : 0,
                "structural_solver_settings" : {"solver_type" : "Static", "model_part_name" : "Structure", "domain_size" : 2, "echo_level" : 0, "analysis_type" : "non_linear",
                    "model_import_settings" : {"input_type" : "mdpa", "input_filename" : "steel_quenching_test"}, "material_import_settings" : {"materials_filename" : "steel_quenching_test_structure.json"},
                    "time_stepping" : {}, "convergence_criterion" : "residual_criterion", "residual_relative_tolerance" : 1.0e-7, "residual_absolute_tolerance" : 1.0e-3, "max_iteration" : 20, "rotation_dofs" : false},
                "thermal_solver_settings" : {"solver_type" : "transient", "analysis_type" : "non_linear", "model_part_name" : "Heat", "domain_size" : 2, "echo_level" : 0, "transient_parameters" : {"theta" : 1.0, "dynamic_tau" : 0.0, "cross_wind_stabilization_factor" : 0.0},
                    "element_replace_settings" : {"element_name" : "NonlinearHeatElement", "condition_name" : "ThermalFace"},
                    "model_import_settings" : {"input_type" : "use_input_model_part"}, "material_import_settings" : {"materials_filename" : "steel_quenching_test_heat.json"},
                    "convergence_criterion" : "residual_criterion", "residual_relative_tolerance" : 1.0e-9, "residual_absolute_tolerance" : 1.0e-6, "max_iteration" : 20, "time_stepping" : {}},
                "metallurgy_settings" : {"heat_source_variable" : "HEAT_FLUX", "kinetics" : {"austenite" : {"start_temperature" : 750.0, "finish_temperature" : 850.0}, "martensite" : {}, "latent_heat" : {}}}},
            "processes" : {"processes" : [
                {"python_module" : "assign_scalar_variable_process", "kratos_module" : "KratosMultiphysics", "Parameters" : {"model_part_name" : "Heat", "variable_name" : "TEMPERATURE", "constrained" : false, "value" : 900.0, "interval" : [0.0, 0.0]}},
                {"python_module" : "assign_vector_variable_process", "kratos_module" : "KratosMultiphysics", "Parameters" : {"model_part_name" : "Structure.Axis", "variable_name" : "DISPLACEMENT", "value" : [0.0, null, null], "constrained" : [true, false, false]}},
                {"python_module" : "assign_vector_variable_process", "kratos_module" : "KratosMultiphysics", "Parameters" : {"model_part_name" : "Structure.Base", "variable_name" : "DISPLACEMENT", "value" : [null, 0.0, null], "constrained" : [false, true, false]}}]}}""")
        solver_settings = parameters["solver_settings"]
        parameters["problem_data"].AddDouble("end_time", end_time)
        for name in ("structural_solver_settings", "thermal_solver_settings"): solver_settings[name]["time_stepping"].AddDouble("time_step", time_step)
        solver_settings["metallurgy_settings"]["kinetics"]["martensite"].AddDouble("start_temperature", martensite_start)
        solver_settings["metallurgy_settings"]["kinetics"]["latent_heat"].AddDouble("martensite", latent_heat)

        with KratosUnittest.WorkFolderScope(".", __file__):
            files = {"steel_quenching_test.mdpa" : mesh, **{"steel_quenching_test_{}.json".format(name) : value for name, value in materials.items()}}
            try:
                for name, value in files.items():
                    with open(name, "w") as file: file.write(value)
                model = KM.Model()
                ConvectionDiffusionAnalysis(model, parameters).Run()
            finally:
                for name in files: kratos_utilities.DeleteFileIfExisting(name)
        structure = model["Structure"]
        fraction = KM.KratosGlobals.GetVariable("MARTENSITE_FRACTION")
        nodes = [structure.Nodes[_node(i, 0)] for i in range(NX + 1)]
        stress = [np.mean([vector[1] for vector in structure.Elements[i + 1].CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, structure.ProcessInfo)]) for i in range(NX)]
        return x, np.array([node.GetSolutionStepValue(KM.TEMPERATURE) for node in nodes]), np.array([node.GetSolutionStepValue(fraction) for node in nodes]), np.array(stress)

    def test_residual_stresses(self):
        """Without transformations the skin has compression. With the martensite, which grows first in the skin and then in the core, the skin has tension"""
        x, temperature, martensite, thermal_stress = self._quench(-1.0e30)
        np.testing.assert_allclose(temperature, 20.0, atol=0.5)
        np.testing.assert_allclose(martensite, 0.0, atol=1.0e-12)
        _, _, martensite, stress = self._quench(MARTENSITE_START)
        np.testing.assert_allclose(martensite, 1.0 - math.exp(-0.011 * 380.0), atol=1.0e-3)
        for values in (thermal_stress, stress): self.assertLess(abs(np.dot(values, np.diff(x))) / THICKNESS, 0.01 * np.abs(values).max())
        self.assertLess(thermal_stress[-1], -3.0e7)
        self.assertGreater(thermal_stress[0], 0.0)
        self.assertGreater(stress[-1], 5.0e7)
        self.assertLess(stress[0], 0.0)

    def test_latent_heat(self):
        """The heat of the transformation makes slower the cooling. With the skin insulated the energy would be L / (rho c) degrees"""
        temperature = self._quench(MARTENSITE_START, end_time=40.0)[1]
        warmer = self._quench(MARTENSITE_START, latent_heat=5.0e8, end_time=40.0)[1]
        self.assertTrue(np.all(warmer > temperature + 10.0))
        self.assertTrue(np.all(warmer < temperature + 5.0e8 / HEAT_CAPACITY))


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
