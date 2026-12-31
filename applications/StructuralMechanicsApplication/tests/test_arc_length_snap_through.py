import KratosMultiphysics
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

# Two-bar truss: half span, rise, and axial stiffness
HALF_SPAN = 10.0
RISE = 1.0
YOUNG_MODULUS = 2.0e6
AREA = 0.5
REFERENCE_LOAD = 100.0

def AnalyticLoad(deflection):
    """Vertical load of a shallow two-bar truss with Green-Lagrange strain, for any deflection of the apex."""
    length_cubed = (HALF_SPAN**2 + RISE**2)**1.5
    current_rise = RISE - deflection
    return YOUNG_MODULUS * AREA * (RISE**2 - current_rise**2) * current_rise / length_cubed

class SnapThroughAnalysis(StructuralMechanicsAnalysis):
    def __init__(self, model, parameters, load_is_nodal):
        super().__init__(model, parameters)
        self.load_is_nodal = load_is_nodal
        self.path = []

    def ApplyBoundaryConditions(self):
        super().ApplyBoundaryConditions()
        # As the load processes do, reset the load to its reference value in each step
        model_part = self.model["Structure"]
        load = KratosMultiphysics.Vector([0.0, -REFERENCE_LOAD, 0.0])
        if self.load_is_nodal:
            model_part.GetNode(2).SetSolutionStepValue(StructuralMechanicsApplication.POINT_LOAD, load)
        else:
            model_part.GetCondition(1).SetValue(StructuralMechanicsApplication.POINT_LOAD, load)

    def OutputSolutionStep(self):
        super().OutputSolutionStep()
        model_part = self.model["Structure"]
        if self.load_is_nodal:
            load = model_part.GetNode(2).GetSolutionStepValue(StructuralMechanicsApplication.POINT_LOAD_Y)
        else:
            load = model_part.GetCondition(1).GetValue(StructuralMechanicsApplication.POINT_LOAD)[1]
        self.path.append((-model_part.GetNode(2).GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Y), -load))

class TestArcLengthSnapThrough(KratosUnittest.TestCase):
    def _FillModelPart(self, model_part):
        model_part.ProcessInfo.SetValue(KratosMultiphysics.DOMAIN_SIZE, 3)

        model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        model_part.CreateNewNode(2, HALF_SPAN, RISE, 0.0)
        model_part.CreateNewNode(3, 2.0 * HALF_SPAN, 0.0, 0.0)

        properties = model_part.CreateNewProperties(1)
        properties.SetValue(KratosMultiphysics.YOUNG_MODULUS, YOUNG_MODULUS)
        properties.SetValue(StructuralMechanicsApplication.CROSS_AREA, AREA)
        properties.SetValue(StructuralMechanicsApplication.TRUSS_PRESTRESS_PK2, 0.0)
        properties.SetValue(KratosMultiphysics.DENSITY, 0.0)
        properties.SetValue(KratosMultiphysics.CONSTITUTIVE_LAW, StructuralMechanicsApplication.TrussConstitutiveLaw())
        model_part.CreateNewElement("TrussElement3D2N", 1, [1, 2], properties)
        model_part.CreateNewElement("TrussElement3D2N", 2, [2, 3], properties)
        model_part.CreateNewCondition("PointLoadCondition3D1N", 1, [2], properties)

        load_model_part = model_part.CreateSubModelPart("Load")
        load_model_part.AddNodes([2])
        load_model_part.AddConditions([1])

        KratosMultiphysics.VariableUtils().AddDof(KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.REACTION_X, model_part)
        KratosMultiphysics.VariableUtils().AddDof(KratosMultiphysics.DISPLACEMENT_Y, KratosMultiphysics.REACTION_Y, model_part)
        KratosMultiphysics.VariableUtils().AddDof(KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.REACTION_Z, model_part)
        for node in model_part.Nodes:
            node.Fix(KratosMultiphysics.DISPLACEMENT_Z)
            if node.Id != 2:
                node.Fix(KratosMultiphysics.DISPLACEMENT_X)
                node.Fix(KratosMultiphysics.DISPLACEMENT_Y)

    def _Run(self, load_is_nodal, predictor_sign, number_of_steps):
        parameters = KratosMultiphysics.Parameters("""{
            "problem_data"    : {
                "problem_name"  : "snap_through",
                "parallel_type" : "OpenMP",
                "echo_level"    : 0,
                "start_time"    : 0.0,
                "end_time"      : 1.0
            },
            "solver_settings" : {
                "solver_type"               : "Static",
                "model_part_name"           : "Structure",
                "domain_size"               : 3,
                "echo_level"                : 0,
                "analysis_type"             : "non_linear",
                "model_import_settings"     : { "input_type" : "use_input_model_part" },
                "time_stepping"             : { "time_step" : 1.0 },
                "solving_strategy_settings" : {
                    "type"              : "arc_length",
                    "advanced_settings" : {
                        "desired_iterations"        : 4,
                        "max_radius_factor"         : 5.0,
                        "min_radius_factor"         : 0.01,
                        "loads_sub_model_part_list" : ["Load"],
                        "loads_variable_list"       : ["POINT_LOAD"]
                    }
                },
                "convergence_criterion"       : "residual_criterion",
                "residual_relative_tolerance" : 1.0e-10,
                "residual_absolute_tolerance" : 1.0e-8,
                "max_iteration"               : 30,
                "linear_solver_settings"      : { "solver_type" : "skyline_lu_factorization" }
            },
            "processes"        : {},
            "output_processes" : {}
        }""")
        parameters["problem_data"]["end_time"].SetDouble(number_of_steps - 0.5)
        parameters["solver_settings"]["solving_strategy_settings"]["advanced_settings"].AddString("predictor_sign", predictor_sign)
        model = KratosMultiphysics.Model()
        analysis = SnapThroughAnalysis(model, parameters, load_is_nodal)
        self._FillModelPart(model["Structure"])
        analysis.Run()
        return analysis.path

    def _CheckCompletePath(self, path):
        limit_load = 2.0 / 3.0**1.5 * YOUNG_MODULUS * AREA * RISE**3 / (HALF_SPAN**2 + RISE**2)**1.5
        for deflection, load in path:
            self.assertAlmostEqual(load, AnalyticLoad(deflection), delta=1.0e-6 * limit_load)

        # The path goes through both limit points and rises again above the first one
        loads = [load for _, load in path]
        deflections = [deflection for deflection, _ in path]
        self.assertTrue(all(b > a for a, b in zip(deflections, deflections[1:])))
        self.assertGreater(deflections[-1], 2.2 * RISE)
        self.assertGreater(loads[-1], limit_load)
        self.assertLess(min(loads), -0.95 * limit_load)
        self.assertGreater(max(load for deflection, load in path if deflection < RISE), 0.95 * limit_load)

    def test_condition_load(self):
        self._CheckCompletePath(self._Run(False, "previous_increment", 80))

    def test_nodal_load(self):
        self._CheckCompletePath(self._Run(True, "previous_increment", 80))

    def test_condition_and_nodal_loads_give_the_same_path(self):
        for condition_point, nodal_point in zip(self._Run(False, "previous_increment", 40), self._Run(True, "previous_increment", 40)):
            self.assertAlmostEqual(condition_point[0], nodal_point[0], places=10)
            self.assertAlmostEqual(condition_point[1], nodal_point[1], places=6)

    def test_positive_predictor_does_not_pass_the_limit_point(self):
        # With the former rule the load cannot decrease along the path
        path = self._Run(False, "positive", 80)
        limit_deflection = RISE * (1.0 - 3.0**-0.5)
        self.assertFalse(any(1.2 * limit_deflection < deflection < RISE for deflection, _ in path[:-1]) and path[-1][0] > 2.2 * RISE)

    def test_unknown_predictor(self):
        with self.assertRaisesRegex(Exception, "predictor_sign"):
            self._Run(False, "wrong_option", 1)

if __name__ == '__main__':
    KratosUnittest.main()
