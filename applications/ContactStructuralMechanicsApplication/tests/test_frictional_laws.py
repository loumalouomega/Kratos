import math
import os

# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis as structural_mechanics_analysis
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA

from contact_structural_mechanics_test_factory import controlledExecutionScope

# Two blocks of size one, pressed one against the other (first step) and then dragged (second step)
_MESHES = {
    2: {
        "mesh": "ALM_frictional_contact_test_2D/hyper_simple_patch_test",
        "law": "LinearElasticPlaneStrain2DLaw",
        "parts": ["Parts_Parts_Auto2", "Parts_Parts_Auto3"],
        "slave": "Parts_Parts_Auto2",
        "bottom": "DISPLACEMENT_Displacement_Auto2",
        "top": "IMPOSE_DISP_Auto1",
        "press": ["0.0", "-2.0e-3", "0.0"],
        "drag": ["{}*1.0e-3*(t-1.0)", "-2.0e-3", "0.0"]
    },
    3: {
        "mesh": "ALM_frictionless_contact_test_3D/3D_contact_simplest_patch_matching_test",
        "law": "HyperElastic3DLaw",
        "parts": ["Parts_Parts_Auto1", "Parts_Parts_Auto2"],
        "slave": "Parts_Parts_Auto2",
        "bottom": "DISPLACEMENT_Displacement_Auto1",
        "top": "DISPLACEMENT_Displacement_Auto2",
        "press": ["0.0", "0.0", "-1.0e-3"],
        "drag": ["{}*1.0e-3*(t-1.0)", "{}*0.4e-3*(t-1.0)", "-1.0e-3"]
    }
}

_MU = 0.1

def _Displacement(name, value, interval):
    return {
        "python_module" : "assign_vector_variable_process",
        "kratos_module" : "KratosMultiphysics",
        "Parameters"    : {
            "model_part_name" : "Structure." + name,
            "variable_name"   : "DISPLACEMENT",
            "value"           : value,
            "interval"        : interval
        }
    }

def _CreateParameters(dim, method, contact_type, law_settings, drag_factor, drag_time, time_step, solver_settings):
    import json
    mesh = _MESHES[dim]
    parameters = {
        "problem_data" : {
            "problem_name"  : "frictional_laws_test",
            "parallel_type" : "OpenMP",
            "echo_level"    : 0,
            "start_time"    : 0.0,
            "end_time"      : 1.0 + drag_time
        },
        "solver_settings" : {
            "solver_type"                     : "Static",
            "model_part_name"                 : "Structure",
            "domain_size"                     : dim,
            "echo_level"                      : 0,
            "analysis_type"                   : "non_linear",
            "model_import_settings"           : {"input_type" : "mdpa", "input_filename" : mesh["mesh"]},
            "material_import_settings"        : {"materials_filename" : ""},
            "time_stepping"                   : {"time_step" : time_step},
            "convergence_criterion"           : "contact_residual_criterion",
            "displacement_relative_tolerance" : 1.0e-9,
            "displacement_absolute_tolerance" : 1.0e-9,
            "residual_relative_tolerance"     : 1.0e-9,
            "residual_absolute_tolerance"     : 1.0e-9,
            "max_iteration"                   : 30,
            "buffer_size"                     : 3,
            "linear_solver_settings"          : {"solver_type" : "skyline_lu_factorization"},
            "contact_settings"                : {"mortar_type" : method + "Contact" + contact_type}
        },
        "processes" : {
            "constraints_process_list" : [
                _Displacement(mesh["bottom"], [0.0, 0.0, 0.0], [0.0, "End"]),
                _Displacement(mesh["top"], mesh["press"], [0.0, 1.0]),
                _Displacement(mesh["top"], [value.format(drag_factor) for value in mesh["drag"]], [1.0, "End"])
            ],
            "contact_process_list" : [{
                "python_module" : method.lower() + "_contact_process",
                "kratos_module" : "KratosMultiphysics.ContactStructuralMechanicsApplication",
                "Parameters"    : {
                    "model_part_name"     : "Structure",
                    "assume_master_slave" : {"0" : [mesh["slave"]]},
                    "contact_model_part"  : {"0" : ["Contact_Part"]},
                    "contact_type"        : contact_type
                }
            }]
        }
    }
    parameters["processes"]["contact_process_list"][0]["Parameters"].update(law_settings)
    parameters["solver_settings"].update(solver_settings)
    return KM.Parameters(json.dumps(parameters))

class _Analysis(structural_mechanics_analysis.StructuralMechanicsAnalysis):
    """Analysis with the materials defined here"""

    def __init__(self, dim, method, contact_type, law_settings, drag_factor=1.0, drag_time=1.0, time_step=1.0, solver_settings=None):
        self.dim = dim
        self.materials_file = os.path.abspath("frictional_laws_test_materials_{}.json".format(os.getpid()))
        materials = KM.Parameters("""{"properties" : []}""")
        for i, part in enumerate(_MESHES[dim]["parts"]):
            material = KM.Parameters("""{"Material" : {"Variables" : {"YOUNG_MODULUS" : 1.0e9, "POISSON_RATIO" : 0.3, "DENSITY" : 1.0, "THICKNESS" : 1.0}, "Tables" : {}, "constitutive_law" : {}}}""")
            material.AddString("model_part_name", "Structure." + part)
            material.AddInt("properties_id", i + 1)
            material["Material"]["constitutive_law"].AddString("name", _MESHES[dim]["law"])
            materials["properties"].Append(material)
        parameters = _CreateParameters(dim, method, contact_type, law_settings, drag_factor, drag_time, time_step, solver_settings or {})
        parameters["solver_settings"]["material_import_settings"]["materials_filename"].SetString(self.materials_file)
        with open(self.materials_file, "w") as materials_file:
            materials_file.write(materials.PrettyPrintJsonString())
        super().__init__(KM.Model(), parameters)
        self.converged = []
        self.iterations = []
        self.step = 1
        self.states = []
        self.slips = []

    def Initialize(self):
        try:
            super().Initialize()
        finally:
            os.remove(self.materials_file)

    def FinalizeSolutionStep(self):
        if self.step == 1 or self.time > 1.0: # Without a change of the displacement imposed there is nothing to solve, and the relative criterion compares rounding errors
            self.converged.append(self.model["Structure"].ProcessInfo[KM.NL_ITERATION_NUMBER] < 30)
        self.iterations.append(self.model["Structure"].ProcessInfo[KM.NL_ITERATION_NUMBER])
        self.step += 1
        super().FinalizeSolutionStep()
        self.slips.append(self.MeanSlip())
        self.states.append({node.Id : {variable.Name() : node.GetValue(variable) for variable in (CSMA.ACCUMULATED_SLIP, CSMA.FRICTIONAL_WORK, CSMA.WEAR_DEPTH, CSMA.RATE_STATE_VARIABLE)} for node in self.SlaveNodes()})

    def MeanSlip(self):
        """Tangential slip of the last step, as difference of the mean displacement of both surfaces"""
        contact = self.structure.GetSubModelPart("Contact_Part").Nodes
        increments = []
        for is_slave in (True, False):
            nodes = [node for node in contact if node.Is(KM.SLAVE) == is_slave]
            increments.append([sum(node.GetSolutionStepValue(KM.DISPLACEMENT)[i] - node.GetSolutionStepValue(KM.DISPLACEMENT, 1)[i] for node in nodes)/len(nodes) for i in range(self.dim - 1)])
        return math.sqrt(sum((a - b)**2 for a, b in zip(*increments)))

    @property
    def structure(self):
        return self.model["Structure"]

    def SlaveNodes(self):
        return [node for node in self.structure.GetSubModelPart("Contact").Nodes if node.Is(KM.SLAVE)]

    def Displacements(self):
        return [value for node in self.structure.Nodes for value in node.GetSolutionStepValue(KM.DISPLACEMENT)]

    def Forces(self):
        """Tangential and normal forces transferred by the contact, with respect to the deformed interface"""
        reaction = [sum(node.GetSolutionStepValue(KM.REACTION)[i] for node in self.structure.GetSubModelPart(_MESHES[self.dim]["bottom"]).Nodes) for i in range(3)]
        normal = [sum(node.GetSolutionStepValue(KM.NORMAL)[i] for node in self.SlaveNodes()) for i in range(3)]
        norm_normal = math.sqrt(sum(value**2 for value in normal))
        normal_force = sum(r * n for r, n in zip(reaction, normal))/norm_normal
        return math.sqrt(sum((r - normal_force * n/norm_normal)**2 for r, n in zip(reaction, normal))), abs(normal_force)

    def Multipliers(self, node):
        """Normal and tangential Lagrange multipliers of a node"""
        multiplier = node.GetSolutionStepValue(KM.VECTOR_LAGRANGE_MULTIPLIER)
        normal = node.GetSolutionStepValue(KM.NORMAL)
        normal_multiplier = sum(l * n for l, n in zip(multiplier, normal))
        return normal_multiplier, [l - normal_multiplier * n for l, n in zip(multiplier, normal)]

    def Overlap(self):
        """Length (2D) or area (3D) where both blocks are in contact, as the top one slides over the bottom one"""
        contact = [node for node in self.structure.GetSubModelPart("Contact_Part").Nodes]
        overlap = 1.0
        for coordinate in ("X", "Y")[:self.dim - 1]:
            slave = [getattr(node, coordinate) for node in contact if node.Is(KM.SLAVE)]
            master = [getattr(node, coordinate) for node in contact if node.IsNot(KM.SLAVE)]
            overlap *= min(max(slave), max(master)) - max(min(slave), min(master))
        return overlap


class TestFrictionalLaws(KratosUnittest.TestCase):
    """Checks the frictional laws selected by name in the settings, with the ALM and penalty conditions"""

    def setUp(self):
        self.severity = KM.Logger.GetDefaultOutput().GetSeverity()
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)

    def tearDown(self):
        KM.Logger.GetDefaultOutput().SetSeverity(self.severity)

    def _Run(self, dim, method, contact_type="Frictional", law_settings=None, nodal_thresholds=None, drag_factor=1.0, drag_time=1.0, time_step=1.0, temperature=None, solver_settings=None):
        with controlledExecutionScope(os.path.dirname(os.path.realpath(__file__))):
            analysis = _Analysis(dim, method, contact_type, law_settings or {}, drag_factor, drag_time, time_step, solver_settings)
            analysis.Initialize()
            for node in analysis.SlaveNodes():
                if nodal_thresholds is not None: # The value of the node has priority over the one of the properties
                    node.SetValue(CSMA.TRESCA_FRICTION_THRESHOLD, nodal_thresholds[node.Id])
                if temperature is not None:
                    node.SetValue(KM.TEMPERATURE, temperature)
            analysis.RunSolutionLoop()
            analysis.Finalize()
        self.assertTrue(all(analysis.converged))
        return analysis

    def _CheckSlip(self, analysis):
        self.assertTrue(all(node.Is(KM.SLIP) and node.Is(KM.ACTIVE) for node in analysis.SlaveNodes()))

    def _CheckTresca(self, dim, method):
        coulomb = self._Run(dim, method, law_settings={"frictional_law" : "Coulomb", "friction_coefficients" : {"0" : _MU}})
        normal_force = coulomb.Forces()[1]
        self.assertGreater(normal_force, 1.0e3)
        self._CheckSlip(coulomb)
        if dim == 3 and method == "ALM": # The normal force includes the penalty of the gap of each pair, which is only zero on average, so the multipliers are checked
            for node in coulomb.SlaveNodes():
                normal_multiplier, tangent_multiplier = coulomb.Multipliers(node)
                slip = node.GetSolutionStepValue(CSMA.WEIGHTED_SLIP)
                norm_tangent = math.sqrt(sum(value**2 for value in tangent_multiplier))
                self.assertAlmostEqual(norm_tangent/(_MU * abs(normal_multiplier)), 1.0, 6)
                self.assertAlmostEqual(sum(t * s for t, s in zip(tangent_multiplier, slip))/(norm_tangent * math.sqrt(sum(value**2 for value in slip))), 1.0, 6)
        else:
            self.assertAlmostEqual(coulomb.Forces()[0]/(_MU * normal_force), 1.0, 9 if dim == 2 else 6)

        threshold = 0.5 * _MU * normal_force
        analysis = self._Run(dim, method, law_settings={"frictional_law" : "TrescaFrictionalLaw", "tresca_thresholds" : {"0" : threshold}})
        self._CheckSlip(analysis)
        self.assertAlmostEqual(analysis.Forces()[0]/(threshold * analysis.Overlap()), 1.0, 6 if dim == 2 else 4)

        # A big threshold means stick. The drag is smaller, otherwise the shear would open the contact
        stick = self._Run(dim, method, law_settings={"frictional_law" : "Tresca", "tresca_thresholds" : {"0" : 1.0e12}}, drag_factor=1.0e-2)
        self.assertTrue(all(node.IsNot(KM.SLIP) and node.Is(KM.ACTIVE) for node in stick.SlaveNodes()))

        # With the pressures of the Coulomb solution, both laws are the same
        if dim == 3 and method == "Penalty": # The conditions paired to a node do not have the same pressure, so the constant pressure of the patch is considered
            thresholds = {node.Id : _MU * normal_force / coulomb.Overlap() for node in coulomb.SlaveNodes()}
        else:
            thresholds = {node.Id : - _MU * node.GetValue(CSMA.AUGMENTED_NORMAL_CONTACT_PRESSURE) for node in coulomb.SlaveNodes()}
        if method == "ALM":
            self.assertGreater(abs(coulomb.structure.ProcessInfo[KM.SCALE_FACTOR] - 1.0), 1.0e-3)
        equivalent = self._Run(dim, method, law_settings={"frictional_law" : "Tresca", "tresca_thresholds" : {"0" : 1.0}}, nodal_thresholds=thresholds)
        self.assertVectorAlmostEqual(equivalent.Displacements(), coulomb.Displacements(), 6 if dim == 3 and method == "Penalty" else 9)

    def _CheckCappedCoulomb(self, dim, method):
        def capped_settings(friction_coefficient, cohesion, maximum_threshold):
            return {"frictional_law" : "CappedCoulomb", "friction_coefficients" : {"0" : friction_coefficient}, "friction_cohesions" : {"0" : cohesion}, "tresca_thresholds" : {"0" : maximum_threshold}}

        # Without reaching the maximum threshold and without cohesion it is Coulomb
        coulomb = self._Run(dim, method, law_settings={"frictional_law" : "Coulomb", "friction_coefficients" : {"0" : _MU}})
        self._CheckSlip(coulomb)
        analysis = self._Run(dim, method, law_settings=capped_settings(_MU, 0.0, 1.0e12))
        self.assertVectorAlmostEqual(analysis.Displacements(), coulomb.Displacements(), 10)

        # If the maximum threshold is always reached it is Tresca
        threshold = 0.25 * _MU * coulomb.Forces()[1]
        tresca = self._Run(dim, method, law_settings={"frictional_law" : "Tresca", "tresca_thresholds" : {"0" : threshold}})
        self._CheckSlip(tresca)
        analysis = self._Run(dim, method, law_settings=capped_settings(_MU, 10.0 * threshold, threshold)) # The cohesion is bigger, as the pressure of a pair may be slightly positive
        self.assertVectorAlmostEqual(analysis.Displacements(), tresca.Displacements(), 10)

        # Only with cohesion it is Tresca too
        analysis = self._Run(dim, method, law_settings=capped_settings(0.0, threshold, 1.0e12))
        self.assertVectorAlmostEqual(analysis.Displacements(), tresca.Displacements(), 10)

        # Cohesion and friction coefficient: both forces are added
        analysis = self._Run(dim, method, law_settings=capped_settings(0.5 * _MU, threshold, 1.0e12))
        self._CheckSlip(analysis)
        if method == "ALM":
            self._CheckMultipliers(analysis, lambda pressure: threshold + 0.5 * _MU * pressure)
        if dim == 2 or method == "Penalty":
            tangent_force, normal_force = analysis.Forces()
            self.assertAlmostEqual(tangent_force/(threshold * analysis.Overlap() + 0.5 * _MU * normal_force), 1.0, 6 if dim == 2 else 4)

        # The maximum threshold is only reached in the nodes with more pressure
        if dim == 3 and method == "ALM":
            pressures = [abs(analysis.Multipliers(node)[0]) * analysis.structure.ProcessInfo[KM.SCALE_FACTOR] for node in analysis.SlaveNodes()]
            maximum_threshold = threshold + 0.5 * _MU * 0.5 * (min(pressures) + max(pressures))
            analysis = self._Run(dim, method, law_settings=capped_settings(0.5 * _MU, threshold, maximum_threshold))
            self._CheckSlip(analysis)
            self._CheckMultipliers(analysis, lambda pressure: min(threshold + 0.5 * _MU * pressure, maximum_threshold))
            capped = [threshold + 0.5 * _MU * abs(analysis.Multipliers(node)[0]) * analysis.structure.ProcessInfo[KM.SCALE_FACTOR] > maximum_threshold for node in analysis.SlaveNodes()]
            self.assertTrue(any(capped) and not all(capped))

    def _CheckMultipliers(self, analysis, threshold, places=6):
        """Checks that the tangential traction of the nodes is the threshold of the law"""
        scale_factor = analysis.structure.ProcessInfo[KM.SCALE_FACTOR]
        for node in analysis.SlaveNodes():
            normal_multiplier, tangent_multiplier = analysis.Multipliers(node)
            traction = scale_factor * math.sqrt(sum(value**2 for value in tangent_multiplier))
            self.assertAlmostEqual(traction/threshold(scale_factor * abs(normal_multiplier)), 1.0, places)

    def _CheckThreshold(self, dim, method, name, parameters, threshold):
        """Checks a law which only depends on the pressure: traction in the nodes (ALM) and force transferred (2D, where the pressure is constant)"""
        settings = {"frictional_law" : name, "frictional_law_parameters" : {"0" : parameters}}
        if dim == 3 and method == "ALM": # The conditions paired to a node have different gaps, which are only zero on average. A law which is not proportional to the pressure is only exact if their effect in the augmented pressure is small
            settings["advanced_ALM_parameters"] = {"manual_ALM" : True, "penalty" : 1.0e8, "scale_factor" : 1.0e9}
        analysis = self._Run(dim, method, law_settings=settings)
        self._CheckSlip(analysis)
        if method == "ALM":
            self._CheckMultipliers(analysis, threshold, 6 if dim == 2 else 3)
        tangent_force, normal_force = analysis.Forces()
        ratio = tangent_force/(threshold(normal_force/analysis.Overlap()) * analysis.Overlap())
        if dim == 2:
            self.assertAlmostEqual(ratio, 1.0, 5 if method == "ALM" else 4)
        elif method == "Penalty": # The conditions paired to a node have different pressures. The laws are concave, so the force is lower than the one of the mean pressure
            self.assertLess(ratio, 1.0 + 1.0e-4)
            self.assertGreater(ratio, 0.8)
        return analysis

    def _CheckPressureLaws(self, dim, method):
        coulomb = self._Run(dim, method, law_settings={"frictional_law" : "Coulomb", "frictional_law_parameters" : {"0" : {"FRICTION_COEFFICIENT" : _MU}}})
        reference = self._Run(dim, method, law_settings={"frictional_law" : "Coulomb", "friction_coefficients" : {"0" : _MU}})
        self.assertEqual(coulomb.Displacements(), reference.Displacements()) # Both ways of defining the parameters are the same
        pressure = coulomb.Forces()[1]/coulomb.Overlap()

        # Smooth transition between Coulomb with cohesion and Tresca
        maximum, cohesion = 0.5 * _MU * pressure, 0.1 * _MU * pressure
        self._CheckThreshold(dim, method, "SmoothCappedCoulomb", {"FRICTION_COEFFICIENT" : _MU, "FRICTION_COHESION" : cohesion, "TRESCA_FRICTION_THRESHOLD" : maximum}, lambda p: maximum * math.tanh((cohesion + _MU * p)/maximum))
        analysis = self._Run(dim, method, law_settings={"frictional_law" : "SmoothCappedCoulomb", "frictional_law_parameters" : {"0" : {"FRICTION_COEFFICIENT" : _MU, "TRESCA_FRICTION_THRESHOLD" : 1.0e14}}})
        self.assertVectorAlmostEqual(analysis.Displacements(), coulomb.Displacements(), 9)

        # Power law
        coefficient = _MU * pressure**0.2
        self._CheckThreshold(dim, method, "PowerLaw", {"FRICTION_POWER_COEFFICIENT" : coefficient, "FRICTION_POWER_EXPONENT" : 0.8, "FRICTION_REFERENCE_PRESSURE" : 1.0e-3 * pressure}, lambda p: coefficient * p**0.8)
        analysis = self._Run(dim, method, law_settings={"frictional_law" : "PowerLaw", "frictional_law_parameters" : {"0" : {"FRICTION_POWER_COEFFICIENT" : _MU, "FRICTION_POWER_EXPONENT" : 1.0, "FRICTION_REFERENCE_PRESSURE" : 1.0}}})
        self.assertVectorAlmostEqual(analysis.Displacements(), coulomb.Displacements(), 10)

        # Wanheim-Bay: in the transition and in the proportional region
        m = 0.3
        root = math.sqrt(1.0 - m)
        limit = (1.0 + 0.5 * math.pi + math.acos(m) + math.sqrt(1.0 - m**2))/(1.0 + root) # Relative to the shear yield stress
        def wanheim_bay(p, k):
            if p < limit * k:
                return p * (1.0 - root)/limit
            return k * (1.0 - root) + k * (m - 1.0 + root) * (1.0 - math.exp((limit - p/k) * (1.0 - root)/(limit * (m - 1.0 + root))))
        for factor in (0.5, 2.0):
            k = factor * pressure/limit
            self._CheckThreshold(dim, method, "WanheimBay", {"FRICTION_FACTOR" : m, "FRICTION_SHEAR_YIELD_STRESS" : k}, lambda p: wanheim_bay(p, k))

    def _CheckSlipLaws(self, dim, method):
        def run(name, parameters, **options):
            settings = {"frictional_law" : name, "frictional_law_parameters" : {"0" : parameters}}
            if dim == 3 and method == "ALM": # The normal force includes the penalty of the gap of each pair (also with Coulomb), see _CheckThreshold
                settings["advanced_ALM_parameters"] = {"manual_ALM" : True, "penalty" : 1.0e8, "scale_factor" : 1.0e9}
            analysis = self._Run(dim, method, law_settings=settings, **options)
            self._CheckSlip(analysis)
            return analysis

        def check(analysis, friction_coefficient, places):
            """The friction coefficient is the one of the law. The laws need the slip, which is estimated with the displacements of both surfaces"""
            tangent_force, normal_force = analysis.Forces()
            self.assertAlmostEqual(tangent_force/(friction_coefficient * normal_force), 1.0, places)

        coulomb = run("Coulomb", {"FRICTION_COEFFICIENT" : _MU})
        slip = coulomb.MeanSlip()
        constant = {"STATIC_FRICTION_COEFFICIENT" : _MU, "DYNAMIC_FRICTION_COEFFICIENT" : _MU}
        decay = {"STATIC_FRICTION_COEFFICIENT" : 1.2 * _MU, "DYNAMIC_FRICTION_COEFFICIENT" : 0.8 * _MU}

        # With both coefficients equal, all of them are Coulomb
        for name, parameters in (("StaticDynamicCoulomb", {"FRICTION_DECAY_COEFFICIENT" : 1.0/slip}), ("SlipWeakening", {"FRICTION_CRITICAL_SLIP" : slip}), ("Stribeck", {"STRIBECK_VELOCITY" : slip})):
            analysis = run(name, {**constant, **parameters})
            self.assertVectorAlmostEqual(analysis.Displacements(), coulomb.Displacements(), 10)
        analysis = run("WearCoulomb", {"FRICTION_COEFFICIENT" : _MU, "WORN_FRICTION_COEFFICIENT" : _MU, "FRICTION_CRITICAL_WORK" : 1.0})
        self.assertVectorAlmostEqual(analysis.Displacements(), coulomb.Displacements(), 10)

        # The friction coefficient depends on the velocity: the same slip in half of the time. The time step also has to be considered
        for time_step in (1.0, 0.5):
            analysis = run("StaticDynamicCoulomb", {**decay, "FRICTION_DECAY_COEFFICIENT" : 1.0/slip}, time_step=time_step)
            velocity = analysis.MeanSlip()/time_step
            check(analysis, 0.8 * _MU + 0.4 * _MU * math.exp(-velocity/slip), 2)
            analysis = run("Stribeck", {**decay, "STRIBECK_VELOCITY" : slip, "VISCOUS_FRICTION_COEFFICIENT" : 0.5 * _MU/slip}, time_step=time_step)
            velocity = analysis.MeanSlip()/time_step
            check(analysis, 0.8 * _MU + 0.4 * _MU * math.exp(-(velocity/slip)**2) + 0.5 * _MU * velocity/slip, 2)
            parameters = {"FRICTION_COEFFICIENT" : _MU, "RATE_STATE_DIRECT_EFFECT" : 0.1 * _MU, "RATE_STATE_EVOLUTION_EFFECT" : 0.05 * _MU, "REFERENCE_SLIP_VELOCITY" : 0.1 * slip, "FRICTION_CRITICAL_SLIP" : slip, "MINIMUM_SLIP_VELOCITY" : 1.0e-3 * slip}
            analysis = run("RateAndState", parameters, time_step=time_step)
            velocity = analysis.MeanSlip()/time_step
            states = [state["RATE_STATE_VARIABLE"] for state in analysis.states[-1].values()]
            state = sum(states)/len(states)
            check(analysis, 0.1 * _MU * math.asinh((velocity + 1.0e-3 * slip)/(0.2 * slip) * math.exp((1.0 + 0.05 * math.log(0.1 * state))/0.1)), 2)

        # The friction coefficient depends on the accumulated slip, whatever the number of steps
        accumulated_slips = []
        for time_step in (1.0, 0.25):
            analysis = run("SlipWeakening", {**decay, "FRICTION_CRITICAL_SLIP" : slip}, time_step=time_step)
            values = [state["ACCUMULATED_SLIP"] for state in analysis.states[-1].values()]
            accumulated_slips.append(sum(values)/len(values))
            check(analysis, 0.8 * _MU + 0.4 * _MU * math.exp(-accumulated_slips[-1]/slip), 2)
        self.assertAlmostEqual(accumulated_slips[0]/slip, 1.0, delta=0.1) # A bit bigger than with Coulomb
        self.assertAlmostEqual(accumulated_slips[1]/accumulated_slips[0], 1.0, 2 if method == "ALM" else 1) # The penalty formulation has a small slip in stick, which is not accumulated

        # The wear of the previous steps modifies the friction coefficient
        pressure = coulomb.Forces()[1]/coulomb.Overlap()
        work = _MU * pressure * slip
        analysis = run("WearCoulomb", {"FRICTION_COEFFICIENT" : _MU, "WORN_FRICTION_COEFFICIENT" : 1.5 * _MU, "FRICTION_CRITICAL_WORK" : work, "ARCHARD_WEAR_COEFFICIENT" : 1.0e-12}, drag_time=2.0)
        works, depths = ([state[name] for state in analysis.states[-2].values()] for name in ("FRICTIONAL_WORK", "WEAR_DEPTH"))
        previous_work = sum(works)/len(works)
        self.assertAlmostEqual(previous_work/work, 1.0, 1)
        self.assertAlmostEqual(sum(depths)/len(depths)/(1.0e-12 * previous_work/_MU), 1.0, 6 if dim == 2 else 3) # In 3D there is a small slip when both blocks are pressed
        # In 3D the pairs have different pressures, so the work is not the same in all the nodes, and the mean one is approximate
        check(analysis, 1.5 * _MU - 0.5 * _MU * math.exp(-previous_work/work), 2 if dim == 2 else 1)

        # The friction coefficient depends on the temperature of the nodes
        analysis = run("ThermalCoulomb", {"FRICTION_COEFFICIENT" : _MU/0.75, "FRICTION_REFERENCE_TEMPERATURE" : 20.0, "FRICTION_LIMIT_TEMPERATURE" : 220.0, "FRICTION_TEMPERATURE_EXPONENT" : 2.0}, temperature=120.0)
        self.assertVectorAlmostEqual(analysis.Displacements(), coulomb.Displacements(), 10)

    def _CheckOrthotropic(self, dim, method):
        def run(parameters):
            analysis = self._Run(dim, method, law_settings={"frictional_law" : "OrthotropicCoulomb", "frictional_law_parameters" : {"0" : parameters}})
            self._CheckSlip(analysis)
            return analysis

        # With the same coefficients it is Coulomb, whatever the direction
        coulomb = self._Run(dim, method, law_settings={"frictional_law" : "Coulomb", "friction_coefficients" : {"0" : _MU}})
        analysis = run({"FRICTION_COEFFICIENT" : _MU, "FRICTION_COEFFICIENT_2" : _MU, "FRICTION_DIRECTION_X" : 0.6, "FRICTION_DIRECTION_Y" : 0.8})
        self.assertVectorAlmostEqual(analysis.Displacements(), coulomb.Displacements(), 10)

        # In 2D there is only one direction, the other coefficient is not considered
        if dim == 2:
            analysis = run({"FRICTION_COEFFICIENT" : _MU, "FRICTION_COEFFICIENT_2" : 0.5 * _MU, "FRICTION_DIRECTION_X" : 1.0})
            self.assertVectorAlmostEqual(analysis.Displacements(), coulomb.Displacements(), 10)
            analysis = run({"FRICTION_COEFFICIENT" : 0.5 * _MU, "FRICTION_COEFFICIENT_2" : _MU, "FRICTION_DIRECTION_Z" : 1.0})
            self.assertVectorAlmostEqual(analysis.Displacements(), coulomb.Displacements(), 10)
            return

        # The traction is in the ellipse, and the slip has the direction given by the potential
        for potential, material_direction in (((_MU, 0.5 * _MU), (1.0, 0.0, 0.0)), ((1.0, 1.0), (1.0, 0.0, 0.0)), ((_MU, 0.5 * _MU), (0.6, 0.8, 0.0))):
            analysis = run({"FRICTION_COEFFICIENT" : _MU, "FRICTION_COEFFICIENT_2" : 0.5 * _MU, "SLIP_POTENTIAL_COEFFICIENT_1" : potential[0], "SLIP_POTENTIAL_COEFFICIENT_2" : potential[1], "FRICTION_DIRECTION_X" : material_direction[0], "FRICTION_DIRECTION_Y" : material_direction[1], "FRICTION_DIRECTION_Z" : material_direction[2]})
            if method == "ALM":
                for node in analysis.SlaveNodes():
                    # The nodes shared by several conditions have the mean of tractions with slightly different directions
                    is_shared = sum(node.Id in [condition_node.Id for condition_node in condition.GetNodes()] for condition in analysis.structure.GetSubModelPart("Contact_Part").Conditions) > 1
                    normal_multiplier, traction = analysis.Multipliers(node)
                    normal = node.GetSolutionStepValue(KM.NORMAL)
                    normal_component = sum(a * b for a, b in zip(material_direction, normal))
                    first = [material_direction[i] - normal_component * normal[i] for i in range(3)]
                    norm_first = math.sqrt(sum(value**2 for value in first))
                    first = [value/norm_first for value in first]
                    second = [normal[1] * first[2] - normal[2] * first[1], normal[2] * first[0] - normal[0] * first[2], normal[0] * first[1] - normal[1] * first[0]]
                    t1, t2 = (sum(a * b for a, b in zip(traction, direction)) for direction in (first, second))
                    self.assertAlmostEqual(math.hypot(t1/_MU, t2/(0.5 * _MU))/abs(normal_multiplier), 1.0, 4 if is_shared else 6)
                    slip = node.GetSolutionStepValue(CSMA.WEIGHTED_SLIP)
                    s1, s2 = (sum(a * b for a, b in zip(slip, direction)) for direction in (first, second))
                    self.assertAlmostEqual((s1 * t2 * potential[0]**2)/(s2 * t1 * potential[1]**2), 1.0, 1 if is_shared else 5)
            else:
                reaction = [sum(node.GetSolutionStepValue(KM.REACTION)[i] for node in analysis.structure.GetSubModelPart(_MESHES[dim]["bottom"]).Nodes) for i in range(3)]
                t1 = material_direction[0] * reaction[0] + material_direction[1] * reaction[1]
                t2 = material_direction[0] * reaction[1] - material_direction[1] * reaction[0]
                self.assertAlmostEqual(math.hypot(t1/_MU, t2/(0.5 * _MU))/abs(reaction[2]), 1.0, 2)

    def _CheckBristles(self, dim, method):
        """The laws of Dahl and LuGre do not have stick, so the traction depends on all the slip"""
        coulomb = self._Run(dim, method, law_settings={"frictional_law" : "Coulomb", "friction_coefficients" : {"0" : _MU}})
        slip = coulomb.MeanSlip()
        parameters = {"Dahl" : {"FRICTION_COEFFICIENT" : _MU}, "LuGre" : {"STATIC_FRICTION_COEFFICIENT" : 1.2 * _MU, "DYNAMIC_FRICTION_COEFFICIENT" : 0.8 * _MU, "STRIBECK_VELOCITY" : slip, "VISCOUS_FRICTION_COEFFICIENT" : 0.1 * _MU/slip}}
        for name, law_parameters in parameters.items():
            for relative_stiffness in (1.0, 1.0e2): # NOTE: With a much higher one (1.0e3) the penalty formulation in 2D does not converge in the first step with slip
                stiffness = relative_stiffness * _MU/slip
                settings = {"frictional_law" : name, "frictional_law_parameters" : {"0" : {**law_parameters, "BRISTLE_STIFFNESS" : stiffness}}}
                if dim == 3 and method == "ALM": # See _CheckSlipLaws
                    settings["advanced_ALM_parameters"] = {"manual_ALM" : True, "penalty" : 1.0e8, "scale_factor" : 1.0e9}
                analysis = self._Run(dim, method, law_settings=settings, time_step=0.25)
                self._CheckSlip(analysis)

                # The friction coefficient of the last step, with the slip of each one
                deflection = 0.0
                for i, increment in enumerate(analysis.slips[-4:]):
                    velocity = increment/0.25
                    limit = _MU if name == "Dahl" else 0.8 * _MU + 0.4 * _MU * math.exp(-(velocity/slip)**2)
                    deflection = (deflection + increment)/(1.0 + stiffness * increment/limit)
                friction_coefficient = stiffness * deflection + (0.0 if name == "Dahl" else 0.1 * _MU * velocity/slip)
                tangent_force, normal_force = analysis.Forces()
                self.assertAlmostEqual(tangent_force/(friction_coefficient * normal_force), 1.0, 1)
                if name == "Dahl" and relative_stiffness > 1.0: # Coulomb
                    self.assertAlmostEqual(tangent_force/(_MU * normal_force), 1.0, 2)

    def _CheckFrictionless(self, dim, method):
        reference = self._Run(dim, method, contact_type="Frictionless")
        self.assertGreater(reference.Forces()[1], 1.0e3)
        for settings in ({"frictional_law" : "Coulomb", "friction_coefficients" : {"0" : 0.0}}, {"frictional_law" : "Tresca", "tresca_thresholds" : {"0" : 0.0}}, {"frictional_law" : "CappedCoulomb", "tresca_thresholds" : {"0" : 1.0e12}}):
            settings["not_normal_update_frictional"] = True # As in the frictionless contact
            analysis = self._Run(dim, method, law_settings=settings)
            self.assertVectorAlmostEqual(analysis.Displacements(), reference.Displacements(), 10)

    def test_alm_2D(self):
        self._CheckTresca(2, "ALM")

    def test_alm_3D(self):
        self._CheckTresca(3, "ALM")

    def test_penalty_2D(self):
        self._CheckTresca(2, "Penalty")

    def test_penalty_3D(self):
        self._CheckTresca(3, "Penalty")

    def test_capped_coulomb_alm_2D(self):
        self._CheckCappedCoulomb(2, "ALM")

    def test_capped_coulomb_alm_3D(self):
        self._CheckCappedCoulomb(3, "ALM")

    def test_capped_coulomb_penalty_2D(self):
        self._CheckCappedCoulomb(2, "Penalty")

    def test_capped_coulomb_penalty_3D(self):
        self._CheckCappedCoulomb(3, "Penalty")

    def test_capped_coulomb_without_maximum_threshold(self):
        with self.assertRaisesRegex(RuntimeError, "must be positive"):
            self._Run(2, "ALM", law_settings={"frictional_law" : "CappedCoulomb", "friction_coefficients" : {"0" : _MU}})

    def test_pressure_laws_alm_2D(self):
        self._CheckPressureLaws(2, "ALM")

    def test_pressure_laws_alm_3D(self):
        self._CheckPressureLaws(3, "ALM")

    def test_pressure_laws_penalty_2D(self):
        self._CheckPressureLaws(2, "Penalty")

    def test_pressure_laws_penalty_3D(self):
        self._CheckPressureLaws(3, "Penalty")

    def test_slip_laws_alm_2D(self):
        self._CheckSlipLaws(2, "ALM")

    def test_slip_laws_alm_3D(self):
        self._CheckSlipLaws(3, "ALM")

    def test_slip_laws_penalty_2D(self):
        self._CheckSlipLaws(2, "Penalty")

    def test_slip_laws_penalty_3D(self):
        self._CheckSlipLaws(3, "Penalty")

    def test_orthotropic_alm_2D(self):
        self._CheckOrthotropic(2, "ALM")

    def test_orthotropic_alm_3D(self):
        self._CheckOrthotropic(3, "ALM")

    def test_orthotropic_penalty_2D(self):
        self._CheckOrthotropic(2, "Penalty")

    def test_orthotropic_penalty_3D(self):
        self._CheckOrthotropic(3, "Penalty")

    def test_bristles_alm_2D(self):
        self._CheckBristles(2, "ALM")

    def test_bristles_alm_3D(self):
        self._CheckBristles(3, "ALM")

    def test_bristles_penalty_2D(self):
        self._CheckBristles(2, "Penalty")

    def test_bristles_penalty_3D(self):
        self._CheckBristles(3, "Penalty")

    def test_dynamic_slip_alm_3D(self):
        # The inertia is negligible, so the slip and the forces must be the static ones, although the time integration predicts a movement of the surfaces. Without operator threshold the slip is always computed with the mortar operators of the last converged configuration
        settings = {"law_settings" : {"friction_coefficients" : {"0" : _MU}, "operator_threshold" : 0.0}, "time_step" : 0.25}
        static = self._Run(3, "ALM", **settings)
        self._CheckSlip(static)
        for strategy in ("newton_raphson", "line_search"):
            dynamic = self._Run(3, "ALM", solver_settings={"solver_type" : "Dynamic", "solving_strategy_settings" : {"type" : strategy, "advanced_settings" : {}}}, **settings)
            self._CheckSlip(dynamic)
            for dynamic_node, static_node in zip(dynamic.SlaveNodes(), static.SlaveNodes()):
                static_slip = static_node.GetSolutionStepValue(CSMA.WEIGHTED_SLIP)
                self.assertVectorAlmostEqual(dynamic_node.GetSolutionStepValue(CSMA.WEIGHTED_SLIP)/static_slip.norm_2(), static_slip/static_slip.norm_2(), 4)
            for dynamic_force, static_force in zip(dynamic.Forces(), static.Forces()):
                self.assertAlmostEqual(dynamic_force/static_force, 1.0, 4)

    def test_wrong_parameters(self):
        with self.assertRaisesRegex(NameError, "FRICTION_FACTOR.*is not a parameter of CoulombFrictionalLaw"):
            self._Run(2, "ALM", law_settings={"frictional_law" : "Coulomb", "frictional_law_parameters" : {"0" : {"FRICTION_FACTOR" : 0.5}}})
        with self.assertRaisesRegex(RuntimeError, "FRICTION_SHEAR_YIELD_STRESS is not defined"):
            self._Run(2, "Penalty", law_settings={"frictional_law" : "WanheimBay", "frictional_law_parameters" : {"0" : {"FRICTION_FACTOR" : 0.5}}})

    def test_frictionless_alm_2D(self):
        self._CheckFrictionless(2, "ALM")

    def test_frictionless_alm_3D(self):
        self._CheckFrictionless(3, "ALM")

    def test_frictionless_penalty_2D(self):
        self._CheckFrictionless(2, "Penalty")

    def test_frictionless_penalty_3D(self):
        self._CheckFrictionless(3, "Penalty")

    def test_unknown_law(self):
        with self.assertRaisesRegex(NameError, "NotALaw"):
            self._Run(2, "ALM", law_settings={"frictional_law" : "NotALaw"})

if __name__ == "__main__":
    KratosUnittest.main()
