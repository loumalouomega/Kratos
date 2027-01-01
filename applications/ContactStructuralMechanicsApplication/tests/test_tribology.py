import json
import math
import os

# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis as structural_mechanics_analysis
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA

from contact_structural_mechanics_test_factory import controlledExecutionScope
import test_frictional_laws

def _Tribology(pairs, **other_settings):
    return {"tribological_pairs" : pairs, **other_settings}

def _Pair(materials, parameters, law="Coulomb", **other_settings):
    return {"materials" : materials, "frictional_law" : law, "parameters" : parameters, **other_settings}

class _PatchAnalysis(test_frictional_laws._Analysis):
    """The patch of the frictional laws, with the friction defined between materials. The tribology is in the file of the materials"""

    def __init__(self, dim, method, tribology, names, law_settings=None, **options):
        super().__init__(dim, method, "Frictional", {"tribology" : {"filename" : "", "materials_filename" : ""}, **(law_settings or {})}, **options)
        with open(self.materials_file, "r") as materials_file:
            materials = json.load(materials_file)
        for material, name in zip(materials["properties"], names):
            material["Material"]["name"] = name
        materials.update(tribology)
        with open(self.materials_file, "w") as materials_file:
            json.dump(materials, materials_file)
        settings = self.project_parameters["processes"]["contact_process_list"][0]["Parameters"]["tribology"]
        for name in ("filename", "materials_filename"):
            settings[name].SetString(self.materials_file)

class _SlidingAnalysis(structural_mechanics_analysis.StructuralMechanicsAnalysis):
    """A block of length one (2D or 3D) pressed against a strip of two materials, the change is in x = 2, and dragged over it

    The strip is [0, 4], and the block is the slave unless the opposite is said. The names are the ones of the materials of the block, and of the two parts of the strip
    """

    STEPS = 8
    START = 0.43 # The left side of the block. NOTE: The nodes of both bodies do not coincide in any step, the convergence is worse if they do
    SLIP = 0.26 # In each step

    def __init__(self, dim, method, tribology, is_strip_slave=False, names=("Rubber", "Steel", "Ice"), temperature=None):
        self.dim = dim
        self.files = {name : os.path.abspath("tribology_test_{}_{}.json".format(name, os.getpid())) for name in ("materials", "tribology")}
        law = "LinearElasticPlaneStrain2DLaw" if dim == 2 else "LinearElastic3DLaw"
        materials = {"properties" : [{
            "model_part_name" : "Structure." + part,
            "properties_id"   : i + 1,
            "Material"        : {"name" : name, "Variables" : {"YOUNG_MODULUS" : 1.0e9, "POISSON_RATIO" : 0.0, "DENSITY" : 1.0, "THICKNESS" : 1.0}, "Tables" : {}, "constitutive_law" : {"name" : law}}
        } for i, (part, name) in enumerate(zip(("Rubber", "Steel", "Ice"), names))]}
        for name, contents in (("materials", materials), ("tribology", tribology)):
            with open(self.files[name], "w") as output_file:
                json.dump(contents, output_file)
        parameters = test_frictional_laws._CreateParameters(dim, method, "Frictional", {
            "assume_master_slave" : {"0" : ["StripContact" if is_strip_slave else "BlockContact"]},
            "contact_model_part"  : {"0" : ["StripContact", "BlockContact"]},
            "tribology"           : {"filename" : self.files["tribology"], "materials_filename" : self.files["materials"]}
        }, 1.0, 1.0, 1.0, {})
        parameters["problem_data"]["end_time"].SetDouble(1.0 + self.STEPS)
        parameters["solver_settings"]["material_import_settings"]["materials_filename"].SetString(self.files["materials"])
        parameters["solver_settings"]["model_import_settings"] = KM.Parameters("""{"input_type" : "use_input_model_part"}""")
        vertical = -1.0e-5
        drag = ["{}*(t-1.0)".format(self.SLIP)] + ["0.0"] * 2
        drag[dim - 1] = str(vertical)
        press = [0.0] * 3
        press[dim - 1] = vertical
        constraints = [
            test_frictional_laws._Displacement("StripBottom", [0.0, 0.0, 0.0], [0.0, "End"]),
            test_frictional_laws._Displacement("BlockTop", press, [0.0, 1.0]),
            test_frictional_laws._Displacement("BlockTop", drag, [1.0, "End"])
        ]
        parameters["processes"]["constraints_process_list"] = KM.Parameters(json.dumps(constraints))
        super().__init__(KM.Model(), parameters)
        self._CreateMesh(self.model["Structure"])
        self.ratios = []
        self.temperature = temperature
        self.positions = [] # Of the left side of the block
        self.accumulated_slips = []
        self.coefficients = [] # The friction coefficient of each slave node, with its initial position
        self.converged = []

    def _CreateMesh(self, structure):
        properties = structure.CreateNewProperties(0)
        for name in ("Steel", "Rubber", "Ice", "StripContact", "BlockContact", "StripBottom", "BlockTop"):
            structure.CreateSubModelPart(name)
        ids = {"node" : 0, "element" : 0, "condition" : 0}
        def create_body(origin, sizes, divisions, get_part, contact, contact_level, fixed):
            nodes = {}
            depth = divisions[2] if self.dim == 3 else 0
            for i in range(divisions[0] + 1):
                for j in range(divisions[1] + 1):
                    for k in range(depth + 1):
                        ids["node"] += 1
                        x, height, width = origin[0] + i * sizes[0]/divisions[0], origin[1] + j * sizes[1]/divisions[1], k * sizes[2]/max(depth, 1)
                        structure.CreateNewNode(ids["node"], x, height if self.dim == 2 else width, 0.0 if self.dim == 2 else height)
                        nodes[i, j, k] = ids["node"]
            for i in range(divisions[0]):
                for j in range(divisions[1]):
                    for k in range(max(depth, 1)):
                        if self.dim == 2:
                            name, indexes = "Element2D4N", [(i, j, 0), (i + 1, j, 0), (i + 1, j + 1, 0), (i, j + 1, 0)]
                        else:
                            name, indexes = "Element3D8N", [(a, b, c) for b in (j, j + 1) for a, c in ((i, k), (i + 1, k), (i + 1, k + 1), (i, k + 1))]
                        ids["element"] += 1
                        part = structure.GetSubModelPart(get_part(i))
                        structure.CreateNewElement("SmallDisplacement" + name, ids["element"], [nodes[index] for index in indexes], properties)
                        part.AddElements([ids["element"]])
                        part.AddNodes([nodes[index] for index in indexes])
            level, is_top = contact_level
            part = structure.GetSubModelPart(contact)
            for i in range(divisions[0]):
                for k in range(max(depth, 1)):
                    indexes = [(i + 1, level, 0), (i, level, 0)] if self.dim == 2 else [(i, level, k), (i + 1, level, k), (i + 1, level, k + 1), (i, level, k + 1)]
                    if not is_top:
                        indexes.reverse()
                    ids["condition"] += 1
                    structure.CreateNewCondition("LineCondition2D2N" if self.dim == 2 else "SurfaceCondition3D4N", ids["condition"], [nodes[index] for index in indexes], properties)
                    part.AddConditions([ids["condition"]])
            part.AddNodes([node for (i, j, k), node in nodes.items() if j == level])
            structure.GetSubModelPart(fixed).AddNodes([node for (i, j, k), node in nodes.items() if j == divisions[1] - level])
        create_body([0.0, 0.0], [4.0, 0.5, 2.0], [8, 1, 2], lambda i : "Steel" if i < 4 else "Ice", "StripContact", (1, True), "StripBottom")
        create_body([self.START, 0.5], [1.0, 0.5, 1.0], [2, 2, 2], lambda i : "Rubber", "BlockContact", (0, False), "BlockTop")
        if self.dim == 3: # The block is in the middle of the strip
            for node in structure.GetSubModelPart("Rubber").Nodes:
                node.Y += 0.5
                node.Y0 += 0.5

    def Initialize(self):
        try:
            super().Initialize()
        finally:
            for name in self.files.values():
                os.remove(name)

    def InitializeSolutionStep(self):
        if self.temperature is not None:
            KM.VariableUtils().SetNonHistoricalVariable(KM.TEMPERATURE, self.temperature, self.model["Structure"].Nodes)
        super().InitializeSolutionStep()

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        self.converged.append(self.model["Structure"].ProcessInfo[KM.NL_ITERATION_NUMBER] < 30)
        reaction = [sum(node.GetSolutionStepValue(KM.REACTION)[i] for node in self.model["Structure.BlockTop"].Nodes) for i in range(3)]
        self.ratios.append(abs(reaction[0]/reaction[self.dim - 1]))
        self.positions.append(self.START + max(0.0, self.SLIP * (self.time - 1.0)))
        slaves = [node for node in self.model["Structure.BlockContact"].Nodes]
        self.accumulated_slips.append(sum(node.GetValue(CSMA.ACCUMULATED_SLIP) for node in slaves)/len(slaves))
        self.coefficients.append([(node.X0, node.GetValue(KM.FRICTION_COEFFICIENT)) for node in slaves])

class TestTribology(KratosUnittest.TestCase):
    """Checks the friction defined between materials"""

    def setUp(self):
        self.severity = KM.Logger.GetDefaultOutput().GetSeverity()
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)

    def tearDown(self):
        KM.Logger.GetDefaultOutput().SetSeverity(self.severity)

    def _Run(self, analysis_type, *args, **kwargs):
        with controlledExecutionScope(os.path.dirname(os.path.realpath(__file__))):
            analysis = analysis_type(*args, **kwargs)
            analysis.Run()
        return analysis

    def _CheckEqualToContactPair(self, dim, method):
        """One pair of materials is the same as one contact pair"""
        for law, parameters in (("Coulomb", {"FRICTION_COEFFICIENT" : 0.1}), ("PowerLaw", {"FRICTION_POWER_COEFFICIENT" : 2.0, "FRICTION_POWER_EXPONENT" : 0.8, "FRICTION_REFERENCE_PRESSURE" : 1.0e3})):
            reference = self._Run(test_frictional_laws._Analysis, dim, method, "Frictional", {"frictional_law" : law, "frictional_law_parameters" : {"0" : parameters}})
            for names in (["Steel", "Rubber"], ["Rubber", "Steel"]):
                analysis = self._Run(_PatchAnalysis, dim, method, _Tribology([_Pair(["Steel", "Rubber"], parameters, law)]), names)
                self.assertTrue(all(analysis.converged))
                self.assertEqual(analysis.iterations, reference.iterations)
                self.assertVectorAlmostEqual(analysis.Displacements(), reference.Displacements(), 14)
                self.assertVectorAlmostEqual(analysis.Forces(), reference.Forces(), 4)

    def _CheckSliding(self, dim, method, is_strip_slave=False):
        """The friction coefficient changes from one material to the other"""
        pairs = [_Pair(["Rubber", "Steel"], {"FRICTION_COEFFICIENT" : 0.3}), _Pair(["Ice", "Rubber"], {"FRICTION_COEFFICIENT" : 0.05})]
        analysis = self._Run(_SlidingAnalysis, dim, method, _Tribology(pairs), is_strip_slave)
        if method == "ALM": # NOTE: With these tolerances some steps of the penalty formulation do not converge, also with the same friction in all the strip
            self.assertTrue(all(analysis.converged))
        for i in range(1, analysis.STEPS + 1):
            # If the block is the slave the friction is the one of its position at the beginning of the step. If it is the strip, the slave nodes have always the same material, but it changes in one element
            position = analysis.positions[i] if is_strip_slave else analysis.positions[i - 1]
            steel = min(max(2.0 - position, 0.0), 1.0) # The part of the block over the steel
            if 0.0 < steel < 1.0: # NOTE: The pressure is not uniform
                delta = 0.06 if is_strip_slave else 0.015 if method == "ALM" else 0.04
            else: # NOTE: If the strip is the slave there is the same difference with a contact pair
                delta = 0.01 if is_strip_slave else 0.002
            self.assertAlmostEqual(analysis.ratios[i], 0.3 * steel + 0.05 * (1.0 - steel), delta=delta)

    def _CheckEvolution(self, dim, method):
        """The friction coefficient depends on the time, the position and the nodal variables. The block slides over the strip from the second step"""
        def run(value, **kwargs):
            """Returns the position of the center of the block at the beginning and at the end of each step, the ratio of the forces and the slip"""
            analysis = self._Run(_SlidingAnalysis, dim, method, {"default_pair" : {"parameters" : {"FRICTION_COEFFICIENT" : value}}}, **kwargs)
            centers = [position + 0.5 for position in analysis.positions]
            return list(zip(centers[:-1], centers[1:], analysis.ratios[1:], analysis.accumulated_slips[1:]))

        for i, (_, _, ratio, _) in enumerate(run("0.1 + 0.02*t")):
            self.assertAlmostEqual(ratio, 0.1 + 0.02 * (i + 2), delta=0.002)
        for _, _, ratio, _ in run({"value" : 0.4, "factors" : [{"variable" : "TEMPERATURE", "data" : [[20.0, 1.0], [220.0, 0.5]]}]}, temperature=120.0):
            self.assertAlmostEqual(ratio, 0.3, delta=0.002)

        # A function of the position
        self._CheckPattern(dim, method, {"default_pair" : {"parameters" : {"FRICTION_COEFFICIENT" : "0.1*X"}}}, False)
        self._CheckPattern(dim, method, {"default_pair" : {"parameters" : {"FRICTION_COEFFICIENT" : {"function" : "0.1*X", "attached_to" : "Rubber"}}}}, False)
        self._CheckPattern(dim, method, {"default_pair" : {"parameters" : {"FRICTION_COEFFICIENT" : "0.1*x"}}}, True)

        start = _SlidingAnalysis.START + 0.5
        # The slip accumulated in the previous steps
        for previous_center, center, ratio, accumulated_slip in run({"variable" : "ACCUMULATED_SLIP", "data" : [[0.0, 0.3], [1.0, 0.1]]}):
            self.assertAlmostEqual(accumulated_slip, center - start, 3)
            self.assertAlmostEqual(ratio, max(0.3 - 0.2 * (previous_center - start), 0.1), delta=0.002)

    def _CheckPattern(self, dim, method, tribology, is_moving, **kwargs):
        """The friction coefficient is 0.1 by the initial position of the block, or by the one over the strip at the beginning of the step"""
        analysis = self._Run(_SlidingAnalysis, dim, method, tribology, **kwargs)
        for i in range(1, analysis.STEPS + 1):
            offset = analysis.positions[i - 1] - analysis.START if is_moving else 0.0
            for position, coefficient in analysis.coefficients[i]:
                self.assertAlmostEqual(coefficient, 0.1 * (position + offset), 5)
            # NOTE: The pressure is not uniform, as the friction tilts the block: the resultant is displaced about the friction coefficient by the half of the height (0.25)
            self.assertAlmostEqual(analysis.ratios[i], 0.1 * (analysis.START + 0.5 + offset), delta=0.01)

    def _CheckAttachedToStrip(self, dim, method):
        """A pattern in the strip, which is the master"""
        value = {"function" : "0.1*X", "attached_to" : "Strip"}
        self._CheckPattern(dim, method, _Tribology([_Pair(["Rubber", "Strip"], {"FRICTION_COEFFICIENT" : value})]), True, names=("Rubber", "Strip", "Strip"))

    def test_contact_pair_alm_2D(self):
        self._CheckEqualToContactPair(2, "ALM")

    def test_contact_pair_alm_3D(self):
        self._CheckEqualToContactPair(3, "ALM")

    def test_contact_pair_penalty_2D(self):
        self._CheckEqualToContactPair(2, "Penalty")

    def test_contact_pair_penalty_3D(self):
        self._CheckEqualToContactPair(3, "Penalty")

    def test_sliding_alm_2D(self):
        self._CheckSliding(2, "ALM")

    def test_sliding_alm_3D(self):
        self._CheckSliding(3, "ALM")

    def test_sliding_penalty_2D(self):
        self._CheckSliding(2, "Penalty")

    def test_sliding_penalty_3D(self):
        self._CheckSliding(3, "Penalty")

    def test_sliding_strip_slave_alm_2D(self):
        self._CheckSliding(2, "ALM", True)

    def test_sliding_strip_slave_alm_3D(self):
        self._CheckSliding(3, "ALM", True)

    def test_evolution_alm_2D(self):
        self._CheckEvolution(2, "ALM")

    def test_evolution_penalty_2D(self):
        self._CheckEvolution(2, "Penalty")

    def test_attached_to_strip_alm_2D(self):
        self._CheckAttachedToStrip(2, "ALM")

    def test_attached_to_strip_penalty_3D(self):
        self._CheckAttachedToStrip(3, "Penalty")

    def test_friction_defined_twice(self):
        tribology = _Tribology([_Pair(["Steel", "Rubber"], {"FRICTION_COEFFICIENT" : 0.1})])
        for settings in ({"friction_coefficients" : {"0" : 0.1}}, {"frictional_law" : "Tresca"}, {"frictional_law_parameters" : {"0" : {"FRICTION_COEFFICIENT" : 0.1}}}):
            with self.assertRaisesRegex(Exception, "The friction is defined twice"):
                self._Run(_PatchAnalysis, 2, "ALM", tribology, ["Steel", "Rubber"], settings)

    def test_missing_pair(self):
        with self.assertRaisesRegex(Exception, "There is no tribological pair, nor a default one, for \"[A-Za-z]+\" and \"[A-Za-z]+\""):
            self._Run(_PatchAnalysis, 2, "ALM", _Tribology([_Pair(["Steel", "Steel"], {"FRICTION_COEFFICIENT" : 0.1})]), ["Steel", "Rubber"])

if __name__ == '__main__':
    KratosUnittest.main()
