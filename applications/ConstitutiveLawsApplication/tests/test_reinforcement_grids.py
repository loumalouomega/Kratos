import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite
from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis

MODELS = {} # The model must exist while its model part is used
STEEL = 200.0e3 # MPa
MEMBRANE, SHELL = ("XX", "YY", "XY"), ("XX", "YY", "XY", "KXX", "KYY", "KXY", "YZ", "XZ")
BILINEAR = {"YOUNG_MODULUS" : STEEL, "YIELD_STRESS" : 500.0, "ISOTROPIC_HARDENING_MODULUS" : 0.0, "CHABOCHE_C" : [0.0], "CHABOCHE_GAMMA" : [0.0]}


def _law(grids, name="ReinforcementMembraneLaw", base_law=None):
    settings = KM.Parameters("""{"name" : "%s", "grids" : []}""" % name)
    for grid in grids:
        item = KM.Parameters("{}")
        for key, value in grid.items():
            if isinstance(value, str): item.AddString(key, value)
            elif isinstance(value, int): item.AddInt(key, value)
            else: item.AddDouble(key, value)
        settings["grids"].Append(item)
    if base_law is not None: settings.AddValue("base_law", KM.Parameters(base_law))
    return settings


def _settings(law, parameters, strains, steps, variables=()):
    """strains: {component : final value or table}. The rest are zero"""
    settings = KM.Parameters("""{"controls" : {}, "material_parameters" : {}, "time_steps" : {}}""")
    settings.AddValue("constitutive_law", law)
    for name, value in parameters.items(): settings["material_parameters"].AddValue(name, KM.Parameters(str(value)))
    for name in (MEMBRANE if "Membrane" in law["name"].GetString() else SHELL):
        table = strains.get(name, 0.0)
        if not isinstance(table, list): table = [[0.0, 0.0], [1.0, table]]
        settings["controls"].AddValue(name, KM.Parameters("""{"type" : "strain", "table" : %s}""" % [[float(a), float(b)] for a, b in table]))
    settings["time_steps"].AddInt("number_of_steps", steps)
    settings.AddStringArray("output_variables", list(variables))
    return settings


def _run(*args, **kwargs):
    return {name : np.array(values) for name, values in MaterialPointAnalysis(_settings(*args, **kwargs)).Run().items()}


def _create_model_part(shell=False):
    model = KM.Model()
    model_part = model.CreateModelPart("main")
    MODELS["last"] = model
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, SMA.POINT_LOAD): model_part.AddNodalSolutionStepVariable(variable)
    if shell:
        for variable in (KM.ROTATION, KM.REACTION_MOMENT, SMA.POINT_MOMENT): model_part.AddNodalSolutionStepVariable(variable)
    model_part.SetBufferSize(2)
    return model_part


def _add_dofs(model_part, shell=False):
    for name in "XYZ":
        KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name), KM.KratosGlobals.GetVariable("REACTION_" + name), model_part)
        if shell: KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("ROTATION_" + name), KM.KratosGlobals.GetVariable("REACTION_MOMENT_" + name), model_part)


def _create_strategy(model_part, tolerance=1.0e-9):
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.DisplacementCriteria(tolerance, 1.0e-14), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), 40, True, False, False)
    strategy.Initialize()
    strategy.Check()
    return strategy


def _solve(strategy, model_part, time):
    model_part.CloneTimeStep(time)
    strategy.InitializeSolutionStep()
    strategy.Predict()
    converged = strategy.SolveSolutionStep()
    strategy.FinalizeSolutionStep()
    return converged


def _set_properties(properties, values):
    for name, value in values.items(): properties[KM.KratosGlobals.GetVariable(name)] = value


def _create_block(model_part, size, divisions, properties, first_node=1):
    """Hexahedra. Returns the function that gives the node (i, j, k)"""
    nx, ny, nz = divisions
    number = lambda i, j, k: first_node + i + (nx + 1) * (j + (ny + 1) * k)
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1): model_part.CreateNewNode(number(i, j, k), size[0] * i / nx, size[1] * j / ny, size[2] * k / nz)
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                model_part.CreateNewElement("SmallDisplacementElement3D8N", model_part.NumberOfElements() + 1,
                    [number(i, j, k), number(i + 1, j, k), number(i + 1, j + 1, k), number(i, j + 1, k), number(i, j, k + 1), number(i + 1, j, k + 1), number(i + 1, j + 1, k + 1), number(i, j + 1, k + 1)], properties)
    return number


class TestReinforcementGrids(KratosUnittest.TestCase):
    def test_orthogonal_grids(self):
        """Two orthogonal mats: in their directions they do not have any stiffness to shear, and at 45 degrees it is A E for each unit of engineering strain, because each bar has half of the strain and half of its force is shear"""
        area, thickness = 1.2e-3, 0.01
        for angle, shear in ((0.0, 0.0), (45.0, area * STEEL / 2.0)):
            law = _law([{"area" : area, "angle" : angle}, {"area" : area, "angle" : angle + 90.0}])
            results = _run(law, {"YOUNG_MODULUS" : STEEL, "THICKNESS" : thickness}, {"XY" : 1.0e-3}, 2, ["REINFORCEMENT_STRESSES"])
            np.testing.assert_allclose(results["CAUCHY_STRESS_VECTOR"][-1] * thickness, [0.0, 0.0, shear * 1.0e-3], atol=1.0e-12)
            np.testing.assert_allclose(results["REINFORCEMENT_STRESSES"][-1], np.array([1.0, -1.0]) * STEEL * 0.5e-3 * math.sin(math.radians(2.0 * angle)), atol=1.0e-9)
        # Any direction: N = A E e d (x) d
        angle, strain = math.radians(25.0), np.array([4.0e-4, -1.0e-4, 3.0e-4])
        results = _run(_law([{"area" : area, "angle" : 25.0}]), {"YOUNG_MODULUS" : STEEL, "THICKNESS" : thickness}, dict(zip(MEMBRANE, strain)), 2)
        projection = np.array([math.cos(angle)**2, math.sin(angle)**2, math.sin(angle) * math.cos(angle)])
        np.testing.assert_allclose(results["CAUCHY_STRESS_VECTOR"][-1] * thickness, area * STEEL * (projection @ strain) * projection, rtol=1.0e-10)

    def test_plastic_moment(self):
        """Two mats in the faces: the elastic stiffness A E h^2 for each mat, and the plastic moment 2 A f h. With only one of them there is coupling"""
        area, offset = 1.0e-3, 0.08
        grid = {"base_law" : "UniaxialChabocheLaw", "area" : area}
        both = _law([dict(grid, offset=offset), dict(grid, offset=-offset)], "ReinforcedShellSectionLaw")
        yielding = 500.0 / STEEL / offset
        results = _run(both, BILINEAR, {"KXX" : 3.0 * yielding}, 30, ["REINFORCEMENT_STRAINS"])
        curvature, stress = results["STRAIN"][:, 3], results["CAUCHY_STRESS_VECTOR"]
        expected = 2.0 * area * offset * np.minimum(500.0, STEEL * offset * curvature)
        np.testing.assert_allclose(stress[:, 3], expected, rtol=1.0e-9)
        self.assertLess(np.abs(np.delete(stress, 3, axis=1)).max(), 1.0e-12)
        np.testing.assert_allclose(results["REINFORCEMENT_STRAINS"][-1], [offset * curvature[-1], -offset * curvature[-1]])
        one = _run(_law([dict(grid, offset=offset)], "ReinforcedShellSectionLaw"), BILINEAR, {"XX" : 1.0e-3, "KXX" : 0.5 * yielding}, 2)["CAUCHY_STRESS_VECTOR"][-1]
        force = area * STEEL * (1.0e-3 + 0.5 * yielding * offset)
        np.testing.assert_allclose(one, [force, 0.0, 0.0, offset * force, 0.0, 0.0, 0.0, 0.0], rtol=1.0e-9, atol=1.0e-12)

    def test_rupture_and_corrosion(self):
        """Loss of area, strength and ductility. The elastic modulus of the steel does not change, and a broken bar does not have force again"""
        area, corrosion = 1.0e-3, 0.2
        grid = {"base_law" : "UniaxialChabocheLaw", "area" : area, "strength_loss" : 1.5, "ductility_loss" : 3.0, "ultimate_strain" : 0.05}
        path = {"XX" : [[0.0, 0.0], [0.5, 0.023], [0.6, 0.0], [1.0, 0.06]]}
        parameters = dict(BILINEAR, THICKNESS=1.0)
        given = _run(_law([dict(grid, corrosion=corrosion)]), parameters, path, 600)
        of_material = _run(_law([grid]), dict(parameters, REINFORCEMENT_CORROSION=corrosion), path, 600)
        for name in ("STRAIN", "CAUCHY_STRESS_VECTOR"): np.testing.assert_allclose(given[name], of_material[name])
        strain, stress = given["STRAIN"][:, 0], given["CAUCHY_STRESS_VECTOR"][:, 0] / area
        self.assertAlmostEqual(stress[0], 0.8 * STEEL * strain[0], delta=1.0e-6)
        yield_stress, ultimate = 0.8 * 500.0 * (1.0 - 1.5 * corrosion), 0.05 * (1.0 - 3.0 * corrosion)
        self.assertAlmostEqual(stress.max(), yield_stress, delta=1.0e-6)
        first = np.argmax(strain > ultimate)
        self.assertAlmostEqual(stress[first - 1], yield_stress, delta=1.0e-6)
        for i in range(first, first + 20):
            self.assertAlmostEqual(stress[i], yield_stress * max(0.0, 1.0 - (strain[i] / ultimate - 1.0) / 0.1), delta=1.0e-6)
        self.assertEqual(np.abs(stress[strain.searchsorted(1.1 * ultimate) + 1:]).max(), 0.0)
        # Without corrosion it does not break in this path until 0.05
        sound = _run(_law([grid]), parameters, {"XX" : 0.045}, 50)
        self.assertAlmostEqual(sound["CAUCHY_STRESS_VECTOR"][-1, 0], 500.0 * area, delta=1.0e-9)

    def test_robustness(self):
        steel = dict(BILINEAR, ISOTROPIC_HARDENING_MODULUS=2000.0, THICKNESS=0.01, REINFORCEMENT_CORROSION=0.1)
        grid = {"base_law" : "UniaxialChabocheLaw", "area" : 1.0e-3, "strength_loss" : 1.2, "ductility_loss" : 2.0, "ultimate_strain" : 0.011}
        grids = [dict(grid, angle=10.0), dict(grid, angle=100.0, area=5.0e-4)]
        sizes = {"XX" : (0.006, -0.002), "YY" : (-0.002, 0.007), "XY" : (0.004, 0.008), "KXX" : (0.05, 0.1), "KYY" : (-0.05, 0.07), "KXY" : (0.03, 0.05), "YZ" : (0.01, 0.01), "XZ" : (0.01, 0.01)}
        for law in (_law(grids), _law([dict(item, offset=offset) for item in grids for offset in (-0.05, 0.05)], "ReinforcedShellSectionLaw")):
            path = {name : [[0.0, 0.0], [0.5, first], [1.0, last]] for name, (first, last) in sizes.items()}
            settings = KM.Parameters("""{"analysis" : {}, "checks" : ["tangent", "units", "step_size", "restart", "clone", "repeat_call", "missing_data"],
                "optional_parameters" : ["REINFORCEMENT_CORROSION", "ISOTROPIC_HARDENING_MODULUS", "THICKNESS"], "tolerances" : {"tangent" : 1e-4}}""")
            settings["analysis"] = _settings(law, steel, path, 60)
            results = RunLawRobustnessSuite(settings)
            self.assertEqual(len(results), 7)
            for result in results.values():
                with self.subTest(law=law["name"].GetString(), check=result.name): self.assertTrue(result.passed, msg=str(result))

    def test_errors(self):
        for grids, name, base_law, message in (([{"area" : 0.0}], "ReinforcementMembraneLaw", None, "must be positive"), ([{"area" : 1.0, "offset" : 0.1}], "ReinforcementMembraneLaw", None, "cannot have \"offset\""),
            ([{"area" : 1.0, "angel" : 1.0}], "ReinforcedShellSectionLaw", None, "Unknown setting"), ([], "ReinforcedShellSectionLaw", None, "needs the list"), ([{"area" : 1.0, "base_law" : "LinearElastic3DLaw"}], "ReinforcementMembraneLaw", None, "must have 1 components"),
            ([{"area" : 1.0}], "ReinforcementMembraneLaw", "\"LinearElasticPlaneStress2DLaw\"", "does not have a \"base_law\"")):
            with self.assertRaisesRegex(Exception, message): KM.KratosGlobals.GetConstitutiveLaw(name).Create(_law(grids, name, base_law), KM.Properties(1))

    def test_strip_in_bending(self):
        """Doubly reinforced strip of thick shells with the concrete integrated in the thickness, and a moment in its end, against the stiffness of the section. The triangles have the direction of the bars in LOCAL_AXIS_1"""
        length, width, thickness, concrete, area, offset, moment = 4.0, 1.0, 0.2, 30.0e3, 1.0e-3, 0.07, 0.02
        for element in ("MITCThickShellElement3D4N", "CSDSG3ThickShellLinearElement3D3N"):
            model_part = _create_model_part(True)
            properties = model_part.CreateNewProperties(1)
            _set_properties(properties, {"THICKNESS" : thickness, "DENSITY" : 0.0})
            concrete_properties, steel_properties = KM.Properties(11), KM.Properties(12)
            _set_properties(concrete_properties, {"YOUNG_MODULUS" : concrete, "POISSON_RATIO" : 0.0, "DENSITY" : 0.0})
            concrete_properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("LinearElasticPlaneStress2DLaw").Clone()
            _set_properties(steel_properties, BILINEAR)
            properties.AddSubProperties(concrete_properties)
            properties.AddSubProperties(steel_properties)
            grid = {"base_law" : "UniaxialChabocheLaw", "properties_id" : 12, "area" : area}
            law = _law([dict(grid, offset=offset), dict(grid, offset=-offset)], "ReinforcedShellSectionLaw", """{"name" : "ThicknessIntegratedIsotropicConstitutiveLaw", "thickness_integration_points" : 5}""")
            properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("ReinforcedShellSectionLaw").Create(law, properties)
            number = 8
            for i in range(number + 1):
                for j in range(2): model_part.CreateNewNode(2 * i + j + 1, length * i / number, width * j, 0.0)
            _add_dofs(model_part, True)
            for i in range(number):
                a = 2 * i + 1
                if "4N" in element: model_part.CreateNewElement(element, i + 1, [a, a + 2, a + 3, a + 1], properties)
                else:
                    model_part.CreateNewElement(element, 2 * i + 1, [a, a + 2, a + 3], properties)
                    model_part.CreateNewElement(element, 2 * i + 2, [a, a + 3, a + 1], properties)
            if "3N" in element:
                for item in model_part.Elements: item.SetValue(KM.LOCAL_AXIS_1, KM.Array3([1.0, 0.0, 0.0]))
            for node in model_part.Nodes:
                for name in ("DISPLACEMENT_Y", "ROTATION_X", "ROTATION_Z") + (("DISPLACEMENT_X", "DISPLACEMENT_Z", "ROTATION_Y") if node.X == 0.0 else ()): node.Fix(KM.KratosGlobals.GetVariable(name))
                if node.X == length: model_part.CreateNewCondition("PointMomentCondition3D1N", node.Id, [node.Id], properties)
            strategy = _create_strategy(model_part)
            for node in model_part.Nodes:
                if node.X == length: node.SetSolutionStepValue(SMA.POINT_MOMENT, [0.0, -0.5 * moment, 0.0])
            self.assertTrue(_solve(strategy, model_part, 1.0))
            stiffness = concrete * thickness**3 / 12.0 + 2.0 * area * STEEL * offset**2
            tip = model_part.GetNode(2 * number + 1)
            self.assertAlmostEqual(tip.GetSolutionStepValue(KM.ROTATION_Y) / (-moment * length / stiffness), 1.0, delta=1.0e-6)
            self.assertAlmostEqual(tip.GetSolutionStepValue(KM.DISPLACEMENT_Z) / (0.5 * moment * length**2 / stiffness), 1.0, delta=1.0e-4)
            stresses = model_part.GetElement(1).CalculateOnIntegrationPoints(CLA.REINFORCEMENT_STRESSES, model_part.ProcessInfo)[0]
            np.testing.assert_allclose(np.sort(np.array(stresses)), np.array([-1.0, 1.0]) * STEEL * offset * moment / stiffness, rtol=1.0e-5)

    def _create_slab(self, mode, divisions=(6, 4, 2)):
        """Solid cantilever with a mat in the middle of its height: with the same nodes, or with others that are tied to the solid"""
        size = (3.0, 1.0, 0.3)
        model_part = _create_model_part()
        concrete, steel = model_part.CreateNewProperties(1), model_part.CreateNewProperties(2)
        _set_properties(concrete, {"YOUNG_MODULUS" : 30.0e3, "POISSON_RATIO" : 0.2, "DENSITY" : 0.0})
        concrete[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("LinearElastic3DLaw").Clone()
        _set_properties(steel, {"YOUNG_MODULUS" : STEEL, "THICKNESS" : 0.01, "DENSITY" : 0.0, "POISSON_RATIO" : 0.0})
        law = _law([{"area" : 0.01, "angle" : 30.0}, {"area" : 0.005, "angle" : 120.0}])
        steel[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("ReinforcementMembraneLaw").Create(law, steel)
        host = model_part.CreateSubModelPart("host")
        nx, ny, nz = divisions
        number = _create_block(host, size, divisions, concrete)
        grid = model_part.CreateSubModelPart("grid")
        if mode == "shared":
            mx, my, node = nx, ny, lambda i, j: number(i, j, 1)
        else:
            mx, my = (nx, ny) if mode == "tied" else (2 * nx + 1, 2 * ny + 1)
            node = lambda i, j: 1001 + i + (mx + 1) * j
            for j in range(my + 1):
                for i in range(mx + 1): grid.CreateNewNode(node(i, j), size[0] * i / mx, size[1] * j / my, size[2] / nz)
        for j in range(my):
            for i in range(mx): model_part.CreateNewElement("MembraneElement3D4N", model_part.NumberOfElements() + 1, [node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)], steel)
        _add_dofs(model_part)
        for item in host.Nodes:
            if item.X == 0.0:
                for name in "XYZ": item.Fix(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name))
            if item.X == size[0]:
                model_part.CreateNewCondition("PointLoadCondition3D1N", item.Id, [item.Id], concrete)
                item.SetSolutionStepValue(SMA.POINT_LOAD, [10.0 / ((ny + 1) * (nz + 1)), 1.0 / ((ny + 1) * (nz + 1)), 0.0])
        if mode != "shared": SMA.EmbeddedEntityUtility.TieNodes(grid, host)
        self.assertTrue(_solve(_create_strategy(model_part), model_part, 1.0))
        return np.array([node.GetSolutionStepValue(KM.DISPLACEMENT) for node in host.Nodes])

    def test_embedded(self):
        """The same displacements with shared nodes and with nodes tied to the solid in the same places, and similar ones with other mesh"""
        shared, tied, other = self._create_slab("shared"), self._create_slab("tied"), self._create_slab("other")
        scale = np.abs(shared).max()
        self.assertLess(np.abs(tied - shared).max(), 1.0e-8 * scale)
        self.assertLess(np.abs(other - shared).max(), 0.01 * scale)
        self.assertGreater(np.abs(other - shared).max(), 1.0e-6 * scale)

    def test_cracked_panel(self):
        """Panel in tension: before cracking the stiffness is the one of the complete section, and after it the one of the bars, with the force of the concrete between them"""
        area, thickness, concrete = 2.0e-3, 0.2, 30.0e3
        model_part = _create_model_part()
        solid, steel = model_part.CreateNewProperties(1), model_part.CreateNewProperties(2)
        _set_properties(solid, {"YOUNG_MODULUS" : concrete, "POISSON_RATIO" : 0.0, "DENSITY" : 0.0, "YIELD_STRESS" : 3.0, "FRACTURE_ENERGY" : 2.0e-4})
        solid[CLA.SOFTENING_TYPE] = 1
        solid[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("SmallStrainIsotropicDamage3DRankine").Clone()
        _set_properties(steel, {"YOUNG_MODULUS" : STEEL, "THICKNESS" : 0.01, "DENSITY" : 0.0, "POISSON_RATIO" : 0.0})
        steel[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("ReinforcementMembraneLaw").Create(_law([{"area" : area}, {"area" : area, "angle" : 90.0}]), steel)
        number = _create_block(model_part, (1.0, 1.0, thickness), (1, 1, 2), solid)
        model_part.CreateNewElement("MembraneElement3D4N", 100, [number(0, 0, 1), number(1, 0, 1), number(1, 1, 1), number(0, 1, 1)], steel)
        _add_dofs(model_part)
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_X)
            if node.Y == 0.0: node.Fix(KM.DISPLACEMENT_Y)
            if node.Z == 0.0: node.Fix(KM.DISPLACEMENT_Z)
        strategy = _create_strategy(model_part)
        strains, forces = np.linspace(0.0, 2.4e-3, 61)[1:], []
        for i, strain in enumerate(strains):
            for node in model_part.Nodes:
                if node.X == 1.0: node.SetSolutionStepValue(KM.DISPLACEMENT_X, strain)
            self.assertTrue(_solve(strategy, model_part, i + 1.0))
            forces.append(sum(node.GetSolutionStepValue(KM.REACTION_X) for node in model_part.Nodes if node.X == 1.0))
        forces = np.array(forces)
        bare, complete = area * STEEL, area * STEEL + concrete * thickness
        elastic = strains < 0.95 * 3.0 / concrete
        self.assertGreater(elastic.sum(), 1)
        np.testing.assert_allclose(forces[elastic], complete * strains[elastic], rtol=1.0e-4)
        cracked = forces[~elastic] / strains[~elastic]
        self.assertTrue(((cracked > bare) & (cracked < 1.0001 * complete)).all())
        self.assertTrue((np.diff(cracked[:9]) < 0.0).all())
        self.assertLess(cracked[-1], 1.01 * bare)

    def test_bond_slip(self):
        """A mat joined to a rigid surface with an elastic bond, and pulled from one end: u = F cosh(k x) / (A E k sinh(k L)), with k^2 = bond / (A E)"""
        area, length, bond, number, force = 1.0e-3, 1.0, 2000.0, 40, 0.1
        model_part = _create_model_part()
        steel, interface = model_part.CreateNewProperties(1), model_part.CreateNewProperties(2)
        _set_properties(steel, {"YOUNG_MODULUS" : STEEL, "THICKNESS" : 0.01, "DENSITY" : 0.0, "POISSON_RATIO" : 0.0})
        steel[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("ReinforcementMembraneLaw").Create(_law([{"area" : area}]), steel)
        _set_properties(interface, {"COHESIVE_NORMAL_STIFFNESS" : 1.0e6, "COHESIVE_SHEAR_STIFFNESS" : bond})
        interface[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("LinearCohesive3DLaw").Clone()
        node = lambda i, j, side: 1 + i + (number + 1) * (j + 2 * side)
        for side in range(2):
            for j in range(2):
                for i in range(number + 1): model_part.CreateNewNode(node(i, j, side), length * i / number, 1.0 * j, 0.0)
        for i in range(number):
            faces = [[node(i, 0, side), node(i + 1, 0, side), node(i + 1, 1, side), node(i, 1, side)] for side in range(2)]
            model_part.CreateNewElement("MembraneElement3D4N", i + 1, faces[1], steel)
            model_part.CreateNewElement("SmallDisplacementCohesiveElement3D8N", number + i + 1, faces[0] + faces[1], interface)
        _add_dofs(model_part)
        for j in range(2):
            for i in range(number + 1):
                for name in "XYZ": model_part.GetNode(node(i, j, 0)).Fix(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name))
            model_part.CreateNewCondition("PointLoadCondition3D1N", j + 1, [node(number, j, 1)], steel)
            model_part.GetNode(node(number, j, 1)).SetSolutionStepValue(SMA.POINT_LOAD, [0.5 * force, 0.0, 0.0])
        self.assertTrue(_solve(_create_strategy(model_part), model_part, 1.0))
        k = math.sqrt(bond / (area * STEEL))
        for i in range(number + 1):
            expected = force * math.cosh(k * length * i / number) / (area * STEEL * k * math.sinh(k * length))
            for j in range(2): self.assertAlmostEqual(model_part.GetNode(node(i, j, 1)).GetSolutionStepValue(KM.DISPLACEMENT_X) / expected, 1.0, delta=0.005)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
