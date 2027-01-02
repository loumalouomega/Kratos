import json
from math import sqrt
import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utils
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from KratosMultiphysics.ContactStructuralMechanicsApplication.thermal_contact_process import ThermalContactProcess

from frictional_blocks_utilities import CreateParameters, FrictionalBlocksAnalysis, FixDisplacement, TotalReaction

ALM, PENALTY = "ALMContactFrictional", "PenaltyContactFrictional"
MODULE = "KratosMultiphysics.ContactStructuralMechanicsApplication"


def _Process(name, **settings):
    return {"python_module" : name, "kratos_module" : MODULE, "Parameters" : settings}


class TestContactInterface(KratosUnittest.TestCase):
    """ Offset of the surfaces, thermal contact and wear """

    def setUp(self):
        self.file_name = self.id().split(".")[-1]
        severity = KM.Logger.GetDefaultOutput().GetSeverity()
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
        self.addCleanup(KM.Logger.GetDefaultOutput().SetSeverity, severity)
        for extension in (".mdpa", ".time", "_materials.json"): self.addCleanup(kratos_utils.DeleteFileIfExisting, self.file_name + extension)

    def _Run(self, blocks, mortar_type, law, end_time, conditions, output, first=(), last=(), time_step=1.0, **settings):
        parameters = json.loads(CreateParameters(self.file_name, blocks, [("upper_bottom", "base_top")], mortar_type, [law], end_time, time_step, **settings).WriteJsonString())
        processes = parameters["processes"]["contact_process_list"]
        processes[:] = [*first, *processes, *last]
        analysis = FrictionalBlocksAnalysis(KM.Model(), KM.Parameters(json.dumps(parameters)), conditions, output)
        analysis.Run()
        self.assertTrue(analysis.all_converged, analysis.iterations)
        return analysis

    def test_offset(self):
        """ Two blocks with a gap in the mesh and the same offset are as the blocks without them. Pressed, and then with a movement and friction """
        def Solve(mortar_type, gap):
            blocks = {"upper" : (np.linspace(0.0, 1.0, 5), np.linspace(1.0, 1.5, 3) + gap), "base" : (np.linspace(-0.5, 1.5, 8), np.linspace(0.5, 1.0, 2))}
            results = []

            def Conditions(model_part, time):
                FixDisplacement(model_part.GetSubModelPart("base").Nodes, 0.0, 0.0)
                FixDisplacement(model_part.GetSubModelPart("upper_top").Nodes, 2.0e-3 * (time - 1.0), -1.0e-3)

            first = [_Process("contact_offset_process", model_part_name="Structure.upper_bottom", offset=0.3 * gap), _Process("contact_offset_process", model_part_name="Structure.base_top", offset="0.7*{}*(1+0*t)".format(gap))] if gap else []
            self._Run(blocks, mortar_type, 0.3, 3.0, Conditions, lambda model_part, time : results.append(TotalReaction(model_part.GetSubModelPart("upper_top").Nodes)), first)
            return np.array(results)

        for mortar_type in (ALM, PENALTY):
            with self.subTest(mortar_type=mortar_type):
                reference = Solve(mortar_type, 0.0)
                self.assertGreater(abs(reference[0, 1]), 1.0)
                self.assertAlmostEqual(abs(reference[-1, 0] / reference[-1, 1]), 0.3, 3)
                for gap in (0.1, 2.0, -0.05): np.testing.assert_allclose(Solve(mortar_type, gap), reference, rtol=1.0e-4, atol=1.0e-6)

    def test_shells(self):
        """ Sandwich of two plates with a mesh in their middle surfaces. The upper one falls until the faces touch, and the pressure of the contact is the load """
        thicknesses, load, distance = (0.1, 0.06), 20.0, 0.0805
        nodes, elements, faces, parts = [], [], [], {}
        for name, divisions, z in (("lower", 3, 0.0), ("upper", 2, distance)):
            first = len(nodes) + 1
            index = lambda i, j : first + i + (divisions + 1) * j
            nodes += [(i / divisions, j / divisions, z) for j in range(divisions + 1) for i in range(divisions + 1)]
            start = len(elements) + 1
            for i, j in np.ndindex(divisions, divisions):
                for triangle in ((index(i, j), index(i + 1, j), index(i + 1, j + 1)), (index(i, j), index(i + 1, j + 1), index(i, j + 1))):
                    elements.append((name, triangle))
                    # The normal of the conditions is the one of the face in contact
                    faces.append(triangle if name == "lower" else triangle[::-1])
            parts[name] = (range(first, len(nodes) + 1), range(start, len(elements) + 1), range(start, len(elements) + 1))
        # The load is in other conditions. They need the orientation of the contact, because all the conditions of a node contribute to its normal
        loads = [triangle[::-1] for name, triangle in elements if name == "upper"]
        parts["load"] = (parts["upper"][0], (), range(len(faces) + 1, len(faces) + len(loads) + 1))
        parts["contact"] = (range(1, len(nodes) + 1), (), range(1, len(faces) + 1))
        with open(self.file_name + ".mdpa", "w") as file:
            file.write("Begin Properties 0\nEnd Properties\n\nBegin Nodes\n" + "".join("{} {!r} {!r} {!r}\n".format(i + 1, *node) for i, node in enumerate(nodes)) + "End Nodes\n\n")
            file.write("Begin Elements ShellThinElement3D3N\n" + "".join("{} 0 {} {} {}\n".format(i + 1, *triangle) for i, (_, triangle) in enumerate(elements)) + "End Elements\n\n")
            file.write("Begin Conditions SurfaceCondition3D3N\n" + "".join("{} 0 {} {} {}\n".format(i + 1, *triangle) for i, triangle in enumerate(faces)) + "End Conditions\n\n")
            file.write("Begin Conditions SurfaceLoadCondition3D3N\n" + "".join("{} 0 {} {} {}\n".format(len(faces) + i + 1, *triangle) for i, triangle in enumerate(loads)) + "End Conditions\n\n")
            for name, ids in parts.items():
                file.write("Begin SubModelPart " + name + "\n" + "".join("Begin SubModelPart{0}\n{1}\nEnd SubModelPart{0}\n".format(kind, "\n".join(map(str, values))) for kind, values in zip(("Nodes", "Elements", "Conditions"), ids)) + "End SubModelPart\n\n")
        with open(self.file_name + "_materials.json", "w") as file:
            json.dump({"properties" : [{"model_part_name" : "Structure." + name, "properties_id" : i + 1, "Material" : {"constitutive_law" : {"name" : "LinearElasticPlaneStress2DLaw"},
                "Variables" : {"YOUNG_MODULUS" : 1.0e6, "POISSON_RATIO" : 0.3, "DENSITY" : 1.0, "THICKNESS" : thickness}, "Tables" : {}}} for i, (name, thickness) in enumerate(zip(("lower", "upper"), thicknesses))]}, file)

        for mortar_type, module, tolerance in (("ALMContactFrictionless", "alm_contact_process", 1.0e-6), ("PenaltyContactFrictionless", "penalty_contact_process", 0.1)):
            with self.subTest(mortar_type=mortar_type):
                results = []

                def Conditions(model_part, time):
                    lower, upper = (model_part.GetSubModelPart(name).Nodes for name in ("lower", "upper"))
                    for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z):
                        KM.VariableUtils().ApplyFixity(variable, True, lower)
                        KM.VariableUtils().ApplyFixity(variable, True, upper)
                    KM.VariableUtils().ApplyFixity(KM.DISPLACEMENT_Z, True, lower)
                    for condition in model_part.GetSubModelPart("load").Conditions: condition.SetValue(SMA.SURFACE_LOAD, [0.0, 0.0, -load])

                def Output(model_part, time):
                    results.append([node.GetSolutionStepValue(KM.DISPLACEMENT_Z) for node in model_part.GetSubModelPart("upper").Nodes])
                    utility = CSMA.ContactInterfaceUtility(model_part.GetSubModelPart("Contact"), model_part.GetSubModelPart("Contact"))
                    utility.UpdatePairs()
                    utility.UpdatePressure()
                    results.append([node.GetValue(KM.CONTACT_PRESSURE) for node in model_part.GetSubModelPart("upper").Nodes])
                    results.append(sum(node.GetSolutionStepValue(KM.REACTION_Z) for node in model_part.GetSubModelPart("lower").Nodes))

                # Small overlap in the beginning, because the upper plate has no other support
                offsets = [_Process("contact_offset_process", model_part_name="Structure." + name, thickness_factor=0.5, offset=0.0 if name == "lower" else 0.001) for name in ("lower", "upper")]
                contact = {"python_module" : module, "kratos_module" : "KratosMultiphysics.ContactStructuralMechanicsApplication", "Parameters" : {
                    "model_part_name" : "Structure", "assume_master_slave" : {"0" : ["upper"]}, "contact_model_part" : {"0" : ["contact"]}, "contact_type" : "Frictionless",
                    "advanced_ALM_parameters" : {"manual_ALM" : True, "penalty" : 1.0e8} if module.startswith("penalty") else {}}}
                parameters = {"problem_data" : {"problem_name" : "shells", "parallel_type" : "OpenMP", "start_time" : 0.0, "end_time" : 1.0, "echo_level" : 0},
                    "solver_settings" : {"model_part_name" : "Structure", "domain_size" : 3, "solver_type" : "Static", "echo_level" : 0, "analysis_type" : "non_linear", "rotation_dofs" : True,
                        "model_import_settings" : {"input_type" : "mdpa", "input_filename" : self.file_name}, "material_import_settings" : {"materials_filename" : self.file_name + "_materials.json"},
                        "contact_settings" : {"mortar_type" : mortar_type}, "time_stepping" : {"time_step" : 1.0}, "convergence_criterion" : "contact_residual_criterion",
                        "residual_relative_tolerance" : 1.0e-9, "residual_absolute_tolerance" : 1.0e-10, "max_iteration" : 30, "linear_solver_settings" : {"solver_type" : "LinearSolversApplication.sparse_lu"}},
                    "processes" : {"contact_process_list" : [*offsets, contact]}, "output_processes" : {}}
                analysis = FrictionalBlocksAnalysis(KM.Model(), KM.Parameters(json.dumps(parameters)), Conditions, Output)
                analysis.Run()
                self.assertTrue(analysis.all_converged)
                np.testing.assert_allclose(results[0], 0.5 * sum(thicknesses) + 0.001 - distance, rtol=max(tolerance, 1.0e-6))
                self.assertAlmostEqual(results[2] / load, 1.0, 5)
                if module.startswith("alm"): np.testing.assert_allclose(results[1], load, rtol=1.0e-5)

    @KratosUnittest.skipIfApplicationsNotAvailable("ConvectionDiffusionApplication")
    def test_friction_heat(self):
        """ Sliding blocks without exchange of heat with the exterior: the heat is the work of the friction, with the part of each block given by the effusivities """
        from KratosMultiphysics.ConvectionDiffusionApplication.convection_diffusion_analysis import ConvectionDiffusionAnalysis
        slip, steps, friction = 1.0e-2, 6, 0.3
        blocks = {"upper" : (np.linspace(0.0, 1.0, 5), np.linspace(1.0, 1.5, 3)), "base" : (np.linspace(-0.5, 1.5, 8), np.linspace(0.5, 1.0, 2))}
        materials = {"upper" : {"DENSITY" : 2.0, "CONDUCTIVITY" : 1.0e-6, "SPECIFIC_HEAT" : 4.0}, "base" : {"DENSITY" : 1.0, "CONDUCTIVITY" : 4.0e-6, "SPECIFIC_HEAT" : 0.5}}
        effusivities = [sqrt(material["DENSITY"] * material["CONDUCTIVITY"] * material["SPECIFIC_HEAT"]) for material in materials.values()]
        for mortar_type, time_step in ((ALM, 0.5), (PENALTY, 1.0)):
            with self.subTest(mortar_type=mortar_type):
                parameters = json.loads(CreateParameters(self.file_name, blocks, [("upper_bottom", "base_top")], mortar_type, [friction], time_step * steps, time_step).WriteJsonString())
                self.addCleanup(kratos_utils.DeleteFileIfExisting, self.file_name + "_thermal_materials.json")
                with open(self.file_name + "_thermal_materials.json", "w") as file:
                    json.dump({"properties" : [{"model_part_name" : "ThermalModelPart." + name, "properties_id" : 11 + i, "Material" : {"Variables" : material, "Tables" : {}}} for i, (name, material) in enumerate(materials.items())]}, file)
                parameters["solver_settings"] = {"solver_type" : "ThermoMechanicallyCoupled", "domain_size" : 2, "structural_solver_settings" : parameters["solver_settings"],
                    "thermal_solver_settings" : {"solver_type" : "Transient", "analysis_type" : "linear", "model_part_name" : "ThermalModelPart", "domain_size" : 2, "reform_dofs_at_each_step" : True,
                        "model_import_settings" : {"input_type" : "use_input_model_part"}, "material_import_settings" : {"materials_filename" : self.file_name + "_thermal_materials.json"}, "time_stepping" : {"time_step" : time_step}}}
                parameters["processes"]["contact_process_list"].append(_Process("thermal_contact_process", thermal_model_part_name="ThermalModelPart", mechanical_model_part_name="Structure",
                    slave_model_part_name="Structure.Contact", master_model_part_name="Structure.Contact", friction_heat=True, friction_heat_fraction="effusivity"))
                works, heats = [], []

                class Analysis(ConvectionDiffusionAnalysis):
                    def ApplyBoundaryConditions(self):
                        super().ApplyBoundaryConditions()
                        model_part = self.model["Structure"]
                        FixDisplacement(model_part.GetSubModelPart("base").Nodes, 0.0, 0.0)
                        FixDisplacement(model_part.GetSubModelPart("upper_top").Nodes, slip * (self.time / time_step - 1.0), -1.0e-3)

                    def FinalizeSolutionStep(self):
                        super().FinalizeSolutionStep()
                        works.append(abs(TotalReaction(self.model["Structure"].GetSubModelPart("upper_top").Nodes)[0]) * slip)
                        heats.append(self._GetListOfProcesses()[-1].friction_heat * time_step)

                model = KM.Model()
                analysis = Analysis(model, KM.Parameters(json.dumps(parameters)))
                analysis.Run()
                # When all the surface slides the elastic energy is constant
                np.testing.assert_allclose(heats[2:], works[2:], rtol=0.01)
                energies = []
                for name, material in materials.items():
                    energies.append(sum(material["DENSITY"] * material["SPECIFIC_HEAT"] * element.GetGeometry().Area() * sum(node.GetSolutionStepValue(KM.TEMPERATURE) for node in element.GetNodes()) / 4.0 for element in model["Structure." + name].Elements))
                # The thermal problem uses the heat of the previous step
                self.assertAlmostEqual(sum(energies) / sum(heats[:-1]), 1.0, 2)
                self.assertAlmostEqual(energies[0] / sum(energies), effusivities[0] / sum(effusivities), 3)

    def test_wear(self):
        """ Block that slides and is pressed by an imposed displacement: the volume of wear is k F s, and the pressure decreases because of it """
        slip, steps, coefficient = 1.0e-2, 4, 1.0e-3
        for mortar_type, update, base_divisions, contact_settings in ((ALM, "gap", 7, {}), (ALM, "mesh", 7, {}), (PENALTY, "gap", 8, {"advanced_ALM_parameters" : {"manual_ALM" : True, "penalty" : 1.0e6}})):
            with self.subTest(mortar_type=mortar_type, update=update):
                # The penalty formulation acts in each pair of faces, so the wear of the nodes needs similar meshes
                blocks = {"upper" : (np.linspace(0.0, 1.0, 5), np.linspace(1.0, 1.5, 3)), "base" : (np.linspace(-0.5, 1.5, base_divisions + 1), np.linspace(0.5, 1.0, 2))}
                forces, depths = [], []

                def Conditions(model_part, time):
                    FixDisplacement(model_part.GetSubModelPart("base").Nodes, 0.0, 0.0)
                    FixDisplacement(model_part.GetSubModelPart("upper_top").Nodes, slip * (time - 1.0), -1.0e-3)

                def Output(model_part, time):
                    forces.append(abs(TotalReaction(model_part.GetSubModelPart("upper_top").Nodes)[1]))
                    depths.append([node.GetValue(CSMA.CONTACT_WEAR) for node in model_part.GetSubModelPart("upper_bottom").Nodes])

                wear = _Process("contact_wear_process", model_part_name="Structure", slave_wear_coefficient=coefficient, master_wear_coefficient=0.5 * coefficient, cycles_per_step=2.0, update=update)
                analysis = self._Run(blocks, mortar_type, 0.0, steps + 1.0, Conditions, Output, last=[wear], contact_settings=contact_settings)
                process = analysis._GetListOfProcesses()[-1]
                self.assertAlmostEqual(process.cycles, 2.0 * (steps + 1))
                # The first step has the small slip of the lateral expansion
                self.assertAlmostEqual(process.volumes[0] / (2.0 * coefficient * sum(forces[1:]) * slip), 1.0, delta=0.01)
                self.assertAlmostEqual(process.volumes[1] / process.volumes[0], 0.5, 8)
                # One dimensional estimation: the lost depth of both sides relaxes the compression of 1e-3
                self.assertAlmostEqual(forces[-1] / forces[0], 1.0 - 1.5 * 2.0 * coefficient * sum(forces[1:-1]) * slip / 1.0e-3, delta=0.02)
                if update == "gap": self.assertAlmostEqual(0.25 * (sum(depths[-1]) - 0.5 * (depths[-1][0] + depths[-1][-1])) / process.volumes[0], 1.0, 2)
                else: self.assertEqual(max(map(abs, depths[-1])), 0.0)

    def test_wear_laws(self):
        """ Factors of the coefficient and number of cycles by the maximum increment, with a pressure given by hand """
        model = KM.Model()
        mp = model.CreateModelPart("Main", 2)
        for variable in (KM.DISPLACEMENT, KM.NORMAL, CSMA.VECTOR_LAGRANGE_MULTIPLIER if hasattr(CSMA, "VECTOR_LAGRANGE_MULTIPLIER") else KM.VECTOR_LAGRANGE_MULTIPLIER): mp.AddNodalSolutionStepVariable(variable)
        slave, master = mp.CreateSubModelPart("Slave"), mp.CreateSubModelPart("Master")
        properties = mp.CreateNewProperties(1)
        for i, x in enumerate((0.0, 1.0)): slave.CreateNewNode(i + 1, x, 0.0, 0.0)
        for i, x in enumerate((-1.0, 0.3, 2.0)): master.CreateNewNode(i + 3, x, 0.0, 0.0)
        slave.CreateNewCondition("LineCondition2D2N", 1, [1, 2], properties)
        master.CreateNewCondition("LineCondition2D2N", 2, [4, 3], properties)
        master.CreateNewCondition("LineCondition2D2N", 3, [5, 4], properties)
        pressure, slip, k = 5.0, 0.1, 1.0e-3
        for node in slave.Nodes:
            node.Set(KM.ACTIVE, True)
            node.SetValue(CSMA.AUGMENTED_NORMAL_CONTACT_PRESSURE, -pressure)
            node.SetSolutionStepValue(KM.DISPLACEMENT_X, slip)
        utility = CSMA.ContactInterfaceUtility(slave, master)
        utility.UpdatePairs()
        self.assertEqual(utility.GetNumberOfPairs(), 2)
        depth = k * pressure * slip
        cycles, slave_volume, master_volume = utility.AddWear(k, 2.0 * k)
        np.testing.assert_allclose([cycles, slave_volume, master_volume], [1.0, depth, 2.0 * depth], rtol=1.0e-10)
        np.testing.assert_allclose([node.GetValue(CSMA.CONTACT_WEAR) for node in slave.Nodes], depth, rtol=1.0e-10)
        # The volume of the master side is in all the area of its nodes, also out of the contact
        areas = (0.65, 1.5, 0.85)
        self.assertAlmostEqual(sum(a * node.GetValue(CSMA.CONTACT_WEAR) for a, node in zip(areas, master.Nodes)), 2.0 * depth, 12)
        cycles, slave_volume, _ = utility.AddWear(k, 0.0, [(0.0, 1.0), (4.0 * depth, 0.2)], 1000.0, 3.0 * depth)
        self.assertAlmostEqual(cycles, 3.0 / 0.8, 8)
        np.testing.assert_allclose([node.GetValue(CSMA.CONTACT_WEAR) for node in slave.Nodes], 4.0 * depth, rtol=1.0e-10)
        cycles, slave_volume, _ = utility.AddWear(k, 0.0, [(0.0, 1.0), (4.0 * depth, 0.2)])
        self.assertAlmostEqual(slave_volume / depth, 0.2, 8)
        utility.MoveNodesByWear()
        for node in slave.Nodes:
            self.assertEqual(node.GetValue(CSMA.CONTACT_WEAR), 0.0)
            self.assertAlmostEqual(abs(node.Y0), 4.2 * depth, 12)

    def _CreateBars(self, dimension, lower, upper, conductivities=(2.0, 5.0), gap=0.0, triangles=(False, False)):
        """ Two bars along the last axis with different meshes, with the temperature imposed in the ends. The slave is the upper one """
        model = KM.Model()
        mp = model.CreateModelPart("Thermal")
        for variable in (KM.TEMPERATURE, KM.REACTION_FLUX, KM.HEAT_FLUX, KM.CONDUCTIVITY, KM.DISPLACEMENT, KM.NORMAL): mp.AddNodalSolutionStepVariable(variable)
        mp.SetBufferSize(2)
        mp.ProcessInfo[KM.DOMAIN_SIZE] = dimension
        mp.ProcessInfo[KM.DELTA_TIME] = 1.0
        mp.ProcessInfo[KM.STATIONARY] = True
        mp.ProcessInfo[KM.TIME_INTEGRATION_THETA] = 1.0
        settings = KM.ConvectionDiffusionSettings()
        settings.SetUnknownVariable(KM.TEMPERATURE)
        settings.SetDiffusionVariable(KM.CONDUCTIVITY)
        settings.SetVolumeSourceVariable(KM.HEAT_FLUX)
        mp.ProcessInfo.SetValue(KM.CONVECTION_DIFFUSION_SETTINGS, settings)
        node_id, element_id, condition_id = 0, 0, 0
        for side, (divisions, start, name, conductivity, triangle) in enumerate(((lower, 0.0, "Master", conductivities[0], triangles[0]), (upper, 1.0 + gap, "Slave", conductivities[1], triangles[1]))):
            properties = mp.CreateNewProperties(side + 1)
            surface, end = mp.CreateSubModelPart(name), mp.CreateSubModelPart(name + "End")
            ids = {}
            shape = [divisions] * (dimension - 1) + [2]
            for index in np.ndindex(*[n + 1 for n in shape]):
                node_id += 1
                position = [i / n for i, n in zip(index, shape)]
                position[-1] += start
                node = mp.CreateNewNode(node_id, *(position + [0.0] * (3 - dimension)))
                node.SetSolutionStepValue(KM.CONDUCTIVITY, conductivity)
                ids[index] = node_id
                if index[-1] == (2 if side == 0 else 0): surface.AddNodes([node_id])
                if index[-1] == (0 if side == 0 else 2): end.AddNodes([node_id])
            for index in np.ndindex(*shape):
                corner = lambda *offset : ids[tuple(i + o for i, o in zip(index, offset))]
                is_surface = index[-1] == (1 if side == 0 else 0)
                level = 1 if side == 0 else 0
                if dimension == 2:
                    a, b, c, d = corner(0, 0), corner(1, 0), corner(1, 1), corner(0, 1)
                    elements, faces = (("LaplacianElement2D3N", (a, b, c)), ("LaplacianElement2D3N", (a, c, d))), (("LineCondition2D2N", (c, d) if side == 0 else (a, b)),)
                else:
                    vertices = [corner(*offset) for offset in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))]
                    elements = [("LaplacianElement3D8N", vertices)] if not triangle else [("LaplacianElement3D4N", [vertices[i] for i in t]) for t in ((0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6))]
                    face = [corner(*offset, level) for offset in ((0, 0), (1, 0), (1, 1), (0, 1))]
                    if side == 1: face = [face[0], face[3], face[2], face[1]]
                    faces = [("SurfaceCondition3D3N", [face[i] for i in t]) for t in ((0, 1, 2), (0, 2, 3))] if triangle else [("SurfaceCondition3D4N", face)]
                for element, nodes in elements:
                    element_id += 1
                    mp.CreateNewElement(element, element_id, list(nodes), properties)
                if is_surface:
                    for condition, nodes in faces:
                        condition_id += 1
                        surface.CreateNewCondition(condition, condition_id, list(nodes), properties)
        KM.VariableUtils().AddDof(KM.TEMPERATURE, KM.REACTION_FLUX, mp)
        return model, mp

    def _SolveBars(self, model, mp, temperatures, steps=1, **settings):
        for name, value in zip(("MasterEnd", "SlaveEnd"), temperatures):
            KM.VariableUtils().SetVariable(KM.TEMPERATURE, value, mp.GetSubModelPart(name).Nodes)
            KM.VariableUtils().ApplyFixity(KM.TEMPERATURE, True, mp.GetSubModelPart(name).Nodes)
        process = ThermalContactProcess(model, KM.Parameters(json.dumps({"thermal_model_part_name" : "Thermal", "slave_model_part_name" : "Thermal.Slave", "master_model_part_name" : "Thermal.Master", **settings})))
        process.ExecuteInitialize()
        strategy = KM.ResidualBasedNewtonRaphsonStrategy(mp, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.DisplacementCriteria(1.0e-10, 1.0e-12), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), 20, True, True, False)
        strategy.Initialize()
        strategy.Check()
        for _ in range(steps):
            process.ExecuteInitializeSolutionStep()
            strategy.InitializeSolutionStep()
            strategy.Predict()
            self.assertTrue(strategy.SolveSolutionStep())
            strategy.FinalizeSolutionStep()
        sides = [[node.GetSolutionStepValue(KM.TEMPERATURE) for node in mp.GetSubModelPart(name).Nodes] for name in ("Master", "Slave")]
        return process, np.array(sides[0]), np.array(sides[1]), sum(node.GetSolutionStepValue(KM.REACTION_FLUX) for node in mp.GetSubModelPart("SlaveEnd").Nodes)

    @KratosUnittest.skipIfApplicationsNotAvailable("ConvectionDiffusionApplication")
    def test_thermal_contact(self):
        """ The heat of two bars in series with the interface, in meshes that do not match. The jump of temperature is q / h """
        import KratosMultiphysics.ConvectionDiffusionApplication
        k1, k2 = 2.0, 5.0
        contact = {"contact_pressure" : 30.0, "contact_conductance" : 40.0, "contact_hardness" : 1000.0}
        h_contact = 40.0 * 0.03**0.95
        cases = ((2, 3, 4, (False, False)), (3, 2, 3, (False, False)), (3, 1, 2, (True, True)), (3, 2, 1, (True, False)), (3, 1, 3, (False, True)))
        for dimension, lower, upper, triangles in cases:
            for gap, settings, conductance in ((0.0, contact, h_contact), (0.0, dict(contact, contact_hardness=0.0), 40.0), (0.2, {"gap_conductivity" : 0.3, "gap_minimum_thickness" : 0.05}, 0.3 / 0.25),
                (0.0, dict(contact, gap_conductivity=0.3, gap_minimum_thickness=0.05), h_contact + 0.3 / 0.05)):
                with self.subTest(dimension=dimension, lower=lower, upper=upper, gap=gap, conductance=conductance):
                    model, mp = self._CreateBars(dimension, lower, upper, (k1, k2), gap, triangles)
                    process, master, slave, _ = self._SolveBars(model, mp, (100.0, 20.0), **settings)
                    self.assertGreaterEqual(process.utility.GetNumberOfPairs(), max(lower, upper))
                    flux = 80.0 / (1.0 / k1 + 1.0 / k2 + 1.0 / conductance)
                    np.testing.assert_allclose(master, 100.0 - flux / k1, rtol=1.0e-8)
                    np.testing.assert_allclose(slave, 20.0 + flux / k2, rtol=1.0e-8)

    @KratosUnittest.skipIfApplicationsNotAvailable("ConvectionDiffusionApplication")
    def test_thermal_radiation(self):
        """ Nonlinear, with the temperatures in degrees Celsius """
        import KratosMultiphysics.ConvectionDiffusionApplication
        k1, k2, c = 2.0, 5.0, 0.8 * 5.67e-8
        model, mp = self._CreateBars(2, 3, 4, (k1, k2), 0.1)
        _, master, slave, _ = self._SolveBars(model, mp, (900.0, 20.0), steps=2, radiation_coefficient=c, temperature_offset=273.15)
        lower, upper = 0.0, 1800.0
        for _ in range(60):
            flux = 0.5 * (lower + upper)
            if c * ((900.0 - flux / k1 + 273.15)**4 - (20.0 + flux / k2 + 273.15)**4) > flux: lower = flux
            else: upper = flux
        np.testing.assert_allclose(master, 900.0 - flux / k1, rtol=1.0e-8)
        np.testing.assert_allclose(slave, 20.0 + flux / k2, rtol=1.0e-8)


if __name__ == "__main__":
    KratosUnittest.main()
