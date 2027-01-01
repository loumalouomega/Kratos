import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.prestressing_tendon import TendonGeometry, TendonForces


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("expected input shall be a Parameters object, encapsulating a json string")
    return PrestressingTendonProcess(model, settings["Parameters"])


class PrestressingTendonProcess(KM.Process):
    """Prestressing tendon inside of solids or shells: mesh, connection to the concrete, losses and stages.

    The mesh of the tendon is independent of the one of the host, because the nodes of the tendon follow the displacement (and the rotation in the shells) of the host element where they are. The process makes this in ExecuteInitialize. With
    several tendons, one process for each one, and the order of the jacking is the one of the intervals.

    Bonded tendons ("bonded" : true): the friction and the anchorage slip come from the formulas of EN 1992-1-1, 5.10.5. In "jacking_interval" the forces of the tendon act on the concrete without the stiffness of the tendon. In the first step
    after it, truss elements with the same forces as initial stress replace them, so there is no movement. Then the losses by the elastic shortening with other tendons, by the creep and the shrinkage and by the relaxation (see
    UniaxialPrestressingSteelLaw) are a result of the model. In this step the other loads should not change much if their elastic loss is important, as the tendon only has stiffness from it.

    Unbonded tendons ("bonded" : false): UnbondedTendonElement slides in the sheath with friction during the whole analysis. In "jacking_interval" the forces of the jacks increase in the ends, and in "anchorage_interval" the ends of the
    tendon go back by the anchorage slip. The other ends are anchored. The solver settings need
        "auxiliary_variables_list"  : ["TENDON_SLIP", "TENDON_SLIP_REACTION"],
        "solving_strategy_settings" : {"type" : "line_search", "advanced_settings" : {"max_line_search_iterations" : 20, "min_alpha" : 1.0e-5, "line_search_tolerance" : 0.1}}
    where the line search is necessary for the changes of the direction of the sliding.

    The problem must use a builder with constraints, for example the block builder. The reactions of the host nodes do not have the forces of the tied nodes: these are the reactions of the nodes of the tendon. The analysis must have steps at the end of the intervals.

    The forces are in GetForces(), for the positions along the tendon GetPositions(), and with "output_file_name" in a file in each step.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model, self.settings = model, settings
        self.jacking_interval = settings["jacking_interval"].GetVector()
        self.anchorage_interval = settings["anchorage_interval"].GetVector()
        self.is_bonded = settings["bonded"].GetBool()
        if len(self.jacking_interval) != 2 or self.jacking_interval[1] <= self.jacking_interval[0]: raise Exception("The jacking interval needs two increasing times.")
        ends = settings["jacked_ends"].GetString()
        if ends not in ("first", "last", "both"): raise Exception("\"jacked_ends\" must be \"first\", \"last\" or \"both\".")
        self.is_jacked = [ends != "last", ends != "first"]
        slip = settings["anchorage_slip"].GetDouble()
        self.slips = [slip if jacked else 0.0 for jacked in self.is_jacked]
        if not self.is_bonded and (len(self.anchorage_interval) != 2 or self.anchorage_interval[1] <= self.anchorage_interval[0] or self.anchorage_interval[0] < self.jacking_interval[1]):
            raise Exception("The unbonded tendons need \"anchorage_interval\" after the jacking.")
        self.state = "initial"

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                   : "Prestressing tendon inside of solids or shells: mesh, connection to the concrete, losses and stages.",
            "host_model_part_name"   : "",
            "tendon_model_part_name" : "",
            "points"                 : [],
            "interpolation"          : "spline",
            "number_of_elements"     : 20,
            "bonded"                 : true,
            "cross_area"             : 0.0,
            "jacking_force"          : 0.0,
            "jacked_ends"            : "first",
            "friction_coefficient"   : 0.19,
            "wobble_coefficient"     : 0.01,
            "anchorage_slip"         : 0.0,
            "jacking_interval"       : [0.0, 1.0],
            "anchorage_interval"     : [],
            "properties_id"          : 0,
            "material"               : {
                "constitutive_law" : {"name" : "TrussConstitutiveLaw"},
                "Variables"        : {"YOUNG_MODULUS" : 195.0e9, "DENSITY" : 7850.0}
            },
            "host_tolerance"         : 1.0e-4,
            "maximum_eccentricity"   : 0.0,
            "output_file_name"       : ""
        }""")

    def ExecuteInitialize(self):
        settings = self.settings
        self.host = self.model[settings["host_model_part_name"].GetString()]
        self.root = self.host.GetRootModelPart()
        name = settings["tendon_model_part_name"].GetString()
        if name.split(".")[0] != self.root.Name: name = self.root.Name + "." + name
        if self.model.HasModelPart(name): raise Exception("The model part " + name + " exists. The process creates it.")
        self.tendon = self.root.CreateSubModelPart(name[len(self.root.Name) + 1:])
        self._CreateProperties()

        self.geometry = TendonGeometry([row.GetVector() for row in settings["points"].values()], settings["interpolation"].GetString())
        if not self.is_bonded and len(self.geometry.GetCorners()) > 0: raise Exception("The unbonded tendons cannot have corners, where the friction would be concentrated. Use another interpolation.")
        force, area = settings["jacking_force"].GetDouble(), settings["cross_area"].GetDouble()
        if force <= 0.0 or area <= 0.0: raise Exception("The cross area and the force of the jacks must be positive.")
        self.area = area
        self.losses = TendonForces(self.geometry, [force if jacked else 0.0 for jacked in self.is_jacked], settings["friction_coefficient"].GetDouble(), settings["wobble_coefficient"].GetDouble(),
            self.properties[KM.YOUNG_MODULUS] * area, self.slips)
        self._CreateMesh()
        eccentricity = SMA.EmbeddedEntityUtility.TieNodes(self.tendon, self.host, settings["host_tolerance"].GetDouble(), settings["maximum_eccentricity"].GetDouble())
        message = "length {:.4g}, angle {:.4g} rad, force at the jack {:.4g} and elongation {:.4g}".format(self.geometry.length, self.geometry.angles[-1], force, self.losses.GetElongation())
        if max(self.slips) > 0.0: message += ", slip lengths of the anchorages {:.4g} and {:.4g}".format(*self.losses.slip_lengths)
        if eccentricity > 0.0: message += ", maximum eccentricity {:.4g}".format(eccentricity)
        KM.Logger.PrintInfo("PrestressingTendonProcess", self.tendon.FullName() + ": " + message)
        if self.is_bonded: self._CreateLoads()

    def _CreateProperties(self):
        settings = self.settings
        properties_id = settings["properties_id"].GetInt()
        if properties_id == 0: properties_id = max([properties.Id for properties in self.root.Properties] + [0]) + 1
        materials = KM.Parameters("""{"properties" : [{}]}""")
        materials["properties"][0].AddString("model_part_name", self.tendon.FullName())
        materials["properties"][0].AddInt("properties_id", properties_id)
        materials["properties"][0].AddValue("Material", settings["material"])
        if not settings["material"].Has("Tables"): materials["properties"][0]["Material"].AddValue("Tables", KM.Parameters("{}"))
        KM.ReadMaterialsUtility(self.model).ReadMaterials(materials)
        self.properties = self.tendon.GetProperties(properties_id)
        self.properties[SMA.CROSS_AREA] = settings["cross_area"].GetDouble()
        self.properties[KM.FRICTION_COEFFICIENT] = settings["friction_coefficient"].GetDouble()
        self.properties[SMA.TENDON_WOBBLE_COEFFICIENT] = settings["wobble_coefficient"].GetDouble()

    def _CreateMesh(self):
        number = self.settings["number_of_elements"].GetInt()
        # The corners have nodes
        positions = np.linspace(0.0, self.geometry.length, number + 1)
        for corner in np.unique(self.geometry.GetCorners()):
            i = np.argmin(np.abs(positions - corner))
            if 0 < i < number and abs(positions[i] - corner) < 0.5 * self.geometry.length / number: positions[i] = corner
            else: positions = np.sort(np.append(positions, corner))
        self.element_positions = positions
        dimension = next(iter(self.host.Elements)).GetGeometry().WorkingSpaceDimension()
        if dimension == 2 and np.any(self.geometry.coordinates[:, 2] != 0.0): raise Exception("The tendon is out of the plane of the model.")
        if not self.is_bonded: positions = np.sort(np.concatenate([positions, 0.5 * (positions[1:] + positions[:-1])]))
        node_id = max([node.Id for node in self.root.Nodes] + [0])
        element_id = max([element.Id for element in self.root.Elements] + [0])
        self.nodes = []
        for x in self.geometry.GetPoints(positions):
            node_id += 1
            node = self.tendon.CreateNewNode(node_id, *x)
            node.AddDof(KM.DISPLACEMENT_X, KM.REACTION_X)
            node.AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y)
            node.AddDof(KM.DISPLACEMENT_Z, KM.REACTION_Z)
            if dimension == 2: node.Fix(KM.DISPLACEMENT_Z)
            if not self.is_bonded:
                if not node.SolutionStepsDataHas(SMA.TENDON_SLIP): raise Exception("The unbonded tendons need TENDON_SLIP and TENDON_SLIP_REACTION in \"auxiliary_variables_list\".")
                node.AddDof(SMA.TENDON_SLIP, SMA.TENDON_SLIP_REACTION)
            self.nodes.append(node)
        self.elements = []
        step = 1 if self.is_bonded else 2
        for i in range(0, len(self.nodes) - 1, step):
            element_id += 1
            ids = [self.nodes[i].Id, self.nodes[i + step].Id] + ([] if self.is_bonded else [self.nodes[i + 1].Id])
            self.elements.append(self.tendon.CreateNewElement(("LinearTrussElement{}D2N" if self.is_bonded else "UnbondedTendonElement{}D3N").format(dimension), element_id, ids, self.properties))
        if self.is_bonded:
            KM.VariableUtils().SetFlag(KM.ACTIVE, False, self.tendon.Elements)
            self.target_forces = self.losses.GetAverageForces(self.element_positions)
        else:
            for node, is_jacked in zip((self.nodes[0], self.nodes[-1]), self.is_jacked):
                if not is_jacked: node.Fix(SMA.TENDON_SLIP)
        self.dimension = dimension

    def _CreateLoads(self):
        # The forces that the polygon of the tendon makes on the concrete, in equilibrium
        x = np.array([[node.X0, node.Y0, node.Z0] for node in self.nodes])
        axes = np.diff(x, axis=0)
        forces = self.target_forces[:, None] * axes / np.linalg.norm(axes, axis=1)[:, None]
        self.loads = np.zeros_like(x)
        self.loads[:-1] += forces
        self.loads[1:] -= forces
        condition_id = max([condition.Id for condition in self.root.Conditions] + [0])
        self.conditions = []
        for node in self.nodes:
            condition_id += 1
            self.conditions.append(self.tendon.CreateNewCondition("PointLoadCondition{}D1N".format(self.dimension), condition_id, [node.Id], self.properties))
            self.conditions[-1].SetValue(SMA.POINT_LOAD, KM.Array3([0.0, 0.0, 0.0]))

    def _GetFactor(self, interval):
        return min(max((self.root.ProcessInfo[KM.TIME] - interval[0]) / (interval[1] - interval[0]), 0.0), 1.0)

    def _IsAfter(self, time):
        return self.root.ProcessInfo[KM.TIME] > time + 1.0e-6 * (self.jacking_interval[1] - self.jacking_interval[0])

    def ExecuteInitializeSolutionStep(self):
        if self.is_bonded: self._InitializeBondedStep()
        else: self._InitializeUnbondedStep()

    def _InitializeBondedStep(self):
        if self.state == "active": return
        if self._IsAfter(self.jacking_interval[1]):
            if self.state == "initial" or self.factor < 1.0 - 1.0e-6: raise Exception("The analysis must have a step at the end of the jacking interval, in the time {}.".format(self.jacking_interval[1]))
            for condition in self.conditions: condition.Set(KM.TO_ERASE, True)
            self.root.RemoveConditionsFromAllLevels(KM.TO_ERASE)
            SMA.EmbeddedEntityUtility.ActivateTrusses(self.tendon, KM.Vector(self.target_forces / self.area))
            self.state = "active"
            KM.Logger.PrintInfo("PrestressingTendonProcess", self.tendon.FullName(), "is bonded")
        else:
            self.factor = self._GetFactor(self.jacking_interval)
            for condition, load in zip(self.conditions, self.loads): condition.SetValue(SMA.POINT_LOAD, KM.Array3(list(self.factor * load)))
            self.state = "jacking"

    def _InitializeUnbondedStep(self):
        ends, elements, signs = (self.nodes[0], self.nodes[-1]), (self.elements[0], self.elements[-1]), (-1.0, 1.0)
        if self._IsAfter(self.jacking_interval[1]) and self.state != "anchored":
            if self.state == "initial" or self.factor < 1.0 - 1.0e-6: raise Exception("The analysis must have a step at the end of the jacking interval, in the time {}.".format(self.jacking_interval[1]))
            self.end_slips = [node.GetSolutionStepValue(SMA.TENDON_SLIP) for node in ends]
            for node, element in zip(ends, elements):
                node.Fix(SMA.TENDON_SLIP)
                element.SetValue(SMA.TENDON_END_FORCES, KM.Vector([0.0, 0.0]))
            self.state = "anchored"
        if self.state == "anchored":
            factor = self._GetFactor(self.anchorage_interval)
            for node, sign, end_slip, slip in zip(ends, signs, self.end_slips, self.slips): node.SetSolutionStepValue(SMA.TENDON_SLIP, end_slip - sign * factor * slip)
        else:
            self.factor = self._GetFactor(self.jacking_interval)
            force = self.factor * self.settings["jacking_force"].GetDouble()
            forces = {element.Id : [0.0, 0.0] for element in elements}
            for i, element in enumerate(elements):
                if self.is_jacked[i]: forces[element.Id][i] = force
            for element in elements: element.SetValue(SMA.TENDON_END_FORCES, KM.Vector(forces[element.Id]))
            self.state = "jacking"

    def GetPositions(self):
        """Distances from the first end: the middle of the trusses, or of the halves of the unbonded elements"""
        x = self.element_positions
        if self.is_bonded: return 0.5 * (x[1:] + x[:-1])
        middle, half = 0.5 * (x[1:] + x[:-1]), 0.25 * (x[1:] - x[:-1])
        return np.column_stack([middle - half, middle + half]).ravel()

    def GetForces(self):
        """Present forces of the tendon"""
        process_info = self.root.ProcessInfo
        if not self.is_bonded: return np.array([element.CalculateOnIntegrationPoints(SMA.AXIAL_FORCE, process_info) for element in self.elements]).ravel()
        if self.state != "active": return (self.factor if self.state == "jacking" else 0.0) * self.target_forces
        return self.area * np.array([np.mean([stress[0] for stress in element.CalculateOnIntegrationPoints(KM.PK2_STRESS_VECTOR, process_info)]) for element in self.elements])

    def ExecuteFinalizeSolutionStep(self):
        name = self.settings["output_file_name"].GetString()
        if name == "": return
        is_first = not hasattr(self, "has_output")
        self.has_output = True
        with open(name, "w" if is_first else "a") as output_file:
            if is_first: output_file.write("# Time, and the force in the positions: " + " ".join("{:.6g}".format(x) for x in self.GetPositions()) + "\n")
            output_file.write("{:.9g} ".format(self.root.ProcessInfo[KM.TIME]) + " ".join("{:.9g}".format(force) for force in self.GetForces()) + "\n")
