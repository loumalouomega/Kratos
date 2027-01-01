import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("expected input shall be a Parameters object, encapsulating a json string")
    return EmbeddedBeamProcess(model, settings["Parameters"])


class EmbeddedBeamProcess(KM.Process):
    """Piles, anchors, rock bolts and dowels: beams or trusses inside of solids, with slip and limit forces in the interface.

    The meshes of the beam and of the solids do not need to match. EmbeddedBeamInterfaceElement connects each element of the beam with the solids around it, with the law of "shaft", which gives forces per unit length. "tip" is the law of the
    base in the last node (empty for none). The laws PileShaftInterface3DLaw and PileTipInterface3DLaw, and the 2D ones, are in the ConstitutiveLawsApplication.

    The beam: with "points" the process creates a straight mesh from the head to the base, with "beam_element" and "material". Without them "beam_model_part_name" already has it, and its elements must go from the head to the base.

    "radius": of the perimeter where the displacement of the solid is taken. Without a radius it is the one of the axis, which needs host elements with the width of the pile: with smaller ones the connection is too flexible, and with larger ones
    too stiff. With the radius the elements can also be smaller than the pile. See the documentation of EmbeddedBeamInterfaceElement.

    "cap_model_part_name": solids of a cap or raft. The nodes of the beam inside of them follow them without slip. If there are two or more, the head cannot rotate freely.

    "installation_time": until it the beam does not exist. In the first step after it the beam starts without forces in the deformed solids. The solver settings need "reform_dofs_at_each_step" : true.

    The rotation of the beam around its axis does not have stiffness in the interface. The process fixes it in the base if "fix_axial_rotation" is true.

    The forces are in GetShaftForces() and GetTipForce(), and with "output_file_name" in a file in each step.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model, self.settings = model, settings
        if settings["radius"].GetDouble() < 0.0: raise Exception("The radius is negative.")
        self.is_installed = False

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                       : "Piles, anchors, rock bolts and dowels: beams or trusses inside of solids, with slip and limit forces in the interface.",
            "host_model_part_name"       : "",
            "beam_model_part_name"       : "",
            "interface_model_part_name"  : "",
            "cap_model_part_name"        : "",
            "points"                     : [],
            "number_of_elements"         : 20,
            "beam_element"               : "",
            "material"                   : {},
            "radius"                     : 0.0,
            "number_of_perimeter_points" : 8,
            "shaft"                      : {},
            "tip"                        : {},
            "fix_axial_rotation"         : true,
            "installation_time"          : 0.0,
            "host_tolerance"             : 1.0e-4,
            "output_file_name"           : ""
        }""")

    def ExecuteInitialize(self):
        settings = self.settings
        self.host = self.model[settings["host_model_part_name"].GetString()]
        self.root = self.host.GetRootModelPart()
        self.dimension = next(iter(self.host.Elements)).GetGeometry().WorkingSpaceDimension()
        if settings["points"].size() > 0: self._CreateBeam()
        else: self.beam = self.model[self._GetFullName(settings["beam_model_part_name"].GetString())]
        self.beam_elements = list(self.beam.Elements)
        if len(self.beam_elements) == 0: raise Exception("The beam " + self.beam.FullName() + " does not have elements.")
        for element in self.beam_elements:
            if element.GetGeometry().PointsNumber() != 2: raise Exception("The elements of the beam must have two nodes.")
        self._FindNodesOfCap()
        self._CreateInterface()
        self.has_rotations = self.beam_elements[0].GetNodes()[0].SolutionStepsDataHas(KM.ROTATION) and self._HasRotations()
        if self.has_rotations and self.dimension == 3 and settings["fix_axial_rotation"].GetBool(): self._FixAxialRotation()
        if settings["installation_time"].GetDouble() > 0.0: self._Remove()
        else: self._Install()

    def _GetFullName(self, name):
        return name if name.split(".")[0] == self.root.Name else self.root.Name + "." + name

    def _CreateModelPart(self, name):
        name = self._GetFullName(name)
        if self.model.HasModelPart(name): raise Exception("The model part " + name + " exists. The process creates it.")
        return self.root.CreateSubModelPart(name[len(self.root.Name) + 1:])

    def _CreateProperties(self, model_part, material):
        materials = KM.Parameters("""{"properties" : [{}]}""")
        materials["properties"][0].AddString("model_part_name", model_part.FullName())
        properties_id = max([properties.Id for properties in self.root.Properties] + [0]) + 1
        materials["properties"][0].AddInt("properties_id", properties_id)
        materials["properties"][0].AddValue("Material", material)
        if not material.Has("Tables"): materials["properties"][0]["Material"].AddValue("Tables", KM.Parameters("{}"))
        KM.ReadMaterialsUtility(self.model).ReadMaterials(materials)
        return model_part.GetProperties(properties_id)

    def _CreateBeam(self):
        settings = self.settings
        points = [np.array(point.GetVector()) for point in settings["points"].values()]
        if len(points) != 2: raise Exception("\"points\" must have the head and the base.")
        points = [np.append(point, np.zeros(3 - len(point))) for point in points]
        if settings["beam_element"].GetString() == "": settings["beam_element"].SetString("LinearTimoshenkoBeamElement{}D2N".format(self.dimension))
        name = settings["beam_element"].GetString()
        self.beam = self._CreateModelPart(settings["beam_model_part_name"].GetString())
        properties = self._CreateProperties(self.beam, settings["material"])
        node_id = max([node.Id for node in self.root.Nodes] + [0])
        element_id = max([element.Id for element in self.root.Elements] + [0])
        number = settings["number_of_elements"].GetInt()
        displacements = [(KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y), (KM.DISPLACEMENT_Z, KM.REACTION_Z)]
        rotations = [(KM.ROTATION_X, KM.REACTION_MOMENT_X), (KM.ROTATION_Y, KM.REACTION_MOMENT_Y), (KM.ROTATION_Z, KM.REACTION_MOMENT_Z)]
        for i in range(number + 1):
            node = self.beam.CreateNewNode(node_id + i + 1, *(points[0] + (points[1] - points[0]) * i / number))
            dofs = displacements if "Truss" in name else displacements + rotations
            if "Truss" not in name and not node.SolutionStepsDataHas(KM.ROTATION): raise Exception("The beams need \"rotation_dofs\" : true in the settings of the solver.")
            for variable, reaction in dofs: node.AddDof(variable, reaction)
            if self.dimension == 2:
                node.Fix(KM.DISPLACEMENT_Z)
                if "Truss" not in name:
                    node.Fix(KM.ROTATION_X)
                    node.Fix(KM.ROTATION_Y)
        for i in range(number): self.beam.CreateNewElement(name, element_id + i + 1, [node_id + i + 1, node_id + i + 2], properties)

    def _HasRotations(self):
        names = [dof.GetVariable().Name() for dof in self.beam_elements[0].GetDofList(self.root.ProcessInfo)]
        return any("ROTATION" in name for name in names)

    def _FindNodesOfCap(self):
        self.cap_node_ids = set()
        name = self.settings["cap_model_part_name"].GetString()
        if name == "": return
        self.cap = self.model[self._GetFullName(name)]
        nodes = list(self.beam.Nodes)
        ids = SMA.EmbeddedEntityUtility.FindHostIds(KM.Matrix([[node.X0, node.Y0, node.Z0] for node in nodes]), self.cap, self.settings["host_tolerance"].GetDouble())
        self.cap_node_ids = {node.Id for node, element_id in zip(nodes, ids) if element_id != 0}
        if len(self.cap_node_ids) == 0: raise Exception("No node of the beam is in the cap " + self.cap.FullName() + ".")
        self.cap_nodes = self._CreateModelPart(self.beam.FullName() + "_cap_nodes")
        self.cap_nodes.AddNodes(sorted(self.cap_node_ids))

    def _CreateInterface(self):
        settings = self.settings
        name = settings["interface_model_part_name"].GetString()
        self.interface = self._CreateModelPart(name if name != "" else self.beam.FullName() + "_interface")
        element_id = max([element.Id for element in self.root.Elements] + [0])
        self.shaft_elements, self.tip_element = [], None
        if settings["shaft"].Has("constitutive_law"):
            shaft = self.interface.CreateSubModelPart("Shaft")
            shaft.AddNodes([node.Id for node in self.beam.Nodes])
            properties = self._CreateProperties(shaft, settings["shaft"])
            for element in self.beam_elements:
                ids = [node.Id for node in element.GetNodes()]
                if all(i in self.cap_node_ids for i in ids): continue
                element_id += 1
                self.shaft_elements.append(shaft.CreateNewElement("EmbeddedBeamInterfaceElement{}D2N".format(self.dimension), element_id, ids, properties))
        if settings["tip"].Has("constitutive_law"):
            tip = self.interface.CreateSubModelPart("Tip")
            properties = self._CreateProperties(tip, settings["tip"])
            first, last = self.beam_elements[-1].GetNodes()
            tip.AddNodes([last.Id])
            self.tip_element = tip.CreateNewElement("EmbeddedBeamInterfaceElement{}D1N".format(self.dimension), element_id + 1, [last.Id], properties)
            self.tip_element.SetValue(KM.LOCAL_AXIS_1, KM.Array3([last.X0 - first.X0, last.Y0 - first.Y0, last.Z0 - first.Z0]))
        if len(self.shaft_elements) == 0 and self.tip_element is None: raise Exception("The beam needs \"shaft\" or \"tip\".")
        SMA.EmbeddedEntityUtility.LinkBeamInterfaces(self.interface, self.host, settings["radius"].GetDouble(), settings["number_of_perimeter_points"].GetInt(), settings["host_tolerance"].GetDouble())

    def _FixAxialRotation(self):
        first, last = self.beam_elements[-1].GetNodes()
        axis = np.array([last.X0 - first.X0, last.Y0 - first.Y0, last.Z0 - first.Z0])
        axis /= np.linalg.norm(axis)
        variables = (KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z)
        k = int(np.argmax(np.abs(axis)))
        if abs(axis[k]) > 1.0 - 1.0e-12:
            last.Fix(variables[k])
            return
        constraint_id = max([constraint.Id for constraint in self.root.MasterSlaveConstraints] + [0]) + 1
        others = [i for i in range(3) if i != k]
        self.beam.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", constraint_id, [last.GetDof(variables[i]) for i in others], [last.GetDof(variables[k])], KM.Matrix([[-axis[i] / axis[k] for i in others]]), KM.Vector([0.0]))

    def _Remove(self):
        for part in (self.beam, self.interface): KM.VariableUtils().SetFlag(KM.ACTIVE, False, part.Elements)
        variables = [KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z] + ([KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z] if self.has_rotations else [])
        self.fixed_dofs = [(node, variable) for node in self.beam.Nodes for variable in variables if not node.IsFixed(variable)]
        for node, variable in self.fixed_dofs: node.Fix(variable)

    def _Install(self):
        is_later = hasattr(self, "fixed_dofs")
        if is_later:
            for part in (self.beam, self.interface): KM.VariableUtils().SetFlag(KM.ACTIVE, True, part.Elements)
            for node, variable in self.fixed_dofs: node.Free(variable)
            SMA.EmbeddedEntityUtility.ResetBeamInterfaces(self.interface)
        if len(self.cap_node_ids) > 0: SMA.EmbeddedEntityUtility.TieNodes(self.cap_nodes, self.cap, self.settings["host_tolerance"].GetDouble(), 0.0, is_later)
        self.is_installed = True
        if is_later: KM.Logger.PrintInfo("EmbeddedBeamProcess", self.beam.FullName() + " is installed")

    def ExecuteInitializeSolutionStep(self):
        if not self.is_installed and self.root.ProcessInfo[KM.TIME] > self.settings["installation_time"].GetDouble() * (1.0 + 1.0e-9): self._Install()

    def GetPositions(self):
        """Distances from the head to the middle of the elements with interface"""
        first = self.beam_elements[0].GetNodes()[0]
        origin = np.array([first.X0, first.Y0, first.Z0])
        centres = [np.mean([[node.X0, node.Y0, node.Z0] for node in element.GetNodes()], axis=0) for element in self.shaft_elements]
        return np.array([np.linalg.norm(centre - origin) for centre in centres])

    def GetShaftForces(self):
        """Forces per unit length of the solids on the beam: axial, positive towards the base, and lateral. One row for each element"""
        if not self.is_installed: return np.zeros((len(self.shaft_elements), self.dimension))
        return np.array([list(element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, self.root.ProcessInfo)[0]) for element in self.shaft_elements])

    def GetTipForce(self):
        """Force of the base, positive in compression"""
        if self.tip_element is None or not self.is_installed: return 0.0
        return -self.tip_element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, self.root.ProcessInfo)[0][0]

    def ExecuteFinalizeSolutionStep(self):
        name = self.settings["output_file_name"].GetString()
        if name == "": return
        is_first = not hasattr(self, "has_output")
        self.has_output = True
        with open(name, "w" if is_first else "a") as output_file:
            if is_first:
                output_file.write("# Time, force of the base, and components of the force per unit length of the shaft (" + str(self.dimension) + " for each element) in the positions: " + " ".join("{:.6g}".format(x) for x in self.GetPositions()) + "\n")
            output_file.write("{:.9g} {:.9g} ".format(self.root.ProcessInfo[KM.TIME], self.GetTipForce()) + " ".join("{:.9g}".format(force) for force in self.GetShaftForces().ravel()) + "\n")
