import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("expected input shall be a Parameters object, encapsulating a json string")
    return WarpingJointProcess(model, settings["Parameters"])


class WarpingJointProcess(KM.Process):
    """Warping of the thin-walled beams (WarpingBeamElement3D2N) in the joints of a frame.

    Without this process the warping is transmitted between all the elements of a node, which is only true for members in the same line with the same section. "type" is one of these, for all the nodes of the model part:

    - "block": the joint is rigid, as with stiffeners and end plates. The warping is zero.
    - "free": each element has its own warping, without bimoment.
    - "transmit": the warping of each other element is "factor" multiplied by the one of the element with the lowest identifier. For two members with an angle the factor can be -1 or other values, which depend on the detail of the joint.

    For the last two the node is separated: each other element has a new node with the same position, and constraints with the same displacement and rotation. The conditions and the other elements remain in the first node. The
    constraints need a block builder and solver, or the elimination one with constraints.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model_part = model[settings["model_part_name"].GetString()]
        self.type, self.factor = settings["type"].GetString(), settings["factor"].GetDouble()
        if self.type not in ("block", "free", "transmit"): raise Exception('The type of the joint is "block", "free" or "transmit", not "{}".'.format(self.type))
        self.new_nodes = {}

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"            : "Warping of the thin-walled beams in the joints of a frame.",
            "model_part_name" : "please_specify_model_part_name",
            "type"            : "block",
            "factor"          : 1.0
        }""")

    def ExecuteInitialize(self):
        if self.type == "block":
            KM.VariableUtils().ApplyFixity(SMA.WARPING, True, self.model_part.Nodes)
            return
        root = self.model_part.GetRootModelPart()
        joints = {node.Id : [] for node in self.model_part.Nodes}
        for element in root.Elements:
            nodes = element.GetNodes()
            if len(nodes) != 2 or "WarpingBeamElement" not in element.Info(): continue
            for i, node in enumerate(nodes):
                if node.Id in joints: joints[node.Id].append((element, i))
        new_id = KM.VariableUtils().GetMaximumNodeId(root) if hasattr(KM.VariableUtils(), "GetMaximumNodeId") else max(node.Id for node in root.Nodes)
        constraint_id = max((constraint.Id for constraint in root.MasterSlaveConstraints), default=0)
        replacements = {}
        for node_id, elements in joints.items():
            node = root.GetNode(node_id)
            for element, i in sorted(elements, key=lambda item: item[0].Id)[1:]:
                new_id += 1
                new_node = root.CreateNewNode(new_id, node.X0, node.Y0, node.Z0)
                for variable, reaction in _get_dofs(): new_node.AddDof(variable, reaction)
                for variable, _ in _get_dofs():
                    if variable.Name() == "WARPING":
                        if self.type == "free": continue
                        factor = self.factor
                    else: factor = 1.0
                    constraint_id += 1
                    root.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", constraint_id, node, variable, new_node, variable, factor, 0.0)
                replacements.setdefault(element.Id, {})[i] = new_node
                self.new_nodes[element.Id, node_id] = new_node
        # The elements are created again with the same properties and data
        for element_id, nodes in replacements.items():
            element = root.GetElement(element_id)
            ids = [nodes[i].Id if i in nodes else node.Id for i, node in enumerate(element.GetNodes())]
            self._ReplaceElement(root, element, ids)

    def _ReplaceElement(self, root, element, ids):
        parts = [part for part in _get_sub_model_parts(root) if part.HasElement(element.Id)]
        name = "LargeRotationWarpingBeamElement3D2N" if "LargeRotation" in element.Info() else "WarpingBeamElement3D2N"
        properties, axis = element.Properties, element.GetValue(KM.LOCAL_AXIS_2) if element.Has(KM.LOCAL_AXIS_2) else None
        element_id = element.Id
        root.RemoveElementFromAllLevels(element_id)
        new_element = root.CreateNewElement(name, element_id, ids, properties)
        if axis is not None: new_element.SetValue(KM.LOCAL_AXIS_2, axis)
        for part in parts:
            part.AddNodes(ids)
            part.AddElements([element_id])


def _get_dofs():
    dofs = [(KM.KratosGlobals.GetVariable(variable + axis), KM.KratosGlobals.GetVariable(reaction + axis)) for variable, reaction in (("DISPLACEMENT_", "REACTION_"), ("ROTATION_", "REACTION_MOMENT_")) for axis in "XYZ"]
    return dofs + [(SMA.WARPING, SMA.WARPING_MOMENT)]


def _get_sub_model_parts(model_part):
    for part in model_part.SubModelParts:
        yield part
        yield from _get_sub_model_parts(part)
