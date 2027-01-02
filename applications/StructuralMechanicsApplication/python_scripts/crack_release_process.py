import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return CrackReleaseProcess(model, settings["Parameters"])


class CrackReleaseProcess(KM.Process):
    """Opens a crack in a body that already has stress, as the residual one of a weld.

    The nodes of the lips are held until the start of "interval". Then they are free, with the force that held them, which decreases to zero at the end of the interval. Use several steps if there is
    plasticity. There are two cases:
        - a half of the model, with the crack in a plane of symmetry: the nodes of the lips are fixed in "fixed_variable". This process fixes them, and another one must not do it.
        - the two lips have their own nodes, in pairs with the same position, which are joined with constraints. "fixed_variable" is an empty string.

    The nodes of the front must not be duplicated. The block builder is needed, which is the default one, because the unknowns change from fixed to free.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model_part = model[settings["model_part_name"].GetString()]
        self.lips = model[settings["crack_lips_part"].GetString()]
        self.variable = KM.KratosGlobals.GetVariable(settings["fixed_variable"].GetString()) if settings["fixed_variable"].GetString() else None
        self.interval = settings["interval"].GetVector()
        self.tolerance = settings["pair_tolerance"].GetDouble()
        if self.interval.Size() != 2 or self.interval[1] <= self.interval[0]:
            raise Exception('CrackReleaseProcess: "interval" must have two increasing times')
        self.conditions, self.constraints, self.forces = {}, [], None

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"            : "Opens a crack in a body with stress, in several steps.",
            "model_part_name" : "",
            "crack_lips_part" : "",
            "fixed_variable"  : "",
            "interval"        : [0.0, 1.0],
            "pair_tolerance"  : 1.0e-9
        }""")

    def ExecuteInitialize(self):
        # The elements that hold the lips
        lip_ids = {node.Id for node in self.lips.Nodes}
        self.elements = [element for element in self.model_part.Elements if any(node.Id in lip_ids for node in element.GetNodes())]
        self.dimension = self.elements[0].GetGeometry().LocalSpaceDimension()
        components = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z)[:self.dimension]
        root = self.model_part.GetRootModelPart()
        if self.variable is not None:
            self.released = list(self.lips.Nodes)
            for node in self.released: node.Fix(self.variable)
        else:
            # Pairs of nodes with the same position
            size = max(max(abs(node.X0), abs(node.Y0), abs(node.Z0)) for node in self.lips.Nodes)
            tolerance = self.tolerance * size
            order = sorted(self.lips.Nodes, key=lambda node: node.X0)
            self.released, pairs, used = [], [], set()
            for index, node in enumerate(order):
                if node.Id in used: continue
                for other in order[index + 1:]:
                    if other.X0 - node.X0 > tolerance: break
                    if other.Id not in used and abs(other.Y0 - node.Y0) <= tolerance and abs(other.Z0 - node.Z0) <= tolerance:
                        pairs.append((node, other))
                        used.update((node.Id, other.Id))
                        break
            if not pairs:
                raise Exception('CrackReleaseProcess: the lips do not have pairs of nodes with the same position. Use "fixed_variable" in a half of the model')
            constraint_id = max((constraint.Id for constraint in root.MasterSlaveConstraints), default=0)
            for master, slave in pairs:
                for component in components:
                    constraint_id += 1
                    self.constraints.append(self.model_part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", constraint_id, master, component, slave, component, 1.0, 0.0))
                self.released += [master, slave]
        condition_id = max((condition.Id for condition in root.Conditions), default=0)
        properties = self.elements[0].Properties
        for node in self.released:
            condition_id += 1
            self.conditions[node.Id] = self.model_part.CreateNewCondition(f"PointLoadCondition{self.dimension}D1N", condition_id, [node.Id], properties)
            # The load is in the condition, so the one of the node can have other loads
            self.conditions[node.Id].SetValue(SMA.POINT_LOAD, KM.Array3(0.0))

    def ExecuteInitializeSolutionStep(self):
        time = self.model_part.ProcessInfo[KM.TIME]
        start, end = self.interval
        if time <= start + 1.0e-9 * (end - start): return
        if self.forces is None:
            self.forces = self._CalculateHoldingForces()
            for constraint in self.constraints: constraint.Set(KM.ACTIVE, False)
            if self.variable is not None:
                for node in self.released: node.Free(self.variable)
        factor = max(0.0, (end - time) / (end - start))
        for node_id, force in self.forces.items():
            self.conditions[node_id].SetValue(SMA.POINT_LOAD, KM.Array3([factor * value for value in force]))

    def _CalculateHoldingForces(self):
        """The forces that are in equilibrium with the elements and with the other loads"""
        process_info = self.model_part.ProcessInfo
        forces = {node.Id: [0.0, 0.0, 0.0] for node in self.released}
        rhs = KM.Vector()
        conditions = [condition for condition in self.model_part.Conditions if any(node.Id in forces for node in condition.GetNodes())]
        for entity in self.elements + conditions:
            nodes = entity.GetNodes()
            entity.CalculateRightHandSide(rhs, process_info)
            if rhs.Size() != len(nodes) * self.dimension: continue
            for i, node in enumerate(nodes):
                if node.Id in forces:
                    for j in range(self.dimension): forces[node.Id][j] -= rhs[i * self.dimension + j]
        if self.variable is not None:
            # The other components are still free or fixed
            axis = self.variable.Name()[-1]
            for force in forces.values():
                for j in range(3):
                    if "XYZ"[j] != axis: force[j] = 0.0
        return forces
