import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.GeoMechanicsApplication as Geo
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise TypeError("expected input shall be a Parameters object, encapsulating a json string")
    return ProgressiveExcavationProcess(model, settings["Parameters"])


def CalculatePanetRelease(distance, radius):
    """Release ratio of the wall of a tunnel at a distance from its face: M. Panet, Le calcul des tunnels par la methode convergence-confinement, Presses ENPC, 1995. It is 0.25 in the face"""
    if distance < 0.0: raise Exception("The distance to the face is negative. The formula is only valid behind the face.")
    return 0.25 + 0.75 * (1.0 - (0.75 / (0.75 + distance / radius))**2)


class ProgressiveExcavationProcess(KM.Process):
    """Removes elements and releases their forces on the rest of the ground in parts, for the convergence-confinement method.

    In the first step after "excavation_time" the process stores the forces F0 of the elements of "excavated_model_part_name" on the wall, and removes them. From then on the wall has the loads (1 - l) F0. The release ratio l is one of these:

    - "release_table": [[time, ratio], ...], linear between the points. 0 is the ground without excavation, and 1 the excavation.
    - "tunnel_face": the ratio of Panet, which is 0.25 in the face of the tunnel, with the "radius" and the "distance_table" [[time, distance of the face], ...]. Before the first time of the table the ratio is 0.

    "release_water_pressure": the water pressure of the wall, where it is not fixed, is also (1 - l) times the initial one: the wall drains. If it is false the wall is impermeable.

    "lining_model_part_name": the elements of the lining, which have their own nodes, and whose mesh does not have to match the one of the ground. They are not active until the ratio is "lining_release". In the next step they are tied to
    the displaced wall, and start without stresses. "lining_tied_model_part_name" has the nodes of the lining in the wall, and it is only needed if there are other ones, as in linings of solids.

    With a lining the solver settings need "rebuild_level" : 2, because the constraints appear during the analysis.

    Several stages: the excavation continues in the next one if the process is also there. Without it, the last loads and the lining stay, but if the stage resets the displacements the constraints of the lining need the process.

    The ground reaction curve is in GetReactionCurve(), and with "output_file_name" in a file in each step. The pressure and the convergence are the means in the wall, with the direction of its normal.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings = settings
        self.excavated = model[settings["excavated_model_part_name"].GetString()]
        self.root = self.excavated.GetRootModelPart()
        name = settings["lining_model_part_name"].GetString()
        self.lining = model[name] if name else None
        name = settings["lining_tied_model_part_name"].GetString()
        self.tied = model[name] if name else self.lining
        face = settings["tunnel_face"]
        face.ValidateAndAssignDefaults(self.GetDefaultParameters()["tunnel_face"])
        self.release_table, self.distance_table = (self._read_table(values) for values in (settings["release_table"], face["distance_table"]))
        if (self.release_table is None) == (self.distance_table is None): raise Exception('The excavation needs either "release_table" or "distance_table" of "tunnel_face".')
        self.radius = face["radius"].GetDouble()
        if self.distance_table is not None and self.radius <= 0.0: raise Exception("The radius of the tunnel must be positive.")
        if self.release_table is not None and (self.release_table[:, 1].min() < 0.0 or self.release_table[:, 1].max() > 1.0): raise Exception("The release ratio must be between 0 and 1.")
        self.lining_release = settings["lining_release"].GetDouble()
        self.wall, self.curve, self.is_lining_tied = None, {}, False

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                        : "Removes elements and releases their forces on the ground in parts.",
            "excavated_model_part_name"   : "",
            "excavation_time"             : 0.0,
            "release_table"               : [],
            "tunnel_face"                 : {
                "radius"         : 0.0,
                "distance_table" : []
            },
            "release_water_pressure"      : false,
            "lining_model_part_name"      : "",
            "lining_tied_model_part_name" : "",
            "lining_release"              : 1.0,
            "lining_tolerance"            : 1.0e-2,
            "output_file_name"            : ""
        }""")

    @staticmethod
    def _read_table(values):
        if values.size() == 0: return None
        table = np.array([list(row.GetVector()) for row in values.values()])
        if table.ndim != 2 or table.shape[1] != 2 or np.any(np.diff(table[:, 0]) <= 0.0): raise Exception("The tables need pairs with increasing time.")
        return table

    def GetReleaseRatio(self, time):
        if self.release_table is not None: return float(np.interp(time, *self.release_table.T))
        if time < self.distance_table[0, 0]: return 0.0
        return CalculatePanetRelease(float(np.interp(time, *self.distance_table.T)), self.radius)

    def GetReactionCurve(self):
        """Arrays with the time, release ratio, mean pressure on the wall without the one of the lining, and mean convergence of the wall"""
        return tuple(np.array([values[i] for _, values in sorted(self.curve.items())]) for i in range(4))

    def ExecuteInitialize(self):
        if self.lining is not None and not self._has_lining(): KM.VariableUtils().SetFlag(KM.ACTIVE, False, self.lining.Elements)

    def ExecuteInitializeSolutionStep(self):
        time = self.root.ProcessInfo[KM.TIME]
        previous_time = time - self.root.ProcessInfo[KM.DELTA_TIME]
        # The steps can be repeated with another size
        if self.wall is None:
            if time <= self.settings["excavation_time"].GetDouble() * (1.0 + 1.0e-12): return
            self._find_wall()
        ratio = self.GetReleaseRatio(time)
        for condition, node in self.wall.conditions:
            force = (1.0 - ratio) * np.array(condition.GetValue(KM.FORCE))
            # The condition also adds the one of the node, which belongs to other loads
            condition.SetValue(SMA.POINT_LOAD, KM.Array3(force - np.array(node.GetSolutionStepValue(SMA.POINT_LOAD))))
        for node, pressure in self.wall.pressures: node.SetSolutionStepValue(KM.WATER_PRESSURE, (1.0 - ratio) * pressure)
        if self.lining is None or self.is_lining_tied: return
        if not self._has_lining() and self.GetReleaseRatio(previous_time) < self.lining_release - 1.0e-9: return
        self._tie_lining(self.GetReleaseRatio(previous_time))

    def ExecuteFinalizeSolutionStep(self):
        if self.wall is None: return
        time = self.root.ProcessInfo[KM.TIME]
        ratio = self.GetReleaseRatio(time)
        displacements = np.array([list(node.GetSolutionStepValue(KM.DISPLACEMENT)) for _, node in self.wall.conditions])
        convergence = -np.sum(displacements * self.wall.normals) / self.wall.area
        self.curve[time] = (time, ratio, (1.0 - ratio) * self.wall.pressure, convergence)
        name = self.settings["output_file_name"].GetString()
        if name:
            with open(name, "w") as output_file:
                output_file.write("# Time, release ratio, mean pressure on the wall, mean convergence of the wall\n")
                for _, values in sorted(self.curve.items()): output_file.write(" ".join("{:.9g}".format(value) for value in values) + "\n")

    class _Wall:
        pass

    def _find_wall(self):
        """Removes the elements, or takes the forces of the previous stage"""
        name = "release_loads"
        self.wall = self._Wall()
        if self.excavated.HasSubModelPart(name):
            part = self.excavated.GetSubModelPart(name)
            conditions = sorted(part.Conditions, key=lambda condition: condition.GetNodes()[0].Id)
            normals = np.array([list(condition.GetValue(KM.NORMAL)) for condition in conditions])
            self.wall.area = sum(condition.GetValue(KM.NODAL_AREA) for condition in conditions)
        else:
            ids, forces, normals, area = Geo.ExcavationUtilities.CalculateWallForces(self.excavated)
            if len(ids) == 0 or area <= 0.0: raise Exception("The elements of {} do not have a wall with other active elements.".format(self.excavated.FullName()))
            forces, normals = np.array(forces), np.array(normals)
            self.wall.area = area
            excavated_nodes = {node.Id for element in self.excavated.Elements for node in element.GetNodes()} - set(ids)
            KM.VariableUtils().SetFlag(KM.ACTIVE, False, self.excavated.Elements)
            # The loads on the removed ground
            for condition in self.root.Conditions:
                if any(node.Id in excavated_nodes for node in condition.GetNodes()): condition.Set(KM.ACTIVE, False)
            part = self.excavated.CreateSubModelPart(name)
            part.AddNodes(ids)
            first_id = 1 + max([0] + [condition.Id for condition in self.root.Conditions])
            dimension = self.root.ProcessInfo[KM.DOMAIN_SIZE] or next(iter(self.excavated.Elements)).GetGeometry().WorkingSpaceDimension()
            properties = next(iter(self.excavated.Elements)).Properties
            conditions = []
            for i, node_id in enumerate(ids):
                condition = part.CreateNewCondition("PointLoadCondition{}D1N".format(dimension), first_id + i, [node_id], properties)
                condition.SetValue(KM.FORCE, KM.Array3(forces[i]))
                condition.SetValue(KM.NORMAL, KM.Array3(normals[i]))
                condition.SetValue(KM.NODAL_AREA, area / len(ids))
                node = condition.GetNodes()[0]
                if node.HasDofFor(KM.WATER_PRESSURE): condition.SetValue(KM.WATER_PRESSURE, node.GetSolutionStepValue(KM.WATER_PRESSURE, 1))
                condition.Initialize(self.root.ProcessInfo)
                conditions.append(condition)
        self.wall.conditions = [(condition, condition.GetNodes()[0]) for condition in conditions]
        self.wall.normals = normals
        sizes = np.maximum(np.linalg.norm(normals, axis=1), 1.0e-300)
        self.wall.pressure = sum(np.dot(list(condition.GetValue(KM.FORCE)), normal) / size for condition, normal, size in zip(conditions, normals, sizes)) / self.wall.area
        self.wall.pressures = []
        if self.settings["release_water_pressure"].GetBool():
            for condition, node in self.wall.conditions:
                if not node.HasDofFor(KM.WATER_PRESSURE) or node.IsFixed(KM.WATER_PRESSURE): continue
                node.Fix(KM.WATER_PRESSURE)
                self.wall.pressures.append((node, condition.GetValue(KM.WATER_PRESSURE)))

    def _has_lining(self):
        return self.lining.NumberOfMasterSlaveConstraints() > 0

    def _tie_lining(self, ratio):
        """Without stresses, in the displaced position of the wall"""
        is_new = not self._has_lining()
        if not is_new:
            # The displacements can have another reference in this stage
            KM.VariableUtils().SetFlag(KM.TO_ERASE, True, self.lining.MasterSlaveConstraints)
            self.lining.RemoveMasterSlaveConstraintsFromAllLevels(KM.TO_ERASE)
        name = "ground_of_the_lining"
        ground = self.root.CreateSubModelPart(name)
        wall = {node.Id for _, node in self.wall.conditions}
        lining = {element.Id for element in self.lining.Elements}
        elements = [element for element in self.root.Elements if element.IsActive() and element.Id not in lining
            and element.GetGeometry().LocalSpaceDimension() == element.GetGeometry().WorkingSpaceDimension() and any(node.Id in wall for node in element.GetNodes())]
        ground.AddNodes(sorted({node.Id for element in elements for node in element.GetNodes()}))
        ground.AddElements([element.Id for element in elements])
        SMA.EmbeddedEntityUtility.TieNodes(self.tied, ground, self.settings["lining_tolerance"].GetDouble(), 0.0, True)
        if self.tied is not self.lining: self.lining.AddMasterSlaveConstraints([constraint.Id for constraint in self.tied.MasterSlaveConstraints])
        self.root.RemoveSubModelPart(name)
        KM.VariableUtils().SetFlag(KM.ACTIVE, True, self.lining.Elements)
        self.is_lining_tied = True
        if is_new: KM.Logger.PrintInfo("ProgressiveExcavationProcess", "The lining starts with the release ratio {:.4g}".format(ratio))
