import os

import numpy as np

# Importing the Kratos Library
import KratosMultiphysics as KM
from KratosMultiphysics.python_linear_solver_factory import ConstructSolver
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis
from KratosMultiphysics.StructuralMechanicsApplication.modal_transient_analysis import ModalTransientAnalysis
from KratosMultiphysics.StructuralMechanicsApplication.seismic.accelerogram import Accelerogram


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return ModalTransientProcess(model, settings["Parameters"])


class ModalTransientProcess(KM.Process):
    """Transient analysis on the modes of an eigenvalue analysis, which is done before it, with shocks, friction and dampers.

    "time" of the functions is either "table" : [[time, value], ...] or "file_name", with two columns, and "scale" multiplies the values. The results are files with the displacements, velocities and
    accelerations of "output_nodes", the forces of the connections and the contacts of each one. The largest absolute displacements are saved in the nodes, as not historical values of DISPLACEMENT.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings, self.model = settings, model
        self.model_part = model[settings["model_part_name"].GetString()]
        self.analysis = None

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                   : "Transient response on a modal basis with local nonlinear forces.",
            "model_part_name"        : "",
            "damping_ratios"         : [0.0],
            "rayleigh_damping"       : {},
            "static_modes"           : true,
            "end_time"               : 1.0,
            "time_step"              : 0.01,
            "integrator_settings"    : {},
            "base_accelerations"     : [],
            "loads"                  : [],
            "connections"            : [],
            "output_nodes"           : [],
            "output_folder"          : "",
            "linear_solver_settings" : {}
        }""")

    default_items = {
        "base_accelerations" : """{"direction" : "X", "table" : [], "file_name" : "", "scale" : 1.0}""",
        "loads" : """{"model_part_name" : "", "force" : [0.0, 0.0, 0.0], "table" : [], "file_name" : "", "scale" : 1.0}""",
        "connections" : """{"name" : "", "node_ids" : [], "axis" : [1.0, 0.0, 0.0], "second_axis" : [], "law" : {}}"""}

    def _GetItems(self, name):
        for item in self.settings[name].values():
            item.ValidateAndAssignDefaults(KM.Parameters(self.default_items[name]))
            yield item

    @staticmethod
    def _GetFunction(item):
        scale = item["scale"].GetDouble()
        if item["file_name"].GetString():
            record = Accelerogram.ReadTwoColumns(item["file_name"].GetString(), scale)
            return record.times, record.acceleration
        if item["table"].size() == 0: raise Exception('A function of time needs "table" or "file_name".')
        rows = np.array([list(row.GetVector()) for row in item["table"].values()])
        return rows[:, 0], scale * rows[:, 1]

    def ExecuteFinalizeSolutionStep(self):
        solver = ConstructSolver(self.settings["linear_solver_settings"]) if self.settings["linear_solver_settings"].Has("solver_type") else None
        rayleigh = self.settings["rayleigh_damping"]
        if rayleigh.Has("alpha") or rayleigh.Has("beta"): damping = {name : rayleigh[name].GetDouble() for name in ("alpha", "beta") if rayleigh.Has(name)}
        else: damping = list(self.settings["damping_ratios"].GetVector())
        self.analysis = analysis = ModalTransientAnalysis(ModalBasis(self.model_part, solver), damping)

        connections, loads = list(self._GetItems("connections")), list(self._GetItems("loads"))
        loaded_nodes = [[node.Id for node in self.model[item["model_part_name"].GetString()].Nodes] for item in loads]
        if self.settings["static_modes"].GetBool():
            points = []
            for item in connections:
                is_friction = item["law"].Has("static_friction") or item["law"].Has("shape")
                points += [node.GetInt() if is_friction else (node.GetInt(), item["axis"].GetVector()) for node in item["node_ids"].values()]
            for item, nodes in zip(loads, loaded_nodes):
                if len(nodes) == 1: points.append((nodes[0], item["force"].GetVector()))
            if points: analysis.AddStaticModes(points)

        for item in self._GetItems("base_accelerations"): analysis.AddBaseAcceleration(item["direction"].GetString(), *self._GetFunction(item))
        for item, nodes in zip(loads, loaded_nodes):
            # The total force is divided between the nodes
            for node in nodes: analysis.AddNodalLoad(node, np.array(item["force"].GetVector()) / len(nodes), *self._GetFunction(item))
        for i, item in enumerate(connections):
            second_axis = list(item["second_axis"].GetVector()) if item["second_axis"].size() > 0 else None
            analysis.AddConnection(item["name"].GetString() or "connection_{}".format(i + 1), [node.GetInt() for node in item["node_ids"].values()], list(item["axis"].GetVector()), item["law"], second_axis)

        end_time = self.settings["end_time"].GetDouble()
        number_of_steps = max(1, int(round(end_time / self.settings["time_step"].GetDouble())))
        analysis.Solve(np.linspace(0.0, end_time, number_of_steps + 1), self.settings["integrator_settings"])
        KM.Logger.PrintInfo("ModalTransientProcess", "{} modes, {} steps and {} rejected ones".format(len(analysis.masses), analysis.solver.GetNumberOfSteps(), analysis.solver.GetNumberOfRejectedSteps()))

        peaks = analysis.GetPeaks()
        for node in self.model_part.Nodes:
            positions = [analysis.GetPosition(node.Id, variable) for variable in analysis.components]
            node.SetValue(KM.DISPLACEMENT, KM.Array3([0.0 if position is None else float(peaks[position]) for position in positions]))
        if self.settings["output_folder"].GetString(): self._Write()

    def _Write(self):
        folder, analysis = self.settings["output_folder"].GetString(), self.analysis
        KM.FilesystemExtensions.MPISafeCreateDirectories(folder)
        for item in self.settings["output_nodes"].values():
            node = item.GetInt()
            columns, names = [analysis.times], ["Time"]
            for kind, label in (("displacement", "U"), ("velocity", "V"), ("acceleration", "A")):
                for variable, axis in zip(analysis.components, "XYZ"):
                    if analysis.GetPosition(node, variable) is None: continue
                    columns.append(analysis.GetHistory(node, variable, kind))
                    names.append(label + axis)
            np.savetxt(os.path.join(folder, "node_{}.csv".format(node)), np.column_stack(columns), delimiter=",", header=",".join(names), comments="")
        for name in analysis.names:
            np.savetxt(os.path.join(folder, name + ".csv"), np.column_stack((analysis.times, analysis.GetConnectionDisplacements(name), analysis.GetConnectionForces(name), analysis.GetImpulseAndWork(name))),
                delimiter=",", header="Time,D1,D2,D3,F1,F2,F3,Impulse,Work", comments="")
            events = analysis.GetEvents(name)
            if events:
                np.savetxt(os.path.join(folder, name + "_events.csv"), np.array([list(event.values()) for event in events]), delimiter=",", header=",".join(events[0]), comments="")
