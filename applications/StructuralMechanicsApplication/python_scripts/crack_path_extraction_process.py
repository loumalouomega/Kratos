import json

import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.StructuralMechanicsApplication.crack_path_extraction import CrackPathExtraction


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return CrackPathExtractionProcess(model, settings["Parameters"])


class CrackPathExtractionProcess(KM.OutputProcess):
    """Writes the position and the opening of the cracks that a damage or phase field represents. See CrackPathExtraction for "extraction_settings".

    "variable_location" is "node_historical", "node_non_historical" or "integration_point". In the last case, the value of a node is the mean of the elements around it.

    The cracks go to "output_model_part_name", a model part with lines. Its nodes have CRACK_OPENING (historical) and the non-historical values NORMAL and DISPLACEMENT, the jump between the two sides. VtkOutput can write it. With
    "output_file_name" they also go to a JSON file, with the results of all the times.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings, self.model = settings, model
        self.model_part = model[settings["model_part_name"].GetString()]
        self.variable = KM.KratosGlobals.GetVariable(settings["variable_name"].GetString())
        self.location = settings["variable_location"].GetString()
        if self.location not in ("node_historical", "node_non_historical", "integration_point"):
            raise Exception("\"variable_location\" must be \"node_historical\", \"node_non_historical\" or \"integration_point\", and not \"{}\".".format(self.location))
        name = settings["output_model_part_name"].GetString()
        self.output = model[name] if model.HasModelPart(name) else model.CreateModelPart(name)
        if not self.output.HasNodalSolutionStepVariable(KM.CRACK_OPENING): self.output.AddNodalSolutionStepVariable(KM.CRACK_OPENING)
        controller = KM.Parameters("{}")
        controller.AddString("model_part_name", settings["model_part_name"].GetString())
        for key in ("output_control_type", "output_interval"): controller.AddValue(key, settings[key])
        self.controller = KM.OutputController(model, controller)
        self.cracks, self.results = [], []

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                   : "Position and opening of the cracks of a damage or phase field.",
            "model_part_name"        : "",
            "variable_name"          : "",
            "variable_location"      : "integration_point",
            "extraction_settings"    : {},
            "output_model_part_name" : "Cracks",
            "output_control_type"    : "step",
            "output_interval"        : 1.0,
            "output_file_name"       : ""
        }""")

    def IsOutputStep(self):
        return self.controller.Evaluate()

    def PrintOutput(self):
        displacements = np.array(KM.VariableUtils().GetSolutionStepValuesVector(self.model_part.Nodes, KM.DISPLACEMENT, 0, 3)).reshape(-1, 3)
        # The mesh can change, as with the adaptive refinement
        self.cracks = CrackPathExtraction(self.model_part, self.settings["extraction_settings"]).Execute(self._get_nodal_values(), displacements)
        self._fill_model_part()
        name = self.settings["output_file_name"].GetString()
        if name != "" and self.model_part.GetCommunicator().MyPID() == 0:
            to_list = lambda values: [None if np.isnan(value) else float(value) for value in values]
            self.results.append({"time" : self.model_part.ProcessInfo[KM.TIME], "cracks" : [{"length" : crack.length, "plane" : crack.plane, "points" : crack.points.tolist(), "opening" : to_list(crack.openings),
                "sliding" : to_list(crack.slidings)} for crack in self.cracks]})
            with open(name if name.endswith(".json") else name + ".json", "w") as file: json.dump(self.results, file, indent=1)
        self.controller.Update()

    def _get_nodal_values(self):
        nodes = self.model_part.Nodes
        if self.location == "node_historical": return [node.GetSolutionStepValue(self.variable) for node in nodes]
        if self.location == "node_non_historical": return [node.GetValue(self.variable) for node in nodes]
        rows = {node.Id : i for i, node in enumerate(nodes)}
        values, weights = np.zeros(len(rows)), np.zeros(len(rows))
        for element in self.model_part.Elements:
            if not element.IsActive(): continue
            results = element.CalculateOnIntegrationPoints(self.variable, self.model_part.ProcessInfo)
            if len(results) == 0: continue
            weight, positions = element.GetGeometry().DomainSize(), [rows[node.Id] for node in element.GetNodes()]
            values[positions] += weight * np.mean(results)
            weights[positions] += weight
        return values / np.where(weights > 0.0, weights, 1.0)

    def _fill_model_part(self):
        KM.VariableUtils().SetFlag(KM.TO_ERASE, True, self.output.Elements)
        KM.VariableUtils().SetFlag(KM.TO_ERASE, True, self.output.Nodes)
        self.output.RemoveElementsFromAllLevels(KM.TO_ERASE)
        self.output.RemoveNodesFromAllLevels(KM.TO_ERASE)
        for variable in (KM.TIME, KM.STEP, KM.DELTA_TIME): self.output.ProcessInfo[variable] = self.model_part.ProcessInfo[variable]
        properties = self.output.GetProperties(0) if self.output.HasProperties(0) else self.output.CreateNewProperties(0)
        node_id, element_id = 0, 0
        for crack in self.cracks:
            for i, point in enumerate(crack.points):
                node_id += 1
                node = self.output.CreateNewNode(node_id, *point.tolist())
                opening, sliding = np.nan_to_num(crack.openings[i]), np.nan_to_num(crack.slidings[i])
                node.SetSolutionStepValue(KM.CRACK_OPENING, float(opening))
                node.SetValue(KM.NORMAL, KM.Array3(crack.normals[i].tolist()))
                node.SetValue(KM.DISPLACEMENT, KM.Array3((opening * crack.normals[i] + sliding * crack.tangents[i]).tolist()))
                if i > 0:
                    element_id += 1
                    self.output.CreateNewElement("Element3D2N", element_id, [node_id - 1, node_id], properties)
