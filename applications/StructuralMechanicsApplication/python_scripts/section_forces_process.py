import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return SectionForcesProcess(model, settings["Parameters"])


def CreateSection(model, settings):
    """Returns the name and the utility of a section with the settings of SectionForcesProcess.GetSectionDefaultParameters()."""
    settings.ValidateAndAssignDefaults(SectionForcesProcess.GetSectionDefaultParameters())
    name = settings["name"].GetString()
    utility_settings = KM.Parameters("{}")
    for key in ("point", "normal", "second_axis", "use_deformed_position"):
        utility_settings.AddValue(key, settings[key])
    side = model[settings["side_model_part_name"].GetString()]
    nodes_name = settings["nodes_model_part_name"].GetString()
    if nodes_name:
        utility = SMA.SectionForcesUtility(side, model[nodes_name], utility_settings)
        free_nodes = utility.GetFreeNodeIds()
        if free_nodes:
            KM.Logger.PrintWarning("SectionForcesProcess", "{} nodes of the section \"{}\" have only elements of the side, and no support, so no force crosses there. The first one is {}.".format(len(free_nodes), name, free_nodes[0]))
    else:
        utility = SMA.SectionForcesUtility(side, utility_settings)
    shared = utility.GetSharedSupportNodeIds()
    if shared:
        KM.Logger.PrintWarning("SectionForcesProcess", "{} nodes of the section \"{}\" are also supports, and their reactions are in the force. The first one is {}.".format(len(shared), name, shared[0]))
    return name, utility


class SectionForcesProcess(KM.Process):
    """Force and moment that cross some sections of the structure in each step.

    A section is defined in one of two ways:
        - "side_model_part_name" with the elements of one side (only the ones in contact with the section are needed), and their conditions if they have loads, and "nodes_model_part_name" with
          the nodes of the section. It can be a support.
        - Without "nodes_model_part_name": the plane with "point" and "normal" divides "side_model_part_name" and the side is the one behind the plane.

    The results are the force that the other side makes on the chosen one and its moment with respect to "point" (by default the mean of the nodes), in the axes of the section: "normal", "second_axis"
    (only its part in the plane) and the product of both. If the normal points out of the side, a positive force is a tension.

    "history" has for each name a list of arrays with time and the six components: F_x F_y F_z M_x M_y M_z. Each section has its own table in "output_folder", if it is not empty.
    """

    COLUMNS = ("F_X", "F_Y", "F_Z", "M_X", "M_Y", "M_Z")

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model = model
        self.settings = settings
        self.sections = {}
        self.history = {}
        self.is_done = False

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"          : "Computes the forces and moments that cross sections of the structure.",
            "sections"      : [],
            "output_folder" : ""
        }""")

    @staticmethod
    def GetSectionDefaultParameters():
        return KM.Parameters("""{
            "name"                  : "section",
            "side_model_part_name"  : "",
            "nodes_model_part_name" : "",
            "point"                 : [],
            "normal"                : [1.0, 0.0, 0.0],
            "second_axis"           : [0.0, 1.0, 0.0],
            "use_deformed_position" : false
        }""")

    def ExecuteBeforeSolutionLoop(self):
        self.sections = {}
        for section_settings in self.settings["sections"].values():
            name, utility = CreateSection(self.model, section_settings)
            if name in self.sections:
                raise Exception("There are two sections with the name \"{}\".".format(name))
            self.sections[name] = utility
        self.history = {name: [] for name in self.sections}
        self.process_info = None
        if self.sections:
            self.process_info = self.model[self.settings["sections"][0]["side_model_part_name"].GetString()].ProcessInfo

    def ExecuteBeforeFinalizeSolutionStep(self):
        self._Calculate()
        self.is_done = True

    def ExecuteFinalizeSolutionStep(self):
        if not self.is_done: # The analysis does not have the previous method
            self._Calculate()
        self.is_done = False

    def _Calculate(self):
        for name, utility in self.sections.items():
            self.history[name].append(np.array([self.process_info[KM.TIME]] + list(utility.Calculate())))

    def ExecuteFinalize(self):
        folder = self.settings["output_folder"].GetString()
        if not folder or KM.ParallelEnvironment.GetDefaultDataCommunicator().Rank() != 0:
            return
        KM.FilesystemExtensions.MPISafeCreateDirectories(folder)
        for name, values in self.history.items():
            np.savetxt("{}/{}.txt".format(folder, name), np.array(values).reshape(-1, 7), header="time " + " ".join(self.COLUMNS))
