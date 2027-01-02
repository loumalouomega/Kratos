import math

import KratosMultiphysics as KM
from KratosMultiphysics.StructuralMechanicsApplication.superelement import CreateRotation, ReducedPart


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return SuperelementProcess(model, settings["Parameters"])


class SuperelementProcess(KM.Process):
    """Adds one or several copies of a reduced part of a structure to a model part, before the solver is initialised

    "file_name" is written by ReducedPart.Save, see the module superelement. Each copy is rotated "rotation_angle" degrees around the line of "rotation_axis" through the origin, and then translated. The interface nodes must be in the model part,
    in the same positions, unless "create_nodes" is true. The results of each copy are given by the list "superelements", for example superelements[0].GetDisplacements().
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(KM.Parameters("""{
            "help"            : "Adds copies of a reduced part of a structure.",
            "model_part_name" : "",
            "file_name"       : "",
            "copies"          : [{}],
            "tolerance"       : 1.0e-6,
            "create_nodes"    : false
        }"""))
        model_part = model[settings["model_part_name"].GetString()]
        if model_part.ProcessInfo[KM.IS_RESTARTED]: raise Exception("The superelements are in the restart file, so this process must not be used in a restarted analysis.")
        self.part, self.superelements = ReducedPart.Load(settings["file_name"].GetString()), []
        for copy in settings["copies"].values():
            copy.ValidateAndAssignDefaults(KM.Parameters("""{"translation" : [0.0, 0.0, 0.0], "rotation_axis" : [0.0, 0.0, 1.0], "rotation_angle" : 0.0}"""))
            rotation = CreateRotation(copy["rotation_axis"].GetVector(), math.radians(copy["rotation_angle"].GetDouble()))
            self.superelements.append(self.part.AddToModelPart(model_part, rotation, list(copy["translation"].GetVector()), settings["tolerance"].GetDouble(), settings["create_nodes"].GetBool()))
