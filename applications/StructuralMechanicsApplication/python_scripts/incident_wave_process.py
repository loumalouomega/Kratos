import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.seismic.free_field import CreateFreeFieldMotion


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return IncidentWaveProcess(model, settings["Parameters"])


class IncidentWaveProcess(KM.Process):
    """Seismic waves that come into the model through its boundaries or through a layer of elements. See CreateFreeFieldMotion (seismic/free_field.py) for "motion", the motion of the ground without the structure.

    "method" is one of these:

    - "absorbing_boundary": the model part has absorbing conditions (absorbing_boundary_process, which must be before this one in the list). Use all of them, the base and the sides. The displacement is the total one.
    - "domain_reduction": the model part is a layer of elastic elements that surrounds the elements of "interior_model_part_name". The displacement is the total one inside, and out of the layer only the one of the waves that
      come from the inside. So the absorbing boundary is out of the layer, without motion.

    "time_step" and "end_time" are only necessary for the motion of a soil column. With the explicit solver use "lumped_mass" : true.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings, self.model = settings, model
        self.model_part = model[settings["model_part_name"].GetString()]
        self.method = settings["method"].GetString()
        if self.method not in ("absorbing_boundary", "domain_reduction"): raise Exception("\"method\" must be \"absorbing_boundary\" or \"domain_reduction\", and not \"{}\".".format(self.method))
        self.motion = None
        self.reduction = None

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                     : "Seismic waves that come into the model.",
            "model_part_name"          : "",
            "method"                   : "absorbing_boundary",
            "interior_model_part_name" : "",
            "lumped_mass"              : false,
            "time_step"                : 0.0,
            "end_time"                 : 0.0,
            "motion"                   : {}
        }""")

    def SetMotion(self, motion):
        """For the FreeFieldMotion created in Python"""
        self.motion = motion

    def ExecuteBeforeSolutionLoop(self):
        if self.motion is None:
            self.motion = CreateFreeFieldMotion(self.model, self.settings["motion"], self.settings["time_step"].GetDouble(), self.settings["end_time"].GetDouble())
        if self.method == "domain_reduction":
            root, name = self.model_part.GetRootModelPart(), self.model_part.Name + "_domain_reduction_loads"
            computing = root.GetSubModelPart(name) if root.HasSubModelPart(name) else root.CreateSubModelPart(name)
            KM.VariableUtils().SetFlag(KM.TO_ERASE, True, computing.Conditions) # The ones of a restart
            computing.RemoveConditionsFromAllLevels(KM.TO_ERASE)
            self.reduction = SMA.DomainReductionUtility(self.model_part, self.model[self.settings["interior_model_part_name"].GetString()], computing, self.settings["lumped_mass"].GetBool())

    def ExecuteInitializeSolutionStep(self):
        time = self.model_part.ProcessInfo[KM.TIME]
        if self.reduction is not None: self.reduction.Apply(self.motion, time)
        else: SMA.AbsorbingBoundaryUtility.SetFreeField(self.model_part, self.motion, time)
