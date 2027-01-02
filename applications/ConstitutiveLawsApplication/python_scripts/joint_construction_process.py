# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication

def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return JointConstructionProcess(model, settings["Parameters"])

class JointConstructionProcess(KM.Process):
    """Grouting and sawing of joints with FrictionalJoint2DLaw or FrictionalJoint3DLaw

    Each event takes place in all the points of the model part at the start of the first step that reaches its time:
    - "grouting": the points that are open and without bond are filled. They touch at their present opening, with a new bond.
    - "sawing": the joint loses its bond and the thickness "width".

    The properties of the model part must not be shared with joints without the events.
    """

    def __init__(self, model, settings):
        super().__init__()
        default_settings = KM.Parameters("""{
            "help"            : "Grouting and sawing of joints with the FrictionalJoint laws",
            "model_part_name" : "please_specify_model_part_name",
            "events"          : []
        }""")
        settings.ValidateAndAssignDefaults(default_settings)
        self.model_part = model[settings["model_part_name"].GetString()]
        self.events = []
        for event in settings["events"].values():
            event.ValidateAndAssignDefaults(KM.Parameters("""{"type" : "grouting", "time" : 0.0, "width" : 0.0}"""))
            kind, time, width = event["type"].GetString(), event["time"].GetDouble(), event["width"].GetDouble()
            if kind not in ("grouting", "sawing"):
                raise Exception(f'JointConstructionProcess: the type of the event is "{kind}", and the options are "grouting" and "sawing"')
            if time <= 0.0:
                raise Exception("JointConstructionProcess: the time of the events must be positive")
            if width < 0.0 or (kind == "grouting" and width != 0.0):
                raise Exception("JointConstructionProcess: the width must be positive, and it is only for the sawing")
            self.events.append((time, kind, width))
        self.events.sort()
        self.variables = {name : KM.KratosGlobals.GetVariable("JOINT_" + name) for name in ("GROUTING_TIME", "SAWING_TIME", "SAWING_WIDTH")}

    def ExecuteInitializeSolutionStep(self):
        process_info = self.model_part.ProcessInfo
        time = process_info[KM.TIME] * (1.0 + 1.0e-12)
        previous_time = process_info.GetPreviousTimeStepInfo()[KM.TIME] * (1.0 + 1.0e-12) if process_info[KM.STEP] > 1 else 0.0
        for kind in ("grouting", "sawing"):
            if sum(previous_time < event[0] <= time and event[1] == kind for event in self.events) > 1:
                raise Exception(f"JointConstructionProcess: there are several events of {kind} in one step")
        # The laws remember the time of their last event, so the last ones are also right after a restart
        for event_time, kind, width in self.events:
            if event_time > time: break
            for properties in {element.Properties.Id : element.Properties for element in self.model_part.Elements}.values():
                if kind == "grouting":
                    properties.SetValue(self.variables["GROUTING_TIME"], event_time)
                else:
                    properties.SetValue(self.variables["SAWING_TIME"], event_time)
                    properties.SetValue(self.variables["SAWING_WIDTH"], width)
