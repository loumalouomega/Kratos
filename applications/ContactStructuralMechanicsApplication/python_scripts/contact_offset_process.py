import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA

def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return ContactOffsetProcess(model, settings["Parameters"])

class ContactOffsetProcess(KM.Process):
    """ Distance between the nodes and the surface of contact, for all the contact formulations

    The offset is "offset", a number or a function of x, y, z and t with the initial coordinates, plus "thickness_factor" multiplied by the THICKNESS of the elements of each node. For the outer face of a shell the factor is 0.5.
    It is measured along the normal of the surface of contact, so it is positive when the surface is outside of the mesh. A function gives a geometry that is not in the mesh, like a small defect or a rounded tool.

    The list of processes must have this one before the contact process, because the search of the contact uses it. The forces of the contact act in the nodes: the moment of the friction in the outer face of a shell is not
    considered.
    """

    def __init__(self, model, settings):
        super().__init__()
        if settings.Has("offset") and settings["offset"].IsNumber(): settings["offset"].SetString(repr(settings["offset"].GetDouble()))
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model_part = model[settings["model_part_name"].GetString()]
        self.thickness_factor = settings["thickness_factor"].GetDouble()
        self.function = KM.GenericFunctionUtility(settings["offset"].GetString())
        self.thickness = {}

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"             : "Distance between the nodes and the surface of contact, along the normal.",
            "model_part_name"  : "please_specify_model_part_name",
            "offset"           : "0.0",
            "thickness_factor" : 0.0
        }""")

    def ExecuteInitialize(self):
        if self.thickness_factor != 0.0:
            ids = {node.Id for node in self.model_part.Nodes}
            for element in self.model_part.GetRootModelPart().Elements:
                if not element.Properties.Has(KM.THICKNESS): continue
                for node in element.GetNodes():
                    if node.Id in ids: self.thickness[node.Id] = max(self.thickness.get(node.Id, 0.0), element.Properties[KM.THICKNESS])
            if len(self.thickness) < len(ids): raise Exception("The elements of some nodes of {} do not have THICKNESS.".format(self.model_part.FullName()))
        self._Assign()

    def ExecuteInitializeSolutionStep(self):
        if self.function.DependsOnSpace() or "t" in self.function.FunctionBody(): self._Assign()

    def _Assign(self):
        time = self.model_part.ProcessInfo[KM.TIME]
        for node in self.model_part.Nodes:
            node.SetValue(CSMA.CONTACT_OFFSET, self.function.CallFunction(node.X0, node.Y0, node.Z0, time, node.X0, node.Y0, node.Z0) + self.thickness_factor * self.thickness.get(node.Id, 0.0))
