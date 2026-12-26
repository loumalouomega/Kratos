# Importing the Kratos Library
import KratosMultiphysics
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication


def Factory(settings, Model):
    if not isinstance(settings, KratosMultiphysics.Parameters):
        raise Exception("expected input shall be a Parameters object, encapsulating a json string")
    return ExtrudeBeamSectionProcess(Model, settings["Parameters"])


class ExtrudeBeamSectionProcess(KratosMultiphysics.Process):
    """Python wrapper around C++ ExtrudeBeamSectionProcess for ProjectParameters.json integration."""

    def __init__(self, Model, settings):
        KratosMultiphysics.Process.__init__(self)
        self.process = StructuralMechanicsApplication.ExtrudeBeamSectionProcess(Model, settings)

    def ExecuteInitialize(self):
        self.process.ExecuteInitialize()

    def ExecuteBeforeSolutionLoop(self):
        self.process.ExecuteBeforeSolutionLoop()

    def ExecuteFinalizeSolutionStep(self):
        self.process.ExecuteFinalizeSolutionStep()

    def ExecuteBeforeOutputStep(self):
        self.process.ExecuteBeforeOutputStep()

    def Execute(self):
        self.process.Execute()
