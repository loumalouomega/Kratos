import KratosMultiphysics
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA


def Factory(settings, model):
    if not isinstance(settings, KratosMultiphysics.Parameters):
        raise TypeError("Expected input shall be a Parameters object, encapsulating a json string.")
    return BeamContactProcess(model, settings["Parameters"])


class BeamContactProcess(KratosMultiphysics.Process):
    """Python process wrapper around C++ BeamContactSearchProcess for ProjectParameters integration."""

    @staticmethod
    def GetDefaultParameters():
        return KratosMultiphysics.Parameters("""{
            "model_part_name": "Structure",
            "beam_model_part_names": [],
            "solid_surface_model_part_names": [],
            "beam_to_beam": {
                "active": true,
                "formulation": "abc",
                "penalty_line": 0.0,
                "penalty_point": 0.0,
                "alpha_1_deg": 10.0,
                "alpha_2_deg": 20.0,
                "gauss_points_per_segment": 5,
                "integration_subsegments": 1,
                "endpoint_contact": true,
                "self_contact": true,
                "self_contact_exclusion_length_factor": 4.0,
                "two_half_pass": false
            },
            "beam_to_surface": {
                "active": false,
                "formulation": "gpts_closest_point",
                "penalty": 0.0,
                "gauss_points_per_segment": 5
            },
            "regularization_gap_factor": 0.1,
            "search_margin_factor": 1.0,
            "search_frequency": "step",
            "max_penetration_ratio": 0.1,
            "max_increment_ratio": 0.5,
            "echo_level": 0
        }""")

    def __init__(self, model, settings):
        super().__init__()
        self.model = model
        self.settings = settings
        self.settings.RecursivelyValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model_part = self.model[self.settings["model_part_name"].GetString()]
        self.search_process = CSMA.BeamContactSearchProcess(self.model_part, self.settings)

    def ExecuteInitialize(self):
        self.search_process.ExecuteInitialize()

    def ExecuteBeforeSolutionLoop(self):
        self.search_process.ExecuteBeforeSolutionLoop()

    def ExecuteInitializeSolutionStep(self):
        self.search_process.ExecuteInitializeSolutionStep()

    def ExecuteFinalizeSolutionStep(self):
        self.search_process.ExecuteFinalizeSolutionStep()

    def Execute(self):
        self.search_process.Execute()

    def Check(self):
        return self.search_process.Check()

    def GetLastNumberOfBeamPairs(self):
        return self.search_process.GetLastNumberOfBeamPairs()

    def GetLastNumberOfSurfacePairs(self):
        return self.search_process.GetLastNumberOfSurfacePairs()

    def CalculateTotalContactPotential(self):
        return self.search_process.CalculateTotalContactPotential()
