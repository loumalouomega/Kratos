import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.python_linear_solver_factory import ConstructSolver
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis
from KratosMultiphysics.StructuralMechanicsApplication.seismic.response_spectrum_analysis import ResponseSpectrumAnalysis


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return ResponseSpectrumProcess(model, settings["Parameters"])


class ResponseSpectrumProcess(KM.Process):
    """Response spectrum analysis after an eigenvalue analysis, see seismic/response_spectrum_analysis.py for the settings of "analysis_settings".

    "results" has names of nodal results (DISPLACEMENT, ROTATION, ACCELERATION, REACTION and REACTION_MOMENT) or variables of the elements. Each one has a table in "output_folder", if it is not
    empty, with the largest absolute value, the minimum and the maximum, and the parts of the inertia and of the motion of the supports. The nodal ones are also saved in the nodes, as not
    historical values. "results" of the class has the objects.

    With "reinforcement_design_settings" the steel of the concrete shells of "results_model_part_name" is calculated with ReinforcementDesignUtility, for the earthquake together with the static forces
    of "permanent_acceleration", e.g. the gravity multiplied by the factor of the combination.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings, self.model = settings, model
        self.model_part = model[settings["model_part_name"].GetString()]
        self.analysis = None
        self.results = {}

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                     : "Largest responses under an earthquake given by its response spectra.",
            "model_part_name"          : "",
            "analysis_settings"        : {},
            "results"                  : ["DISPLACEMENT", "REACTION"],
            "results_model_part_name"  : "",
            "output_folder"            : "",
            "reinforcement_design_settings" : {},
            "permanent_acceleration"   : [0.0, 0.0, 0.0],
            "linear_solver_settings"   : {}
        }""")

    def ExecuteFinalizeSolutionStep(self):
        solver = ConstructSolver(self.settings["linear_solver_settings"]) if self.settings["linear_solver_settings"].Has("solver_type") else None
        self.analysis = ResponseSpectrumAnalysis(ModalBasis(self.model_part, solver), self.settings["analysis_settings"].Clone(), self.model)
        name = self.settings["results_model_part_name"].GetString()
        results_model_part = self.model[name] if name else None
        for name in self.settings["results"].GetStringArray():
            result = self.analysis.Calculate(name, results_model_part)
            self.results[name] = result
            if isinstance(result.layout[0][1], str):
                for node in self.model_part.Nodes: node.SetValue(KM.KratosGlobals.GetVariable(name), KM.Array3([0.0, 0.0, 0.0]))
                for (node_id, component), value in zip(result.layout, result.values):
                    self.model_part.GetNode(node_id).SetValue(KM.KratosGlobals.GetVariable(component), value)
            if self.settings["output_folder"].GetString():
                self._Write(name, result)

        if self.settings["reinforcement_design_settings"].Has("section"):
            self._Design(results_model_part if results_model_part is not None else self.model_part)

    def _Design(self, model_part):
        design = SMA.ReinforcementDesignUtility(model_part, self.settings["reinforcement_design_settings"].Clone())
        basis = self.analysis.basis
        motion = sum(component * basis.GetUnitMotion(name) for name, component in zip("XYZ", self.settings["permanent_acceleration"].GetVector()))
        permanent = self.analysis.CalculateShellForces(SMA.ReinforcementDesignUtility(model_part, self.settings["reinforcement_design_settings"].Clone()), self._GetPermanentDisplacement(motion)[None])[0]
        self.analysis.AddToReinforcementDesign(design, permanent)
        design.WriteResults()

    def _GetPermanentDisplacement(self, motion):
        basis = self.analysis.basis
        return basis.SolveStatic(np.where(np.array(basis.utility.GetFixedDofs()) > 0.5, 0.0, basis.MultiplyMass(motion)))

    def _Write(self, name, result):
        KM.FilesystemExtensions.MPISafeCreateDirectories(self.settings["output_folder"].GetString())
        is_nodal = isinstance(result.layout[0][1], str)
        with open("{}/{}.dat".format(self.settings["output_folder"].GetString(), name), "w") as file:
            file.write("# {} ABSOLUTE MINIMUM MAXIMUM INERTIAL ANCHOR\n".format("NODE COMPONENT" if is_nodal else "ELEMENT POINT COMPONENT"))
            for labels, *values in zip(result.layout, result.values, result.minimum, result.maximum, result.inertial, result.anchor):
                file.write(" ".join(str(label) for label in labels) + " " + " ".join("{:.9e}".format(value) for value in values) + "\n")
