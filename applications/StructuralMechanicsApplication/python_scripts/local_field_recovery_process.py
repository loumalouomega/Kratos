import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.periodic_cell_homogenization import PeriodicCellHomogenization


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters): raise Exception("expected input shall be a Parameters object, encapsulating a json string")
    return LocalFieldRecoveryProcess(model, settings["Parameters"])


class LocalFieldRecoveryProcess(KM.Process):
    """Fields of a periodic cell in a point of a model with its equivalent properties

    The cell gets the stresses of the coarse model in the point (the forces and moments in the shells), and its temperature. The results are DISPLACEMENT in the nodes of the cell, without the motion of its centre, and
    CAUCHY_STRESS_VECTOR in its elements (non historical). They are not valid in a distance of about one cell from the edges, the supports and the forces in points.

    "cell_directions" are the directions X and Y of the cell in the coarse model. The cells of solids without "cell_input_filename" must be already in the model.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(KM.Parameters("""{
            "help"                    : "This process recovers the local fields of a periodic cell in a point of a homogenised model",
            "model_part_name"         : "PLEASE_SPECIFY_MODEL_PART_NAME",
            "cell_model_part_name"    : "PLEASE_SPECIFY_CELL_MODEL_PART_NAME",
            "cell_input_filename"     : "",
            "cell_materials_filename" : "",
            "cell_settings"           : {},
            "point"                   : [0.0, 0.0, 0.0],
            "cell_directions"         : [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            "pressure"                : 0.0,
            "interval"                : [0.0, "End"]
        }"""))
        self.model = model
        self.settings = settings
        self.interval = KM.IntervalUtility(settings)
        self.point = np.array([settings["point"][i].GetDouble() for i in range(3)])
        first, second = (np.array([settings["cell_directions"][i][j].GetDouble() for j in range(3)]) for i in range(2))
        if abs(first @ second) > 1.0e-6 * np.linalg.norm(first) * np.linalg.norm(second): raise Exception("The \"cell_directions\" must be orthogonal")
        first, second = first / np.linalg.norm(first), second / np.linalg.norm(second)
        self.axes = np.array([first, second, np.cross(first, second)])
        self.stress = None

        name = settings["cell_model_part_name"].GetString()
        file_name = settings["cell_input_filename"].GetString()
        if file_name:
            cell = model.CreateModelPart(name)
            for variable in (KM.DISPLACEMENT, KM.TEMPERATURE): cell.AddNodalSolutionStepVariable(variable)
            cell.ProcessInfo[KM.DOMAIN_SIZE] = 3
            KM.ModelPartIO(file_name).ReadModelPart(cell)
            KM.ReadMaterialsUtility(KM.Parameters("""{"Parameters" : {"materials_filename" : "%s"}}""" % settings["cell_materials_filename"].GetString()), model)

    def ExecuteInitialize(self):
        self.homogenization = PeriodicCellHomogenization(self.model[self.settings["cell_model_part_name"].GetString()], self.settings["cell_settings"])
        self.homogenization.Run()

    def ExecuteBeforeSolutionLoop(self):
        # Element with the point, or the closest one
        coarse = self.model[self.settings["model_part_name"].GetString()]
        identifier = KM.BruteForcePointLocator(coarse).FindElement(KM.Point(*self.point), KM.Vector(), KM.Configuration.Initial, 1.0e-6)
        if identifier > 0: self.element = coarse.Elements[identifier]
        else: self.element = min(coarse.Elements, key=lambda element: np.linalg.norm(np.array(list(element.GetGeometry().Center())) - self.point))

    def _GetValue(self, variable):
        """Value in the point with a linear function of the ones of the integration points of the element"""
        process_info = self.model[self.settings["model_part_name"].GetString()].ProcessInfo
        values = np.array([np.array(value) for value in self.element.CalculateOnIntegrationPoints(variable, process_info)])
        points = np.array(self.element.GetIntegrationPoints())
        matrix = np.hstack([np.ones((len(points), 1)), points - self.point])
        return np.tensordot(np.linalg.pinv(matrix)[0], values, axes=1)

    def _GetCoarseStress(self):
        rotate = lambda tensor: self.axes @ tensor @ self.axes.T
        if self.homogenization.is_plate:
            force, moment = rotate(self._GetValue(SMA.SHELL_FORCE_GLOBAL)), rotate(self._GetValue(SMA.SHELL_MOMENT_GLOBAL))
            return [force[0, 0], force[1, 1], force[0, 1], moment[0, 0], moment[1, 1], moment[0, 1], force[1, 2], force[0, 2]]
        stress = self._GetValue(KM.CAUCHY_STRESS_VECTOR)
        if len(stress) == 3:
            tensor = rotate(np.array([[stress[0], stress[2], 0.0], [stress[2], stress[1], 0.0], [0.0, 0.0, 0.0]]))
            return [tensor[0, 0], tensor[1, 1], tensor[0, 1]]
        tensor = rotate(np.array([[stress[0], stress[3], stress[5]], [stress[3], stress[1], stress[4]], [stress[5], stress[4], stress[2]]]))
        return [tensor[0, 0], tensor[1, 1], tensor[2, 2], tensor[0, 1], tensor[1, 2], tensor[0, 2]]

    def ExecuteFinalizeSolutionStep(self):
        coarse = self.model[self.settings["model_part_name"].GetString()]
        if not self.interval.IsInInterval(coarse.ProcessInfo[KM.TIME]): return
        temperature = None
        if coarse.HasNodalSolutionStepVariable(KM.TEMPERATURE): temperature = sum(node.GetSolutionStepValue(KM.TEMPERATURE) for node in self.element.GetNodes()) / len(self.element.GetNodes())
        self.stress = self._GetCoarseStress()
        self.local_stresses = self.homogenization.Recover(self.stress, temperature, self.settings["pressure"].GetDouble())
