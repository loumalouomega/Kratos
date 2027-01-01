import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.load_combination_envelope import LoadCombinationEnvelope
from KratosMultiphysics.StructuralMechanicsApplication.reinforcement_verification_process import ReinforcementVerificationProcess


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return ConcreteBeamVerificationProcess(model, settings["Parameters"])


class ConcreteBeamVerificationProcess(ReinforcementVerificationProcess):
    """Margin of the beams and columns of reinforced concrete of a model part under axial force and biaxial bending.

    The section is the same for all the elements of the model part, and "verification_settings" has its settings (see ConcreteSectionInteraction) and "limit_state". The rest of the settings are the ones of
    ReinforcementVerificationProcess. Shear and torsion are not checked.

    The results are REINFORCEMENT_MARGIN, REINFORCEMENT_COMBINATION, REINFORCEMENT_STATUS (1 if the permanent load is outside in some point, which then has no margin) and REINFORCEMENT_ANGLE, in this case the
    one from the local axis y to the compressed side of the section. The forces are the ones in the integration points, which are not at the ends of the elements.
    """

    def _CreateUtility(self):
        settings = self.settings["verification_settings"].Clone()
        limit_state = "ultimate"
        if settings.Has("limit_state"):
            limit_state = settings["limit_state"].GetString()
            settings.RemoveValue("limit_state")
        return _BeamVerification(self.model_part, SMA.ConcreteSectionInteraction(settings, limit_state))


class _BeamVerification:
    """With the functions of ReinforcementVerificationUtility that the process uses."""

    def __init__(self, model_part, section):
        self.model_part = model_part
        self.section = section
        names = {KM.CompareElementsAndConditionsUtility.GetRegisteredName(element) for element in model_part.Elements}
        if len(names) > 1:
            raise Exception("The model part \"{}\" has more than one type of beam: {}.".format(model_part.FullName(), sorted(names)))
        name = names.pop() if names else ""
        # Variables, components and signs of N, My and Mz
        self.is_vector = name.startswith("Cr")
        if "Beam" not in name:
            raise Exception("The elements \"{}\" are not beams.".format(name))
        if self.is_vector:
            self.components = [(KM.FORCE, 0, 1.0), None, (KM.MOMENT, 2, -1.0)] if "2D" in name else [(KM.FORCE, 0, 1.0), (KM.MOMENT, 1, 1.0), (KM.MOMENT, 2, 1.0)]
        elif "Element2D" in name:
            self.components = [(SMA.AXIAL_FORCE, 0, 1.0), None, (SMA.BENDING_MOMENT, 0, 1.0)]
        else:
            # This element has the opposite sign of the moment around y
            sign = -1.0 if name.startswith("LinearTimoshenkoBeamElement") else 1.0
            self.components = [(SMA.AXIAL_FORCE, 0, 1.0), (SMA.BENDING_MOMENT_Y, 0, sign), (SMA.BENDING_MOMENT_Z, 0, 1.0)]
        layout = SMA.ElementResultsUtilities.GetResultsLayout(model_part, self.components[0][0])
        positions = {element.Id: i for i, element in enumerate(model_part.Elements)}
        owners = [positions[row[0]] for row in layout]
        if self.is_vector:
            owners = owners[::3]
        self.envelope = LoadCombinationEnvelope(owners, model_part.NumberOfElements())
        self.owners = np.array(owners, dtype=int)
        self.Clear()

    def Clear(self):
        self.envelope.cases = []
        self.permanent = np.zeros((len(self.owners), 3))
        n = self.model_part.NumberOfElements()
        self.margins, self.combinations, self.angles, self.status = np.zeros(n), np.full(n, -1), np.zeros(n), np.zeros(n, dtype=int)
        self.number_of_combinations = 0

    def _GetCurrentForces(self):
        result = np.zeros((len(self.owners), 3))
        for i, component in enumerate(self.components):
            if component:
                values = np.array(SMA.ElementResultsUtilities.GetResults(self.model_part, component[0]))
                result[:, i] = component[2] * (values.reshape(-1, 3)[:, component[1]] if self.is_vector else values)
        return result

    def SetCurrentPermanentForces(self):
        self.permanent = self._GetCurrentForces()

    def SetPermanentForces(self, factors):
        self.permanent = self.envelope.Combine(list(factors))

    def StoreUnitCase(self):
        self.envelope.AddCase(self._GetCurrentForces())

    def AddCurrentForces(self):
        envelope = LoadCombinationEnvelope(self.owners, len(self.margins))
        envelope.AddCase(self._GetCurrentForces())
        self._Add(envelope, [[1.0]])

    def AddCombinations(self, factors):
        self._Add(self.envelope, np.array(factors, ndmin=2))

    def _Add(self, envelope, factors):
        angles = []

        def calculate(forces):
            result = np.array(self.section.CalculateUtilisations(KM.Matrix(self.permanent), KM.Matrix(forces)))
            self.status[self.owners[result[:, 1] == 0.0]] = 1
            angles.append(result[:, 2])
            return np.where(result[:, 1] == 0.0, np.nan, result[:, 0])

        values, combinations, points = envelope.Calculate(factors, calculate)
        for i in np.flatnonzero(combinations >= 0):
            if self.combinations[i] < 0 or 1.0 - values[i] < self.margins[i]:
                self.margins[i] = 1.0 - values[i]
                self.angles[i] = angles[combinations[i]][points[i]]
                self.combinations[i] = self.number_of_combinations + combinations[i]
        self.number_of_combinations += len(factors)

    def WriteResults(self):
        for i, element in enumerate(self.model_part.Elements):
            element.SetValue(SMA.REINFORCEMENT_MARGIN, float(self.margins[i]))
            element.SetValue(SMA.REINFORCEMENT_COMBINATION, int(self.combinations[i]))
            element.SetValue(SMA.REINFORCEMENT_ANGLE, float(self.angles[i]))
            element.SetValue(SMA.REINFORCEMENT_STATUS, int(self.status[i]))
