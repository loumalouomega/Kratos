import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication import random_vibration as rv
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return RandomVibrationProcess(model, settings["Parameters"])


class RandomVibrationProcess(KM.Process):
    """Stationary response to random loads, with the modes of an eigenvalue analysis, which is the analysis of this process.

    - "base_accelerations": list of {"direction" : "X", "density" : {...}}
    - "forces": list of {"model_part_name", "variable" : "DISPLACEMENT_X", "values" : [one for each node, or only one for all of them], "density" : {...}, "coherence" : {...}}
      coherence: {"type" : "none"}, independent forces, {"type" : "full"}, {"type" : "exponential", "length"} or {"type" : "davenport", "decay", "mean_speed"}
    - density: see CreateSpectralDensity in random_vibration.py, e.g. {"type" : "table", "frequencies", "values", "sides" : "one" or "two", "unit" : "Hz" or "rad/s"}

    Results, in the not historical values: DISPLACEMENT (and ROTATION) of the nodes, with the standard deviations, and in the elements of "stress_model_part_name" VON_MISES_STRESS, the largest quadratic mean of their points, and with
    "fatigue_model" also FATIGUE_DAMAGE in "duration" and FATIGUE_LIFE, in the time unit. "results" has the RandomVibration object.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model, self.settings, self.model_part, self.results = model, settings, model[settings["model_part_name"].GetString()], None

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                   : "Random vibration with the modes of the structure.",
            "model_part_name"        : "",
            "damping_ratios"         : [0.05],
            "maximum_frequency"      : 0.0,
            "base_accelerations"     : [],
            "forces"                 : [],
            "stress_model_part_name" : "",
            "duration"               : 0.0,
            "fatigue_model"          : {},
            "fatigue_method"         : "dirlik"
        }""")

    def ExecuteFinalize(self):
        settings = self.settings
        basis = ModalBasis(self.model_part)
        loads = [rv.RandomLoad.FromBaseAcceleration(basis, load["direction"].GetString(), rv.CreateSpectralDensity(load["density"])) for load in settings["base_accelerations"].values()]
        loads += [self._CreateForce(basis, load) for load in settings["forces"].values()]
        if not loads: raise Exception("There are no random loads.")
        ratios = np.array(settings["damping_ratios"].GetVector())
        maximum = settings["maximum_frequency"].GetDouble()
        frequencies = None if maximum == 0.0 else np.linspace(0.0, maximum, 1001)
        self.results = rv.RandomVibration(basis, ratios[0] if len(ratios) == 1 else ratios, loads, frequencies)
        deviations = self.results.CalculateDisplacementDeviations()
        values = {}
        for node_id, name, value in zip(basis.utility.GetDofNodeIds(), basis.utility.GetDofVariableNames(), deviations): values.setdefault((node_id, name[:-2]), [0.0, 0.0, 0.0])["XYZ".index(name[-1])] = float(value)
        for (node_id, name), value in values.items():
            variable = KM.KratosGlobals.GetVariable(name)
            if name in ("DISPLACEMENT", "ROTATION"): self.model_part.GetNode(node_id).SetValue(variable, KM.Array3(value))
        if settings["stress_model_part_name"].GetString(): self._CalculateStresses(self.model[settings["stress_model_part_name"].GetString()])

    def _CreateForce(self, basis, settings):
        settings.ValidateAndAssignDefaults(KM.Parameters("""{"model_part_name" : "", "variable" : "DISPLACEMENT_X", "values" : [1.0], "density" : {}, "coherence" : {"type" : "none"}}"""))
        nodes = list(self.model[settings["model_part_name"].GetString()].Nodes)
        values = np.broadcast_to(np.array(settings["values"].GetVector()), (len(nodes),))
        vectors = np.zeros((len(nodes), basis.modes.shape[1]))
        variable = KM.KratosGlobals.GetVariable(settings["variable"].GetString())
        for i, node in enumerate(nodes): vectors[i, basis.utility.GetDofIndex(node.Id, variable)] = values[i]
        density, coherence, kind = rv.CreateSpectralDensity(settings["density"]), settings["coherence"], settings["coherence"]["type"].GetString()
        if kind == "full": return rv.RandomLoad(vectors.sum(axis=0), density)
        functions = {"none" : lambda: None, "exponential" : lambda: rv.CreateExponentialCoherence(coherence["length"].GetDouble()), "davenport" : lambda: rv.CreateDavenportCoherence(coherence["decay"].GetDouble(), coherence["mean_speed"].GetDouble())}
        if kind not in functions: raise Exception('Unknown coherence "{}". The options are "full", "none", "exponential" and "davenport".'.format(kind))
        return rv.RandomLoad(vectors, density, functions[kind](), [[node.X0, node.Y0, node.Z0] for node in nodes])

    def _CalculateStresses(self, model_part):
        stresses, owners = self.results.CalculateElementStresses(model_part.Elements)
        moments = self.results.CalculateVonMisesMoments(stresses)
        duration, has_fatigue = self.settings["duration"].GetDouble(), len(list(self.settings["fatigue_model"].keys())) > 0
        if has_fatigue:
            if duration <= 0.0: raise Exception('The fatigue damage needs "duration".')
            curve = rv.CreateFatigueCurve(self.settings["fatigue_model"])
        for element in model_part.Elements:
            positions = np.nonzero(owners == element.Id)[0]
            if len(positions) == 0: continue
            i = positions[np.argmax(moments.standard_deviation[positions])]
            element.SetValue(SMA.VON_MISES_STRESS, float(moments.standard_deviation[i]))
            if has_fatigue:
                damage = rv.CalculateFatigueDamage(rv.SpectralMoments(moments.m0[i], moments.m1[i], moments.m2[i], moments.m4[i]), duration, curve, self.settings["fatigue_method"].GetString())
                element.SetValue(SMA.FATIGUE_DAMAGE, damage)
                element.SetValue(SMA.FATIGUE_LIFE, duration / damage if damage > 0.0 else 1.0e30)
