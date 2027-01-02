import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.StructuralMechanicsApplication.seismic.accelerogram import Accelerogram
from KratosMultiphysics.StructuralMechanicsApplication.seismic.floor_spectra import Broaden, CalculateFloorSpectra, CreateModeAccelerance, Equipment, Smooth
from KratosMultiphysics.StructuralMechanicsApplication.seismic.response_spectrum_tools import GetFrequencies


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return FloorSpectrumProcess(model, settings["Parameters"])


class FloorSpectrumProcess(KM.Process):
    """Saves the acceleration of a node in a dynamic analysis with a constant step, and at the end writes its spectra.

    With "formulation" : "relative", as in SeismicBaseMotionProcess, the acceleration of the ground is added: it is "gravity_acceleration" - VOLUME_ACCELERATION in the node.

    "equipment" is a list of {"mass", "frequency", "damping"}. Their masses must be in the model, fixed to the floor. "floor_mode" has the modal mass of the floor, equipment included and with the value 1 of the mode in the
    floor, its frequency and its damping. With more modes, set "accelerance" in Python, with CreateModalAccelerance.

    The file has the frequencies and one column for each damping.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings = settings
        self.model_part = model[settings["model_part_name"].GetString()]
        self.formulation, self.direction = settings["formulation"].GetString(), settings["direction"].GetString()
        if self.formulation not in ("relative", "absolute"): raise Exception('"formulation" is "relative" or "absolute", not "{}".'.format(self.formulation))
        if self.direction not in ("X", "Y", "Z"): raise Exception('"direction" is "X", "Y" or "Z", not "{}".'.format(self.direction))
        self.equipment, self.accelerance = None, None
        items = list(settings["equipment"].values())
        if items:
            for item in items: item.ValidateAndAssignDefaults(KM.Parameters("""{"mass" : 0.0, "frequency" : 0.0, "damping" : 0.05}"""))
            self.equipment = Equipment(*[[item[name].GetDouble() for item in items] for name in ("mass", "frequency", "damping")])
            mode = settings["floor_mode"]
            mode.ValidateAndAssignDefaults(self.GetDefaultParameters()["floor_mode"])
            if mode["mass"].GetDouble() > 0.0: self.accelerance = CreateModeAccelerance(*[mode[name].GetDouble() for name in ("mass", "frequency", "damping")])
        self.times, self.accelerations = [], []

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                 : "Spectra of the acceleration of a floor.",
            "model_part_name"      : "",
            "node_id"              : 1,
            "direction"            : "X",
            "formulation"          : "relative",
            "gravity_acceleration" : 0.0,
            "dampings"             : [0.02, 0.05],
            "frequency_range"      : [0.2, 50.0],
            "broadening_ratio"     : 0.0,
            "smoothing_tolerance"  : 0.0,
            "equipment"            : [],
            "floor_mode"           : {
                "mass"      : 0.0,
                "frequency" : 1.0,
                "damping"   : 0.05
            },
            "output_file_name"     : ""
        }""")

    def ExecuteFinalizeSolutionStep(self):
        node = self.model_part.GetNode(self.settings["node_id"].GetInt())
        value = node.GetSolutionStepValue(KM.KratosGlobals.GetVariable("ACCELERATION_" + self.direction))
        if self.formulation == "relative":
            value += self.settings["gravity_acceleration"].GetDouble() - node.GetSolutionStepValue(KM.KratosGlobals.GetVariable("VOLUME_ACCELERATION_" + self.direction))
        self.times.append(self.model_part.ProcessInfo[KM.TIME])
        self.accelerations.append(value)

    def GetRecord(self):
        """Absolute acceleration of the floor, with the interaction if there is equipment. The first value is in the first step"""
        if len(self.times) < 2: raise Exception("The spectrum of a floor needs more than one step.")
        steps = np.diff(self.times)
        if np.ptp(steps) > 1.0e-6 * steps.mean(): raise Exception("The spectrum of a floor needs a constant time step.")
        record = Accelerogram(float(steps.mean()), self.accelerations)
        if self.equipment is None: return record
        if self.accelerance is None: raise Exception('The equipment needs the "floor_mode", or an "accelerance" given in Python.')
        return self.equipment.Correct(record, self.accelerance)

    def GetSpectra(self):
        dampings = list(self.settings["dampings"].GetVector())
        # The distance between the frequencies is lower than the half of the width of the peaks, which is two times the damping
        frequencies = GetFrequencies(*self.settings["frequency_range"].GetVector(), number_per_decade=max(40, int(2.5 / max(min(dampings), 0.005))))
        spectra = CalculateFloorSpectra([self.GetRecord()], dampings, frequencies)
        if self.settings["broadening_ratio"].GetDouble() > 0.0: spectra = [Broaden(spectrum, self.settings["broadening_ratio"].GetDouble()) for spectrum in spectra]
        if self.settings["smoothing_tolerance"].GetDouble() > 0.0: spectra = [Smooth(spectrum, self.settings["smoothing_tolerance"].GetDouble()) for spectrum in spectra]
        return spectra

    def ExecuteFinalize(self):
        file_name = self.settings["output_file_name"].GetString()
        if file_name == "": return
        spectra = self.GetSpectra()
        frequencies = np.unique(np.concatenate([spectrum.frequencies for spectrum in spectra]))
        with open(file_name, "w") as file:
            file.write("# frequency_Hz " + " ".join("damping_{:g}".format(spectrum.damping) for spectrum in spectra) + "\n")
            for row in np.column_stack([frequencies] + [spectrum(frequencies) for spectrum in spectra]): file.write(" ".join("{:.8e}".format(value) for value in row) + "\n")
