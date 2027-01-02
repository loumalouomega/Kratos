import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return ComputeEnergyReleaseRateProcess(model, settings["Parameters"])


class ComputeEnergyReleaseRateProcess(KM.Process):
    """Energy release rate, stress intensity factors and T-stress of a crack in each step.

    The theory and the settings of the crack are in CrackFrontUtility. The others are:
        - "compute_modes": stress intensity factors and T-stress. If not, they are zero.
        - "extrapolation_distance": if it is positive, the intensity factors are also computed with the displacements of the lips up to that distance, as a second estimate.
        - "quarter_points": moves the nodes in the middle of the edges that start in the front to a quarter of their length, before the analysis. Only with quadratic elements.
        - "initial_state_time": the state at the end of the first step that reaches this time is the initial one of the crack, as the residual stress of a weld, which must be in equilibrium. Open the crack
          after it, for example with crack_release_process. Before this time there are no results. If it is negative there is no initial state.
        - "output_file": a line for each step, ring and node of the front.

    "history" has for each step the time and an array [ring, node, column] with "columns". In plane strain and in 3D, G_IRWIN is the energy release rate given by the intensity factors: if it is not
    near G, the rings are not valid (too few elements, or other lip, edge or material inside) or the model is not elastic.
    """

    columns = ("ABSCISSA", "G", "K_I", "K_II", "K_III", "T_STRESS", "G_IRWIN")

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings = settings
        self.model = model
        self.model_part = model[settings["model_part_name"].GetString()]
        self.utility = None
        self.file = None
        self.history = []
        self.extrapolation = []
        self.is_closed = False
        self.is_not_proportional = False

    @staticmethod
    def GetDefaultParameters():
        defaults = KM.Parameters("""{
            "help"                   : "Computes the energy release rate and the stress intensity factors of a crack.",
            "model_part_name"        : "",
            "compute_modes"          : true,
            "extrapolation_distance" : 0.0,
            "quarter_points"         : false,
            "initial_state_time"     : -1.0,
            "output_file"            : ""
        }""")
        defaults.AddMissingParameters(SMA.CrackFrontUtility.GetDefaultParameters())
        return defaults

    def ExecuteInitialize(self):
        if self.settings["quarter_points"].GetBool():
            front = self.model[self.settings["crack_front_part"].GetString()]
            if SMA.CrackFrontUtility.MoveMidNodesToQuarterPoints(self.model_part, front) == 0:
                KM.Logger.PrintWarning("ComputeEnergyReleaseRateProcess", "There are no nodes to move to the quarter points.")

    def ExecuteBeforeSolutionLoop(self):
        utility_settings = KM.Parameters("{}")
        for key in SMA.CrackFrontUtility.GetDefaultParameters().keys():
            utility_settings.AddValue(key, self.settings[key])
        self.utility = SMA.CrackFrontUtility(self.model_part, utility_settings)
        properties = next(iter(self.model_part.Elements)).Properties
        young, poisson = (properties[variable] if properties.Has(variable) else 0.0 for variable in (KM.YOUNG_MODULUS, KM.POISSON_RATIO))
        self.shear_modulus = young / (2.0 * (1.0 + poisson))
        self.plane_modulus = young if self.utility.IsPlaneStress() else young / (1.0 - poisson**2)
        file_name = self.settings["output_file"].GetString()
        if file_name:
            self.file = open(file_name, "w")
            names = ("TIME", "RING", "NODE") + self.columns
            if self.settings["extrapolation_distance"].GetDouble() > 0.0:
                names += ("K_I_EXTRAPOLATED", "K_II_EXTRAPOLATED", "K_III_EXTRAPOLATED")
            self.file.write("# " + " ".join(names) + "\n")

    def ExecuteFinalizeSolutionStep(self):
        time = self.model_part.ProcessInfo[KM.TIME]
        compute_modes = self.settings["compute_modes"].GetBool()
        distance = self.settings["extrapolation_distance"].GetDouble()
        initial_time = self.settings["initial_state_time"].GetDouble()
        if initial_time >= 0.0 and not self.utility.HasInitialState():
            if time >= initial_time * (1.0 - 1.0e-12): self.utility.SetInitialState()
            return
        if self.settings["accumulated_work"].GetBool():
            self.utility.Update()
            if self.utility.GetNonProportionality() > 0.1 and not self.is_not_proportional:
                self.is_not_proportional = True
                KM.Logger.PrintWarning("ComputeEnergyReleaseRateProcess", "The stress is not proportional since time {} (indicator {:.2f}), so J is not valid if there is plasticity.".format(time, self.utility.GetNonProportionality()))

        results = np.array([np.array(self.utility.Calculate(ring, compute_modes)) for ring in range(self.utility.GetNumberOfRings())])
        irwin = np.zeros(results.shape[:2] + (1,))
        if compute_modes:
            irwin[:, :, 0] = (results[:, :, 2]**2 + results[:, :, 3]**2) / self.plane_modulus + results[:, :, 4]**2 / (2.0 * self.shear_modulus)
            scale = np.abs(results[:, :, 2:5]).max()
            if results[:, :, 2].min() < -1.0e-3 * scale and not self.is_closed:
                self.is_closed = True
                KM.Logger.PrintWarning("ComputeEnergyReleaseRateProcess", "K_I is negative at time {}: the lips are in contact, which is not in these results.".format(time))
        results = np.concatenate((results, irwin), axis=2)
        self.history.append((time, results))
        extrapolation = None
        if distance > 0.0:
            extrapolation = np.array(self.utility.CalculateWithDisplacementExtrapolation(distance))
            self.extrapolation.append((time, extrapolation))

        if self.file is not None:
            for ring, ring_results in enumerate(results):
                for index, (node, values) in enumerate(zip(self.utility.GetNodeIds(), ring_results)):
                    values = list(values) + ([] if extrapolation is None else list(extrapolation[index, 1:]))
                    self.file.write("{:.9e} {} {} ".format(time, ring, node) + " ".join("{:.9e}".format(value) for value in values) + "\n")
            self.file.flush()

    def ExecuteFinalize(self):
        if self.file is not None:
            self.file.close()
            self.file = None
