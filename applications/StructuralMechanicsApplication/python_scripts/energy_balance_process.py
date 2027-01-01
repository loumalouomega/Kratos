import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return EnergyBalanceProcess(model, settings["Parameters"])


class EnergyBalanceProcess(KM.Process):
    """Table with the energies of each step, and a warning if they do not close.

    The energies are the ones of EnergyBalanceUtility. "model_part_name" must have all the elements and conditions with work, usually the whole model. The solver must compute the reactions if there
    are displacements that are not zero in the supports.

    The residual is compared with the largest energy. Values over "tolerance" are normal with schemes with numerical dissipation, and with large steps in nonlinear problems, and mean that the
    time step or the convergence tolerance should be smaller.
    """

    COLUMNS = ("kinetic", "internal", "strain", "dissipated", "damping", "external", "contact", "residual")

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model_part = model[settings["model_part_name"].GetString()]
        self.utility = SMA.EnergyBalanceUtility(self.model_part, KM.Parameters("""{"contact_model_part_name" : "%s"}""" % settings["contact_model_part_name"].GetString()))
        self.tolerance = settings["tolerance"].GetDouble()
        self.file_name = settings["output_file"].GetString()
        self.file = None
        self.history = []
        self.is_done = False
        self.was_above = False

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                    : "Writes the balance of energy.",
            "model_part_name"         : "",
            "contact_model_part_name" : "",
            "output_file"             : "",
            "tolerance"               : 0.05
        }""")

    def ExecuteBeforeSolutionLoop(self):
        self.utility.Initialize()
        self.history = []
        if self.file_name and self.model_part.GetCommunicator().MyPID() == 0:
            self.file = open(self.file_name, "w")
            self.file.write("# time " + " ".join(self.COLUMNS) + "\n")

    def ExecuteBeforeFinalizeSolutionStep(self):
        self._Update()
        self.is_done = True

    def ExecuteFinalizeSolutionStep(self):
        if not self.is_done:
            # The analysis does not have the previous method. The materials are already at the end of the step, so the time does not advance again
            process_info = self.model_part.ProcessInfo
            delta_time = process_info[KM.DELTA_TIME]
            process_info[KM.DELTA_TIME] = 1.0e-9 * delta_time
            self._Update()
            process_info[KM.DELTA_TIME] = delta_time
        self.is_done = False

    def _Update(self):
        energies = self.utility.Update()
        time = self.model_part.ProcessInfo[KM.TIME]
        values = {name: getattr(energies, name) for name in self.COLUMNS}
        values["time"] = time
        self.history.append(values)
        if self.file:
            self.file.write(" ".join("{:.12e}".format(values[name]) for name in ("time",) + self.COLUMNS) + "\n")
            self.file.flush()
        is_above = abs(energies.residual) > self.tolerance * energies.scale
        if is_above and not self.was_above:
            KM.Logger.PrintWarning("EnergyBalanceProcess", "The energy does not close in time {}: the residual is {:.3g} % of the largest energy.".format(time, 100.0 * energies.residual / energies.scale))
        self.was_above = is_above

    def ExecuteFinalize(self):
        if self.file:
            self.file.close()
            self.file = None
