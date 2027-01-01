import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return ViscousStabilisationReportProcess(model, settings["Parameters"])


class ViscousStabilisationReportProcess(KM.Process):
    """Compares the energy of the viscous part of the laws ViscousStabilisation with the total one.

    The viscous energy is the dissipated one plus the stored one, and the total energy is the work of the stresses. A large ratio means that
    the viscosity changes the result, usually the failure load. In that case there is a warning, one time each time that the limit is passed.
    With "output_file" it writes a table with the time, the energies and the ratio of each step.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model = model
        self.settings = settings
        self.maximum_ratio = settings["maximum_ratio"].GetDouble()
        self.is_above_limit = False
        self.ratio = 0.0
        self.viscous_energy = 0.0
        self.total_energy = 0.0
        self.file = None

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "model_part_name" : "please_specify_model_part_name",
            "maximum_ratio"   : 0.05,
            "output_file"     : ""
        }""")

    def ExecuteInitialize(self):
        self.model_part = self.model[self.settings["model_part_name"].GetString()]
        file_name = self.settings["output_file"].GetString()
        if file_name != "" and self.model_part.GetCommunicator().MyPID() == 0:
            self.file = open(file_name, "w")
            self.file.write("# Time, viscous energy, total energy, ratio\n")

    def ExecuteFinalizeSolutionStep(self):
        integral = SMA.ElementResultsUtilities.CalculateIntegral
        self.viscous_energy = integral(self.model_part, CLA.VISCOUS_STABILISATION_DISSIPATION) + integral(self.model_part, CLA.VISCOUS_STABILISATION_ENERGY)
        self.total_energy = integral(self.model_part, CLA.STRESS_WORK)
        self.ratio = self.viscous_energy / abs(self.total_energy) if self.total_energy != 0.0 else 0.0
        if self.file is not None:
            self.file.write("{:.9e} {:.9e} {:.9e} {:.9e}\n".format(self.model_part.ProcessInfo[KM.TIME], self.viscous_energy, self.total_energy, self.ratio))
            self.file.flush()
        is_above_limit = self.ratio > self.maximum_ratio
        if is_above_limit and not self.is_above_limit:
            KM.Logger.PrintWarning("ViscousStabilisationReportProcess", "The viscous energy is {:.2f} % of the total one in time {}. Reduce VISCOUS_STABILISATION_TIME or the load rate.".format(
                100.0 * self.ratio, self.model_part.ProcessInfo[KM.TIME]))
        self.is_above_limit = is_above_limit

    def ExecuteFinalize(self):
        KM.Logger.PrintInfo("ViscousStabilisationReportProcess", "The viscous energy is {:.2f} % of the total one at the end.".format(100.0 * self.ratio))
        if self.file is not None:
            self.file.close()
            self.file = None
