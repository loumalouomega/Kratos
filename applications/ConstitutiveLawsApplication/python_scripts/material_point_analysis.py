# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication as CLA


def CreateMaterial(constitutive_law_name, material_parameters, tables=None, accessors=None):
    """Returns the constitutive law and the properties of a material.

    The values of material_parameters and tables have the format of the "Variables" and "Tables" of the StructuralMaterials files.
    """
    settings = KM.Parameters("""{"Variables" : {}, "Tables" : {}}""")
    # The laws that need parameters of their own (e.g. the composites) are defined with an object instead of a name
    if isinstance(constitutive_law_name, KM.Parameters) and constitutive_law_name.IsSubParameter():
        settings.AddValue("constitutive_law", constitutive_law_name)
    else:
        settings.AddEmptyValue("constitutive_law")
        settings["constitutive_law"] = KM.Parameters("""{"name" : ""}""")
        name = constitutive_law_name.GetString() if isinstance(constitutive_law_name, KM.Parameters) else constitutive_law_name
        settings["constitutive_law"]["name"].SetString(name)
    settings["Variables"] = material_parameters
    if tables is not None:
        settings["Tables"] = tables
    if accessors is not None:
        settings.AddValue("accessors", accessors)

    model = KM.Model()
    properties = KM.Properties(1)
    KM.ReadMaterialsUtility(model).AssignMaterialToProperty(settings, properties)
    return properties.GetValue(KM.CONSTITUTIVE_LAW), properties


class _Control:
    """Value of a prescribed strain or stress along the time."""
    def __init__(self, settings, name):
        if settings.Has("table") == settings.Has("value"):
            raise Exception('The control "{}" needs either a "table" or a "value".'.format(name))
        if settings.Has("table"):
            self.rows = [(row[0].GetDouble(), row[1].GetDouble()) for row in settings["table"].values()]
            if len(self.rows) == 0 or any(b[0] <= a[0] for a, b in zip(self.rows[:-1], self.rows[1:])):
                raise Exception('The times of the "table" of the control "{}" must increase.'.format(name))
        else:
            self.rows = [(0.0, settings["value"].GetDouble())]

    def __call__(self, time):
        """Linear interpolation. The first and last values are kept outside of the table."""
        if time <= self.rows[0][0]:
            return self.rows[0][1]
        for (t0, v0), (t1, v1) in zip(self.rows[:-1], self.rows[1:]):
            if time <= t1:
                return v0 + (v1 - v0) * (time - t0) / (t1 - t0)
        return self.rows[-1][1]


class MaterialPointAnalysis:
    """Solves one material point under mixed control of the strains and the stresses.

    Each component of "controls" (XX, YY, ZZ, XY, YZ, XZ) prescribes a strain or a stress. The components that are not
    given have zero stress. The shear strains are engineering ones. The generalised laws of shells also have the curvatures
    KXX, KYY and KXY, whose stresses are the moments. More general conditions are given in "linear_conditions",
    each one in the place of a component: {"XX" : {"stress_factors" : [...], "strain_factors" : [...], "value" : 0.0}}

    The results are in the dictionary "results" after Run: "TIME", "STRAIN", "CAUCHY_STRESS_VECTOR" and the "output_variables".
    """

    components = {
        1 : ["XX"],
        3 : ["XX", "YY", "XY"],
        4 : ["XX", "YY", "ZZ", "XY"],
        6 : ["XX", "YY", "ZZ", "XY", "YZ", "XZ"],
        8 : ["XX", "YY", "XY", "KXX", "KYY", "KXY", "YZ", "XZ"]}

    def __init__(self, settings):
        self.settings = settings
        self.settings.AddMissingParameters(self.GetDefaultParameters())
        for key in self.settings.keys():
            if not self.GetDefaultParameters().Has(key):
                raise Exception('Unknown setting "{}" of the material point analysis.'.format(key))

        law, self.properties = CreateMaterial(self.settings["constitutive_law"], self.settings["material_parameters"], self.settings["tables"], self.settings["accessors"])
        driver_settings = self.settings["driver_settings"]
        if not driver_settings.Has("strain_measure"):
            driver_settings.AddValue("strain_measure", self.settings["strain_measure"])
        self.nodal_variables = {name : _Control(self.settings["nodal_variables"][name], name) for name in self.settings["nodal_variables"].keys()}
        if self.nodal_variables:
            driver_settings.AddStringArray("nodal_variables", list(self.nodal_variables))
        self.driver = CLA.MaterialPointDriver(law, self.properties, driver_settings)
        self.strain_size = law.GetStrainSize()
        if self.settings["initial_stress"].size() > 0:
            self.driver.SetInitialState(KM.Vector(self.strain_size, 0.0), self.settings["initial_stress"].GetVector())

        self.time_settings = self.settings["time_steps"]
        self.time_settings.ValidateAndAssignDefaults(self.GetDefaultParameters()["time_steps"])
        # With a list of times the steps do not have the same length
        self.times = list(self.time_settings["times"].GetVector()) if self.time_settings["times"].size() > 0 else None
        if self.times is not None:
            if any(t1 <= t0 for t0, t1 in zip([0.0] + self.times, self.times)):
                raise Exception("The times of the material point analysis must be positive and increasing.")
            self.time_settings["number_of_steps"].SetInt(len(self.times))
            self.time_settings["end_time"].SetDouble(self.times[-1])

        self.output_variables = [KM.KratosGlobals.GetVariable(name) for name in self.settings["output_variables"].GetStringArray()
            if name not in ("CAUCHY_STRESS_VECTOR", "STRAIN")]
        self._PrepareConditions()

        self.temperature = None
        if self.settings["temperature"].Has("table") or self.settings["temperature"].Has("value"):
            self.temperature = _Control(self.settings["temperature"], "temperature")

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "constitutive_law"    : "",
            "material_parameters" : {},
            "tables"              : {},
            "accessors"           : {},
            "strain_measure"      : "infinitesimal",
            "driver_settings"     : {},
            "time_steps"          : {
                "end_time"        : 1.0,
                "number_of_steps" : 100,
                "times"           : [],
                "max_step_cuts"   : 6
            },
            "controls"            : {},
            "linear_conditions"   : {},
            "temperature"         : {},
            "nodal_variables"     : {},
            "initial_stress"      : [],
            "output_variables"    : [],
            "check_material"      : true
        }""")

    def _PrepareConditions(self):
        size = self.strain_size
        names = self.components[size]
        self.stress_factors = KM.Matrix(size, size, 0.0)
        self.strain_factors = KM.Matrix(size, size, 0.0)
        for name in self.settings["controls"].keys():
            if name not in names:
                raise Exception('Unknown component "{}". The components of this law are {}.'.format(name, names))
            if self.settings["linear_conditions"].Has(name):
                raise Exception('The component "{}" is both in "controls" and in "linear_conditions".'.format(name))

        self.targets = []
        for i, name in enumerate(names):
            if self.settings["controls"].Has(name):
                control = self.settings["controls"][name]
                control_type = control["type"].GetString()
                if control_type not in ("strain", "stress"):
                    raise Exception('Unknown type "{}" of the control "{}". The options are "strain" and "stress".'.format(control_type, name))
                factors = self.strain_factors if control_type == "strain" else self.stress_factors
                factors[i, i] = 1.0
                self.targets.append(_Control(control, name))
            elif self.settings["linear_conditions"].Has(name):
                condition = self.settings["linear_conditions"][name]
                for key, factors in (("stress_factors", self.stress_factors), ("strain_factors", self.strain_factors)):
                    if condition.Has(key):
                        for j, value in enumerate(condition[key].GetVector()):
                            factors[i, j] = value
                self.targets.append(_Control(condition, name))
            else:
                self.stress_factors[i, i] = 1.0
                self.targets.append(lambda time : 0.0)
        for name in self.settings["linear_conditions"].keys():
            if name not in names:
                raise Exception('Unknown component "{}". The components of this law are {}.'.format(name, names))

    def Initialize(self):
        if self.settings["check_material"].GetBool():
            if self.driver.Check() != 0:
                raise Exception("The Check of the constitutive law has failed.")
        self.time = 0.0
        self.number_of_step_cuts = 0
        self.results = {"TIME" : [], "STRAIN" : [], "CAUCHY_STRESS_VECTOR" : []}
        for variable in self.output_variables:
            self.results[variable.Name()] = []

    def Run(self):
        self.Initialize()
        self.RunSteps(1, self.time_settings["number_of_steps"].GetInt())
        return self.results

    def RunSteps(self, first_step, last_step):
        """Solves the steps from first_step to last_step, both included. The first step of the analysis is 1."""
        number_of_steps = self.time_settings["number_of_steps"].GetInt()
        end_time = self.time_settings["end_time"].GetDouble()
        for step in range(first_step, last_step + 1):
            time = end_time * step / number_of_steps if self.times is None else self.times[step - 1]
            self._AdvanceTo(time, self.time_settings["max_step_cuts"].GetInt())
            self._SaveResults()

    def SolveStepWithoutFinalizing(self, time):
        """Solves the step, but the history does not change."""
        self.SetFields(self.driver, time)
        self.driver.SetTime(time)
        target = KM.Vector(self.strain_size)
        for i in range(self.strain_size):
            target[i] = self.targets[i](time)
        return self.driver.SolveStep(self.stress_factors, self.strain_factors, target)

    def SetFields(self, driver, time):
        """Temperature and the rest of the nodal variables."""
        if self.temperature is not None:
            driver.SetTemperature(self.temperature(time))
        for name, control in self.nodal_variables.items():
            driver.SetNodalVariable(KM.KratosGlobals.GetVariable(name), control(time))

    def _AdvanceTo(self, time, available_cuts):
        if self.SolveStepWithoutFinalizing(time):
            self.driver.FinalizeStep()
            self.time = time
            return
        if available_cuts <= 0:
            raise RuntimeError("The material point has not converged at time {}, after reducing the step.".format(time))
        self.number_of_step_cuts += 1
        self._AdvanceTo(0.5 * (self.time + time), available_cuts - 1)
        self._AdvanceTo(time, available_cuts - 1)

    def _SaveResults(self):
        self.results["TIME"].append(self.time)
        self.results["STRAIN"].append(list(self.driver.GetStrain()))
        self.results["CAUCHY_STRESS_VECTOR"].append(list(self.driver.GetStress()))
        for variable in self.output_variables:
            self.results[variable.Name()].append(self._GetVariable(variable))

    def _GetVariable(self, variable):
        law = self.driver.GetConstitutiveLaw()
        if law.Has(variable):
            value = law.GetValue(variable)
        else:
            # On a copy, because some laws change their history when a value is calculated
            value = law.Clone().CalculateValue(self.driver.GetConstitutiveLawParameters(), variable)
        return value if isinstance(value, (bool, int, float)) else list(value)
