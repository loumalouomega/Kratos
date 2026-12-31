import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils


class ElementalViscosity:
    """
    Dynamic viscosity of each element, evaluated with the velocity and temperature of each Runge-Kutta stage.

    It is only used if some of its models is active. Otherwise VectorizedCFDStage works with the constant viscosity.
    """

    def __init__(self, settings, DN, viscosity):
        self.cfd_utils = cfd_utils.CFDUtils()
        self.DN = DN
        self.law = TemperatureLaw(settings["temperature_law"], viscosity)
        self.is_constant = self.law.is_constant

    @classmethod
    def GetDefaultSettings(cls):
        settings = KM.Parameters("{}")
        settings.AddValue("temperature_law", TemperatureLaw.GetDefaultSettings())
        return settings

    def Compute(self, v_el, T_el):
        """
        Parameters
        ----------
        v_el : (n_elem, n_node, n_dim)
        T_el : (n_elem,)
            Mean temperature of the elements, or None without the thermal problem
        """
        xp = cfd_utils.xp
        if self.law.is_constant:
            return xp.full(self.DN.shape[0], self.law.value, dtype=self.DN.dtype)
        return self.law.Compute(T_el)


class TemperatureLaw:
    """
    Material property that depends on temperature.

    - "constant": the value given in the materials file.
    - "linear": v = v_0·(1 + slope·(T - T_0)), with v_0 the value given in the materials file.
    - "sutherland": v = v_0·(T/T_0)^1.5·(T_0 + S)/(T + S), with v_0 the value given in the materials file.
    """

    def __init__(self, settings, value):
        settings.ValidateAndAssignDefaults(self.GetDefaultSettings())
        self.law = settings["law"].GetString()
        if self.law not in ("constant", "linear", "sutherland"):
            raise ValueError(f"Provided law is '{self.law}'. It must be 'constant', 'linear' or 'sutherland'.")
        self.value = value
        self.T_0 = settings["reference_temperature"].GetDouble()
        self.slope = settings["slope"].GetDouble()
        self.S = settings["sutherland_constant"].GetDouble()
        self.is_constant = self.law == "constant"

    @classmethod
    def GetDefaultSettings(cls):
        return KM.Parameters("""{
            "law" : "constant",
            "reference_temperature" : 273.0,
            "slope" : 0.0,
            "sutherland_constant" : 110.5
        }""")

    def Compute(self, T):
        """Values for the given array of temperatures."""
        xp = cfd_utils.xp
        if self.law == "linear":
            return self.value * (1.0 + self.slope * (T - self.T_0))
        if self.law == "sutherland":
            # The temperature may be invalid in a stage of a substep that is going to be rejected
            T = xp.maximum(T, 1.0e-3 * self.T_0)
            return self.value * (T / self.T_0)**1.5 * (self.T_0 + self.S) / (T + self.S)
        return xp.full_like(T, self.value)
