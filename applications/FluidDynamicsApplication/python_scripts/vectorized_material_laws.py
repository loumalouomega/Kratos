import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils


class ElementalViscosity:
    """
    Dynamic viscosity of each element, evaluated with the velocity and temperature of each Runge-Kutta stage:

        mu = min(mu_T(T)·f(shear rate), mu_max) + rho·nu_t

    with mu_T the temperature law, f the rheology and nu_t the viscosity of the turbulence model.

    It is only used if some of its models is active. Otherwise VectorizedCFDStage works with the constant viscosity.
    """

    def __init__(self, settings, DN, volumes, rho, viscosity):
        settings.RecursivelyValidateAndAssignDefaults(self.GetDefaultSettings())
        self.cfd_utils = cfd_utils.CFDUtils()
        self.DN = DN
        self.rho = rho
        self.law = TemperatureLaw(settings["temperature_law"], viscosity)

        rheology = settings["rheology"]
        self.rheology = rheology["law"].GetString()
        if self.rheology not in ("newtonian", "power_law", "bingham"):
            raise ValueError(f"Provided rheology is '{self.rheology}'. It must be 'newtonian', 'power_law' or 'bingham'.")
        self.maximum_viscosity = rheology["maximum_viscosity"].GetDouble()
        if self.rheology != "newtonian" and self.maximum_viscosity <= 0.0:
            raise ValueError("A positive 'maximum_viscosity' is required by the non-Newtonian rheologies.")
        self.flow_index = rheology["flow_index"].GetDouble()
        self.yield_stress = rheology["yield_stress"].GetDouble()
        self.regularization_time = rheology["regularization_time"].GetDouble()

        self.turbulence_model = settings["turbulence_model"].GetString()
        C_s = settings["smagorinsky_constant"].GetDouble()
        constants = {"none": 0.0, "smagorinsky": C_s**2, "wale": settings["wale_constant"].GetDouble()**2, "vreman": 2.5 * C_s**2}
        if self.turbulence_model not in constants:
            raise ValueError(f"Provided turbulence model is '{self.turbulence_model}'. It must be one of {list(constants)}.")
        # The filter width is the size of the element, volume^(1/dim)
        self.C_delta_2 = constants[self.turbulence_model] * volumes**(2.0 / DN.shape[2])
        self.nu_t = None # Turbulent viscosity of the last evaluation

        self.is_constant = self.law.is_constant and self.rheology == "newtonian" and self.turbulence_model == "none"

    @classmethod
    def GetDefaultSettings(cls):
        settings = KM.Parameters("""{
            "rheology" : {
                "law" : "newtonian",
                "flow_index" : 1.0,
                "yield_stress" : 0.0,
                "regularization_time" : 1.0e3,
                "maximum_viscosity" : 0.0
            },
            "turbulence_model" : "none",
            "smagorinsky_constant" : 0.17,
            "wale_constant" : 0.325
        }""")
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
            mu = xp.full(self.DN.shape[0], self.law.value, dtype=self.DN.dtype)
        else:
            mu = self.law.Compute(T_el)

        if self.rheology != "newtonian" or self.turbulence_model != "none":
            grad_v = self.cfd_utils.ComputeElementalGradient(self.DN, v_el)
        if self.rheology != "newtonian":
            mu = self._ApplyRheology(mu, grad_v)
        if self.turbulence_model != "none":
            self.nu_t = self.ComputeTurbulentViscosity(grad_v)
            mu += self.rho * self.nu_t
        return mu

    def _ApplyRheology(self, mu, grad_v):
        """
        - "power_law": mu·shear_rate^(n - 1), with the viscosity of the materials file as consistency index.
        - "bingham": mu + tau_y·(1 - exp(-m·shear_rate))/shear_rate (Papanastasiou regularization).
        """
        xp = cfd_utils.xp
        strain = 0.5 * (grad_v + grad_v.swapaxes(1, 2))
        shear_rate = xp.sqrt(2.0 * xp.sum(strain**2, axis=(1, 2)))
        # Only to avoid the division by zero: the viscosity at rest is limited by its maximum value
        shear_rate = xp.maximum(shear_rate, 1.0e-10)
        if self.rheology == "power_law":
            mu = mu * shear_rate**(self.flow_index - 1.0)
        else:
            mu = mu - self.yield_stress * xp.expm1(-self.regularization_time * shear_rate) / shear_rate
        return xp.minimum(mu, self.maximum_viscosity)

    def ComputeTurbulentViscosity(self, grad_v):
        """Subgrid viscosity nu_t of each element, with grad_v[e,k,l] = ∂v_k/∂x_l."""
        xp = cfd_utils.xp
        # The models are homogeneous of degree one in the gradient. Evaluating them with the normalized gradient
        # keeps the high powers of WALE inside the range of float32
        norm = xp.sqrt(xp.sum(grad_v**2, axis=(1, 2)))
        tiny = xp.finfo(grad_v.dtype).tiny
        g = grad_v / xp.maximum(norm, tiny)[:, None, None]

        if self.turbulence_model == "vreman":
            beta = xp.matmul(g, g.swapaxes(1, 2))
            B = 0.5 * (xp.trace(beta, axis1=1, axis2=2)**2 - xp.sum(beta**2, axis=(1, 2)))
            value = xp.sqrt(xp.maximum(B, 0.0))
        else:
            S = 0.5 * (g + g.swapaxes(1, 2))
            SS = xp.sum(S**2, axis=(1, 2))
            if self.turbulence_model == "smagorinsky":
                value = xp.sqrt(2.0 * SS)
            else: # Note that the deviatoric part is always that of a 3x3 tensor
                g_2 = xp.matmul(g, g)
                S_d = 0.5 * (g_2 + g_2.swapaxes(1, 2))
                SdSd = xp.maximum(xp.sum(S_d**2, axis=(1, 2)) - xp.trace(g_2, axis1=1, axis2=2)**2 / 3.0, 0.0)
                value = SdSd**1.5 / (SS**2.5 + SdSd**1.25 + tiny)
        return self.C_delta_2 * norm * value


class PorousDrag:
    """
    Brinkman-Forchheimer drag -sigma·u in some regions of the fluid, with sigma = mu/K + rho·C_F·|u|/sqrt(K).

    sigma is frozen at the beginning of the substep and the drag is treated implicitly on the lumped diagonal, so it
    does not limit the time step. This is a first order approximation in time, but its steady state is exact.
    """

    def __init__(self, stage, settings):
        """settings is a list of 'model_part_name', 'permeability' and 'forchheimer_coefficient'."""
        xp = cfd_utils.xp
        self.stage = stage
        self.cfd_utils = cfd_utils.CFDUtils()
        inverse_K = np.zeros(stage.DN.shape[0])
        C_F = np.zeros(stage.DN.shape[0])
        elements = {geometry.Id: i for i, geometry in enumerate(stage.vol_mp.Geometries)}
        for region in settings.values():
            region.ValidateAndAssignDefaults(KM.Parameters("""{
                "model_part_name" : "",
                "permeability" : 1.0,
                "forchheimer_coefficient" : 0.0
            }"""))
            ids = [elements[g.Id] for g in stage.model.GetModelPart(region["model_part_name"].GetString()).Geometries if g.Id in elements]
            inverse_K[ids] = 1.0 / region["permeability"].GetDouble()
            C_F[ids] = region["forchheimer_coefficient"].GetDouble()
        self.inverse_K = xp.asarray(inverse_K, dtype=cfd_utils.PRECISION)
        self.C_F_sqrt_K = xp.asarray(C_F * np.sqrt(inverse_K), dtype=cfd_utils.PRECISION)

    def Update(self, v_el, viscosity):
        """Compute sigma in the elements and in the nodes."""
        xp = cfd_utils.xp
        stage = self.stage
        self.v_mean = self.cfd_utils.ComputeElementalMean(v_el).copy()
        self.sigma_el = viscosity * self.inverse_K + stage.rho * self.C_F_sqrt_K * xp.linalg.norm(self.v_mean, axis=1)
        self.sigma = xp.zeros(stage.nnodes, dtype=cfd_utils.PRECISION)
        contribution = xp.repeat((self.sigma_el * stage.volumes_xp / stage.n_in_el)[:, None], stage.n_in_el, axis=1)
        self.cfd_utils.AssembleVector(stage.connectivity, contribution, self.sigma)
        self.sigma *= stage.Minv

    def ComputeDampingFactor(self, sigma, dt):
        """1/(1 + dt·sigma/rho), with sigma the elemental or the nodal coefficient."""
        return 1.0 / (1.0 + (dt / self.stage.rho) * sigma)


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
