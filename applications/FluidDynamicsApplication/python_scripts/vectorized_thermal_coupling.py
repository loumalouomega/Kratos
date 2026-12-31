import math

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
from KratosMultiphysics.FluidDynamicsApplication.vectorized_thermal_solver import VectorizedThermalSolver, ThermalModelPartInterface
from KratosMultiphysics.FluidDynamicsApplication.vectorized_low_mach_gas import LowMachGas

xp = None


class VectorizedThermalCoupling:
    """
    Boussinesq coupling of the temperature equation with VectorizedCFDStage.

    The force per unit mass is f = -beta·(T - T_ref)·g. It has no hydrostatic part, so the pressure of the
    coupled problem is p' = p - rho_0·g·x.

    - "per_stage": both equations are advanced together. In each Runge-Kutta stage the force uses the stage
      temperature and the temperature is convected with the stage velocity.
    - "staggered": the velocity is advanced with the force at the beginning of the substep, and then the
      temperature is advanced with the new velocity.

    For each substep the CFD stage calls:

        SetSubstep -> BeginSubstep -> (ComputeStageBodyForce -> EvaluateStage) x n_stages -> FinalizeSubstep -> Commit

    The accepted temperature only changes in Commit, so a rejected substep is repeated from SetSubstep.
    """

    def __init__(self, model, model_part, settings, DN, volumes, connectivity, h):
        global xp
        xp = cfd_utils.xp

        self.scheme = settings["coupling_scheme"].GetString()
        if self.scheme not in ("per_stage", "staggered"):
            raise ValueError(f"Provided 'coupling_scheme' is '{self.scheme}'. It must be either 'per_stage' or 'staggered'.")
        dim = DN.shape[2]
        self.gravity = [settings["gravity"].GetVector()[d] for d in range(dim)]
        beta = settings["thermal_expansion_coefficient"].GetDouble()
        low_mach = settings["low_mach"]["enabled"].GetBool()
        if low_mach:
            self._CheckLowMachSettings(settings)
            beta = 1.0 / settings["reference_temperature"].GetDouble() # Only used in the velocity and time scales
        self.beta_g = [beta * g for g in self.gravity]
        self.beta_g_norm = math.sqrt(sum(c**2 for c in self.beta_g))
        self.turbulent_prandtl = settings["turbulent_prandtl_number"].GetDouble()
        self.max_buoyancy_number = settings["max_buoyancy_number"].GetDouble()
        self.length = settings["characteristic_length"].GetDouble()
        if self.length <= 0.0 and self.beta_g_norm > 0.0: # Size of the domain in the direction of gravity
            heights = [sum(c * x for c, x in zip(self.beta_g, (node.X, node.Y, node.Z))) / self.beta_g_norm for node in model_part.Nodes]
            self.length = max(heights) - min(heights)

        self.subcycling = settings["thermal_subcycling"].GetBool()
        if self.subcycling and self.scheme != "staggered":
            raise ValueError("'thermal_subcycling' requires the 'staggered' coupling scheme.")

        # Conjugate heat transfer: the solid elements only exist in the thermal problem
        solids = []
        for i, region in enumerate(settings["solid_regions"].values()):
            region_model_part = model_part.CreateSubModelPart(f"thermal_solid_model_part_{i}")
            region_model_part.AddGeometries(self._GetVolumeGeometryIds(model, region, dim))
            solids.append((region_model_part.Geometries, *(region[name].GetDouble() for name in ("density", "specific_heat", "conductivity"))))

        # The solver only knows its own settings
        solver_settings = settings.Clone()
        for name in self._GetCouplingSettings().keys():
            solver_settings.RemoveValue(name)
        self.interface = ThermalModelPartInterface(model, model_part, solver_settings, DN, volumes, connectivity, h, solids)
        self.solver = self.interface.solver
        self.gas = None
        if low_mach:
            rho, cp = (self.interface.GetMaterialProperty(model_part, v) for v in (KM.DENSITY, KM.SPECIFIC_HEAT))
            self.gas = LowMachGas(settings["low_mach"], self.solver, rho, cp)
            self.solver.gas = self.gas
        self.connectivity = connectivity
        self.b_el = xp.empty(DN.shape, dtype=cfd_utils.PRECISION)

        self.solid_nodes = None
        if len(solids) > 0:
            self.solid_nodes = xp.unique(self.solver.connectivity[self.solver.n_fluid_elem:])
            self.v_el_all = xp.zeros((self.solver.n_elem, *DN.shape[1:]), dtype=cfd_utils.PRECISION)
        self.delta_T = 0.0
        self.body_force_warning = False

    @staticmethod
    def _CheckLowMachSettings(settings):
        if settings["reference_temperature"].GetDouble() <= 0.0:
            raise ValueError("The low-Mach problem requires absolute temperatures and a positive 'reference_temperature'.")
        if settings["conservative_form"].GetBool():
            raise ValueError("The low-Mach problem requires 'conservative_form' to be false: the divergence of the velocity is not zero.")
        if settings["coupling_scheme"].GetString() != "per_stage":
            raise ValueError("The low-Mach problem requires the 'per_stage' coupling scheme.")
        if settings["fct"].GetBool() or settings["solid_regions"].size() > 0 or settings["specific_heat_law"]["law"].GetString() != "constant":
            raise ValueError("The low-Mach problem cannot be combined with 'fct', 'solid_regions' or 'specific_heat_law'.")

    @classmethod
    def _GetCouplingSettings(cls):
        settings = KM.Parameters("""{
            "coupling_scheme" : "per_stage",
            "gravity" : [0.0, 0.0, 0.0],
            "thermal_expansion_coefficient" : 0.0,
            "characteristic_length" : 0.0,
            "max_buoyancy_number" : 0.3,
            "thermal_subcycling" : false,
            "turbulent_prandtl_number" : 0.85,
            "solid_regions" : []
        }""")
        settings.AddValue("low_mach", LowMachGas.GetDefaultSettings())
        return settings

    @staticmethod
    def _GetVolumeGeometryIds(model, region, dim):
        region.ValidateAndAssignDefaults(KM.Parameters("""{
            "model_part_name" : "",
            "density" : 1.0,
            "specific_heat" : 1.0,
            "conductivity" : 1.0
        }"""))
        return [g.Id for g in model.GetModelPart(region["model_part_name"].GetString()).Geometries if len(g) == dim + 1]

    @classmethod
    def GetSolidGeometryIds(cls, model, settings, dim):
        """Ids of the volume geometries that do not belong to the fluid."""
        return {i for region in settings["solid_regions"].values() for i in cls._GetVolumeGeometryIds(model, region, dim)}

    def _GetConvectionVelocity(self, v_el):
        """Elemental velocity in all the elements of the thermal problem: zero in the solids."""
        if self.solid_nodes is None:
            return v_el
        self.v_el_all[:self.solver.n_fluid_elem] = v_el
        return self.v_el_all

    @classmethod
    def GetDefaultSettings(cls):
        settings = VectorizedThermalSolver.GetDefaultSettings()
        settings.AddMissingParameters(cls._GetCouplingSettings())
        return settings

    # ------------------------------------------------------------------
    # User time step
    # ------------------------------------------------------------------
    def CollectStepData(self, b_old, b_new):
        self.interface.CollectStepData()
        self.b_old, self.b_new = b_old, b_new
        if self.beta_g_norm > 0.0:
            self.delta_T = self._ComputeTemperatureScale()
            if not self.body_force_warning and bool(xp.any(b_new != 0.0)):
                self.body_force_warning = True
                KM.Logger.PrintWarning("VectorizedThermalCoupling",
                    "BODY_FORCE is not zero and it is added to the buoyancy. Do not use it for the gravity of 'thermal_settings'.")

    def StoreStepData(self, v_el, dt_step):
        self.interface.StoreStepData(self._GetConvectionVelocity(v_el), dt_step)

    def _ComputeTemperatureScale(self):
        """Temperature difference expected in the current step, including the one that sources and fluxes can produce."""
        solver = self.solver
        values = [solver.reference_temperature]
        values += [float(reduction(v)) for v in (solver.T, solver.T_fixed_old, solver.T_fixed_new) if v.size for reduction in (xp.min, xp.max)]
        values += [f["T_inf"] for f in solver.faces if f["h"] != 0.0 or f["emissivity_sigma"] != 0.0]
        k = float(xp.min(solver.k))
        flux_scale = max([abs(f["heat_flux"]) for f in solver.faces], default=0.0) * self.length / k
        return max(max(values) - min(values), flux_scale, solver.maximum_source * self.length**2 / k)

    def GetVelocityScale(self, v_el):
        """
        Free-fall velocity: the flow may start from rest, so the previous velocity is not a valid reference.
        In low-Mach problems the expansion of the gas also produces velocity.
        """
        scale = math.sqrt(self.beta_g_norm * self.delta_T * self.length)
        if self.gas is not None:
            self.solver.UpdateProperties(self.solver.T)
            S = self.gas.ComputeDivergenceSource(self.solver.T, v_el, xp.zeros_like(self.solver.T_fixed_old))
            mean_S = float((self.gas.lumped_volume * xp.abs(S)).sum(dtype=xp.float64)) / self.gas.volume
            scale += mean_S * self.gas.volume**(1.0 / len(self.gravity))
        return scale

    def ComputeMaximumDeltaTime(self, v_el):
        max_dt = math.inf if self.subcycling else self.solver.ComputeDiffusiveDeltaTime(self._GetConvectionVelocity(v_el))
        if self.beta_g_norm * self.delta_T > 0.0:
            max_dt = min(max_dt, self.max_buoyancy_number / math.sqrt(self.beta_g_norm * self.delta_T / self.length))
        return max_dt

    # ------------------------------------------------------------------
    # Substep
    # ------------------------------------------------------------------
    def SetSubstep(self, factor_old, factor_new):
        """Set the position of the substep inside the user time step (0 beginning, 1 end)."""
        self.factors = (factor_old, factor_new)

    def BeginSubstep(self, v_el, dt, tableau):
        self.dt, self.tableau = dt, tableau
        if self.scheme == "per_stage":
            self.solver.BeginSubstep(self._GetConvectionVelocity(v_el), dt, *self.factors, tableau)

    def SetTurbulentViscosity(self, nu_t):
        self.solver.alpha_turbulent = nu_t / self.turbulent_prandtl

    def GetElementalTemperature(self, stage=False):
        """Mean temperature of the fluid elements, at the beginning of the substep or in the current stage."""
        T = self.solver.T_stage if stage and self.scheme == "per_stage" else self.solver.T
        return xp.mean(xp.take(T, self.connectivity, axis=0), axis=1)

    def ComputeStageBodyForce(self, i):
        """Elemental force per unit mass at the given stage."""
        T = self.solver.ComputeStageTemperature(i) if self.scheme == "per_stage" else self.solver.T
        if self.gas is not None: # Density of the stage
            self.solver.UpdateProperties(T)
        return self.ComputeBodyForce(T, self.tableau[2][i])

    def ComputeBodyForce(self, T, c):
        """Elemental BODY_FORCE plus buoyancy for the given nodal temperature. c is the position in the substep (0 to 1)."""
        factor = self.factors[0] + c * (self.factors[1] - self.factors[0])
        b = (1.0 - factor) * self.b_old + factor * self.b_new
        if self.gas is not None:
            b = self.gas.ComputeForce(T, b, self.gravity)
        elif self.beta_g_norm > 0.0:
            theta = T - self.solver.reference_temperature
            for d, beta_g in enumerate(self.beta_g):
                b[:, d] -= beta_g * theta
        return xp.take(b, self.connectivity, axis=0, out=self.b_el)

    def EvaluateStage(self, i, v_el):
        if self.scheme == "per_stage":
            self.solver.EvaluateStage(i, self._GetConvectionVelocity(v_el))

    def FinalizeSubstep(self, v_el):
        """Compute the new temperature. Returns False if it is not valid, so the substep must be repeated."""
        v_el = self._GetConvectionVelocity(v_el)
        if self.scheme == "per_stage":
            return self.solver.IsValid(self.solver.FinalizeSubstep(v_el))

        # With subcycling, only the last thermal substep is left to be accepted by Commit
        n = math.ceil(self.dt / self.solver.ComputeDiffusiveDeltaTime(v_el)) if self.subcycling else 1
        T_old, subscale_old = self.solver.T.copy(), self.solver.subscale.copy() if self.solver.dynamic_subscales else None
        t_0, t_1 = self.factors
        for j in range(n):
            self.solver.BeginSubstep(v_el, self.dt / n, t_0 + j / n * (t_1 - t_0), t_0 + (j + 1) / n * (t_1 - t_0), self.tableau)
            for i in range(len(self.tableau[1])):
                self.solver.ComputeStageTemperature(i)
                self.solver.EvaluateStage(i, v_el)
            if not self.solver.IsValid(self.solver.FinalizeSubstep(v_el)):
                self.solver.T[:] = T_old
                if subscale_old is not None:
                    self.solver.subscale[:] = subscale_old
                return False
            if j < n - 1:
                self.solver.Commit()
        return True

    def ComputeDivergenceSource(self, v_el):
        """Nodal ∇·u at the end of the substep in low-Mach problems. The gas is left with the state at that time."""
        T = self.solver.FinalizeSubstep(None)
        self.solver.UpdateProperties(T)
        self.solver._InterpolateSource(self.factors[1])
        return self.gas.ComputeDivergenceSource(T, v_el, self.solver.GetFixedRate())

    def Commit(self):
        self.solver.Commit()
