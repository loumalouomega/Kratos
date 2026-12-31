import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils


class LowMachGas:
    """
    Ideal gas in the low-Mach limit: rho = P/(R·T), with a thermodynamic pressure P(t) that is uniform in space.

        rho·cp·DT/Dt = ∇·(k∇T) + Q + dP/dt
        ∇·u = S = (1/T)·DT/Dt - (1/P)·dP/dt

    In a closed domain P is given by the conservation of the mass, P = rho_mean·R·V/∫(1/T). Its derivative is the one that
    makes ∫S = 0 in the discrete problem, as otherwise the pressure problem would not have a solution.
    """

    def __init__(self, settings, solver, rho, cp):
        """solver is the VectorizedThermalSolver, and rho the constant density used by the fluid to scale the body force."""
        self.solver = solver
        self.R = settings["gas_constant"].GetDouble()
        self.P = settings["thermodynamic_pressure"].GetDouble()
        self.mean_density = settings["mean_density"].GetDouble() # Not positive: that of the first temperature field
        self.closed_domain = settings["closed_domain"].GetBool()
        self.cp = cp
        self.rho_scale = rho
        self.rho_0 = self.P / (self.R * solver.reference_temperature) # Hydrostatic density
        self.lumped_volume = 1.0 / solver.inv_lumped_volume
        self.volume = float(self.lumped_volume.sum(dtype=cfd_utils.xp.float64))
        self.dP_dt = 0.0

    @classmethod
    def GetDefaultSettings(cls):
        return KM.Parameters("""{
            "enabled" : false,
            "thermodynamic_pressure" : 101325.0,
            "gas_constant" : 287.0,
            "mean_density" : 0.0,
            "closed_domain" : true
        }""")

    def ComputePressure(self, T):
        """Thermodynamic pressure for the given nodal temperature, accumulated in double precision."""
        if not self.closed_domain:
            return self.P
        integral = float((self.lumped_volume / T).sum(dtype=cfd_utils.xp.float64))
        if self.mean_density <= 0.0:
            self.mean_density = self.P * integral / (self.R * self.volume)
        return self.mean_density * self.R * self.volume / integral

    def ComputeDensity(self, T):
        return self.ComputePressure(T) / (self.R * T)

    def Update(self, T, T_el_mean):
        """Set the state of the gas, and the heat capacity of the thermal solver, for the given temperature."""
        self.P = self.ComputePressure(T)
        self.rho = self.P / (self.R * T)
        self.rho_el = self.P / (self.R * T_el_mean)
        self.solver.rho_cp[:] = self.cp * self.rho_el
        self.solver.lumped_capacity[:] = self.cp * self.lumped_volume * self.rho
        self.solver.inv_lumped_capacity = 1.0 / self.solver.lumped_capacity

    def _ComputeFixedMaterialDerivative(self, T, u_el, fixed_rate):
        """dT/dt + u·∇T in the fixed nodes, with the lumped projection of ∇T. The second term is zero in the walls."""
        xp = cfd_utils.xp
        solver = self.solver
        u = xp.zeros((solver.n_nodes, solver.dim), dtype=cfd_utils.PRECISION)
        u[solver.connectivity] = u_el
        u_fixed = u[solver.fixed_nodes]
        if not bool(xp.any(u_fixed != 0.0)):
            return fixed_rate
        grad_T = solver.cfd_utils.ComputeElementalGradient(solver.DN, xp.take(T, solver.connectivity, axis=0))
        grad_T *= (solver.volumes / solver.n_in_el)[:, None]
        projection = xp.zeros_like(u)
        solver.cfd_utils.AssembleVector(solver.connectivity, xp.repeat(grad_T[:, None, :], solver.n_in_el, axis=1), projection)
        projection *= solver.inv_lumped_volume[:, None]
        return fixed_rate + xp.sum(u_fixed * projection[solver.fixed_nodes], axis=1)

    def ComputeDivergenceSource(self, T, u_el, fixed_rate):
        """
        Compute dP/dt and return the nodal S for the temperature T of the last Update.

        fixed_rate is dT/dt in the fixed nodes. There the heat balance gives the reaction and not DT/Dt.
        """
        xp = cfd_utils.xp
        solver = self.solver
        self.dP_dt = 0.0
        heat = solver.ComputeResidual(T, None, xp.empty_like(T)) # Conduction, sources and boundary loads
        S = heat * solver.inv_lumped_capacity / T
        S[solver.fixed_nodes] = self._ComputeFixedMaterialDerivative(T, u_el, fixed_rate) / T[solver.fixed_nodes]
        if self.closed_domain:
            # DT/Dt includes dP/dt/(rho·cp), except in the fixed nodes. Note that rho·cp·T is uniform
            work = xp.full_like(T, self.R / (self.cp * self.P))
            work[solver.fixed_nodes] = 0.0
            integrate = lambda f: float((self.lumped_volume * f).sum(dtype=xp.float64))
            self.dP_dt = integrate(S) / (self.volume / self.P - integrate(work))
            S += self.dP_dt * (work - 1.0 / self.P)
        return S

    def ComputeForce(self, T, b, gravity):
        """Force [(rho - rho_0)·g + rho·b]/rho_scale, with b the nodal BODY_FORCE."""
        rho = self.ComputeDensity(T)
        force = b * (rho / self.rho_scale)[:, None]
        for d, g in enumerate(gravity):
            force[:, d] += g * (rho - self.rho_0) / self.rho_scale
        return force
