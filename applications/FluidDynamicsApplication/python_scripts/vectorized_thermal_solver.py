import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication.python_pool as python_pool
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
from KratosMultiphysics.FluidDynamicsApplication.vectorized_material_laws import TemperatureLaw

xp = None


class VectorizedThermalSolver:
    """
    Explicit OSS-stabilized P1 solver for rho*cp*(dT/dt + u·∇T) - ∇·(k∇T) = Q.

    The class only works on plain arrays, so the same code serves the standalone thermal stage and the
    coupled CFD stage. The caller owns the Runge-Kutta loop and, for each substep, calls:

        BeginSubstep -> (ComputeStageTemperature -> EvaluateStage) x n_stages -> FinalizeSubstep

    None of these modify the accepted temperature self.T. A substep is accepted with Commit(); a rejected
    one is simply repeated from BeginSubstep.
    """

    def __init__(self, settings, DN, volumes, connectivity, h, n_nodes, rho, cp, k, n_fluid_elem=None):
        """
        rho, cp and k can be constants or elemental arrays.

        The temperature laws only apply to the first n_fluid_elem elements (all of them by default), which must have
        the same rho, cp and k. The rest are solids.
        """
        global xp
        xp = cfd_utils.xp

        settings.RecursivelyValidateAndAssignDefaults(self.GetDefaultSettings())
        self.max_fourier = settings["max_fourier_number"].GetDouble()
        self.conservative_form = settings["conservative_form"].GetBool()
        self.reference_temperature = settings["reference_temperature"].GetDouble()
        self.dynamic_subscales = settings["dynamic_subscales"].GetBool()
        self.stefan_boltzmann = settings["stefan_boltzmann_constant"].GetDouble()
        self.check_bounds = settings["temperature_bounds"]["check"].GetBool()
        self.bounds_tolerance = settings["temperature_bounds"]["tolerance"].GetDouble()
        self.discontinuity_capturing = settings["discontinuity_capturing"].GetBool()
        self.C_dc = settings["discontinuity_capturing_constant"].GetDouble()
        self.fct = settings["fct"].GetBool()
        if self.fct and (self.discontinuity_capturing or self.dynamic_subscales):
            raise ValueError("'fct' replaces the subscale stabilization: it cannot be combined with 'discontinuity_capturing' or 'dynamic_subscales'.")

        self.cfd_utils = cfd_utils.CFDUtils()
        precision = cfd_utils.PRECISION
        self.DN = xp.asarray(DN, dtype=precision)
        self.volumes = xp.asarray(volumes, dtype=precision)
        self.connectivity = xp.asarray(connectivity, dtype=xp.int32)
        self.h = xp.asarray(h, dtype=precision)
        self.n_nodes = n_nodes
        self.n_elem, self.n_in_el, self.dim = self.DN.shape

        # NumPy assembles several times faster with flat indices of its native integer type
        self.assembly_indices = self.connectivity.ravel().astype(xp.int64)

        # Material properties are stored per element
        rho, cp, k = (np.broadcast_to(np.asarray(value, dtype=float), (self.n_elem,)) for value in (rho, cp, k))
        self.rho_cp = xp.asarray(rho * cp, dtype=precision).copy()
        self.k = xp.asarray(k, dtype=precision).copy()
        self.n_fluid_elem = self.n_elem if n_fluid_elem is None else n_fluid_elem
        self.k_law = TemperatureLaw(settings["conductivity_law"], float(k[0]))
        self.rho_cp_law = TemperatureLaw(settings["specific_heat_law"], float(rho[0] * cp[0]))
        self.alpha_turbulent = None # Turbulent diffusivity of the fluid elements
        self.gas = None # State of the gas in low-Mach problems, set by VectorizedThermalCoupling

        # Lumped volume (projection) and lumped heat capacity (time derivative)
        ones = xp.ones(self.n_in_el, dtype=precision) / self.n_in_el
        lumped_volume = xp.zeros(n_nodes, dtype=precision)
        self.cfd_utils.AssembleVector(self.connectivity, self.volumes[:, None] * ones, lumped_volume)
        self.inv_lumped_volume = 1.0 / lumped_volume
        self.lumped_capacity = xp.empty(n_nodes, dtype=precision)
        self._AssembleLumpedCapacity()

        # Nodal state and Runge-Kutta storage
        self.T = xp.zeros(n_nodes, dtype=precision)
        self.T_stage = xp.empty(n_nodes, dtype=precision)
        self.T_new = xp.empty(n_nodes, dtype=precision)
        self.xi = xp.zeros(n_nodes, dtype=precision)
        self.k_rk = []

        # Elemental storage that must persist through a substep
        self.T_el = xp.empty((self.n_elem, self.n_in_el), dtype=precision)
        self.xi_el = xp.zeros((self.n_elem, self.n_in_el), dtype=precision)
        self.tau = xp.empty(self.n_elem, dtype=precision)
        if self.dynamic_subscales:
            self.subscale = xp.zeros((self.n_elem, self.n_in_el), dtype=precision)
            self.subscale_new = xp.zeros((self.n_elem, self.n_in_el), dtype=precision)

        if self.fct:
            self._InitializeFCT()

        nn = self.n_elem * self.n_in_el
        self.pool = python_pool.BufferPool(sizes=[nn, nn, nn * self.dim], xp=xp, dtype=precision)

        # Boundary conditions and source
        self.fixed_nodes = xp.zeros(0, dtype=xp.int32)
        self.T_fixed_old = xp.zeros(0, dtype=precision)
        self.T_fixed_new = xp.zeros(0, dtype=precision)
        self.faces = []
        self.source = None
        self.source_increment = None
        self.maximum_source = 0.0
        self.bounds = None

    @classmethod
    def GetDefaultSettings(cls):
        settings = KM.Parameters("""{
            "enabled" : false,
            "max_fourier_number" : 0.2,
            "conservative_form" : true,
            "reference_temperature" : 0.0,
            "dynamic_subscales" : false,
            "discontinuity_capturing" : false,
            "discontinuity_capturing_constant" : 0.7,
            "fct" : false,
            "stefan_boltzmann_constant" : 5.670374419e-8,
            "temperature_bounds" : {
                "check" : true,
                "tolerance" : 0.1
            },
            "thermal_faces" : []
        }""")
        settings.AddValue("conductivity_law", TemperatureLaw.GetDefaultSettings())
        settings.AddValue("specific_heat_law", TemperatureLaw.GetDefaultSettings())
        return settings

    @classmethod
    def GetDefaultFaceSettings(cls):
        # Same names as the ApplyThermalFaceProcess of the ConvectionDiffusionApplication, plus the imposed flux
        return KM.Parameters("""{
            "model_part_name" : "",
            "ambient_temperature" : 0.0,
            "add_ambient_radiation" : false,
            "emissivity" : 0.0,
            "add_ambient_convection" : false,
            "convection_coefficient" : 0.0,
            "heat_flux" : 0.0
        }""")

    # ------------------------------------------------------------------
    # Temperature-dependent properties
    # ------------------------------------------------------------------
    def _AssembleLumpedCapacity(self):
        self.lumped_capacity.fill(0.0)
        self._Assemble(xp.repeat((self.rho_cp * self.volumes / self.n_in_el)[:, None], self.n_in_el, axis=1), self.lumped_capacity)
        self.inv_lumped_capacity = 1.0 / self.lumped_capacity

    def UpdateProperties(self, T):
        """Evaluate the laws of the fluid elements at their mean temperature."""
        if self.k_law.is_constant and self.rho_cp_law.is_constant and self.alpha_turbulent is None and self.gas is None:
            return
        n = self.n_fluid_elem
        T_mean = xp.mean(xp.take(T, self.connectivity[:n], axis=0), axis=1)
        if self.gas is not None:
            self.gas.Update(T, T_mean)
        elif not self.rho_cp_law.is_constant:
            self.rho_cp[:n] = self.rho_cp_law.Compute(T_mean)
            self._AssembleLumpedCapacity()
            if self.fct:
                self._AssembleFCTCapacity()
        self.k[:n] = self.k_law.Compute(T_mean)
        if self.alpha_turbulent is not None:
            self.k[:n] += self.rho_cp[:n] * self.alpha_turbulent

    # ------------------------------------------------------------------
    # Problem data
    # ------------------------------------------------------------------
    def SetTemperature(self, T):
        self.T[:] = xp.asarray(T, dtype=cfd_utils.PRECISION)

    def SetDirichlet(self, node_ids, old_values, new_values):
        """Set the fixed nodes and their values at the beginning and end of the current time step."""
        self.fixed_nodes = xp.asarray(node_ids, dtype=xp.int32)
        self.T_fixed_old = xp.asarray(old_values, dtype=cfd_utils.PRECISION)
        self.T_fixed_new = xp.asarray(new_values, dtype=cfd_utils.PRECISION)

    def SetSource(self, Q, Q_old=None):
        """
        Set the nodal volumetric source at the end of the time step. An all-zero field disables it.

        Q_old is the source at the beginning of the time step, with a linear variation in between.
        """
        fields = [xp.asarray(q, dtype=cfd_utils.PRECISION) for q in (Q, Q_old) if q is not None]
        self.maximum_source = max(float(xp.max(xp.abs(q))) for q in fields)
        self.source = None
        self.source_increment = None
        if self.maximum_source > 0.0:
            self.source_new = self._IntegrateSource(fields[0])
            self.source = self.source_new
            if len(fields) == 2 and bool(xp.any(fields[1] != fields[0])):
                self.source_increment = self.source_new - self._IntegrateSource(fields[1])

    def _IntegrateSource(self, Q):
        source = self.cfd_utils.ComputeConvectiveContribution(xp.take(Q, self.connectivity, axis=0))
        source *= self.volumes[:, None]
        return source

    def _InterpolateSource(self, time_factor):
        if self.source_increment is not None:
            self.source = self.source_new - (1.0 - time_factor) * self.source_increment

    def AddFaces(self, face_connectivity, face_areas, heat_flux=0.0, convection_coefficient=0.0, emissivity=0.0, ambient_temperature=0.0):
        """
        Add a boundary with outward heat flux -k·dT/dn = heat_flux + h(T - T_inf) + eps·sigma(T^4 - T_inf^4).

        The face integrals are lumped (A/2 per node in 2D, A/3 in 3D), so they reduce to nodal areas.
        """
        face_connectivity = np.asarray(face_connectivity)
        n_in_face = face_connectivity.shape[1]
        nodal_area = np.zeros(self.n_nodes)
        np.add.at(nodal_area, face_connectivity, np.asarray(face_areas, dtype=float)[:, None] / n_in_face)
        nodes = np.unique(face_connectivity)
        self.faces.append({
            "nodes" : xp.asarray(nodes, dtype=xp.int32),
            "area" : xp.asarray(nodal_area[nodes], dtype=cfd_utils.PRECISION),
            "heat_flux" : heat_flux,
            "h" : convection_coefficient,
            "emissivity_sigma" : emissivity * self.stefan_boltzmann,
            "T_inf" : ambient_temperature
        })

    def InitializeBounds(self, minimum=None, maximum=None):
        """
        Set the reference range of the temperature-bound check.

        By default it is that of the initial field, the Dirichlet values and the ambient temperatures. A source
        or an imposed flux may legitimately heat the domain beyond it, so then only finiteness is checked.
        """
        if minimum is None or maximum is None:
            if self.source is not None or any(f["heat_flux"] != 0.0 for f in self.faces):
                self.bounds = None
                return
            # The current temperature only counts the first time: otherwise a slow drift would enlarge the range
            values = [self.T_fixed_old, self.T_fixed_new] + ([self.T] if self.bounds is None else [])
            candidates = [] if self.bounds is None else list(self.bounds)
            candidates += [float(reduction(v)) for v in values if v.size for reduction in (xp.min, xp.max)]
            candidates += [f["T_inf"] for f in self.faces if f["h"] != 0.0 or f["emissivity_sigma"] != 0.0]
            minimum, maximum = min(candidates), max(candidates)
        self.bounds = (minimum, maximum)

    # ------------------------------------------------------------------
    # Time step
    # ------------------------------------------------------------------
    def ComputeConvectiveSpectralRadius(self, u_el):
        """Elemental |u|/h, with the same definition used by the momentum equation (max_i |u_mean·∇N_i|)."""
        u_mean = self.cfd_utils.ComputeElementalMean(u_el)
        return xp.max(xp.abs(xp.matmul(self.DN, u_mean[:, :, None])[:, :, 0]), axis=1)

    def ComputeDiffusiveDeltaTime(self, u_el=None):
        """
        Maximum time step given by the Fourier number and by the (explicit) Robin and radiation loads.

        With discontinuity capturing or FCT it also depends on the velocity.
        """
        self.UpdateProperties(self.T)
        rate = self.k / (self.rho_cp * self.h**2)
        if self.discontinuity_capturing and u_el is not None:
            rate += self._ComputeMaximumCapturingConductivity(self.cfd_utils.ComputeElementalMean(u_el)) / (self.rho_cp * self.h**2)
        rate = float(xp.max(rate))
        max_dt = self.max_fourier / rate if rate > 0.0 else math.inf
        if self.fct:
            max_dt = min(max_dt, self._ComputeFCTDeltaTime(u_el))
        for f in self.faces:
            if f["h"] != 0.0 or f["emissivity_sigma"] != 0.0:
                nodes = f["nodes"]
                T_max = max(float(xp.max(xp.abs(self.T[nodes]))), abs(f["T_inf"]))
                h_eff = f["h"] + 4.0 * f["emissivity_sigma"] * T_max**3
                rate = h_eff * float(xp.max(f["area"] * self.inv_lumped_capacity[nodes]))
                max_dt = min(max_dt, self.max_fourier / rate)
        return max_dt

    def _Assemble(self, elemental_values, out):
        self.cfd_utils.AssembleVector(self.assembly_indices, elemental_values.ravel(), out)

    # ------------------------------------------------------------------
    # Spatial terms
    # ------------------------------------------------------------------
    def ComputeTau(self, rho_conv, dt):
        """tau = 1 / (rho*cp*(2|u|/h + 4*alpha/h^2)), with the same lower bound on the denominator as momentum."""
        denominator = 2.0 * self.rho_cp * rho_conv + 4.0 * self.k / self.h**2
        xp.maximum(denominator, 1.0e-3 * self.rho_cp / dt, out=denominator)
        xp.reciprocal(denominator, out=self.tau)

    def _ComputeConvectiveOperator(self, T_el, u_el, out):
        """rho*cp*(u·∇T) at the nodes of each element."""
        grad_T = self.cfd_utils.ComputeElementalGradient(self.DN, T_el, out=self.pool.Get(2, (self.n_elem, self.dim)))
        self.cfd_utils.ComputeElementalConvectiveOperator(u_el, grad_T, out=out)
        self.pool.Release(grad_T)
        out *= self.rho_cp[:, None]
        return out

    def ComputeProjection(self, T, u_el):
        """xi_i = (1/m_i)·sum_e (w_i, rho*cp*u·∇T)_e"""
        T_el = xp.take(T, self.connectivity, axis=0, out=self.T_el)
        conv = self._ComputeConvectiveOperator(T_el, u_el, self.pool.Get(0, T_el.shape))
        contribution = self.cfd_utils.ComputeConvectiveContribution(conv, out=self.pool.Get(1, T_el.shape))
        self.pool.Release(conv)
        contribution *= self.volumes[:, None]
        self.xi.fill(0.0)
        self._Assemble(contribution, self.xi)
        self.pool.Release(contribution)
        self.xi *= self.inv_lumped_volume
        xp.take(self.xi, self.connectivity, axis=0, out=self.xi_el)

    def ComputeResidual(self, T, u_el, out):
        """
        Assemble the nodal heat balance (W) at temperature T: everything but the rho*cp*dT/dt term.

        u_el can be None (pure conduction).
        """
        shape = (self.n_elem, self.n_in_el)
        T_el = xp.take(T, self.connectivity, axis=0, out=self.T_el)

        if u_el is not None and self.discontinuity_capturing:
            capturing_term = self._ComputeDiscontinuityCapturing(T_el, u_el)

        # -(∇w, k∇T)
        res = self.cfd_utils.ApplyLaplacian(self.DN, T_el, out=self.pool.Get(0, shape))
        res *= -self.k[:, None]

        if u_el is not None:
            conv = self._ComputeConvectiveOperator(T_el, u_el, self.pool.Get(1, shape))

            # -(rho*cp*u·∇w, tau*(rho*cp*u·∇T - xi)), or its dynamic subscale counterpart
            beta = conv - self.xi_el
            if self.dynamic_subscales:
                beta = -self._ComputeSubscale(beta)
            else:
                beta *= self.tau[:, None]
            beta *= self.rho_cp[:, None]
            res -= self.cfd_utils.ComputeScalarStabilization(self.DN, u_el, beta)

            # -(w, rho*cp*(u·∇T + (T - T_ref)·∇·u))
            # Note that T_ref does not alter the heat balance of a closed domain but avoids the spurious
            # source rho*cp*T_ref·∇·u that appears because stage velocities are not divergence-free
            if self.conservative_form:
                div_u = self.cfd_utils.ComputeElementalDivergence(self.DN, u_el)
                div_u *= self.rho_cp
                conv += (T_el - self.reference_temperature) * div_u[:, None]
            res -= self.cfd_utils.ComputeConvectiveContribution(conv)
            self.pool.Release(conv)

            if self.discontinuity_capturing:
                res -= capturing_term

        res *= self.volumes[:, None]
        if self.source is not None:
            res += self.source

        out.fill(0.0)
        self._Assemble(res, out)
        self.pool.Release(res)
        if self.gas is not None:
            out += self.gas.dP_dt * self.gas.lumped_volume
        self._AddBoundaryLoads(T, out)
        return out

    def _AddBoundaryLoads(self, T, out):
        """Add the lumped boundary loads evaluated at the given temperature. Nodes are unique within each boundary."""
        for f in self.faces:
            T_face = T[f["nodes"]]
            q = f["h"] * (T_face - f["T_inf"]) + f["heat_flux"]
            if f["emissivity_sigma"] != 0.0:
                q += f["emissivity_sigma"] * (T_face**4 - f["T_inf"]**4)
            out[f["nodes"]] -= f["area"] * q

    def _ComputeSubscale(self, beta):
        """theta'^{n+1} = (rho*cp/dt + 1/tau)^{-1}·(rho*cp*theta'^n/dt - beta), stored at the nodes of each element."""
        inertia = (self.rho_cp / self.dt)[:, None]
        xp.multiply(inertia, self.subscale, out=self.subscale_new)
        self.subscale_new -= beta
        self.subscale_new /= inertia + (1.0 / self.tau)[:, None]
        return self.subscale_new

    # ------------------------------------------------------------------
    # Discontinuity capturing: crosswind dissipation (Codina, 1993)
    # ------------------------------------------------------------------
    def _ComputeMaximumCapturingConductivity(self, u_mean):
        """Upper bound of k_dc: 0.5*C_dc*h*rho*cp*|u|, which is its value if the residual were the whole convective term."""
        return 0.5 * self.C_dc * self.h * self.rho_cp * xp.linalg.norm(u_mean, axis=1)

    def _ComputeDiscontinuityCapturing(self, T_el, u_el):
        """
        (∇w, k_dc (I - û⊗û) ∇T), with k_dc = 0.5*C_dc*h*|R_e|/|∇T| evaluated (frozen) at the current stage.

        R_e is the projected residual rho*cp*u·∇T - xi. The complete convective term would not vanish with the
        mesh size where the solution is smooth but unsteady, making the method first order everywhere.
        The bound of k_dc makes it possible to include it in the Fourier number before knowing its value.
        """
        grad_T = self.cfd_utils.ComputeElementalGradient(self.DN, T_el)
        residual = self._ComputeConvectiveOperator(T_el, u_el, self.pool.Get(0, T_el.shape))
        residual -= self.xi_el
        residual_norm = xp.mean(xp.abs(residual), axis=1)
        self.pool.Release(residual)

        u_mean = self.cfd_utils.ComputeElementalMean(u_el)
        k_dc = 0.5 * self.C_dc * self.h * residual_norm
        k_dc /= xp.maximum(xp.linalg.norm(grad_T, axis=1), xp.finfo(k_dc.dtype).tiny)
        k_dc = xp.minimum(k_dc, self._ComputeMaximumCapturingConductivity(u_mean))
        return self.cfd_utils.ComputeCrosswindDiffusion(self.DN, grad_T, u_mean, k_dc)

    # ------------------------------------------------------------------
    # Flux-corrected transport: linearized FEM-FCT (Kuzmin, 2009)
    # ------------------------------------------------------------------
    def _InitializeFCT(self):
        """Build the CSR graph (with the position of the transposed entries) and the consistent capacity matrix."""
        self.fct_graph, self.fct_csr_indices = self.cfd_utils.ComputeSymmetricGraph(self.connectivity, self.n_nodes)
        self.fct_capacity = xp.empty(self.fct_graph[1].shape[0], dtype=cfd_utils.PRECISION)
        self._AssembleFCTCapacity()

    def _AssembleFCTCapacity(self):
        M_e = self.cfd_utils.GetElementalMassMatrix(self.dim)
        self.fct_capacity.fill(0.0)
        capacity_el = (self.rho_cp * self.volumes)[:, None, None] * M_e
        self.cfd_utils.AssembleVector(self.fct_csr_indices, capacity_el.reshape(self.n_elem * self.n_in_el**2), self.fct_capacity)

    def _ComputeFCTOperator(self, u_el):
        if u_el is None:
            u_el = xp.zeros_like(self.DN)
        K_el = self.cfd_utils.ComputeTransportMatrix(self.DN, u_el, self.rho_cp, self.k, self.conservative_form)
        K_el *= self.volumes[:, None, None]
        K = xp.zeros_like(self.fct_capacity)
        self.cfd_utils.AssembleVector(self.fct_csr_indices, K_el.ravel(), K)
        return K

    def _ComputeFCTDeltaTime(self, u_el):
        """Largest time step for which the forward Euler low order solution satisfies the maximum principle."""
        K = self._ComputeFCTOperator(u_el)
        indptr, columns, rows, transposed = self.fct_graph
        off_diagonal = K + xp.maximum(xp.maximum(-K, -K[transposed]), 0.0)
        off_diagonal[rows == columns] = 0.0
        row_sum = xp.zeros(self.n_nodes, dtype=cfd_utils.PRECISION)
        self.cfd_utils.AssembleVector(rows, off_diagonal, row_sum)
        rate = float(xp.max(row_sum * self.inv_lumped_capacity))
        return 1.0 / rate if rate > 0.0 else math.inf

    def _ComputeFCTForwardEuler(self, T, u_el, time_factor, out):
        """
        One bounded forward Euler step of size dt from T: low order prediction plus limited antidiffusion.

        time_factor is the position inside the user time step at the end of the forward Euler step.
        """
        # The operator acts on T - T_ref, see the note about the reference temperature in ComputeResidual
        T_rel = T - self.reference_temperature
        K = self._ComputeFCTOperator(u_el)
        high, low = self.cfd_utils.ComputeFCTLowOrderRate(self.fct_graph, K, T_rel)
        loads = xp.zeros_like(T)
        if self.source is not None:
            self._Assemble(self.source, loads)
        self._AddBoundaryLoads(T, loads)

        T_low = T_rel + self.dt * self.inv_lumped_capacity * (low + loads)
        rate = self.inv_lumped_capacity * (high + loads)
        # The residual of a fixed node is its reaction: the fluxes and the bounds need the imposed evolution instead
        self.ApplyDirichlet(T_low, time_factor)
        T_low[self.fixed_nodes] -= self.reference_temperature
        rate[self.fixed_nodes] = self.GetFixedRate()
        correction = self.cfd_utils.ComputeFCTCorrection(
            self.fct_graph, K, self.fct_capacity, T_rel, rate, T_low, self.lumped_capacity / self.dt)
        out[:] = T_low + self.dt * self.inv_lumped_capacity * correction
        out += self.reference_temperature
        # The next stage is a combination of bounded states only if the fixed values are already imposed here
        self.ApplyDirichlet(out, time_factor)

    # ------------------------------------------------------------------
    # Runge-Kutta substep
    # ------------------------------------------------------------------
    def ApplyDirichlet(self, T, time_factor):
        """Overwrite the fixed values. time_factor is the position inside the user time step (0 old, 1 new)."""
        T[self.fixed_nodes] = (1.0 - time_factor) * self.T_fixed_old + time_factor * self.T_fixed_new

    def GetFixedRate(self):
        """Time derivative of the fixed values."""
        t_0, t_1 = self.time_factors
        return (self.T_fixed_new - self.T_fixed_old) * ((t_1 - t_0) / self.dt)

    def BeginSubstep(self, u_el, dt, time_factor_old, time_factor_new, tableau):
        """Compute the data frozen during the substep: tau and the lagged projection."""
        self.dt = dt
        self.time_factors = (time_factor_old, time_factor_new)
        self.A, self.b, self.c = tableau
        if self.fct and tuple(self.c) != (0.0, 1.0, 0.5):
            raise ValueError("'fct' requires the SSPRK3 time scheme.")
        if len(self.k_rk) != len(self.b):
            self.k_rk = [xp.empty(self.n_nodes, dtype=cfd_utils.PRECISION) for _ in self.b]
        self.UpdateProperties(self.T)
        if u_el is not None and not self.fct:
            self.ComputeTau(self.ComputeConvectiveSpectralRadius(u_el), dt)
            self.ComputeProjection(self.T, u_el)

    def ComputeStageTemperature(self, i):
        self.T_stage[:] = self.T
        if self.fct:
            # Convex combinations of forward Euler steps (Shu-Osher form of SSPRK3), stored in k_rk. The stage
            # times and values are those of the Butcher form, so the velocity can still be advanced with the latter
            if i > 0:
                weight = (1.0, 0.25)[i - 1]
                self.T_stage *= 1.0 - weight
                self.T_stage += weight * self.k_rk[i - 1]
        else:
            for j, a_ij in enumerate(self.A[i]):
                if a_ij != 0.0:
                    self.T_stage += (self.dt * a_ij) * self.k_rk[j]
        t_0, t_1 = self.time_factors
        self.ApplyDirichlet(self.T_stage, t_0 + self.c[i] * (t_1 - t_0))
        return self.T_stage

    def EvaluateStage(self, i, u_el):
        t_0, t_1 = self.time_factors
        self._InterpolateSource(t_0 + self.c[i] * (t_1 - t_0))
        self.UpdateProperties(self.T_stage)
        if self.fct:
            self._ComputeFCTForwardEuler(self.T_stage, u_el, t_0 + min(self.c[i] + 1.0, 1.0) * (t_1 - t_0), self.k_rk[i])
            return
        if self.gas is not None: # Update dP/dt
            self.gas.ComputeDivergenceSource(self.T_stage, u_el, self.GetFixedRate())
        self.ComputeResidual(self.T_stage, u_el, self.k_rk[i])
        self.k_rk[i] *= self.inv_lumped_capacity

    def FinalizeSubstep(self, u_el):
        self.T_new[:] = self.T
        if self.fct:
            self.T_new /= 3.0
            self.T_new += (2.0 / 3.0) * self.k_rk[2]
        else:
            for b_i, k_i in zip(self.b, self.k_rk):
                self.T_new += (self.dt * b_i) * k_i
        self.ApplyDirichlet(self.T_new, self.time_factors[1])
        if self.dynamic_subscales and u_el is not None:
            T_el = xp.take(self.T_new, self.connectivity, axis=0, out=self.T_el)
            conv = self._ComputeConvectiveOperator(T_el, u_el, self.pool.Get(1, T_el.shape))
            self._ComputeSubscale(conv - self.xi_el)
            self.pool.Release(conv)
        return self.T_new

    def IsValid(self, T):
        """Check that the temperature is finite and inside [Tmin - tol·dT, Tmax + tol·dT]."""
        T_min, T_max = cfd_utils._host_scalars(xp, xp.min(T), xp.max(T))
        if not (math.isfinite(T_min) and math.isfinite(T_max)): # Note that NaN comparisons silently return False
            return False
        if self.check_bounds and self.bounds is not None:
            # The round-off allowance only matters for an initially uniform temperature
            margin = self.bounds_tolerance * (self.bounds[1] - self.bounds[0]) + 1.0e-5 * max(map(abs, self.bounds))
            return self.bounds[0] - margin <= T_min and T_max <= self.bounds[1] + margin
        return True

    def Commit(self):
        """Accept the last computed substep."""
        self.T, self.T_new = self.T_new, self.T
        if self.dynamic_subscales:
            self.subscale, self.subscale_new = self.subscale_new, self.subscale

    # ------------------------------------------------------------------
    # Output
    # ------------------------------------------------------------------
    def ComputeReactions(self, u_el, dt_step):
        """
        Heat (W) that enters the domain through each fixed node, as the residual of the discrete heat balance.

        dt_step is the user time step, needed for the capacity term if the fixed values change in time.
        """
        self.UpdateProperties(self.T)
        if u_el is not None:
            self.ComputeProjection(self.T, u_el)
            if self.fct: # Near the wall the reaction is that of the stabilized scheme, which needs tau
                self.ComputeTau(self.ComputeConvectiveSpectralRadius(u_el), dt_step)
        self._InterpolateSource(1.0)
        if self.gas is not None:
            self.gas.ComputeDivergenceSource(self.T, u_el, (self.T_fixed_new - self.T_fixed_old) / dt_step)
        residual = self.ComputeResidual(self.T, u_el, xp.empty(self.n_nodes, dtype=cfd_utils.PRECISION))
        reactions = xp.zeros(self.n_nodes, dtype=cfd_utils.PRECISION)
        rate = (self.T_fixed_new - self.T_fixed_old) / dt_step
        reactions[self.fixed_nodes] = self.lumped_capacity[self.fixed_nodes] * rate - residual[self.fixed_nodes]
        return reactions

    def ComputeThermalEnergy(self):
        """sum_i (m·rho·cp)_i·(T_i - T_ref), accumulated in double precision."""
        return float(xp.sum(self.lumped_capacity.astype(xp.float64) * (self.T.astype(xp.float64) - self.reference_temperature)))


class ThermalModelPartInterface:
    """Kratos side of the thermal problem: variables, materials, boundary faces and data transfer with the solver."""

    @staticmethod
    def AddVariables(model_part):
        model_part.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        model_part.AddNodalSolutionStepVariable(KM.REACTION_FLUX)
        model_part.AddNodalSolutionStepVariable(KM.HEAT_FLUX)

    @staticmethod
    def AddDofs(model_part):
        KM.VariableUtils().AddDof(KM.TEMPERATURE, KM.REACTION_FLUX, model_part)

    @staticmethod
    def GetMaterialProperty(model_part, variable):
        # As in the CFD stage, properties are assumed to be defined in the property with Id 1
        properties = model_part.GetProperties(1)
        if not properties.Has(variable):
            raise Exception(f"{variable.Name()} is not found in the material properties.")
        return properties.GetValue(variable)

    @staticmethod
    def GetGeometryArrays(geometries):
        """Return DN, volumes, connectivity (starting in 0) and h of a container with linear simplices."""
        connectivity_adaptor = KM.TensorAdaptors.ConnectivityIdsTensorAdaptor(geometries)
        connectivity_adaptor.CollectData()
        connectivity = np.asarray(connectivity_adaptor.data).astype(np.int64) - 1
        DN_adaptor = KM.TensorAdaptors.GeometriesTensorAdaptor(
            geometries,
            KM.TensorAdaptors.GeometriesTensorAdaptor.DatumType.ShapeFunctionDerivatives,
            KM.GeometryData.IntegrationMethod.GI_GAUSS_1)
        DN_adaptor.CollectData()
        DN = np.array(DN_adaptor.data)[:, 0] # A single integration point
        volumes = np.array([g.DomainSize() for g in geometries])
        h = np.mean(1.0 / np.linalg.norm(DN, axis=2), axis=1) # As in VectorizedCFDStage.ComputeH
        return DN, volumes, connectivity, h

    def __init__(self, model, model_part, settings, DN, volumes, connectivity, h, solids=()):
        """
        DN, volumes, connectivity and h are those of the fluid. 'solids' is a list of (geometries, rho, cp, k)
        with the solid regions, whose elements are added after those of the fluid.
        """
        properties = [self.GetMaterialProperty(model_part, v) for v in (KM.DENSITY, KM.SPECIFIC_HEAT, KM.CONDUCTIVITY)]
        n_fluid_elem = len(volumes)
        if len(solids) > 0:
            arrays = [[cfd_utils.asnumpy(a) for a in (DN, volumes, connectivity, h)]]
            arrays += [self.GetGeometryArrays(geometries) for geometries, *_ in solids]
            DN, volumes, connectivity, h = (np.concatenate(a) for a in zip(*arrays))
            sizes = [len(a[1]) for a in arrays]
            properties = [np.repeat([fluid_value, *solid_values], sizes) for fluid_value, *solid_values in zip(properties, *(s[1:] for s in solids))]
        self.solver = VectorizedThermalSolver(settings, DN, volumes, connectivity, h, len(model_part.Nodes), *properties, n_fluid_elem=n_fluid_elem)

        for face_settings in settings["thermal_faces"].values():
            face_settings.ValidateAndAssignDefaults(VectorizedThermalSolver.GetDefaultFaceSettings())
            geometries = model.GetModelPart(face_settings["model_part_name"].GetString()).Geometries
            faces = [[node.Id - 1 for node in g] for g in geometries if len(g) == self.solver.dim]
            if len(faces) == 0:
                raise Exception(f"Thermal face model part '{face_settings['model_part_name'].GetString()}' has no face geometries.")
            areas = [g.DomainSize() for g in geometries if len(g) == self.solver.dim]
            self.solver.AddFaces(faces, areas,
                heat_flux=face_settings["heat_flux"].GetDouble(),
                convection_coefficient=face_settings["convection_coefficient"].GetDouble() if face_settings["add_ambient_convection"].GetBool() else 0.0,
                emissivity=face_settings["emissivity"].GetDouble() if face_settings["add_ambient_radiation"].GetBool() else 0.0,
                ambient_temperature=face_settings["ambient_temperature"].GetDouble())

        nodes = model_part.Nodes
        adaptor = KM.TensorAdaptors.HistoricalVariableTensorAdaptor
        self.T_adaptor = adaptor(nodes, KM.TEMPERATURE, 0)
        self.T_adaptor_n = adaptor(nodes, KM.TEMPERATURE, 1)
        self.Q_adaptor = adaptor(nodes, KM.HEAT_FLUX, 0)
        self.Q_adaptor_n = adaptor(nodes, KM.HEAT_FLUX, 1)
        self.reaction_adaptor = adaptor(nodes, KM.REACTION_FLUX, 0)
        self.nodes = nodes
        self.fixed_nodes = None

    def CollectStepData(self):
        """Read the old temperature, the fixed values and the source of the current time step."""
        if self.fixed_nodes is None: # As for the velocity, the fixity is assumed not to change in time
            fixity_adaptor = KM.TensorAdaptors.FixityTensorAdaptor(self.nodes, [KM.TEMPERATURE])
            fixity_adaptor.CollectData()
            self.fixed_nodes = np.where(np.asarray(fixity_adaptor.data).ravel())[0]

        for adaptor in (self.T_adaptor, self.T_adaptor_n, self.Q_adaptor, self.Q_adaptor_n):
            adaptor.CollectData()
        self.solver.SetTemperature(self.T_adaptor_n.data)
        self.solver.SetDirichlet(self.fixed_nodes, self.T_adaptor_n.data[self.fixed_nodes], self.T_adaptor.data[self.fixed_nodes])
        self.solver.SetSource(self.Q_adaptor.data, self.Q_adaptor_n.data)
        self.solver.InitializeBounds()

    def StoreStepData(self, u_el, dt_step):
        self.T_adaptor.data = cfd_utils.asnumpy(self.solver.T).astype(np.float64)
        self.T_adaptor.StoreData()
        self.reaction_adaptor.data = cfd_utils.asnumpy(self.solver.ComputeReactions(u_el, dt_step)).astype(np.float64)
        self.reaction_adaptor.StoreData()

    @staticmethod
    def ComputeNusseltNumber(boundary_model_part, length, delta_T, conductivity):
        """Nu = L/(k·dT)·(heat entering through the boundary)/(its area), from the reactions of the fixed nodes."""
        heat = math.fsum(node.GetSolutionStepValue(KM.REACTION_FLUX) for node in boundary_model_part.Nodes)
        area = math.fsum(geometry.DomainSize() for geometry in boundary_model_part.Geometries)
        return length / (conductivity * delta_T) * heat / area
