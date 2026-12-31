import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils

xp = None


class VectorizedScalarTransport:
    """
    Explicit P1 transport of a batch of passive scalars: dc/dt + u·∇c - ∇·((D + nu_t/Sc_t)∇c) = 0.

    The scalars are stored in the last axis of the arrays, c[node, scalar], and share the convective operator. They
    follow the protocol of VectorizedThermalSolver: BeginSubstep -> (ComputeStage -> EvaluateStage) x n_stages ->
    FinalizeSubstep -> Commit, and are only modified by Commit.

    - "fct" true (recommended): bounded FEM-FCT scheme, it requires SSPRK3.
    - "fct" false: OSS stabilization, as in the temperature equation. It is not bounded.

    - "conservative_form" true: adds (c - c_ref)·∇·u. The mass of a closed domain is conserved exactly, but as the
      velocity is not exactly divergence-free the bounds are not, even with FCT.
    - "conservative_form" false (default): FCT is strictly bounded, but the mass is not conserved exactly.
    """

    def __init__(self, settings, DN, volumes, connectivity, h, n_nodes):
        global xp
        xp = cfd_utils.xp

        settings.ValidateAndAssignDefaults(self.GetDefaultSettings())
        self.fct = settings["fct"].GetBool()
        self.conservative_form = settings["conservative_form"].GetBool()
        self.max_fourier = settings["max_fourier_number"].GetDouble()
        self.turbulent_schmidt = settings["turbulent_schmidt_number"].GetDouble()
        precision = cfd_utils.PRECISION
        scalars = list(settings["scalars"].values())
        for scalar in scalars:
            scalar.ValidateAndAssignDefaults(self.GetDefaultScalarSettings())
        self.D = xp.asarray([scalar["diffusivity"].GetDouble() for scalar in scalars], dtype=precision)
        self.reference = xp.asarray([scalar["reference_value"].GetDouble() for scalar in scalars], dtype=precision)

        self.cfd_utils = cfd_utils.CFDUtils()
        self.DN, self.volumes, self.h = (xp.asarray(a, dtype=precision) for a in (DN, volumes, h))
        self.connectivity = xp.asarray(connectivity, dtype=xp.int32)
        self.n_elem, self.n_in_el, self.dim = self.DN.shape
        self.n_nodes, self.n_scalars = n_nodes, len(scalars)
        self.nu_t = None

        self.lumped_mass = self._Assemble(xp.repeat((self.volumes / self.n_in_el)[:, None], self.n_in_el, axis=1))
        self.M_e = self.cfd_utils.GetElementalMassMatrix(self.dim)
        shape = (n_nodes, self.n_scalars)
        self.c = xp.zeros(shape, dtype=precision)
        self.c_stage = xp.empty(shape, dtype=precision)
        self.c_new = xp.empty(shape, dtype=precision)
        self.rates = []

        if self.fct:
            self._InitializeFCT()

    @classmethod
    def GetDefaultSettings(cls):
        return KM.Parameters("""{
            "fct" : true,
            "conservative_form" : false,
            "max_fourier_number" : 0.2,
            "turbulent_schmidt_number" : 0.85,
            "scalars" : []
        }""")

    @classmethod
    def GetDefaultScalarSettings(cls):
        return KM.Parameters("""{
            "variable_name" : "",
            "diffusivity" : 0.0,
            "reference_value" : 0.0
        }""")

    def _Assemble(self, elemental_values):
        """Assemble (n_elem, n_node, ...) contributions."""
        out = xp.zeros((self.n_nodes, *elemental_values.shape[2:]), dtype=cfd_utils.PRECISION)
        self.cfd_utils.AssembleVector(self.connectivity, elemental_values, out)
        return out

    # ------------------------------------------------------------------
    # Problem data
    # ------------------------------------------------------------------
    def SetScalars(self, c):
        self.c[:] = xp.asarray(c, dtype=cfd_utils.PRECISION)

    def SetDirichlet(self, is_fixed, old_values, new_values):
        """All the arguments have shape (n_nodes, n_scalars). The values of the free entries are not used."""
        self.fixed = xp.nonzero(xp.asarray(is_fixed))
        self.fixed_old = xp.asarray(old_values, dtype=cfd_utils.PRECISION)[self.fixed]
        self.fixed_new = xp.asarray(new_values, dtype=cfd_utils.PRECISION)[self.fixed]

    def ApplyDirichlet(self, c, time_factor):
        c[self.fixed] = (1.0 - time_factor) * self.fixed_old + time_factor * self.fixed_new

    # ------------------------------------------------------------------
    # Time step
    # ------------------------------------------------------------------
    def ComputeMaximumDeltaTime(self, u_el):
        D_max = xp.max(self.D)
        if self.nu_t is not None:
            D_max = D_max + self.nu_t / self.turbulent_schmidt
        rate = float(xp.max(D_max / self.h**2))
        max_dt = self.max_fourier / rate if rate > 0.0 else math.inf
        if self.fct: # Maximum principle of the forward Euler low order solution
            K_convection = self._ComputeFCTConvection(u_el)
            indptr, columns, rows, transposed = self.graph
            for s in range(self.n_scalars):
                K = K_convection + self.D[s] * self.K_diffusion
                off_diagonal = K + xp.maximum(xp.maximum(-K, -K[transposed]), 0.0)
                off_diagonal[rows == columns] = 0.0
                row_sum = xp.zeros(self.n_nodes, dtype=cfd_utils.PRECISION)
                self.cfd_utils.AssembleVector(rows, off_diagonal, row_sum)
                rate = float(xp.max(row_sum / self.lumped_mass))
                if rate > 0.0:
                    max_dt = min(max_dt, 1.0 / rate)
        return max_dt

    # ------------------------------------------------------------------
    # OSS stabilization
    # ------------------------------------------------------------------
    def _ComputeConvectiveOperator(self, c_el, u_el):
        """u·∇c at the nodes of each element, and ∇c."""
        grad_c = xp.matmul(c_el.swapaxes(1, 2), self.DN) # (n_elem, n_scalars, n_dim)
        return xp.matmul(u_el, grad_c.swapaxes(1, 2)), grad_c

    def _ComputeResidual(self, c, u_el):
        c_el = xp.take(c, self.connectivity, axis=0)
        conv, grad_c = self._ComputeConvectiveOperator(c_el, u_el)

        # -(∇w, D∇c)
        D = self.D[None, :] if self.nu_t is None else self.D[None, :] + (self.nu_t / self.turbulent_schmidt)[:, None]
        res = -xp.matmul(self.DN, (D[:, :, None] * grad_c).swapaxes(1, 2))

        # -(u·∇w, tau·(u·∇c - xi))
        beta = xp.matmul(self.M_e, self.tau[:, None, :] * (conv - self.xi_el))
        res -= xp.matmul(xp.matmul(self.DN, u_el.swapaxes(1, 2)), beta)

        # -(w, u·∇c + (c - c_ref)·∇·u)
        if self.conservative_form:
            div_u = self.cfd_utils.ComputeElementalDivergence(self.DN, u_el)
            conv += (c_el - self.reference) * div_u[:, None, None]
        res -= xp.matmul(self.M_e, conv)
        res *= self.volumes[:, None, None]
        return self._Assemble(res)

    def _ComputeStabilization(self, u_el, dt):
        """tau and projection of the convective term, frozen during the substep."""
        u_mean = self.cfd_utils.ComputeElementalMean(u_el)
        u_h = xp.max(xp.abs(xp.matmul(self.DN, u_mean[:, :, None])[:, :, 0]), axis=1)
        D = self.D[None, :] if self.nu_t is None else self.D[None, :] + (self.nu_t / self.turbulent_schmidt)[:, None]
        self.tau = 1.0 / xp.maximum(2.0 * u_h[:, None] + 4.0 * D / self.h[:, None]**2, 1.0e-3 / dt)
        conv, _ = self._ComputeConvectiveOperator(xp.take(self.c, self.connectivity, axis=0), u_el)
        xi = self._Assemble(xp.matmul(self.M_e, conv) * self.volumes[:, None, None])
        xi /= self.lumped_mass[:, None]
        self.xi_el = xp.take(xi, self.connectivity, axis=0)

    # ------------------------------------------------------------------
    # Flux-corrected transport, see VectorizedThermalSolver
    # ------------------------------------------------------------------
    def _InitializeFCT(self):
        self.graph, self.csr_indices = self.cfd_utils.ComputeSymmetricGraph(self.connectivity, self.n_nodes)
        self.M_c = self._AssembleCSR(self.volumes[:, None, None] * self.M_e)
        self.K_diffusion = self._AssembleCSR(-self.volumes[:, None, None] * xp.matmul(self.DN, self.DN.swapaxes(1, 2)))

    def _AssembleCSR(self, values_el):
        values = xp.zeros(self.graph[1].shape[0], dtype=cfd_utils.PRECISION)
        self.cfd_utils.AssembleVector(self.csr_indices, values_el.ravel(), values)
        return values

    def _ComputeFCTConvection(self, u_el):
        """Part of the transport operator that is common to all the scalars, including the turbulent diffusion."""
        ones = xp.ones(self.n_elem, dtype=cfd_utils.PRECISION)
        D_t = xp.zeros_like(ones) if self.nu_t is None else self.nu_t / self.turbulent_schmidt
        return self._AssembleCSR(self.volumes[:, None, None] * self.cfd_utils.ComputeTransportMatrix(self.DN, u_el, ones, D_t, self.conservative_form))

    def _ComputeFCTForwardEuler(self, c, u_el, time_factor):
        """Bounded forward Euler step of size dt."""
        K_convection = self._ComputeFCTConvection(u_el)
        c_rel = c - self.reference
        operators = [K_convection + self.D[s] * self.K_diffusion for s in range(self.n_scalars)]
        high, low = xp.empty_like(c), xp.empty_like(c)
        for s, K in enumerate(operators):
            high[:, s], low[:, s] = self.cfd_utils.ComputeFCTLowOrderRate(self.graph, K, xp.ascontiguousarray(c_rel[:, s]))

        inverse_mass = (1.0 / self.lumped_mass)[:, None]
        c_low = c + self.dt * inverse_mass * low
        rate = inverse_mass * high
        # The fluxes and bounds of the fixed nodes need their imposed evolution
        self.ApplyDirichlet(c_low, time_factor)
        t_0, t_1 = self.time_factors
        rate[self.fixed] = (self.fixed_new - self.fixed_old) * ((t_1 - t_0) / self.dt)
        c_low -= self.reference

        correction = xp.empty_like(c)
        for s, K in enumerate(operators):
            correction[:, s] = self.cfd_utils.ComputeFCTCorrection(self.graph, K, self.M_c,
                *(xp.ascontiguousarray(a[:, s]) for a in (c_rel, rate, c_low)), self.lumped_mass / self.dt)
        result = c_low + self.dt * inverse_mass * correction + self.reference
        self.ApplyDirichlet(result, time_factor)
        return result

    # ------------------------------------------------------------------
    # Runge-Kutta substep
    # ------------------------------------------------------------------
    def BeginSubstep(self, u_el, dt, time_factor_old, time_factor_new, tableau):
        self.dt = dt
        self.time_factors = (time_factor_old, time_factor_new)
        self.A, self.b, self.t = tableau
        self.rates = [None] * len(self.b)
        if self.fct and tuple(self.t) != (0.0, 1.0, 0.5):
            raise ValueError("The 'fct' option of the scalar transport requires the SSPRK3 time scheme.")
        if not self.fct:
            self._ComputeStabilization(u_el, dt)

    def ComputeStage(self, i):
        self.c_stage[:] = self.c
        if self.fct: # Shu-Osher form of SSPRK3
            if i > 0:
                weight = (1.0, 0.25)[i - 1]
                self.c_stage *= 1.0 - weight
                self.c_stage += weight * self.rates[i - 1]
        else:
            for a_ij, rate in zip(self.A[i], self.rates):
                if a_ij != 0.0:
                    self.c_stage += (self.dt * a_ij) * rate
        t_0, t_1 = self.time_factors
        self.ApplyDirichlet(self.c_stage, t_0 + self.t[i] * (t_1 - t_0))
        return self.c_stage

    def EvaluateStage(self, i, u_el):
        if self.fct:
            t_0, t_1 = self.time_factors
            self.rates[i] = self._ComputeFCTForwardEuler(self.c_stage, u_el, t_0 + min(self.t[i] + 1.0, 1.0) * (t_1 - t_0))
        else:
            self.rates[i] = self._ComputeResidual(self.c_stage, u_el) / self.lumped_mass[:, None]

    def FinalizeSubstep(self):
        """Compute the new values. Returns False if they are not finite, so the substep must be repeated."""
        if self.fct:
            self.c_new[:] = self.c / 3.0 + (2.0 / 3.0) * self.rates[2]
        else:
            self.c_new[:] = self.c
            for b_i, rate in zip(self.b, self.rates):
                self.c_new += (self.dt * b_i) * rate
        self.ApplyDirichlet(self.c_new, self.time_factors[1])
        return bool(xp.all(xp.isfinite(self.c_new)))

    def Commit(self):
        self.c, self.c_new = self.c_new, self.c


class ScalarModelPartInterface:
    """Kratos side of the scalar transport: each scalar is a nodal variable with historical database."""

    @staticmethod
    def GetVariables(settings):
        return [KM.KratosGlobals.GetVariable(scalar["variable_name"].GetString()) for scalar in settings["scalars"].values()]

    def __init__(self, model_part, settings, solver):
        self.solver = solver
        self.nodes = model_part.Nodes
        self.variables = self.GetVariables(settings)
        adaptor = KM.TensorAdaptors.HistoricalVariableTensorAdaptor
        self.adaptors = [adaptor(self.nodes, variable, 0) for variable in self.variables]
        self.adaptors_n = [adaptor(self.nodes, variable, 1) for variable in self.variables]
        self.is_fixed = None

    def CollectStepData(self):
        if self.is_fixed is None: # As for the velocity, the fixity is assumed not to change in time
            fixity_adaptor = KM.TensorAdaptors.FixityTensorAdaptor(self.nodes, self.variables)
            fixity_adaptor.CollectData()
            self.is_fixed = np.array(fixity_adaptor.data, dtype=bool).reshape((len(self.nodes), len(self.variables)))
        old, new = (np.stack([self._Collect(a) for a in adaptors], axis=1) for adaptors in (self.adaptors_n, self.adaptors))
        self.solver.SetScalars(old)
        self.solver.SetDirichlet(self.is_fixed, old, new)

    @staticmethod
    def _Collect(adaptor):
        adaptor.CollectData()
        return np.array(adaptor.data)

    def StoreStepData(self):
        for adaptor, values in zip(self.adaptors, cfd_utils.asnumpy(self.solver.c).T):
            adaptor.data = values.astype(np.float64)
            adaptor.StoreData()
