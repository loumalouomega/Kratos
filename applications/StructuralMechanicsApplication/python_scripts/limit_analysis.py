from dataclasses import dataclass

import numpy as np

import KratosMultiphysics as KM


@dataclass
class LimitLoad:
    """Limit factors of the loads, for an exponent of the Norton-Hoff law"""
    exponent: float
    upper_bound: float      # Of the kinematic theorem, with the velocities of the solution
    lower_estimate: float   # Of the static theorem, with its stresses. None if there are permanent loads
    multiplier: float       # The factor in equilibrium with the stresses of the viscous material
    iterations: int


class LimitAnalysis:
    """Collapse load of a rigid-plastic structure, without the history of the loads

    The displacements of the model part are the velocities of the collapse mechanism. They minimise the dissipation of a viscous material (Norton-Hoff) with a power of the proportional loads of 1, for exponents that go from 2, a linear
    problem, to almost 1, the plastic material:

        minimise  integral W_m(e(u)) dV - F0(u)   with   F(u) = 1        K(u) du = F0 + factor F - Fint(u),   F . (u + du) = 1

    - Upper bound: the dissipation of the plastic material with the velocities, minus the power of the permanent loads F0. With quadratic elements with pressure and volumetric strain the velocities only are incompressible in a weak sense
      With the dilatancy of Drucker-Prager it is also an estimate, which tends to the limit load with the exponent, because the strains fulfil the normality rule with a penalty
    - Lower estimate: the factor of the loads, divided by the highest ratio between the stress and its limit. It is not a bound, because finite elements are only in equilibrium in a weak sense, and the criterion is only evaluated in the
      integration points

    The elements need the laws SmallStrainNortonHoff... of ConstitutiveLawsApplication, and for incompressible materials or soils with dilatancy a mixed formulation: SmallDisplacementMixedUPThetaElement... of second order. The fixed
    degrees of freedom have zero velocity.

    "volume_penalty", by unit of the strength and of the inverse of the mean strain rate, is the term PENALTY_COEFFICIENT of those elements. Without it the mechanisms that concentrate in an element change its volume in some points, and the
    upper bound can be lower than the collapse load.

    "loads_sub_model_part_list" are the sub model parts with the conditions of the proportional loads: an empty list is all the conditions. With "proportional_body_forces" the nodal VOLUME_ACCELERATION is also proportional.
    """

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "loads_sub_model_part_list" : [],
            "proportional_body_forces"  : false,
            "exponents"                 : [2.0, 1.5, 1.25, 1.12, 1.06, 1.03, 1.02, 1.01],
            "volume_penalty"            : 1.0,
            "tolerance"                 : 1.0e-7,
            "maximum_iterations"        : 100,
            "linear_solver_settings"    : {"solver_type" : "LinearSolversApplication.sparse_lu"},
            "echo_level"                : 0
        }""")

    def __init__(self, model_part, settings=None):
        import KratosMultiphysics.ConstitutiveLawsApplication as CLA
        from KratosMultiphysics.python_linear_solver_factory import ConstructSolver
        self.applications = CLA
        self.settings = settings if settings is not None else KM.Parameters("{}")
        self.settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model_part = model_part
        if model_part.NumberOfMasterSlaveConstraints() > 0: raise RuntimeError("LimitAnalysis does not support master-slave constraints")
        self.linear_solver = ConstructSolver(self.settings["linear_solver_settings"])
        self.scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
        self.builder = KM.ResidualBasedBlockBuilderAndSolver(self.linear_solver)
        self.results = []

    def Run(self):
        """Returns a LimitLoad for each exponent"""
        process_info = self.model_part.ProcessInfo
        process_info[self.applications.NORTON_HOFF_EXPONENT] = self.settings["exponents"].GetVector()[0]
        process_info[self.applications.NORTON_HOFF_REFERENCE_RATE] = 1.0
        self._Initialize()
        # With dilatancy the relation between the strains is nonlinear, and it is not possible to start with a high penalty
        has_dilatancy = any(element.Properties.Has(self.applications.DRUCKER_PRAGER_COEFFICIENT) and element.Properties[self.applications.DRUCKER_PRAGER_COEFFICIENT] > 0.0 for element in self.elements)
        self.penalties = [10.0, 10.0, 100.0, 1000.0] if has_dilatancy else [1.0e5, 1.0e5]
        process_info[self.applications.NORTON_HOFF_VOLUMETRIC_PENALTY] = self.penalties[0]
        self._SetReferenceRate(1.0)
        for count, exponent in enumerate(self.settings["exponents"].GetVector()):
            process_info[self.applications.NORTON_HOFF_EXPONENT] = exponent
            factor, iterations = self._Solve()
            if count == 0: # The mean strain rate is the reference one of the law
                for penalty in self.penalties:
                    process_info[self.applications.NORTON_HOFF_VOLUMETRIC_PENALTY] = penalty
                    dissipation, _, _ = self._CalculateResults()
                    self._SetReferenceRate(dissipation / self.total_strength)
                    factor, more_iterations = self._Solve()
                    iterations += more_iterations
            dissipation, ratio, permanent_power = self._CalculateResults()
            lower = None if self.has_permanent_loads else factor / ratio
            self.results.append(LimitLoad(exponent, dissipation - permanent_power, lower, factor, iterations))
            if self.settings["echo_level"].GetInt() > 0: KM.Logger.PrintInfo("LimitAnalysis", self.results[-1])
        return self.results

    def _SetReferenceRate(self, rate):
        self.model_part.ProcessInfo[self.applications.NORTON_HOFF_REFERENCE_RATE] = rate
        for properties in {element.Properties.Id : element.Properties for element in self.elements}.values():
            properties[KM.PENALTY_COEFFICIENT] = self.settings["volume_penalty"].GetDouble() * properties[KM.YIELD_STRESS] / rate

    def _Initialize(self):
        model_part = self.model_part
        self.scheme.Initialize(model_part)
        self.scheme.InitializeElements(model_part)
        self.scheme.InitializeConditions(model_part)
        self.builder.SetUpDofSet(self.scheme, model_part)
        self.builder.SetUpSystem(model_part)
        self.A, self.x, self.b = (KM.UblasSparseSpace().CreateEmptyMatrixPointer(), KM.UblasSparseSpace().CreateEmptyVectorPointer(), KM.UblasSparseSpace().CreateEmptyVectorPointer())
        self.builder.ResizeAndInitializeVectors(self.scheme, self.A, self.x, self.b, model_part)
        self.scheme.InitializeSolutionStep(model_part, self.A, self.x, self.b)
        self.dofs = self.builder.GetDofSet()
        for dof in self.dofs: dof.SetSolutionStepValue(0.0)
        self.solution = np.zeros(self.builder.GetEquationSystemSize())

        # Without strains the residual has the external forces
        names = self.settings["loads_sub_model_part_list"].GetStringArray()
        self.loads = list(model_part.Conditions) if len(names) == 0 else [condition for name in names for condition in model_part.GetSubModelPart(name).Conditions]
        total = self._BuildResidual()
        self._SetProportionalLoads(False)
        permanent = self._BuildResidual()
        self.load = total - permanent
        if not np.any(self.load): raise RuntimeError("LimitAnalysis: there are no proportional loads")
        self.has_permanent_loads = np.linalg.norm(permanent) > 1.0e-12 * np.linalg.norm(self.load)
        self.permanent_load = permanent
        self._SetProportionalLoads(True)

        process_info = model_part.ProcessInfo
        self.elements = [element for element in model_part.Elements if element.IsNotDefined(KM.ACTIVE) or element.Is(KM.ACTIVE)]
        self.weights = [np.array(element.CalculateOnIntegrationPoints(KM.INTEGRATION_WEIGHT, process_info)) for element in self.elements]
        self.strengths = [element.Properties[KM.YIELD_STRESS] for element in self.elements]
        self.total_strength = sum(strength * weights.sum() for strength, weights in zip(self.strengths, self.weights))

    def _SetProportionalLoads(self, are_active):
        if are_active:
            for condition, was_active in self.activity: condition.Set(KM.ACTIVE, was_active)
            for node, value in self.body_forces: node.SetSolutionStepValue(KM.VOLUME_ACCELERATION, value)
            return
        self.activity = [(condition, condition.IsNotDefined(KM.ACTIVE) or condition.Is(KM.ACTIVE)) for condition in self.loads]
        for condition in self.loads: condition.Set(KM.ACTIVE, False)
        self.body_forces = []
        if self.settings["proportional_body_forces"].GetBool():
            self.body_forces = [(node, KM.Array3(list(node.GetSolutionStepValue(KM.VOLUME_ACCELERATION)))) for node in self.model_part.Nodes]
            for node, _ in self.body_forces: node.SetSolutionStepValue(KM.VOLUME_ACCELERATION, KM.Array3([0.0, 0.0, 0.0]))

    def _BuildResidual(self):
        KM.UblasSparseSpace().SetToZeroVector(self.b)
        self.builder.BuildRHS(self.scheme, self.model_part, self.b)
        return np.array(self.b)

    def _SolveSystem(self, right_hand_side):
        for i, value in enumerate(right_hand_side.tolist()): self.b[i] = value
        KM.UblasSparseSpace().SetToZeroVector(self.x)
        self.linear_solver.PerformSolutionStep(self.A, self.x, self.b)
        return np.array(self.x)

    def _SetSolution(self, values):
        for i, value in enumerate((values - self.solution).tolist()): self.x[i] = value
        self.scheme.Update(self.model_part, self.dofs, self.A, self.x, self.b)
        self.solution = values

    def _Solve(self):
        """Newton's method with a line search. The problem is convex, so the projection of the residual in the direction decreases along it"""
        tolerance, maximum = self.settings["tolerance"].GetDouble(), self.settings["maximum_iterations"].GetInt()
        # The loads of the model are in the residual
        residual = lambda factor: self._BuildResidual() + (factor - 1.0) * self.load
        for iteration in range(1, maximum + 1):
            KM.UblasSparseSpace().SetToZeroMatrix(self.A)
            self.builder.BuildLHS(self.scheme, self.model_part, self.A)
            unbalanced = residual(0.0)
            self.builder.ApplyDirichletConditions(self.scheme, self.model_part, self.A, self.x, self.b)
            self.linear_solver.InitializeSolutionStep(self.A, self.x, self.b)
            load_solution, correction = self._SolveSystem(self.load), self._SolveSystem(unbalanced)
            self.linear_solver.FinalizeSolutionStep(self.A, self.x, self.b)
            factor = (1.0 - self.load @ (self.solution + correction)) / (self.load @ load_solution)
            direction = correction + factor * load_solution
            start, is_admissible = self.solution, abs(self.load @ self.solution - 1.0) < 1.0e-6
            decrement = direction @ (unbalanced + factor * self.load)
            if is_admissible and abs(decrement) <= tolerance * abs(factor): return factor, iteration
            self._SetSolution(start + direction)
            if is_admissible: self._SearchLine(start, direction, decrement, lambda: direction @ residual(factor))
        raise RuntimeError(f"LimitAnalysis: no convergence with the exponent {self.model_part.ProcessInfo[self.applications.NORTON_HOFF_EXPONENT]}")

    def _SearchLine(self, start, direction, initial_slope, calculate_slope):
        low, high, low_slope, step = 0.0, None, initial_slope, 1.0
        for _ in range(12):
            slope = calculate_slope()
            if abs(slope) <= 0.5 * abs(initial_slope): return
            if slope > 0.0: low, low_slope = step, slope
            else: high, high_slope = step, slope
            if high is None: step = 2.0 * low
            else: step = min(max(low + (high - low) * low_slope / (low_slope - high_slope), low + 0.1 * (high - low)), high - 0.1 * (high - low))
            self._SetSolution(start + step * direction)

    def _CalculateResults(self):
        """Dissipation of the plastic material, highest ratio between the stress and the limit, and power of the permanent loads"""
        process_info, dissipation, ratio = self.model_part.ProcessInfo, 0.0, 0.0
        for element, weights, strength in zip(self.elements, self.weights, self.strengths):
            dissipation += weights @ np.array(element.CalculateOnIntegrationPoints(KM.PLASTIC_DISSIPATION, process_info))
            ratio = max(ratio, max(element.CalculateOnIntegrationPoints(self.applications.UNIAXIAL_STRESS, process_info)) / strength)
        return dissipation, ratio, self.permanent_load @ self.solution
