import numpy as np

import KratosMultiphysics
import KratosMultiphysics.GeoMechanicsApplication as KratosGeo
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_U_Pw_solver import UPwSolver


def CreateSolver(model, custom_settings):
    return UPwTSolver(model, custom_settings)


def CalculateWaterViscosity(temperature):
    """In Pa s, with the temperature in degrees Celsius. Vogel's law, with the usual coefficients for water"""
    return 2.414e-5 * 10.0**(247.8 / (temperature + 133.15))


def CreateWaterViscosityTable(reference_viscosity=None, minimum=0.0, maximum=150.0, number_of_intervals=150):
    """Table of viscosity and temperature for the properties. reference_viscosity is the one at 20 degrees in the units of the model"""
    factor = reference_viscosity / CalculateWaterViscosity(20.0) if reference_viscosity else 1.0
    table = KratosMultiphysics.PiecewiseLinearTable()
    for temperature in np.linspace(minimum, maximum, number_of_intervals + 1).tolist(): table.AddRow(temperature, factor * CalculateWaterViscosity(temperature))
    return table


class UPwTSolver(UPwSolver):
    """Solver of displacement, pore pressure and temperature

    The properties of the ground need the ones of the U-Pw and of the thermal elements. The effects of the temperature are optional:
    - THERMAL_EXPANSION_COEFFICIENT_SOLID (linear) and THERMAL_EXPANSION_COEFFICIENT_WATER (linear: a third of the volumetric one)
    - A table of DYNAMIC_VISCOSITY and TEMPERATURE. "water_viscosity" adds the one of water, where DYNAMIC_VISCOSITY is the value at 20 degrees
    - CONSIDER_HEAT_ADVECTION

    "coupling_type" : "monolithic" solves everything in the same system, and "staggered" the temperature and the rest in turns until the fields do not change.
    The model only needs the U-Pw elements: the solver creates the thermal ones.
    """

    @classmethod
    def GetDefaultParameters(cls):
        this_defaults = KratosMultiphysics.Parameters("""{
            "solver_type": "geomechanics_U_Pw_T_solver",
            "coupling_type": "monolithic",
            "maximum_coupling_iterations": 30,
            "coupling_tolerance": 1.0e-6,
            "water_viscosity": false,
            "scheme_type": "Backward_Euler",
            "convergence_criterion": "all_fields_criterion",
            "temperature_relative_tolerance": 1.0e-4,
            "temperature_absolute_tolerance": 1.0e-9,
            "linear_solver_settings": {"solver_type": "LinearSolversApplication.sparse_lu"}
        }""")
        this_defaults.AddMissingParameters(super().GetDefaultParameters())
        return this_defaults

    def AddDofs(self):
        super().AddDofs()
        KratosMultiphysics.VariableUtils().AddDof(KratosMultiphysics.TEMPERATURE, self.main_model_part)

    def GetComputingModelPart(self):
        return super().GetComputingModelPart() if self.solved_model_part is None else self.solved_model_part

    def Initialize(self):
        self.ground_model_part = super().GetComputingModelPart()
        if self.settings["solution_type"].GetString().lower() not in ("quasi_static", "quasi-static"):
            raise RuntimeError("The solver with temperature is only for quasi-static problems")
        if self.settings["water_viscosity"].GetBool():
            for properties in self.main_model_part.Properties:
                if properties.Has(KratosMultiphysics.DYNAMIC_VISCOSITY):
                    properties.SetTable(KratosMultiphysics.TEMPERATURE, KratosMultiphysics.DYNAMIC_VISCOSITY, CreateWaterViscosityTable(properties[KratosMultiphysics.DYNAMIC_VISCOSITY]))

        utilities = KratosGeo.ThermalCouplingUtilities
        self.main_model_part.ProcessInfo.SetValue(KratosGeo.DT_TEMPERATURE_COEFFICIENT, 1.0)
        if self._IsStaggered():
            self.solved_model_part = self._CreateAuxiliaryModelPart("mechanical")
            utilities.CreateMechanicalModelPart(self.ground_model_part, self.solved_model_part)
            self.thermal_model_part = self._CreateAuxiliaryModelPart("thermal")
            utilities.CreateThermalModelPart(self.ground_model_part, self.thermal_model_part)
            self._CreateThermalStrategy()
        else:
            self.solved_model_part = self._CreateAuxiliaryModelPart("coupled")
            utilities.CreateCoupledModelPart(self.ground_model_part, self.solved_model_part)
            self.thermal_model_part = self.solved_model_part
        try:
            super().Initialize()
        finally:
            self.solved_model_part = None # The rest of the analysis uses the model of the user

    def InitializeSolutionStep(self):
        KratosGeo.ThermalCouplingUtilities.SynchroniseActivity(self.ground_model_part, self.thermal_model_part)
        if self._IsStaggered(): self.thermal_strategy.InitializeSolutionStep()
        super().InitializeSolutionStep()

    def Predict(self):
        if self._IsStaggered(): self.thermal_strategy.Predict()
        super().Predict()

    def SolveSolutionStep(self):
        if not self._IsStaggered(): return super().SolveSolutionStep()
        fields = self._GetFields()
        for iteration in range(1, self.settings["maximum_coupling_iterations"].GetInt() + 1):
            self.coupling_iterations = iteration
            converged = self.thermal_strategy.SolveSolutionStep() and super().SolveSolutionStep()
            if not converged: return False
            previous, fields = fields, self._GetFields()
            change = max(np.linalg.norm(new - old) / max(np.linalg.norm(new), 1.0e-30) for new, old in zip(fields, previous))
            KratosMultiphysics.Logger.PrintInfo("GeoMechanics_U_Pw_T_Solver", "Coupling iteration", iteration, "relative change", change)
            if change <= self.settings["coupling_tolerance"].GetDouble(): return True
        return False

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        if self._IsStaggered(): self.thermal_strategy.FinalizeSolutionStep()

    def Check(self):
        super().Check()
        if self._IsStaggered(): self.thermal_strategy.Check()

    def Clear(self):
        super().Clear()
        if self._IsStaggered(): self.thermal_strategy.Clear()

    #### Specific internal functions ####

    solved_model_part = None

    def _IsStaggered(self):
        coupling_type = self.settings["coupling_type"].GetString().lower()
        if coupling_type not in ("monolithic", "staggered"):
            raise RuntimeError(f"Undefined coupling type '{coupling_type}'. The options are 'monolithic' and 'staggered'")
        return coupling_type == "staggered"

    def _GetFields(self):
        utilities, nodes = KratosMultiphysics.VariableUtils(), self.ground_model_part.Nodes
        return [np.array(utilities.GetSolutionStepValuesVector(self.thermal_model_part.Nodes, KratosMultiphysics.TEMPERATURE, 0)),
            np.array(utilities.GetSolutionStepValuesVector(nodes, KratosMultiphysics.WATER_PRESSURE, 0)),
            np.array(utilities.GetSolutionStepValuesVector(nodes, KratosMultiphysics.DISPLACEMENT, 0, 3))]

    def _CreateAuxiliaryModelPart(self, suffix):
        name = self.main_model_part.Name + "_" + suffix
        if self.model.HasModelPart(name): self.model.DeleteModelPart(name) # Of a previous stage
        return self.model.CreateModelPart(name)

    def _CreateThermalStrategy(self):
        scheme_type = self.settings["scheme_type"].GetString().lower()
        if scheme_type == "newmark": scheme = KratosGeo.GeneralizedNewmarkTScheme(self.settings["newmark_theta"].GetDouble())
        else: scheme = KratosGeo.BackwardEulerTScheme()
        builder_and_solver = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(self._ConstructLinearSolver())
        self.thermal_strategy = KratosMultiphysics.ResidualBasedNewtonRaphsonStrategy(self.thermal_model_part, scheme, self._MakeCriterion([KratosMultiphysics.TEMPERATURE]), builder_and_solver,
            self.settings["max_iterations"].GetInt(), False, self.settings["reform_dofs_at_each_step"].GetBool(), False)
        self.thermal_strategy.SetEchoLevel(self.settings["echo_level"].GetInt())
        self.thermal_strategy.Initialize()

    def _ConstructScheme(self, scheme_type, solution_type):
        scheme = super()._ConstructScheme(scheme_type, solution_type)
        if self._IsStaggered(): return scheme
        if self.settings["rayleigh_m"].GetDouble() != 0.0 or self.settings["rayleigh_k"].GetDouble() != 0.0:
            raise RuntimeError("Rayleigh damping is only available with the staggered coupling")
        if scheme_type.lower() == "newmark":
            return KratosGeo.NewmarkQuasistaticUPwTScheme(*(self.settings["newmark_" + name].GetDouble() for name in ("beta", "gamma", "theta")))
        return KratosGeo.BackwardEulerQuasistaticUPwTScheme()

    def _ConstructConvergenceCriterion(self, convergence_criterion):
        if convergence_criterion.lower() != "all_fields_criterion": return super()._ConstructConvergenceCriterion(convergence_criterion)
        variables = [KratosMultiphysics.DISPLACEMENT, KratosMultiphysics.WATER_PRESSURE]
        return self._MakeCriterion(variables if self._IsStaggered() else variables + [KratosMultiphysics.TEMPERATURE])

    def _MakeCriterion(self, variables):
        tolerances = [(variable, *(self.settings[variable.Name().lower() + "_" + kind + "_tolerance"].GetDouble() for kind in ("relative", "absolute"))) for variable in variables]
        criterion = KratosMultiphysics.MixedGenericCriteria(tolerances)
        criterion.SetEchoLevel(self.settings["echo_level"].GetInt())
        return criterion
