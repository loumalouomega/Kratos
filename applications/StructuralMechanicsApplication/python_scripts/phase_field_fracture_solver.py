# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics import python_linear_solver_factory as linear_solver_factory

# Import the solvers of the displacements
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_static_solver import StaticMechanicalSolver
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_implicit_dynamic_solver import ImplicitMechanicalSolver
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_explicit_dynamic_solver import ExplicitMechanicalSolver

# Other imports
import numpy as np

def CreateSolver(model, custom_settings):
    solver_type = custom_settings["mechanical_solver_type"].GetString() if custom_settings.Has("mechanical_solver_type") else "static"
    solvers = {"static": PhaseFieldStaticSolver, "implicit_dynamic": PhaseFieldImplicitDynamicSolver, "explicit_dynamic": PhaseFieldExplicitDynamicSolver}
    if solver_type not in solvers:
        raise Exception("\"mechanical_solver_type\" must be one of {}, and not \"{}\".".format(list(solvers), solver_type))
    return solvers[solver_type](model, custom_settings)

class PhaseFieldSolverMixin:
    """Fracture with a phase field, CRACK_PHASE_FIELD, which is 0 in the sound material and 1 in the crack.

    The displacements and the phase field are solved one after the other until the phase field does not change. The displacements are solved by the base class, so all its settings can be used, and the
    strategy of the solver is the one of the displacements.

    The elements with a phase field are the ones whose law is SmallStrainPhaseField...Law (ConstitutiveLawsApplication). For plane stress, use it inside of PlaneStressReduction2DLaw. The values of
    "phase_field_settings" that are parameters of the material are only used in the properties that do not have them:
        - "model": PHASE_FIELD_MODEL. "PF_CZM" (the strength is a parameter of the material), "AT1" or "AT2".
        - "length_scale": PHASE_FIELD_LENGTH_SCALE. The elements should not be larger than half of it where there are cracks.
        - "energy_split": PHASE_FIELD_ENERGY_SPLIT. By default, "rankine" with PF_CZM and "spectral" with AT1 and AT2. "hybrid_formulation": PHASE_FIELD_HYBRID_FORMULATION.
    The other ones are:
        - "irreversibility": "history_field", where the driving energy never decreases, or "bound", where the phase field never decreases. The second one minimises the real energy, but it solves more systems.
        - "staggered_tolerance": of the largest change of the phase field between two passes. "max_staggered_iterations" = 1 is the cheap method with one pass, for small steps.
        - "acceleration": "aitken" or "none". The first one needs up to three times fewer passes before the rupture, and with the second one and "bound" each pass reduces the energy.
        - "calculate_energies": after each pass. They are in GetEnergies().
        - "mesh_refinement": with PhaseFieldFractureAnalysis and linear triangles or tetrahedra, the elements where the phase field is larger than "phase_field_threshold", or the driving energy larger than
          "driving_energy_ratio" of the one that starts the damage (0.25 is half of the strength), are divided until "target_size", and the step is solved again. Without "target_size" the mesh does not change.
    """

    @classmethod
    def GetDefaultParameters(cls):
        this_defaults = KM.Parameters("""{
            "mechanical_solver_type" : "static",
            "phase_field_settings"   : {
                "model_part_name"            : "",
                "model"                      : "PF_CZM",
                "length_scale"               : 0.0,
                "energy_split"               : "",
                "hybrid_formulation"         : false,
                "irreversibility"            : "history_field",
                "staggered_tolerance"        : 1.0e-4,
                "max_staggered_iterations"   : 200,
                "acceleration"               : "aitken",
                "max_active_set_iterations"  : 50,
                "max_newton_iterations"      : 30,
                "newton_tolerance"           : 1.0e-7,
                "calculate_energies"         : false,
                "mesh_refinement"            : {
                    "target_size"                : 0.0,
                    "phase_field_threshold"      : 0.05,
                    "driving_energy_ratio"       : 0.25,
                    "max_refinements_by_step"    : 20
                },
                "linear_solver_settings"     : {
                    "solver_type"                    : "amgcl",
                    "smoother_type"                  : "ilu0",
                    "krylov_type"                    : "cg",
                    "coarsening_type"                : "aggregation",
                    "max_iteration"                  : 500,
                    "tolerance"                      : 1e-10,
                    "scaling"                        : false
                }
            }
        }""")
        this_defaults.AddMissingParameters(super().GetDefaultParameters())
        return this_defaults

    def __init__(self, model, custom_settings):
        super().__init__(model, custom_settings)
        self.phase_field_settings = self.settings["phase_field_settings"]
        # The linear solver has its own default settings
        defaults = self.GetDefaultParameters()["phase_field_settings"]
        source = self.phase_field_settings if self.phase_field_settings.Has("linear_solver_settings") else defaults
        linear_solver_settings = source["linear_solver_settings"].Clone()
        for settings in (self.phase_field_settings, defaults): settings.RemoveValue("linear_solver_settings")
        self.phase_field_settings.RecursivelyValidateAndAssignDefaults(defaults)
        self.phase_field_settings.AddValue("linear_solver_settings", linear_solver_settings)

        irreversibility = self.phase_field_settings["irreversibility"].GetString()
        if irreversibility not in ("history_field", "bound"):
            raise Exception("\"irreversibility\" must be \"history_field\" or \"bound\", and not \"{}\".".format(irreversibility))
        self.use_history = irreversibility == "history_field"
        self.use_aitken = {"none": False, "aitken": True}[self.phase_field_settings["acceleration"].GetString()]
        self.max_staggered_iterations = self.phase_field_settings["max_staggered_iterations"].GetInt()
        self.staggered_tolerance = self.phase_field_settings["staggered_tolerance"].GetDouble()
        self.staggered_iterations = 0
        self.energies = []

        name = self.phase_field_settings["model_part_name"].GetString()
        if name == "": name = self.main_model_part.Name + "PhaseField"
        self.phase_field_model_part = self.model.CreateModelPart(name) # Its elements are created in PrepareModelPart

    def AddVariables(self):
        super().AddVariables()
        self.main_model_part.AddNodalSolutionStepVariable(SMA.CRACK_PHASE_FIELD)
        self.main_model_part.AddNodalSolutionStepVariable(SMA.REACTION_CRACK_PHASE_FIELD)

    def GetMinimumBufferSize(self):
        return max(2, super().GetMinimumBufferSize())

    def PrepareModelPart(self):
        super().PrepareModelPart()
        self._CreatePhaseFieldModelPart()

    def AddDofs(self):
        super().AddDofs()
        KM.VariableUtils().AddDof(SMA.CRACK_PHASE_FIELD, SMA.REACTION_CRACK_PHASE_FIELD, self.phase_field_model_part)

    def Initialize(self):
        super().Initialize()
        self._InitializePhaseField()

    def InitializeSolutionStep(self):
        super().InitializeSolutionStep()
        self._GetPhaseFieldStrategy().InitializeSolutionStep()

    def SolveSolutionStep(self):
        nodes = self.phase_field_model_part.Nodes
        get_phase_field = lambda: np.array(KM.VariableUtils().GetSolutionStepValuesVector(nodes, SMA.CRACK_PHASE_FIELD, 0))
        self.energies = []
        values, factor, old_change = get_phase_field(), 1.0, None
        is_converged = False
        for iteration in range(1, self.max_staggered_iterations + 1):
            self.staggered_iterations = iteration
            if not super().SolveSolutionStep(): return False
            self._CalculateEnergies()

            self.phase_field_utility.TransferDrivingEnergy(self.use_history)
            is_phase_field_converged = self._SolvePhaseField()
            new_values = get_phase_field()
            change = new_values - values
            error = np.max(np.abs(change), initial=0.0)
            self._CalculateEnergies()
            if self.settings["echo_level"].GetInt() > 0:
                KM.Logger.PrintInfo("::[PhaseFieldFractureSolver]::", "Pass {}: change of the phase field {:.3e}".format(iteration, error))
            if (is_phase_field_converged and error < self.staggered_tolerance) or self.max_staggered_iterations == 1:
                is_converged = True
                break
            if self.use_aitken:
                if old_change is not None:
                    difference = change - old_change
                    factor = np.clip(-factor * old_change.dot(difference) / max(difference.dot(difference), 1.0e-300), 1.0, 10.0)
                if factor != 1.0:
                    new_values = np.clip(values + factor * change, np.minimum(values, new_values), 1.0)
                    KM.VariableUtils().SetSolutionStepValuesVector(nodes, SMA.CRACK_PHASE_FIELD, KM.Vector(new_values), 0)
                old_change = change
            values = new_values
        if not is_converged:
            KM.Logger.PrintWarning("::[PhaseFieldFractureSolver]::", "The phase field did not converge in {} passes.".format(self.max_staggered_iterations))
        return is_converged

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        self._GetPhaseFieldStrategy().FinalizeSolutionStep()

    def Check(self):
        super().Check()
        self._GetPhaseFieldStrategy().Check()

    def Clear(self):
        super().Clear()
        if hasattr(self, "_phase_field_strategy"): self._phase_field_strategy.Clear()

    def GetEnergies(self):
        """The strain energy and the one of the cracks after each solution of the last step (displacements, phase field, displacements...), if "calculate_energies" is true"""
        return self.energies

    def RefineMesh(self):
        """Refines the mesh where the phase field needs it and goes back to the beginning of the step. It must be called before FinalizeSolutionStep. Returns False if it was not necessary"""
        settings = self.phase_field_settings["mesh_refinement"]
        target_size = settings["target_size"].GetDouble()
        if target_size <= 0.0: return False
        sizes = self.phase_field_utility.CalculateNodalSizes(target_size, settings["phase_field_threshold"].GetDouble(), settings["driving_energy_ratio"].GetDouble())
        if len(sizes) == 0: return False

        self.phase_field_utility.ReleaseActiveSet()
        self.main_model_part.OverwriteSolutionStepData(1, 0)
        if self.settings["move_mesh_flag"].GetBool(): KM.VariableUtils().UpdateCurrentPosition(self.main_model_part.Nodes)
        editor = SMA.SimplexMeshEditor(self.main_model_part)
        editor.RefineMesh(sizes)
        KM.Logger.PrintInfo("::[PhaseFieldFractureSolver]::", "The mesh has been refined. Nodes: {}. Minimum quality: {:.2f}".format(self.main_model_part.NumberOfNodes(), editor.GetMinimumQuality()))

        # The state of the laws must not be initialized again
        self.Clear()
        del self._phase_field_strategy
        name = self.phase_field_model_part.Name
        self.model.DeleteModelPart(name)
        self.phase_field_model_part = self.model.CreateModelPart(name)
        self._CreatePhaseFieldModelPart()
        process_info = self.main_model_part.ProcessInfo
        is_restarted = process_info[KM.IS_RESTARTED]
        process_info[KM.IS_RESTARTED] = True
        super().Initialize()
        process_info[KM.IS_RESTARTED] = is_restarted
        self._InitializePhaseField()
        return True

    #### Private functions ####

    def _InitializePhaseField(self):
        self.phase_field_utility = SMA.PhaseFieldUtility(self.GetComputingModelPart(), self.phase_field_model_part)
        self._GetPhaseFieldStrategy().SetEchoLevel(self.settings["echo_level"].GetInt() - 1)
        self._GetPhaseFieldStrategy().Initialize()

    def _CreatePhaseFieldModelPart(self):
        settings = self.phase_field_settings
        model, split = settings["model"].GetString(), settings["energy_split"].GetString()
        for properties in self.main_model_part.Properties:
            if not properties.Has(KM.CONSTITUTIVE_LAW) or not properties[KM.CONSTITUTIVE_LAW].Has(SMA.CRACK_DRIVING_ENERGY_HISTORY): continue
            if not properties.Has(SMA.PHASE_FIELD_MODEL): properties[SMA.PHASE_FIELD_MODEL] = model
            if not properties.Has(SMA.PHASE_FIELD_ENERGY_SPLIT):
                properties[SMA.PHASE_FIELD_ENERGY_SPLIT] = split if split != "" else ("rankine" if properties[SMA.PHASE_FIELD_MODEL] == "PF_CZM" else "spectral")
            if not properties.Has(SMA.PHASE_FIELD_HYBRID_FORMULATION): properties[SMA.PHASE_FIELD_HYBRID_FORMULATION] = settings["hybrid_formulation"].GetBool()
            if not properties.Has(SMA.PHASE_FIELD_LENGTH_SCALE): properties[SMA.PHASE_FIELD_LENGTH_SCALE] = settings["length_scale"].GetDouble()
        number_of_elements = SMA.PhaseFieldUtility.CreateElements(self.GetComputingModelPart(), self.phase_field_model_part)
        if number_of_elements == 0:
            raise Exception("There are not elements with a law for the phase field, like SmallStrainPhaseField3DLaw.")

    def _SolvePhaseField(self):
        """The phase field for the current driving energy"""
        strategy = self._GetPhaseFieldStrategy()
        utility = self.phase_field_utility
        if self.use_history:
            # Nothing to solve while there is no damage
            is_converged = utility.CalculateReactions() < 1.0e-10 or strategy.SolveSolutionStep()
        else:
            is_converged = False
            utility.ApplyActiveSet()
            if utility.CalculateReactions() < 1.0e-10: is_converged = utility.UpdateActiveSet() == 0
            if not is_converged:
                for _ in range(self.phase_field_settings["max_active_set_iterations"].GetInt()):
                    if not strategy.SolveSolutionStep(): break
                    if utility.UpdateActiveSet() == 0:
                        is_converged = True
                        break
        utility.LimitPhaseField()
        if not is_converged and self.settings["echo_level"].GetInt() > 0: KM.Logger.PrintWarning("::[PhaseFieldFractureSolver]::", "The equation of the phase field did not converge.")
        return is_converged

    def _CalculateEnergies(self):
        if self.phase_field_settings["calculate_energies"].GetBool(): self.energies.append(tuple(self.phase_field_utility.CalculateEnergies()))

    def _GetPhaseFieldStrategy(self):
        if not hasattr(self, "_phase_field_strategy"): self._phase_field_strategy = self._CreatePhaseFieldStrategy()
        return self._phase_field_strategy

    def _CreatePhaseFieldStrategy(self):
        settings = self.phase_field_settings
        linear_solver = linear_solver_factory.ConstructSolver(settings["linear_solver_settings"])
        builder_and_solver = KM.ResidualBasedBlockBuilderAndSolver(linear_solver)
        scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
        is_linear = all(element.Properties[SMA.PHASE_FIELD_MODEL] != "PF_CZM" for element in self.phase_field_model_part.Elements)
        if is_linear:
            return KM.ResidualBasedLinearStrategy(self.phase_field_model_part, scheme, builder_and_solver, True, False, False, False)
        tolerance = settings["newton_tolerance"].GetDouble()
        criterion = KM.DisplacementCriteria(tolerance, tolerance)
        criterion.SetEchoLevel(0)
        return KM.ResidualBasedNewtonRaphsonStrategy(self.phase_field_model_part, scheme, criterion, builder_and_solver, settings["max_newton_iterations"].GetInt(), True, False, False)

class PhaseFieldStaticSolver(PhaseFieldSolverMixin, StaticMechanicalSolver):
    pass

class PhaseFieldImplicitDynamicSolver(PhaseFieldSolverMixin, ImplicitMechanicalSolver):
    pass

class PhaseFieldExplicitDynamicSolver(PhaseFieldSolverMixin, ExplicitMechanicalSolver):
    """With one pass in each step, because the explicit strategy advances the displacements each time"""

    def __init__(self, model, custom_settings):
        super().__init__(model, custom_settings)
        self.max_staggered_iterations = 1
