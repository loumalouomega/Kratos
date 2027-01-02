import sys

# Importing the Kratos Library
import KratosMultiphysics

# Import applications
import KratosMultiphysics.StructuralMechanicsApplication as KratosSMA
import KratosMultiphysics.ConvectionDiffusionApplication as ConvDiff

# Importing the base class
from KratosMultiphysics.python_solver import PythonSolver

def CreateSolver(main_model_part, custom_settings):
    return CoupledThermoMechanicalSolver(main_model_part, custom_settings)

class CoupledThermoMechanicalSolver(PythonSolver):

    @classmethod
    def GetDefaultParameters(cls):

        # "drying_solver_settings" is optional. They are the settings of other convection-diffusion solver, with the water content of the concrete as the unknown and NonlinearHeatElement. It is solved
        # after the thermal one, and it calculates RELATIVE_HUMIDITY too, for the structural laws with creep and shrinkage.
        # Its materials need other "properties_id" than the ones of the thermal solver, because each one has its own DIFFUSION_LAW
        # "metallurgy_settings" is optional too. They are the settings of MetallurgicalPhasesUtility of the ConstitutiveLawsApplication, for the phases of the steels. They are calculated after the temperature
        default_settings = KratosMultiphysics.Parameters("""
        {
            "solver_type" : "ThermoMechanicallyCoupled",
            "domain_size" : -1,
            "echo_level": 0,
            "structural_solver_settings": {
                "solver_type": "Static",
                "model_part_name"                 : "Structure",
                "domain_size"                     : 2,
                "echo_level"                      : 1,
                "analysis_type"                   : "non_linear",
                "model_import_settings": {
                    "input_type": "mdpa",
                    "input_filename": "unknown_name"
                },
            "material_import_settings"        : {
                "materials_filename" : "StructuralMaterials.json"
            }
            },
            "thermal_solver_settings": {
                "solver_type": "Transient",
                "analysis_type": "linear",
                "model_import_settings": {
                    "input_type": "use_input_model_part"
                },
                "material_import_settings": {
                        "materials_filename": "ThermalMaterials.json"
                }
            },
            "drying_solver_settings": {},
            "metallurgy_settings": {},
            "time_integration_method": "implicit"
        }
        """)

        default_settings.AddMissingParameters(super().GetDefaultParameters())
        return default_settings

    def __init__(self, model, custom_settings):

        super(CoupledThermoMechanicalSolver, self).__init__(model, custom_settings)

        ## Get domain size
        self.domain_size = self.settings["domain_size"].GetInt()

        from KratosMultiphysics.StructuralMechanicsApplication import python_solvers_wrapper_structural
        self.structural_solver = python_solvers_wrapper_structural.CreateSolverByParameters(self.model, self.settings["structural_solver_settings"],"OpenMP")

        from KratosMultiphysics.ConvectionDiffusionApplication import python_solvers_wrapper_convection_diffusion
        self.thermal_solver = python_solvers_wrapper_convection_diffusion.CreateSolverByParameters(self.model,self.settings["thermal_solver_settings"],"OpenMP")

        self.drying_solver = None
        if self.settings["drying_solver_settings"].Has("solver_type"):
            drying_settings = self.settings["drying_solver_settings"]
            if not drying_settings.Has("model_part_name"): drying_settings.AddString("model_part_name", "DryingModelPart")
            if not drying_settings.Has("convection_diffusion_variables"): drying_settings.AddValue("convection_diffusion_variables", KratosMultiphysics.Parameters("{}"))
            if not drying_settings["convection_diffusion_variables"].Has("unknown_variable"): drying_settings["convection_diffusion_variables"].AddString("unknown_variable", "WATER_CONTENT")
            for variable in ("volume_source_variable", "surface_source_variable", "convection_variable"):
                # By default, the sources and the velocity of the heat are not the ones of the water
                if not drying_settings["convection_diffusion_variables"].Has(variable): drying_settings["convection_diffusion_variables"].AddString(variable, "")
            self.drying_solver = python_solvers_wrapper_convection_diffusion.CreateSolverByParameters(self.model, drying_settings, "OpenMP")
        self.metallurgical_phases = None
        self.has_metallurgy = len(list(self.settings["metallurgy_settings"].keys())) > 0
        self.diffusion_solvers = [solver for solver in (self.thermal_solver, self.drying_solver) if solver is not None]

        solver_type = self.settings["structural_solver_settings"]["solver_type"].GetString()
        self.is_dynamic = solver_type == "dynamic"

    def AddVariables(self):
        # Import the structural and thermal solver variables. Then merge them to have them in both structural and thermal solvers.
        self.structural_solver.AddVariables()
        self.thermal_solver.AddVariables()
        if self.drying_solver is not None:
            self.drying_solver.AddVariables()
            self.drying_solver.main_model_part.AddNodalSolutionStepVariable(KratosMultiphysics.RELATIVE_HUMIDITY)
            KratosMultiphysics.MergeVariableListsUtility().Merge(self.structural_solver.main_model_part, self.drying_solver.main_model_part)
        if self.has_metallurgy:
            from KratosMultiphysics.ConstitutiveLawsApplication import MetallurgicalPhasesUtility
            MetallurgicalPhasesUtility.AddVariables(self.structural_solver.main_model_part)
        KratosMultiphysics.MergeVariableListsUtility().Merge(self.structural_solver.main_model_part, self.thermal_solver.main_model_part)
        if self.drying_solver is not None: KratosMultiphysics.MergeVariableListsUtility().Merge(self.structural_solver.main_model_part, self.drying_solver.main_model_part)

    def ImportModelPart(self):
        # Call the structural solver to import the model part from the mdpa
        self.structural_solver.ImportModelPart()

    def PrepareModelPart(self):
        self.structural_solver.PrepareModelPart()

        # Save the convection diffusion settings. All the solvers share the ProcessInfo
        self.convection_diffusion_settings = [solver.main_model_part.ProcessInfo.GetValue(KratosMultiphysics.CONVECTION_DIFFUSION_SETTINGS) for solver in self.diffusion_solvers]
        self.time_integration_parameters = {}

        # Here the structural model part is cloned to be thermal model part so that the nodes are shared
        modeler = KratosMultiphysics.ConnectivityPreserveModeler()
        element_name, condition_name = ("EulerianConvDiff2D", "ThermalFace2D2N") if self.domain_size == 2 else ("EulerianConvDiff3D", "ThermalFace3D3N")
        for solver in self.diffusion_solvers:
            modeler.GenerateModelPart(self.structural_solver.main_model_part, solver.main_model_part, element_name, condition_name)
            self._Activate(solver)
            solver.PrepareModelPart()

    def _Activate(self, solver):
        """Set the values of the ProcessInfo that are different in each diffusion solver"""
        index = self.diffusion_solvers.index(solver)
        process_info = solver.main_model_part.ProcessInfo
        process_info.SetValue(KratosMultiphysics.CONVECTION_DIFFUSION_SETTINGS, self.convection_diffusion_settings[index])
        for variable, value in self.time_integration_parameters.get(index, []): process_info[variable] = value

    def AddDofs(self):
        self.structural_solver.AddDofs()
        for solver in self.diffusion_solvers: solver.AddDofs()

    def AdaptMesh(self):
        pass

    def GetComputingModelPart(self):
        return self.structural_solver.GetComputingModelPart()

    def GetOutputVariables(self):
        pass

    def GetMinimumBufferSize(self):
        buffer_size_fluid = self.structural_solver.GetMinimumBufferSize()
        buffer_size_thermal = max(solver.GetMinimumBufferSize() for solver in self.diffusion_solvers)
        return max(buffer_size_fluid, buffer_size_thermal)

    def Initialize(self):
        self.structural_solver.Initialize()
        for index, solver in enumerate(self.diffusion_solvers):
            self._Activate(solver)
            solver.Initialize()
            variables = (KratosMultiphysics.TIME_INTEGRATION_THETA, KratosMultiphysics.DYNAMIC_TAU, KratosMultiphysics.STATIONARY)
            self.time_integration_parameters[index] = [(variable, solver.main_model_part.ProcessInfo[variable]) for variable in variables]

        if self.has_metallurgy:
            from KratosMultiphysics.ConstitutiveLawsApplication import MetallurgicalPhasesUtility
            self.metallurgical_phases = MetallurgicalPhasesUtility(self.thermal_solver.main_model_part, self.settings["metallurgy_settings"])

    def Clear(self):
        (self.structural_solver).Clear()
        for solver in self.diffusion_solvers: solver.Clear()

    def Check(self):
        (self.structural_solver).Check()
        for solver in self.diffusion_solvers:
            self._Activate(solver)
            solver.Check()

    def SetEchoLevel(self, level):
        (self.structural_solver).SetEchoLevel(level)
        for solver in self.diffusion_solvers: solver.SetEchoLevel(level)

    def AdvanceInTime(self, current_time):
        #NOTE: the cloning is done ONLY ONCE since the nodes are shared
        new_time = self.structural_solver.AdvanceInTime(current_time)
        return new_time

    def InitializeSolutionStep(self):
        pass

    def Predict(self):
        pass

    def SolveSolutionStep(self):
        self._Activate(self.thermal_solver)
        self.thermal_solver.InitializeSolutionStep()
        self.thermal_solver.Predict()

        KratosMultiphysics.Logger.PrintInfo("\t" + "Solving THERMAL part...")
        thermal_is_converged = self.thermal_solver.SolveSolutionStep()

        if self.metallurgical_phases is not None: self.metallurgical_phases.Calculate()

        drying_is_converged = True
        if self.drying_solver is not None:
            self._Activate(self.drying_solver)
            self.drying_solver.InitializeSolutionStep()
            self.drying_solver.Predict()
            KratosMultiphysics.Logger.PrintInfo("\t" + "Solving DRYING part...")
            drying_is_converged = self.drying_solver.SolveSolutionStep()
            ConvDiff.NonlinearHeatUtility.CalculateNodalHumidity(self.drying_solver.GetComputingModelPart())

        self.structural_solver.InitializeSolutionStep()

        self.structural_solver.Predict()

        KratosMultiphysics.Logger.PrintInfo("\t" + "Solving STRUCTURAL part...")
        solid_is_converged = self.structural_solver.SolveSolutionStep()

        self.RemoveConvectiveVelocity()

        return solid_is_converged and thermal_is_converged and drying_is_converged

    def FinalizeSolutionStep(self):
        self.structural_solver.FinalizeSolutionStep()
        for solver in self.diffusion_solvers:
            self._Activate(solver)
            solver.FinalizeSolutionStep()

    def RemoveConvectiveVelocity(self):
        if self.is_dynamic:
            KratosMultiphysics.VariableUtils().CopyModelPartNodalVar(KratosMultiphysics.VELOCITY, KratosMultiphysics.MESH_VELOCITY, self.thermal_solver.GetComputingModelPart(), self.thermal_solver.GetComputingModelPart(), 0)