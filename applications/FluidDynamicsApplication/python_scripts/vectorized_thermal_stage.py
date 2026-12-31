import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.analysis_stage as analysis_stage
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage
from KratosMultiphysics.FluidDynamicsApplication.vectorized_thermal_solver import VectorizedThermalSolver, ThermalModelPartInterface

xp = None


class VectorizedThermalStage(analysis_stage.AnalysisStage):
    """
    Explicit solution of the temperature equation with zero or prescribed velocity.

    The convective velocity is read from the nodal VELOCITY, which processes can set at each time step. The
    substepping, retry and data-transfer patterns are those of VectorizedCFDStage.
    """

    def __init__(self, model, project_parameters):
        problem_data = project_parameters["problem_data"]
        precision = problem_data["precision"].GetString() if problem_data.Has("precision") else "float64"
        parallel_type = problem_data["parallel_type"].GetString() if problem_data.Has("parallel_type") else "open_mp"
        cfd_utils.configure(parallel_type, precision)
        global xp
        xp = cfd_utils.xp

        settings = project_parameters["solver_settings"]
        settings.RecursivelyValidateAndAssignDefaults(self._GetDefaultSolvingSettings())
        self.settings = settings

        model_part_name = settings["model_part_name"].GetString()
        if model_part_name == "":
            raise ValueError('Please provide the model part name as the "model_part_name" (string) parameter!')
        self.model_part = model.GetModelPart(model_part_name) if model.HasModelPart(model_part_name) else model.CreateModelPart(model_part_name)

        self.dim = settings["domain_size"].GetInt()
        if self.dim not in (2, 3):
            raise ValueError(f"Provided domain size is '{self.dim}'. Only 2 or 3 are supported.")
        self.model_part.ProcessInfo.SetValue(KM.DOMAIN_SIZE, self.dim)

        time_stepping = settings["time_stepping"]
        self.dt = time_stepping["time_step"].GetDouble()
        self.max_cfl = time_stepping["max_cfl_number"].GetDouble()
        self.increase_factor = time_stepping["cfl_number_increase_factor"].GetDouble()
        self.decrease_factor = time_stepping["cfl_number_decrease_factor"].GetDouble()
        self.dt_scale = 1.0 # Reduction applied to all the time step limits after a rejected substep
        self.max_consecutive_rejections = 50
        self.tableau = VectorizedCFDStage.GetButcherTableau(settings["time_scheme"].GetString())

        super().__init__(model, project_parameters)

    @classmethod
    def _GetDefaultSolvingSettings(cls):
        default_settings = KM.Parameters("""{
            "solver_type" : "none",
            "model_part_name" : "",
            "domain_size" : -1,
            "material_import_settings" : {
                "materials_filename" : ""
            },
            "time_stepping" : {
                "time_step" : 0.1,
                "max_cfl_number" : 0.5,
                "cfl_number_increase_factor" : 1.05,
                "cfl_number_decrease_factor" : 0.7
            },
            "time_scheme" : "RK4"
        }""")
        default_settings.AddValue("thermal_settings", VectorizedThermalSolver.GetDefaultSettings())
        return default_settings

    def _AddVariables(self):
        self.model_part.AddNodalSolutionStepVariable(KM.VELOCITY)
        ThermalModelPartInterface.AddVariables(self.model_part)
        self.model_part.SetBufferSize(2)

    def _AddDofs(self):
        ThermalModelPartInterface.AddDofs(self.model_part)

    def _PrepareModelPart(self):
        super()._PrepareModelPart()
        materials_filename = self.settings["material_import_settings"]["materials_filename"].GetString()
        if materials_filename == "":
            raise ValueError('Please provide the "materials_filename" within the "material_import_settings" block!')
        material_settings = KM.Parameters("""{"Parameters": {"materials_filename": ""}}""")
        material_settings["Parameters"]["materials_filename"].SetString(materials_filename)
        KM.ReadMaterialsUtility(material_settings, self.model)

    def _GetSimulationName(self):
        return "Vectorized Thermal Analysis"

    def GetComputingModelPart(self):
        return self.model_part

    def _AdvanceTime(self):
        self.time += self.dt # Note that this is the user defined time
        self.model_part.CloneTimeStep(self.time)
        self.model_part.ProcessInfo[KM.STEP] += 1
        return self.time

    def Initialize(self):
        super().Initialize()
        self.model_part.ProcessInfo[KM.STEP] = 0

        volume_mp = self.model_part.CreateSubModelPart("thermal_computational_model_part")
        volume_mp.AddGeometries([g.Id for g in self.model_part.Geometries if len(g) == self.dim + 1])
        connectivity_adaptor = KM.TensorAdaptors.ConnectivityIdsTensorAdaptor(volume_mp.Geometries)
        connectivity_adaptor.CollectData()
        connectivity = np.asarray(connectivity_adaptor.data).astype(np.int64) - 1 # Indices start in 0
        DN_adaptor = KM.TensorAdaptors.GeometriesTensorAdaptor(
            volume_mp.Geometries,
            KM.TensorAdaptors.GeometriesTensorAdaptor.DatumType.ShapeFunctionDerivatives,
            KM.GeometryData.IntegrationMethod.GI_GAUSS_1)
        DN_adaptor.CollectData()
        DN = np.array(DN_adaptor.data)[:, 0] # A single integration point
        volumes = np.array([g.DomainSize() for g in volume_mp.Geometries])
        h = np.mean(1.0 / np.linalg.norm(DN, axis=2), axis=1) # As in VectorizedCFDStage.ComputeH

        self.thermal = ThermalModelPartInterface(self.model, self.model_part, self.settings["thermal_settings"], DN, volumes, connectivity, h)
        self.v_adaptor = KM.TensorAdaptors.HistoricalVariableTensorAdaptor(self.model_part.Nodes, KM.VELOCITY, data_shape=[self.dim], step_index=0)
        self.v_adaptor_n = KM.TensorAdaptors.HistoricalVariableTensorAdaptor(self.model_part.Nodes, KM.VELOCITY, data_shape=[self.dim], step_index=1)

    def _GetElementalVelocity(self, adaptor):
        adaptor.CollectData()
        v = xp.asarray(adaptor.data.reshape((-1, self.dim)), dtype=cfd_utils.PRECISION)
        return xp.take(v, self.thermal.solver.connectivity, axis=0)

    def SolveSolutionStep(self):
        solver = self.thermal.solver
        self.thermal.CollectStepData()

        # The prescribed velocity is interpolated linearly within the time step, as the Dirichlet values
        u_old, u_new = self._GetElementalVelocity(self.v_adaptor_n), self._GetElementalVelocity(self.v_adaptor)
        has_velocity = bool(xp.any(u_old != 0.0)) or bool(xp.any(u_new != 0.0))
        velocity = lambda factor: (1.0 - factor) * u_old + factor * u_new if has_velocity else None

        max_dt = min(self.dt, *(solver.ComputeDiffusiveDeltaTime(u if has_velocity else None) for u in (u_old, u_new)))
        if has_velocity:
            rho_conv = max(float(xp.max(solver.ComputeConvectiveSpectralRadius(u))) for u in (u_old, u_new))
            max_dt = min(max_dt, self.max_cfl / rho_conv)

        current_time = self.time - self.dt
        n_rejections = 0
        while self.time - current_time > 1.0e-12:
            n_substeps = math.ceil((self.time - current_time) / (self.dt_scale * max_dt))
            substep_dt = (self.time - current_time) / n_substeps
            factor_old = 1.0 - (self.time - current_time) / self.dt
            factor_new = factor_old + substep_dt / self.dt

            solver.BeginSubstep(velocity(factor_old), substep_dt, factor_old, factor_new, self.tableau)
            for i, c_i in enumerate(self.tableau[2]):
                solver.ComputeStageTemperature(i)
                solver.EvaluateStage(i, velocity(factor_old + c_i * (factor_new - factor_old)))

            if solver.IsValid(solver.FinalizeSubstep(velocity(factor_new))):
                solver.Commit()
                current_time += substep_dt
                n_rejections = 0
                self.dt_scale = min(self.dt_scale * self.increase_factor, 1.0)
            else:
                n_rejections += 1
                if n_rejections > self.max_consecutive_rejections:
                    raise RuntimeError(f"{self.__class__.__name__}: substep rejected {n_rejections} consecutive times. "
                                       "The solution does not recover by reducing the time step; aborting.")
                self.dt_scale *= self.decrease_factor
                KM.Logger.PrintWarning(self.__class__.__name__,
                    f"Temperature is not finite or out of bounds. Repeating substep with time step factor {self.dt_scale:.3e}.")

        self.thermal.StoreStepData(velocity(1.0), self.dt)


if __name__ == "__main__":
    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KM.Parameters(parameter_file.read())
    VectorizedThermalStage(KM.Model(), parameters).Run()
