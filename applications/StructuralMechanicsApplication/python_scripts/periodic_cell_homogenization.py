import json
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics import python_linear_solver_factory


class PeriodicCellHomogenization:
    """Equivalent properties of a periodic cell of a solid or a plate, for one or several temperatures. See PeriodicCellHomogenizationUtility for the equations

    The settings are:
        "cell_type"              : "solid" or "plate" (periodic in X and Y)
        "symmetry_planes"        : true if the model part is the part of a solid cell between its planes of symmetry
        "void_model_part_name"   : model part with the conditions of the faces of the voids with pressure
        "mesh_tolerance"         : to find the nodes of the opposite faces, relative to the diagonal of the cell
        "temperatures"           : the properties with an accessor are evaluated with each one. Empty for a single calculation
        "reference_temperature"  : temperature without thermal strains
        "linear_solver_settings" : empty for the fastest direct solver
    """

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "cell_type"              : "solid",
            "symmetry_planes"        : false,
            "void_model_part_name"   : "",
            "mesh_tolerance"         : 1.0e-5,
            "temperatures"           : [],
            "reference_temperature"  : 0.0,
            "linear_solver_settings" : {}
        }""")

    def __init__(self, model_part, settings=None):
        self.model_part = model_part
        self.settings = settings if settings is not None else KM.Parameters("{}")
        self.settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.is_plate = self.settings["cell_type"].GetString() == "plate"
        self.temperatures = self.settings["temperatures"].GetVector()
        self.temperatures = [self.temperatures[i] for i in range(self.temperatures.Size())]
        self.reference_temperature = self.settings["reference_temperature"].GetDouble()
        if any(b <= a for a, b in zip(self.temperatures, self.temperatures[1:])): raise Exception("The \"temperatures\" must be in increasing order")
        if self.temperatures and not model_part.HasNodalSolutionStepVariable(KM.TEMPERATURE): raise Exception("The model part {} needs TEMPERATURE in its nodes".format(model_part.FullName()))

        KM.EntitiesUtilities.InitializeAllEntities(model_part)
        utility_settings = KM.Parameters("{}")
        for name in ("cell_type", "symmetry_planes", "void_model_part_name", "mesh_tolerance"): utility_settings.AddValue(name, self.settings[name])
        solver_settings = self.settings["linear_solver_settings"]
        if solver_settings.Has("solver_type"): solver = python_linear_solver_factory.ConstructSolver(solver_settings)
        else: solver = python_linear_solver_factory.CreateFastestAvailableDirectLinearSolver()
        # The solver of the core makes the factorisation in each solution
        utility_settings.AddBool("reuse_factorization", "Skyline" not in str(type(solver)) and "skyline" not in str(solver).lower())
        self.utility = SMA.PeriodicCellHomogenizationUtility(model_part, utility_settings, solver)
        self.results = []

    def Run(self):
        """Calculate for all the temperatures. The result is a dictionary for each one"""
        self.results = []
        for temperature in self.temperatures or [None]: self.results.append(self._Calculate(temperature))
        self.current_temperature = self.temperatures[-1] if self.temperatures else None
        return self.results

    def _Calculate(self, temperature):
        if temperature is not None: KM.VariableUtils().SetVariable(KM.TEMPERATURE, temperature, self.model_part.Nodes)
        self.utility.Calculate()
        utility = self.utility
        return {
            "temperature" : temperature, "stiffness" : np.array(utility.GetStiffness()), "averaged_stresses" : np.array(utility.GetAveragedStresses()), "thermal_expansion" : np.array(utility.GetThermalExpansion()),
            "pressure_coefficients" : np.array(utility.GetPressureCoefficients()), "conductivity" : np.array(utility.GetConductivity()), "density" : utility.GetDensity(), "heat_capacity" : utility.GetHeatCapacity(),
            "volume_fraction" : utility.GetVolumeFraction()}

    @staticmethod
    def GetEngineeringConstants(stiffness):
        """Constants of an orthotropic material in the axes of the cell, from its 3x3 or 6x6 stiffness. NU_ij is the contraction in j with a stress in i"""
        compliance = np.linalg.inv(stiffness)
        axes, shears = ("XYZ", ("XY", "YZ", "XZ")) if len(stiffness) == 6 else ("XY", ("XY",))
        constants = {"E_" + axis : 1.0 / compliance[i, i] for i, axis in enumerate(axes)}
        constants.update({"NU_" + axes[i] + axes[j] : -compliance[j, i] / compliance[i, i] for i in range(len(axes)) for j in range(len(axes)) if i != j})
        constants.update({"G_" + name : 1.0 / compliance[len(axes) + i, len(axes) + i] for i, name in enumerate(shears)})
        return constants

    def GetLawName(self):
        return "HomogenizedElasticShellLaw" if self.is_plate else "HomogenizedElastic3DLaw" if len(self.results[0]["stiffness"]) == 6 else "HomogenizedElastic2DLaw"

    def GetVariables(self):
        """Values of the properties of the law of the equivalent material"""
        variables = {"ELASTICITY_TENSOR" : np.vstack([result["stiffness"] for result in self.results]).tolist(), "REFERENCE_TEMPERATURE" : self.reference_temperature}
        expansions = np.vstack([result["thermal_expansion"] for result in self.results])
        if np.any(expansions != 0.0): variables["THERMAL_EXPANSION_VECTORS"] = expansions.tolist()
        if self.temperatures: variables["HOMOGENIZATION_TEMPERATURES"] = list(self.temperatures)
        density, capacity, conductivity = (self.results[0][name] for name in ("density", "heat_capacity", "conductivity"))
        thickness = 1.0
        if self.is_plate: thickness = variables["THICKNESS"] = self.utility.GetThickness()
        if density > 0.0: variables["DENSITY"] = density / thickness
        if capacity > 0.0: variables["SPECIFIC_HEAT"] = capacity / density
        mean = np.trace(conductivity) / len(conductivity)
        if mean > 0.0 and np.allclose(conductivity, mean * np.eye(len(conductivity)), rtol=0.0, atol=1.0e-3 * mean): variables["CONDUCTIVITY"] = mean / thickness
        return variables

    def AssignToProperties(self, properties):
        for name, value in self.GetVariables().items():
            if name in ("ELASTICITY_TENSOR", "THERMAL_EXPANSION_VECTORS"): value = KM.Matrix(value)
            elif name == "HOMOGENIZATION_TEMPERATURES": value = KM.Vector(value)
            properties[KM.KratosGlobals.GetVariable(name)] = value
        properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw(self.GetLawName()).Clone()

    def GetMaterials(self, model_part_name, properties_id=1):
        """Materials of the coarse model, in the format of its JSON file"""
        return {"properties" : [{"model_part_name" : model_part_name, "properties_id" : properties_id, "Material" : {"constitutive_law" : {"name" : self.GetLawName()}, "Variables" : self.GetVariables(), "Tables" : {}}}]}

    def WriteMaterials(self, file_name, model_part_name, properties_id=1):
        with open(file_name, "w") as file: json.dump(self.GetMaterials(model_part_name, properties_id), file, indent=4)

    def Recover(self, stress, temperature=None, pressure=0.0):
        """Displacements and stresses of the cell from the stress of the coarse model (the 8 forces and moments in the plates). With several temperatures, the cell is solved again with the current one"""
        if temperature is not None and self.temperatures and temperature != self.current_temperature:
            # The laws of the coarse model do not extrapolate
            limited = min(max(temperature, self.temperatures[0]), self.temperatures[-1])
            if limited != self.current_temperature:
                self._Calculate(limited)
                self.current_temperature = limited
        increment = 0.0 if temperature is None else temperature - self.reference_temperature
        return np.array(self.utility.Recover(KM.Vector([float(value) for value in stress]), increment, pressure))
