# System imports
import math

import numpy as np

# Importing the Kratos Library
import KratosMultiphysics as KM
from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis

# Exponent of the stress in the units of the material parameters. The lengths and the times keep their units
STRESS_EXPONENTS = {
    "REINFORCEMENT_CORROSION" : 0,
    "AAR_EXPANSION" : 0, "AAR_CHARACTERISTIC_TIME" : 0, "AAR_LATENCY_TIME" : 0, "AAR_CHARACTERISTIC_ACTIVATION" : 0, "AAR_LATENCY_ACTIVATION" : 0, "AAR_HUMIDITY_EXPONENT" : 0, "DEF_EXPANSION" : 0, "DEF_CHARACTERISTIC_TIME" : 0, "DEF_LATENCY_TIME" : 0, "DEF_CHARACTERISTIC_ACTIVATION" : 0, "DEF_LATENCY_ACTIVATION" : 0,
    "DEF_THRESHOLD_TEMPERATURE" : 0, "DEF_DISSOLUTION_TIME" : 0, "SWELLING_COMPRESSION_EXPONENT" : 0, "SWELLING_LATENCY_COMPRESSION" : 0, "SWELLING_TENSION_RESIDUAL" : 0, "SWELLING_STIFFNESS_RATIO" : 0, "SWELLING_STRENGTH_RATIO" : 0, "GEL_VOLUME" : 0, "GEL_BIOT_COEFFICIENT" : 0, "GEL_FILLING_DEGREE" : 0,
    "SWELLING_BLOCKING_STRESS" : 1, "SWELLING_COMPRESSIVE_STRENGTH" : 1, "SWELLING_TENSION_LIMIT" : 1, "GEL_STIFFNESS" : 1,
    "DRUCKER_PRAGER_COEFFICIENT" : 0, "NORTON_HOFF_EXPONENT" : 0, "NORTON_HOFF_REFERENCE_RATE" : 0, "NORTON_HOFF_VOLUMETRIC_PENALTY" : 0,
    "FERRITE_YIELD_STRESS" : 1, "PEARLITE_YIELD_STRESS" : 1, "BAINITE_YIELD_STRESS" : 1, "MARTENSITE_YIELD_STRESS" : 1, "AUSTENITE_YIELD_STRESS" : 1, "FERRITE_HARDENING_MODULUS" : 1,
    "PEARLITE_HARDENING_MODULUS" : 1, "BAINITE_HARDENING_MODULUS" : 1, "MARTENSITE_HARDENING_MODULUS" : 1, "AUSTENITE_HARDENING_MODULUS" : 1, "TEMPERED_BAINITE_YIELD_STRESS" : 1, "TEMPERED_MARTENSITE_YIELD_STRESS" : 1,
    "FERRITE_TRANSFORMATION_PLASTICITY" : -1, "PEARLITE_TRANSFORMATION_PLASTICITY" : -1, "BAINITE_TRANSFORMATION_PLASTICITY" : -1, "MARTENSITE_TRANSFORMATION_PLASTICITY" : -1, "PHASE_MIXTURE_EXPONENT" : 0, "HARDENING_TRANSMISSION" : 0,
    "ANNEALING_TIME" : 0, "ANNEALING_RESIDUAL_HARDENING" : 0, "AUSTENITE_THERMAL_EXPANSION" : 0, "AUSTENITE_COMPACTNESS_STRAIN" : 0,
    "POROSITY" : 0, "COALESCENCE_POROSITY" : 0, "FAILURE_POROSITY" : 0, "NUCLEATION_POROSITY" : 0, "NUCLEATION_STRAIN" : 0, "NUCLEATION_STRAIN_DEVIATION" : 0, "POROSITY_EXTRAPOLATION" : 0,
    "POROSITY_ACCELERATION" : 0, "TVERGAARD_Q1" : 0, "TVERGAARD_Q2" : 0, "ROUSSELIER_D" : 0, "ROUSSELIER_STRESS" : 1,
    "PRESTRESSING_STEEL_STRENGTH" : 1, "RELAXATION_LOSS_1000H" : 0, "RELAXATION_CLASS" : 0, "RELAXATION_REFERENCE_TIME" : 0,
    "YOUNG_MODULUS" : 1, "SHEAR_MODULUS" : 1, "BULK_MODULUS" : 1, "YIELD_STRESS" : 1, "YIELD_STRESS_TENSION" : 1,
    "YIELD_STRESS_COMPRESSION" : 1, "MAXIMUM_STRESS" : 1, "FRACTURE_ENERGY" : 1, "FRACTURE_ENERGY_COMPRESSION" : 1,
    "FRACTURE_ENERGY_TENSION" : 1, "COHESION" : 1, "YOUNG_MODULUS_X" : 1, "YOUNG_MODULUS_Y" : 1, "YOUNG_MODULUS_Z" : 1,
    "SHEAR_MODULUS_XY" : 1, "SHEAR_MODULUS_YZ" : 1, "SHEAR_MODULUS_XZ" : 1, "ISOTROPIC_HARDENING_MODULUS" : 1,
    "EXPONENTIAL_SATURATION_YIELD_STRESS" : 1, "REFERENCE_HARDENING_MODULUS" : 1, "INFINITY_HARDENING_MODULUS" : 1,
    "HARDENING_MODULUS" : 1, "CREEP_K" : 1, "STRAIN_HARDENING_RATIO" : 0, "MENEGOTTO_PINTO_R0" : 0, "MENEGOTTO_PINTO_A1" : 0,
    "PRESSURE_EXPONENT" : 0, "REFERENCE_STRAIN_EXPONENT" : 0, "REFERENCE_SHEAR_STRAIN" : 0, "BACKBONE_EXPONENT" : 0, "MINIMUM_SURFACE_STRAIN" : 0,
    "MAXIMUM_SURFACE_STRAIN" : 0, "CRITICAL_STATE_SHEAR_RATIO" : 0, "NORMAL_EARTH_PRESSURE_COEFFICIENT" : 0, "FAILURE_RATIO" : 0, "NUMBER_OF_YIELD_SURFACES" : 0,
    "BACKBONE_SHEAR_STRAINS" : 0, "BACKBONE_MODULUS_RATIOS" : 0, "REFERENCE_PRESSURE" : 1, "SECANT_MODULUS_50" : 1, "UNLOADING_MODULUS" : 1,
    "OEDOMETER_MODULUS" : 1, "SMALL_STRAIN_SHEAR_MODULUS" : 1,
    "PHASE_FIELD_TENSILE_STRENGTH" : 1, "PHASE_FIELD_LENGTH_SCALE" : 0, "PHASE_FIELD_RESIDUAL_STIFFNESS" : 0, "PHASE_FIELD_MODEL" : 0, "PHASE_FIELD_SOFTENING" : 0,
    "PHASE_FIELD_ENERGY_SPLIT" : 0, "PHASE_FIELD_HYBRID_FORMULATION" : 0,
    "CRACK_SPACING" : 0, "SOFTENING_SHAPE_PARAMETER" : 0, "DAMAGE_RELAXATION_TIME" : 0,
    "CRACKING_FORCE" : 1, "CRACKING_MOMENT" : 1, "CRACKED_TENSION_RATIO" : 0, "CRACKED_BENDING_RATIO" : 0, "CRACKED_COMPRESSION_RATIO" : 0, "COMPRESSION_DAMAGE_FORCE" : 1,
    "BENDING_YOUNG_MODULUS" : 1, "STEEL_YIELD_STRESS" : 1, "STEEL_LEVER_ARM" : 0, "STEEL_HARDENING_MODULUS" : 1, "STEEL_AREA_X_TOP" : 0, "STEEL_AREA_Y_TOP" : 0,
    "STEEL_AREA_X_BOTTOM" : 0, "STEEL_AREA_Y_BOTTOM" : 0,
    "UNIAXIAL_COMPRESSIVE_STRENGTH" : 1, "HOEK_BROWN_MI" : 0, "GEOLOGICAL_STRENGTH_INDEX" : 0, "RESIDUAL_GEOLOGICAL_STRENGTH_INDEX" : 0, "DISTURBANCE_FACTOR" : 0,
    "HOEK_BROWN_MB" : 0, "HOEK_BROWN_S" : 0, "HOEK_BROWN_A" : 0, "HOEK_BROWN_DILATION_RATIO" : 0, "STRENGTH_REDUCTION_FACTOR" : 0, "RESIDUAL_COHESION" : 1,
    "RESIDUAL_FRICTION_ANGLE" : 0, "SOFTENING_PLASTIC_STRAIN" : 0, "SOFTENING_REFERENCE_LENGTH" : 0, "APEX_ROUNDING" : 0, "LODE_ROUNDING_ANGLE" : 0,
    "MENEGOTTO_PINTO_A2" : 0, "MENEGOTTO_PINTO_A3" : 0, "MENEGOTTO_PINTO_A4" : 0, "BAR_SLENDERNESS" : 0, "ULTIMATE_STRAIN" : 0,
    "MAZARS_THRESHOLD_TENSION" : 0, "MAZARS_THRESHOLD_COMPRESSION" : 0, "MAZARS_A_TENSION" : 0, "MAZARS_A_COMPRESSION" : 0,
    "MAZARS_B_TENSION" : 0, "MAZARS_B_COMPRESSION" : 0, "MAZARS_BETA" : 0, "MAZARS_K" : 0,
    "CRUSHING_STRAIN" : 0, "REGULARIZATION_LENGTH" : 0, "YIELD_STRAIN_COMPRESSION" : 0, "RESIDUAL_STRESS_COMPRESSION" : 1,
    "CREEP_DAMAGE_RESISTANCE" : 1, "CREEP_DAMAGE_R" : 0, "CREEP_DAMAGE_K" : 0, "CREEP_DAMAGE_ALPHA" : 0, "CREEP_DAMAGE_BETA" : 0, "HAYHURST_STRAIN_RATE" : 0, "HAYHURST_HARDENING" : 1,
    "HAYHURST_HARDENING_LIMIT" : 0, "HAYHURST_COARSENING_RATE" : 0, "HAYHURST_CAVITATION" : 0, "HAYHURST_TRIAXIALITY_EXPONENT" : 0,
    "CREEP_N" : 0, "CREEP_M_INVERSE" : 0, "CREEP_THETA" : 0,
    "DENSITY" : 0, "POISSON_RATIO" : 0, "POISSON_RATIO_XY" : 0, "POISSON_RATIO_YZ" : 0, "POISSON_RATIO_XZ" : 0,
    "THICKNESS" : 0, "FRICTION_ANGLE" : 0, "DILATANCY_ANGLE" : 0, "SOFTENING_TYPE" : 0, "SOFTENING_TYPE_COMPRESSION" : 0,
    "HARDENING_CURVE" : 0, "KINEMATIC_HARDENING_TYPE" : 0, "MAXIMUM_STRESS_POSITION" : 0, "HARDENING_EXPONENT" : 0,
    "VISCOUS_PARAMETER" : 0, "DELAY_TIME" : 0, "TANGENT_OPERATOR_ESTIMATION" : 0, "MAX_NUMBER_NL_CL_ITERATIONS" : 0,
    "THERMAL_EXPANSION_COEFFICIENT" : 0, "REFERENCE_TEMPERATURE" : 0, "PERTURBATION_SIZE" : 0,
    "YIELD_STRESS_INFINITY" : 1, "ISOTROPIC_HARDENING_EXPONENT" : 0, "NORTON_K" : 1, "NORTON_N" : 0, "CHABOCHE_C" : 1, "CHABOCHE_GAMMA" : 0,
    "CHABOCHE_C_RATIO" : 0, "CHABOCHE_C_EXPONENT" : 0, "CHABOCHE_GAMMA_RATIO" : 0, "SECOND_HARDENING_STRESS" : 1, "SECOND_HARDENING_EXPONENT" : 0,
    "POWER_HARDENING_STRESS" : 1, "POWER_HARDENING_STRAIN" : 0, "POWER_HARDENING_EXPONENT" : 0, "LUDERS_YIELD_STRESS" : 1, "HARDENING_RESTORATION_RATE" : 0,
    "CHABOCHE_DELTA" : 0, "CHABOCHE_RECOVERY_TIME" : 0, "CHABOCHE_RECOVERY_STRESS" : 1, "CHABOCHE_RECOVERY_EXPONENT" : 0, "CHABOCHE_MEMORY_Q0" : 1,
    "CHABOCHE_MEMORY_QM" : 1, "CHABOCHE_MEMORY_MU" : 0, "CHABOCHE_MEMORY_ETA" : 0,
    "HYPERELASTIC_C10" : 1, "HYPERELASTIC_C01" : 1, "HYPERELASTIC_C20" : 1, "HYPERELASTIC_C30" : 1, "OGDEN_SHEAR_MODULI" : 1,
    "DAMAGE_ONSET_STRESS_COMPRESSION" : 1, "BIAXIAL_COMPRESSION_MULTIPLIER" : 0, "STIFFNESS_RECOVERY_FACTOR" : 0, "DAMAGE_AT_HALF_TENSILE_STRENGTH" : 0,
    "DAMAGE_AT_COMPRESSIVE_STRENGTH" : 0, "FLOW_POTENTIAL_ECCENTRICITY" : 0, "MERIDIAN_RATIO" : 0,
    "KELVIN_COMPLIANCES" : -1, "KELVIN_TIMES" : 0, "CREEP_POISSON_RATIO" : 0, "CREEP_AGE_EXPONENT" : 0, "CREEP_AGE_CONSTANT" : 0, "CREEP_REFERENCE_AGE" : 0, "CONCRETE_AGE" : 0,
    "DRYING_CREEP_VISCOSITY" : 1, "DRYING_SHRINKAGE_COEFFICIENT" : 0, "AUTOGENOUS_SHRINKAGE_COEFFICIENT" : 0, "INITIAL_RELATIVE_HUMIDITY" : 0, "INITIAL_WATER_CONTENT" : 0, "ACTIVATION_TEMPERATURE" : 0,
    "CREEP_DAMAGE_COUPLING" : 0, "BURGERS_SPHERICAL_STIFFNESS" : 1, "BURGERS_SPHERICAL_VISCOSITY" : 1, "BURGERS_SPHERICAL_PERMANENT_VISCOSITY" : 1, "BURGERS_DEVIATORIC_STIFFNESS" : 1,
    "BURGERS_DEVIATORIC_VISCOSITY" : 1, "BURGERS_DEVIATORIC_PERMANENT_VISCOSITY" : 1, "BURGERS_CONSOLIDATION_STRAIN" : 0,
    "CRITICAL_STATE_LINE" : 0, "NORMAL_COMPRESSION_SLOPE" : 0, "SWELLING_SLOPE" : 0, "INITIAL_VOID_RATIO" : 0, "TENSILE_PRESSURE_OFFSET" : 1, "PRE_CONSOLIDATION_STRESS" : 1, "OVER_CONSOLIDATION_RATIO" : 0,
    "SUCTION" : 1, "INITIAL_SUCTION" : 1, "SUCTION_YIELD_LIMIT" : 1, "SUCTION_COMPRESSION_SLOPE" : 0, "SUCTION_SWELLING_SLOPE" : 0, "COMPRESSION_SLOPE_RATIO" : 0, "SUCTION_STIFFENING_RATE" : -1,
    "SUCTION_COHESION_SLOPE" : 0, "COLLAPSE_REFERENCE_PRESSURE" : 1, "FLOW_NON_ASSOCIATIVITY" : 0, "SUCTION_REFERENCE_PRESSURE" : 1, "SWELLING_COEFFICIENT" : 0, "SWELLING_REFERENCE_SUCTION" : 1, "SWELLING_EXPONENT" : 0,
    "VISCO_HYPERELASTIC_RATIOS" : 0, "VISCO_HYPERELASTIC_TIMES" : 0, "WLF_C1" : 0, "WLF_C2" : 0, "MULLINS_R" : 0, "MULLINS_M" : 1, "MULLINS_BETA" : 0,
    "OGDEN_EXPONENTS" : 0, "OGDEN_POISSON_RATIOS" : 0,
    "KINEMATIC_PLASTICITY_PARAMETERS" : [1, 0, 0]}


class CheckResult:
    """Result of one check. "passed" is None if the check has not been done."""
    def __init__(self, name, passed, measure=None, message=""):
        self.name = name
        self.passed = passed
        self.measure = measure
        self.message = message

    def __str__(self):
        status = "SKIPPED" if self.passed is None else ("PASSED" if self.passed else "FAILED")
        measure = "" if self.measure is None else " ({:.3e})".format(self.measure)
        return "{:12s} {:8s}{} {}".format(self.name, status, measure, self.message)


class LawRobustnessSuite:
    """Checks that a constitutive law must pass, whatever the material that it represents.

    "analysis" has the settings of the MaterialPointAnalysis with the loading path of the checks. The path must take the law
    into its nonlinear range. The strains of that path are then applied in the rest of the checks.

    The checks are:
      tangent       the tangent of the law is the derivative of the stress
      rotation      if the strain is rotated, the stress rotates with it. Remove it for the anisotropic laws
      units         if the material parameters are given in other units of stress, the stress is the same one
      step_size     the solution converges with the number of steps
      restart       saving and loading the law does not change the solution
      clone         two copies of the law do not share their history
      repeat_call   the stress does not depend on the previous calls in the same step
      missing_data  the Check of the law reports the material parameters that are missing, if they are needed
    """

    checks = ["tangent", "rotation", "units", "step_size", "restart", "clone", "repeat_call", "missing_data"]

    def __init__(self, settings):
        self.settings = settings
        self.settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings["tolerances"].ValidateAndAssignDefaults(self.GetDefaultParameters()["tolerances"])
        for name in self.settings["checks"].GetStringArray():
            if name not in self.checks:
                raise Exception('Unknown check "{}". The options are {}.'.format(name, self.checks))

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "analysis"            : {},
            "checks"              : ["tangent", "rotation", "units", "step_size", "restart", "clone", "repeat_call", "missing_data"],
            "optional_parameters" : [],
            "stress_exponents"    : {},
            "tolerances"          : {
                "tangent"               : 1.0e-5,
                "tangent_perturbation"  : 0.0,
                "tangent_skipped_steps" : 0,
                "rotation"              : 1.0e-8,
                "units"                 : 1.0e-8,
                "step_size_order"       : 0.7,
                "step_size_exact"       : 1.0e-8,
                "restart"               : 1.0e-14,
                "clone"                 : 1.0e-14,
                "repeat_call"           : 1.0e-14
            }
        }""")

    def Run(self):
        """Returns the list of results. An error in one check does not stop the other ones."""
        results = []
        for name in self.settings["checks"].GetStringArray():
            try:
                results.append(getattr(self, "_Check_" + name)())
            except Exception as error: # The laws raise errors of many types, and all of them are failures of the law
                results.append(CheckResult(name, False, None, "error: " + str(error).strip().split("\n")[0]))
        return results

    # Tools

    def _Tolerance(self, name):
        return self.settings["tolerances"][name].GetDouble()

    def _Analysis(self, number_of_steps=None):
        settings = self.settings["analysis"].Clone()
        if number_of_steps is not None:
            settings["time_steps"]["number_of_steps"].SetInt(number_of_steps)
        return MaterialPointAnalysis(settings)

    def _ReferencePath(self):
        """Strains and stresses of the loading path."""
        if not hasattr(self, "reference"):
            analysis = self._Analysis()
            results = analysis.Run()
            self.reference = (results["TIME"], np.array(results["STRAIN"]), np.array(results["CAUCHY_STRESS_VECTOR"]))
        return self.reference

    def _StrainDriver(self, material_parameters=None, stress_factor=1.0):
        """Driver at the initial state."""
        analysis = self._Analysis()
        if material_parameters is not None:
            settings = self.settings["analysis"].Clone()
            settings["material_parameters"] = material_parameters
            if stress_factor != 1.0:
                self._ScaleFields(settings, stress_factor)
            analysis = MaterialPointAnalysis(settings)
        self._SetState(analysis, 0.0)
        return analysis

    @staticmethod
    def _SetState(analysis, time):
        analysis.SetFields(analysis.driver, time)

    def _ApplyStrain(self, analysis, driver, time, strain, finalize=True):
        """Applies a strain to a driver, which can be the one of the analysis or a copy."""
        size = analysis.strain_size
        analysis.SetFields(driver, time)
        driver.SetTime(time)
        identity, zero = KM.Matrix(size, size, 0.0), KM.Matrix(size, size, 0.0)
        for i in range(size):
            identity[i, i] = 1.0
        if not driver.SolveStep(zero, identity, KM.Vector(list(strain))):
            raise RuntimeError("the stress is not finite")
        stress = np.array(driver.GetStress())
        if finalize:
            driver.FinalizeStep()
        return stress

    def _ApplyPath(self, analysis, times, strains):
        return np.array([self._ApplyStrain(analysis, analysis.driver, time, strain) for time, strain in zip(times, strains)])

    @staticmethod
    def _Difference(a, b):
        if not (np.isfinite(a).all() and np.isfinite(b).all()):
            return math.inf
        scale = np.abs(b).max()
        return np.abs(a - b).max() / (scale if scale > 0.0 else 1.0)

    # Checks

    def _Check_tangent(self):
        times, strains, _ = self._ReferencePath()
        analysis = self._StrainDriver()
        driver = analysis.driver
        errors = []
        for time, strain in zip(times, strains):
            self._ApplyStrain(analysis, driver, time, strain, False)
            error = driver.CalculateTangentError(KM.Vector(list(strain)), self._Tolerance("tangent_perturbation"))
            errors.append(error if math.isfinite(error) else math.inf)
            driver.FinalizeStep()
        # The derivative does not exist where the law changes from one branch to another. The user says how many steps have it
        skipped = self.settings["tolerances"]["tangent_skipped_steps"].GetInt()
        error = sorted(errors)[max(0, len(errors) - 1 - skipped)]
        return CheckResult("tangent", bool(error <= self._Tolerance("tangent")), error, "largest error in step {}".format(errors.index(error) + 1))

    @staticmethod
    def _RotationMatrices(strain_size):
        """Rotation of the vectors of strains and stresses in Voigt notation."""
        def rotation(axis, angle):
            axis = np.array(axis) / np.linalg.norm(axis)
            K = np.array([[0.0, -axis[2], axis[1]], [axis[2], 0.0, -axis[0]], [-axis[1], axis[0], 0.0]])
            return np.eye(3) + math.sin(angle) * K + (1.0 - math.cos(angle)) * K @ K
        if strain_size == 8: # Shells: membrane, bending and transverse shear
            Q = rotation([0.0, 0.0, 1.0], 0.6)
            plane_strain, plane_stress = LawRobustnessSuite._RotationMatrices(3)
            shear = Q[1::-1, 1::-1]
            strain_rotation, stress_rotation = np.zeros((8, 8)), np.zeros((8, 8))
            for start in (0, 3):
                strain_rotation[start:start + 3, start:start + 3] = plane_strain
                stress_rotation[start:start + 3, start:start + 3] = plane_stress
            strain_rotation[6:, 6:] = stress_rotation[6:, 6:] = shear
            return strain_rotation, stress_rotation
        Q = rotation([1.0, 2.0, -0.7], 0.9) if strain_size == 6 else rotation([0.0, 0.0, 1.0], 0.6)
        if strain_size == 1: Q = np.eye(3) # There are no other directions
        pairs = {1 : [(0, 0)], 3 : [(0, 0), (1, 1), (0, 1)], 4 : [(0, 0), (1, 1), (2, 2), (0, 1)],
            6 : [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)]}[strain_size]
        stress_rotation, strain_rotation = np.zeros((strain_size, strain_size)), np.zeros((strain_size, strain_size))
        for col, (k, l) in enumerate(pairs):
            tensor = np.zeros((3, 3))
            tensor[k, l] = tensor[l, k] = 1.0
            rotated = Q @ tensor @ Q.T
            for row, (i, j) in enumerate(pairs):
                stress_rotation[row, col] = rotated[i, j]
                strain_rotation[row, col] = rotated[i, j] * (1.0 if i == j else 2.0) * (1.0 if k == l else 0.5)
        return strain_rotation, stress_rotation

    def _Check_rotation(self):
        times, strains, _ = self._ReferencePath()
        analysis = self._StrainDriver()
        strain_rotation, stress_rotation = self._RotationMatrices(analysis.strain_size)
        stresses = self._ApplyPath(analysis, times, strains)
        rotated_stresses = self._ApplyPath(self._StrainDriver(), times, strains @ strain_rotation.T)
        error = self._Difference(rotated_stresses, stresses @ stress_rotation.T)
        return CheckResult("rotation", bool(error <= self._Tolerance("rotation")), error)

    def _ScaleStressUnits(self, factor):
        """Returns the material parameters in other units, or the name of the first one whose units are not known."""
        parameters = self.settings["analysis"]["material_parameters"].Clone()
        for name in parameters.keys():
            short_name = name.split(".")[-1]
            if self.settings["stress_exponents"].Has(short_name):
                entry = self.settings["stress_exponents"][short_name]
                exponents = entry.GetVector() if entry.IsVector() else entry.GetDouble()
            elif short_name in STRESS_EXPONENTS:
                exponents = STRESS_EXPONENTS[short_name]
            else:
                return short_name
            if parameters[name].IsVector():
                values = list(parameters[name].GetVector())
                if isinstance(exponents, (int, float)):
                    exponents = [exponents] * len(values)
                else:
                    exponents = list(exponents) + [0] * (len(values) - len(exponents))
                parameters[name].SetVector(KM.Vector([value * factor**exponent for value, exponent in zip(values, exponents)]))
            elif exponents != 0:
                parameters[name].SetDouble(parameters[name].GetDouble() * factor**exponents)
        return parameters

    @staticmethod
    def _ScaleFields(settings, factor):
        """The initial stress and the nodal variables with units of stress."""
        if settings.Has("initial_stress"):
            settings["initial_stress"].SetVector(KM.Vector([factor * value for value in settings["initial_stress"].GetVector()]))
        if settings.Has("nodal_variables"):
            for name in settings["nodal_variables"].keys():
                exponent = STRESS_EXPONENTS.get(name, 0)
                if exponent == 0:
                    continue
                control = settings["nodal_variables"][name]
                if control.Has("value"):
                    control["value"].SetDouble(control["value"].GetDouble() * factor**exponent)
                else:
                    for row in control["table"].values():
                        row[1].SetDouble(row[1].GetDouble() * factor**exponent)

    def _Check_units(self):
        if self.settings["analysis"].Has("tables") and len(list(self.settings["analysis"]["tables"].keys())) > 0:
            return CheckResult("units", None, None, "the units of the tables are not known")
        times, strains, _ = self._ReferencePath()
        stresses = self._ApplyPath(self._StrainDriver(), times, strains)
        # In both senses. An absolute tolerance can be harmless with small stresses but not with large ones, or the other way
        error = 0.0
        for factor in (1.0e6, 1.0e-6):
            parameters = self._ScaleStressUnits(factor)
            if isinstance(parameters, str):
                return CheckResult("units", None, None, 'the units of {} are not known. Add it to "stress_exponents"'.format(parameters))
            scaled_stresses = self._ApplyPath(self._StrainDriver(parameters, factor), times, strains) / factor
            error = max(error, self._Difference(scaled_stresses, stresses))
        return CheckResult("units", bool(error <= self._Tolerance("units")), error)

    def _Check_step_size(self):
        number_of_steps = self.settings["analysis"]["time_steps"]["number_of_steps"].GetInt()
        solutions = []
        for factor in (1, 2, 4):
            results = self._Analysis(factor * number_of_steps).Run()
            solutions.append(np.array(results["CAUCHY_STRESS_VECTOR"])[factor - 1::factor])
        coarse, medium = self._Difference(solutions[0], solutions[2]), self._Difference(solutions[1], solutions[2])
        if not math.isfinite(coarse) or not math.isfinite(medium):
            return CheckResult("step_size", False, coarse, "the stress is not finite")
        if coarse <= self._Tolerance("step_size_exact"):
            return CheckResult("step_size", True, coarse, "the solution does not depend on the steps")
        # With errors proportional to h^p, the quotient of the differences with the finest solution is 2^p + 1
        ratio = coarse / medium if medium > 0.0 else math.inf
        order = math.log2(ratio - 1.0) if ratio > 1.0 else -math.inf
        return CheckResult("step_size", bool(order >= self._Tolerance("step_size_order")), coarse, "order {:.2f}".format(order))

    def _Check_restart(self):
        times, strains, _ = self._ReferencePath()
        analysis = self._StrainDriver()
        half = len(times) // 2
        for time, strain in zip(times[:half], strains[:half]):
            self._ApplyStrain(analysis, analysis.driver, time, strain)
        copy = analysis.driver.RestartedCopy()
        stresses = np.array([[self._ApplyStrain(analysis, driver, time, strain) for time, strain in zip(times[half:], strains[half:])]
            for driver in (analysis.driver, copy)])
        error = self._Difference(stresses[1], stresses[0])
        return CheckResult("restart", bool(error <= self._Tolerance("restart")), error)

    def _Check_clone(self):
        times, strains, _ = self._ReferencePath()
        reference = self._ApplyPath(self._StrainDriver(), times, strains)
        analysis = self._StrainDriver()
        half = len(times) // 2
        for time, strain in zip(times[:half], strains[:half]):
            self._ApplyStrain(analysis, analysis.driver, time, strain)
        copy = analysis.driver.Clone()
        # The original law follows another path before each step of the copy
        stresses = []
        for time, strain in zip(times[half:], strains[half:]):
            self._ApplyStrain(analysis, analysis.driver, time, -1.5 * strain)
            stresses.append(self._ApplyStrain(analysis, copy, time, strain))
        error = self._Difference(np.array(stresses), reference[half:])
        return CheckResult("clone", bool(error <= self._Tolerance("clone")), error)

    def _Check_repeat_call(self):
        times, strains, _ = self._ReferencePath()
        reference = self._ApplyPath(self._StrainDriver(), times, strains)
        analysis = self._StrainDriver()
        driver = analysis.driver
        stresses = []
        largest_strain = np.abs(strains).max()
        other_strain = np.array([(-1.0)**i for i in range(analysis.strain_size)]) * largest_strain
        for time, strain in zip(times, strains):
            self._ApplyStrain(analysis, driver, time, strain, False)
            driver.CalculateStress(KM.Vector(list(strain + other_strain)))
            driver.CalculateTangent(KM.Vector(list(strain - other_strain)))
            stresses.append(np.array(driver.CalculateStress(KM.Vector(list(strain)))))
            driver.FinalizeStep()
        error = self._Difference(np.array(stresses), reference)
        return CheckResult("repeat_call", bool(error <= self._Tolerance("repeat_call")), error)

    def _Check_missing_data(self):
        times, strains, _ = self._ReferencePath()
        reference = self._ApplyPath(self._StrainDriver(), times, strains)
        optional_parameters = self.settings["optional_parameters"].GetStringArray()
        silent = []
        for name in self.settings["analysis"]["material_parameters"].keys():
            short_name = name.split(".")[-1]
            if short_name in optional_parameters:
                continue
            parameters = self.settings["analysis"]["material_parameters"].Clone()
            parameters.RemoveValue(name)
            analysis = self._StrainDriver(parameters)
            try:
                analysis.driver.Check()
            except Exception as error:
                if short_name in str(error):
                    continue
                silent.append(short_name + " (reported without its name)")
                continue
            # The Check says nothing. It is right only if the parameter is not used
            try:
                difference = self._Difference(self._ApplyPath(analysis, times, strains), reference)
            except Exception:
                difference = math.inf
            if not difference <= 1.0e-12:
                silent.append(short_name)
        return CheckResult("missing_data", len(silent) == 0, None, "" if len(silent) == 0 else "not reported: " + ", ".join(silent))


def RunLawRobustnessSuite(settings):
    """Runs the checks, prints the results and returns them in a dictionary."""
    results = LawRobustnessSuite(settings).Run()
    name = settings["analysis"]["constitutive_law"]
    KM.Logger.PrintInfo("LawRobustnessSuite", name.GetString() if name.IsString() else name["name"].GetString())
    for result in results:
        KM.Logger.PrintInfo("LawRobustnessSuite", "   " + str(result))
    return {result.name : result for result in results}
