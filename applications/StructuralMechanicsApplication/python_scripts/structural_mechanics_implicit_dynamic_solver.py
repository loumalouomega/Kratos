# Importing the Kratos Library
import KratosMultiphysics

# Import applications
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication

# Import base class file
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_solver import MechanicalSolver

from KratosMultiphysics.StructuralMechanicsApplication import auxiliary_methods_solvers
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis
from KratosMultiphysics.StructuralMechanicsApplication.modal_damping import SetModalDamping

def CreateSolver(model, custom_settings):
    return ImplicitMechanicalSolver(model, custom_settings)

class ImplicitMechanicalSolver(MechanicalSolver):
    """The structural mechanics implicit dynamic solver.

    This class creates the mechanical solvers for implicit dynamic analysis.
    It supports the Newmark, Bossak, BDF and dynamic relaxation schemes, and the ones of StructuralDynamicsScheme:
    "generalized_alpha" and "hht", with "spectral_radius", and "tr_bdf2", where two steps of Kratos make one of "time_step",
    which changes with the estimated error if "adaptive_time_step_settings" has a "tolerance".

    With "basis_file_name" in "modal_damping_settings" (see modal_basis_process.py) each of its modes has the given damping ratio.
    The Rayleigh damping is only for the rest of the motion. It needs one of the StructuralDynamicsScheme.

    See structural_mechanics_solver.py for more information.
    """
    def __init__(self, model, custom_settings):
        # Construct the base solver.
        super().__init__(model, custom_settings)
        defaults = self.GetDefaultParameters()
        self.settings["adaptive_time_step_settings"].ValidateAndAssignDefaults(defaults["adaptive_time_step_settings"])
        for name in ("basis_file_name", "damping_ratios"): # The ratios can be a number or a vector
            if not self.settings["modal_damping_settings"].Has(name):
                self.settings["modal_damping_settings"].AddValue(name, defaults["modal_damping_settings"][name])
        self.__time_step = None
        self.__modal_damping_is_set = False
        KratosMultiphysics.Logger.PrintInfo("::[ImplicitMechanicalSolver]:: ", "Construction finished")

    @classmethod
    def GetDefaultParameters(cls):
        this_defaults = KratosMultiphysics.Parameters("""{
            "time_integration_method" : "implicit",
            "scheme_type"             : "bossak",
            "damp_factor_m"           :-0.3,
            "newmark_beta"            : 0.25,
            "rayleigh_alpha"          : 0.0,
            "rayleigh_beta"           : 0.0,
            "spectral_radius"         : 0.8,
            "adaptive_time_step_settings" : {
                "tolerance"           : 0.0,
                "minimum_time_step"   : 0.0,
                "maximum_time_step"   : 1.0e30,
                "maximum_growth"      : 2.0
            },
            "modal_damping_settings" : {
                "basis_file_name"     : "",
                "damping_ratios"      : 0.05
            }
        }""")
        this_defaults.AddMissingParameters(super().GetDefaultParameters())
        return this_defaults

    def GetMinimumBufferSize(self):
        base_min_buffer_size = super().GetMinimumBufferSize()

        scheme_type = self.settings["scheme_type"].GetString()
        if scheme_type == "tr_bdf2":
            return max(base_min_buffer_size, 3)
        elif "bdf" in scheme_type or scheme_type == "backward_euler":
            return max(base_min_buffer_size, auxiliary_methods_solvers.GetBDFIntegrationOrder(scheme_type)+1)
        else:
            return base_min_buffer_size

    def AddVariables(self):
        super().AddVariables()
        self._add_dynamic_variables()
        KratosMultiphysics.Logger.PrintInfo("::[ImplicitMechanicalSolver]:: ", "Variables ADDED")

    def AddDofs(self):
        super().AddDofs()
        self._add_dynamic_dofs()
        KratosMultiphysics.Logger.PrintInfo("::[ImplicitMechanicalSolver]:: ", "DOF's ADDED")

    def InitializeSolutionStep(self):
        # Using the base InitializeSolutionStep
        super().InitializeSolutionStep()

        # Some pre-processes may affect the system of equations, we rebuild the equation ids
        process_info = self.main_model_part.ProcessInfo
        if process_info[KratosMultiphysics.STEP] == 1 and process_info[StructuralMechanicsApplication.RESET_EQUATION_IDS]:
            # Resetting the global equations ids
            self._GetBuilderAndSolver().SetUpSystem(self.GetComputingModelPart())

        # The modes are of the dofs of the model part, which exist now
        if self._has_modal_damping() and not self.__modal_damping_is_set:
            basis = ModalBasis.Load(self.settings["modal_damping_settings"]["basis_file_name"].GetString(), self.GetComputingModelPart())
            SetModalDamping(self._GetBuilderAndSolver(), basis, self._get_damping_ratios(), self.settings["rayleigh_alpha"].GetDouble(), self.settings["rayleigh_beta"].GetDouble())
            self.__modal_damping_is_set = True

    def ComputeDeltaTime(self):
        """In "tr_bdf2" the time step of the settings, or the one of the estimated error, has two stages."""
        if self.settings["scheme_type"].GetString() != "tr_bdf2":
            return super().ComputeDeltaTime()
        scheme = self._GetScheme()
        fraction = scheme.GetFractionOfFirstStage()
        if not scheme.NextStageIsFirst():
            return (1.0 - fraction) * self.__time_step
        settings = self.settings["adaptive_time_step_settings"]
        tolerance = settings["tolerance"].GetDouble()
        if tolerance <= 0.0 or self.__time_step is None:
            self.__time_step = super().ComputeDeltaTime()
        else:
            # The local error is of third order. The step is not repeated, so the next one corrects it
            error = scheme.GetErrorEstimate()
            growth = settings["maximum_growth"].GetDouble()
            factor = growth if error == 0.0 else min(growth, max(0.1, 0.9 * (tolerance / error)**(1.0 / 3.0)))
            self.__time_step = min(settings["maximum_time_step"].GetDouble(), max(settings["minimum_time_step"].GetDouble(), factor * self.__time_step))
        return fraction * self.__time_step

    #### Private functions ####

    def _has_modal_damping(self):
        return self.settings["modal_damping_settings"]["basis_file_name"].GetString() != ""

    def _get_damping_ratios(self):
        ratios = self.settings["modal_damping_settings"]["damping_ratios"]
        return ratios.GetDouble() if ratios.IsNumber() else list(ratios.GetVector())

    def _CreateBuilderAndSolver(self):
        if not self._has_modal_damping():
            return super()._CreateBuilderAndSolver()
        settings = self.settings["builder_and_solver_settings"]
        if settings["type"].GetString() != "block":
            raise Exception('The modal damping needs the "block" builder and solver.')
        return StructuralMechanicsApplication.ModalDampingBuilderAndSolver(self._GetLinearSolver(), settings["advanced_settings"])

    def _CreateScheme(self):
        scheme_type = self.settings["scheme_type"].GetString()

        # Setting the Rayleigh damping parameters
        process_info = self.main_model_part.ProcessInfo
        process_info[StructuralMechanicsApplication.RAYLEIGH_ALPHA] = self.settings["rayleigh_alpha"].GetDouble()
        process_info[StructuralMechanicsApplication.RAYLEIGH_BETA] = self.settings["rayleigh_beta"].GetDouble()

        # Check that OSS are supported by current scheme
        oss_available_schemes = ("newmark","bossak")
        if self.settings["use_orthogonal_subscales"].GetBool():
            if not scheme_type in oss_available_schemes:
                err_msg = f"'{scheme_type}' scheme does not support OSS. Please switch 'use_orthogonal_subscales' off."
                raise Exception(err_msg)

        # Setting the time integration schemes
        if scheme_type in ("newmark", "bossak"):
            scheme_settings = KratosMultiphysics.Parameters("""{
                "damp_factor_m" : 0.0,
                "newmark_beta" : 0.0,
                "projection_variables_list" : []
            }""")
            scheme_settings["damp_factor_m"].SetDouble(0.0 if scheme_type == "newmark" else self.settings["damp_factor_m"].GetDouble())
            scheme_settings["newmark_beta"].SetDouble(self.settings["newmark_beta"].GetDouble())
            if self.settings["use_orthogonal_subscales"].GetBool():
                if self.settings["volumetric_strain_dofs"].GetBool():
                    scheme_settings["projection_variables_list"].SetStringArray(["VOLUMETRIC_STRAIN_PROJECTION","DISPLACEMENT_PROJECTION"])
            mechanical_scheme = StructuralMechanicsApplication.StructuralMechanicsBossakScheme(scheme_settings)
        elif scheme_type in ("generalized_alpha", "hht", "tr_bdf2"):
            scheme_settings = KratosMultiphysics.Parameters("{}")
            scheme_settings.AddString("method", scheme_type)
            scheme_settings.AddDouble("spectral_radius", self.settings["spectral_radius"].GetDouble())
            mechanical_scheme = StructuralMechanicsApplication.StructuralDynamicsScheme(scheme_settings)
        elif(scheme_type == "pseudo_static"):
            mechanical_scheme = KratosMultiphysics.ResidualBasedPseudoStaticDisplacementScheme(StructuralMechanicsApplication.RAYLEIGH_BETA)
        elif(scheme_type.startswith("bdf") or scheme_type == "backward_euler"):
            order = auxiliary_methods_solvers.GetBDFIntegrationOrder(scheme_type)
            # In case of rotation dof we declare the dynamic variables
            if self.settings["rotation_dofs"].GetBool():
                bdf_parameters = KratosMultiphysics.Parameters(""" {
                    "domain_size"           : 3,
                    "integration_order"     : 2,
                    "solution_variables"    : ["DISPLACEMENT","ROTATION"]
                } """)
                bdf_parameters["domain_size"].SetInt(process_info[KratosMultiphysics.DOMAIN_SIZE])
                mechanical_scheme = KratosMultiphysics.ResidualBasedBDFCustomScheme(order, bdf_parameters)
            else:
                mechanical_scheme = KratosMultiphysics.ResidualBasedBDFDisplacementScheme(order)
        elif(scheme_type == "relaxation"):
            damp_factor_f =-0.3
            dynamic_factor_m = 10.0
            mechanical_scheme = StructuralMechanicsApplication.ResidualBasedRelaxationScheme(damp_factor_f, dynamic_factor_m)
        else:
            err_msg = "The requested scheme type \"" + scheme_type + "\" is not available!\n"
            err_msg += "Available options are: \"newmark\", \"bossak\", \"generalized_alpha\", \"hht\", \"tr_bdf2\", \"pseudo_static\", \"backward_euler\", \"bdf1\", \"bdf2\", \"bdf3\", \"bdf4\", \"bdf5\", \"relaxation\""
            raise Exception(err_msg)
        return mechanical_scheme
