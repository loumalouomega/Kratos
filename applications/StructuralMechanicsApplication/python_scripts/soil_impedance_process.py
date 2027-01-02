import json

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication import convolution_quadrature
from KratosMultiphysics.StructuralMechanicsApplication.superelement import ReducedPart


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return SoilImpedanceProcess(model, settings["Parameters"])


_COMPONENTS = ["DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z", "ROTATION_X", "ROTATION_Y", "ROTATION_Z"]


class SoilImpedanceProcess(KM.Process):
    """Ground under a foundation, or any other linear medium, given by an impedance that depends on the frequency, in an analysis in time where the structure can be nonlinear.

    The reaction of the ground is a convolution of the displacements of the foundation, see convolution_quadrature. Its first weight is a stiffness, in a Superelement, and the past is a load. The time step must be constant.

    - "model_part_name": the nodes of the foundation. Only one, if it is rigid. "components" are the ones of each node, such as ["DISPLACEMENT_X", "DISPLACEMENT_Y", "ROTATION_Z"]. The rows of the impedance go node by node.
    - "impedance": {"type" : "disk", "shear_modulus", "poisson_ratio", "density", "radius"}: rigid disk on an elastic half-space, with cone models and only one node.
                   {"type" : "file", "file_name"}: npz with "values" (number of points x n x n) in the complex frequencies of convolution_quadrature.GetLaplacePoints(time_step, number_of_steps), and "static", the stiffness for s = 0.
                   In Python there is also SetImpedance, with a function of s.
    - "vertical_axis": of the disk, 1 (Y) or 2 (Z).
    - "static_time": until this time the analysis is static (weight of the structure), with the stiffness of zero frequency. It is much smaller than the first weight.
    - "number_of_steps": of the dynamic part. More than the ones of the analysis, by a factor of 1.5, because the last weights are less accurate.
    - "regular_part": "automatic" takes out of the quadrature the terms M s^2 + C s + K of the high frequencies, and the scheme of the structure integrates them. "none": everything with the quadrature.
    - "window": number of steps of the past that are summed. The older ones are compressed with "compression_tolerance". 0: no compression.
    The reactions of the ground, without the part of inertia and damping of the regular part, are in reactions, a list with (time, vector).
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model, self.settings = model, settings
        self.impedance, self.static_stiffness, self.free_field, self.reactions = None, None, None, []

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                  : "Impedance of the ground that depends on the frequency, in the time domain.",
            "model_part_name"       : "please_specify_model_part_name",
            "components"            : ["DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z", "ROTATION_X", "ROTATION_Y", "ROTATION_Z"],
            "impedance"             : {},
            "vertical_axis"         : 2,
            "time_step"             : 0.0,
            "number_of_steps"       : 1000,
            "static_time"           : 0.0,
            "regular_part"          : "automatic",
            "window"                : 0,
            "compression_tolerance" : 1.0e-8
        }""")

    def SetImpedance(self, impedance, static_stiffness=None):
        """impedance: function of s, or the values in GetLaplacePoints. static_stiffness: by default the function in s = 0"""
        self.impedance, self.static_stiffness = impedance, static_stiffness

    def SetFreeFieldMotion(self, motion):
        """Motion of the ground without the structure, a function of the time that gives a vector with the displacements of the rows. The reaction depends on the difference"""
        self.free_field = motion

    def ExecuteInitialize(self):
        self.model_part = self.model[self.settings["model_part_name"].GetString()]
        names = self.settings["components"].GetStringArray()
        self.nodes, indices = list(self.model_part.Nodes), [_COMPONENTS.index(name) for name in names]
        self.size = len(self.nodes) * len(names)
        if self.impedance is None: self._read_impedance(names)
        self.time_step, number_of_steps = self.settings["time_step"].GetDouble(), self.settings["number_of_steps"].GetInt()
        if self.time_step <= 0.0: raise Exception("SoilImpedanceProcess needs the \"time_step\" of the analysis, which must be constant")
        if self.static_stiffness is None:
            if not callable(self.impedance): raise Exception("SoilImpedanceProcess needs the static stiffness with an impedance given by its values")
            self.static_stiffness = np.real(np.atleast_2d(self.impedance(0.0)))
        self.static_stiffness = np.array(np.atleast_2d(self.static_stiffness), dtype=float)
        regular_type = self.settings["regular_part"].GetString()
        if regular_type not in ("automatic", "none"): raise Exception(f"Unknown regular part \"{regular_type}\". The options are \"automatic\" and \"none\"")
        regular = convolution_quadrature.RegularPart(self.size)
        if regular_type == "automatic":
            if not callable(self.impedance): raise Exception("The values of the impedance do not give its regular part. Use \"regular_part\" : \"none\"")
            regular = convolution_quadrature.RegularPart.Fit(self.impedance, self.time_step)
        weights = convolution_quadrature.CalculateWeights(regular.Subtract(self.impedance) if callable(self.impedance) else self.impedance, self.time_step, number_of_steps)
        if weights.shape[1:] != (self.size, self.size): raise Exception(f"The impedance has the size {weights.shape[1]}, and the foundation has {self.size} degrees of freedom")
        window = self.settings["window"].GetInt()
        self.convolution = convolution_quadrature.Convolution(weights, window if window > 0 else None, self.settings["compression_tolerance"].GetDouble())
        self.regular, self.first_weight = regular, regular.stiffness + weights[0]
        part = ReducedPart(stiffness=self.first_weight, mass=regular.mass, damping=regular.damping, components=np.array([6 * i + index for i in range(len(self.nodes)) for index in indices]), coordinates=np.array([[node.X0, node.Y0, node.Z0] for node in self.nodes]),
            node_ids=[node.Id for node in self.nodes], basis=np.eye(self.size), dof_node_ids=[node.Id for node in self.nodes for _ in names], dof_names=names * len(self.nodes), frequencies=[])
        self.superelement = part.AddToModelPart(self.model_part, node_ids=[node.Id for node in self.nodes])
        self.static_displacement = np.zeros(self.size)
        self.properties = self.superelement.element.Properties
        if self._is_static(self.model_part.ProcessInfo[KM.TIME] + 0.5 * self.time_step): self._set_matrices(True)
        self._is_in_static_stage = self._is_static(self.model_part.ProcessInfo[KM.TIME] + 0.5 * self.time_step)

    def ExecuteInitializeSolutionStep(self):
        time = self.model_part.ProcessInfo[KM.TIME]
        is_static = self._is_static(time)
        if is_static != self._is_in_static_stage: self._set_matrices(is_static)
        self._is_in_static_stage = is_static
        if is_static:
            self.superelement.SetLoad(np.zeros(self.size))
            return
        step = self.model_part.ProcessInfo[KM.DELTA_TIME]
        if abs(step - self.time_step) > 1.0e-6 * self.time_step: raise Exception(f"The time step is {step}, and the weights of the impedance are for {self.time_step}")
        self._past = self.convolution.CalculateForce()
        self._reference = self.static_displacement + (0.0 if self.free_field is None else np.asarray(self.free_field(time), dtype=float))
        # Reaction = K_static u_static + Z_0 (u - u_reference) + past. The element has Z_0 u
        self._load = self.first_weight @ self._reference - self.static_stiffness @ self.static_displacement - self._past
        self.superelement.SetLoad(self._load)

    def ExecuteFinalizeSolutionStep(self):
        displacement, time = self._get_displacement(), self.model_part.ProcessInfo[KM.TIME]
        if self._is_in_static_stage:
            self.static_displacement = displacement
            self.reactions.append((time, self.static_stiffness @ displacement))
        else:
            self.convolution.Append(displacement - self._reference)
            self.reactions.append((time, self.first_weight @ displacement - self._load))

    def _is_static(self, time): return time <= self.settings["static_time"].GetDouble() + 1.0e-6 * self.time_step

    def _set_matrices(self, is_static):
        zero = np.zeros((self.size, self.size))
        for variable, matrix, static_matrix in ((SMA.DISCRETE_STIFFNESS_MATRIX, self.first_weight, self.static_stiffness), (SMA.DISCRETE_MASS_MATRIX, self.regular.mass, zero), (SMA.DISCRETE_DAMPING_MATRIX, self.regular.damping, zero)):
            self.properties.SetValue(variable, KM.Matrix(static_matrix if is_static else matrix))

    def _get_displacement(self): return self.superelement.GetUnknowns()

    def _read_impedance(self, names):
        data = json.loads(self.settings["impedance"].WriteJsonString())
        kind = data.pop("type", None)
        if kind == "disk":
            if len(self.nodes) != 1: raise Exception(f"The disk is rigid, and the foundation has {len(self.nodes)} nodes")
            vertical = self.settings["vertical_axis"].GetInt()
            directions = ["vertical" if i == vertical else "horizontal" for i in range(3)] + ["torsion" if i == vertical else "rocking" for i in range(3)]
            self.impedance = convolution_quadrature.CreateDiskImpedance(data["shear_modulus"], data["poisson_ratio"], data["density"], data["radius"], [directions[_COMPONENTS.index(name)] for name in names])
        elif kind == "file":
            values = np.load(data["file_name"])
            self.impedance, self.static_stiffness = values["values"], values["static"]
        else: raise Exception("The type of the impedance must be \"disk\" or \"file\", or use SetImpedance in Python")
