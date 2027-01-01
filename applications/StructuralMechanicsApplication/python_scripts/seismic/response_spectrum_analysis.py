import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.seismic import modal_combination
from KratosMultiphysics.StructuralMechanicsApplication.seismic import response_spectrum_tools


# S, TB, TC and TD recommended in EN 1998-1, tables 3.2 and 3.3. The national annexes can have other values.
_eurocode_soils = {
    1 : {"A" : (1.0, 0.15, 0.4, 2.0), "B" : (1.2, 0.15, 0.5, 2.0), "C" : (1.15, 0.2, 0.6, 2.0), "D" : (1.35, 0.2, 0.8, 2.0), "E" : (1.4, 0.15, 0.5, 2.0)},
    2 : {"A" : (1.0, 0.05, 0.25, 1.2), "B" : (1.35, 0.05, 0.25, 1.2), "C" : (1.5, 0.1, 0.25, 1.2), "D" : (1.8, 0.1, 0.3, 1.2), "E" : (1.6, 0.05, 0.25, 1.2)}}


def CreateSpectrum(settings):
    """Spectrum from its settings. "type" is "table", "EN1998-1", "EN1998-1_design" or "ASCE7". With a "soil" (A to E) the values of S, TB, TC and TD are the recommended ones of EN 1998-1."""
    defaults = {
        "table" : """{"type" : "", "scale" : 1.0, "abscissa" : "frequency", "kind" : "acceleration", "damping" : 0.05, "values" : [[1.0, 1.0]], "curves" : []}""",
        "EN1998-1" : """{"type" : "", "scale" : 1.0, "ag" : 1.0, "S" : 1.0, "TB" : 0.15, "TC" : 0.5, "TD" : 2.0, "soil" : "", "spectrum_type" : 1}""",
        "EN1998-1_design" : """{"type" : "", "scale" : 1.0, "ag" : 1.0, "S" : 1.0, "TB" : 0.15, "TC" : 0.5, "TD" : 2.0, "soil" : "", "spectrum_type" : 1, "q" : 1.5, "beta" : 0.2}""",
        "ASCE7" : """{"type" : "", "scale" : 1.0, "SDS" : 1.0, "SD1" : 0.6, "TL" : 8.0}"""}
    kind = settings["type"].GetString()
    if kind not in defaults: raise Exception('Unknown type of spectrum "{}". The options are {}.'.format(kind, list(defaults)))
    settings.ValidateAndAssignDefaults(KM.Parameters(defaults[kind]))
    get = lambda name: settings[name].GetDouble()
    scale = get("scale")
    if kind.startswith("EN1998-1"):
        soil = settings["soil"].GetString()
        shape = _eurocode_soils[settings["spectrum_type"].GetInt()][soil] if soil else [get(name) for name in ("S", "TB", "TC", "TD")]
    if kind == "table":
        curves = [settings["curves"][i] for i in range(settings["curves"].size())] or [settings]
        spectra = []
        for curve in curves:
            table = np.array(curve["values"].GetMatrix())
            spectra.append(response_spectrum_tools.CreateSpectrumFromTable(table[:, 0], table[:, 1], curve["damping"].GetDouble(), settings["abscissa"].GetString(), settings["kind"].GetString()).Scale(scale))
    elif kind == "EN1998-1":
        spectra = [response_spectrum_tools.CreateEurocode8Spectrum(get("ag"), *shape, damping).Scale(scale) for damping in np.unique(np.append(np.geomspace(0.005, 0.3, 25), [0.02, 0.05, 0.1]))]
    elif kind == "EN1998-1_design":
        spectra = [response_spectrum_tools.CreateEurocode8DesignSpectrum(get("ag"), *shape, get("q"), get("beta")).Scale(scale)]
    else:
        spectra = [response_spectrum_tools.CreateAsce7Spectrum(get("SDS"), get("SD1"), get("TL")).Scale(scale)]
    return response_spectrum_tools.DampedSpectrum(spectra)


def CalculateGuptaFrequencies(spectrum, damping):
    """The two frequencies of the rule of Gupta from the largest acceleration and pseudo-velocity, and from the frequency where the acceleration is the one of the ground"""
    f = response_spectrum_tools.GetFrequencies(0.1, 50.0, 100)
    accelerations = spectrum(f, damping)
    first = accelerations.max() / (2.0 * math.pi * (accelerations / (2.0 * math.pi * f)).max())
    rigid = f[np.flatnonzero(accelerations > 1.02 * accelerations[-1]).max(initial=0)]
    return first, (first + 2.0 * max(rigid, 1.01 * first)) / 3.0


class _Fields:
    """Displacements and absolute accelerations of some static states, in arrays [state, dof]. The forces of a state are the ones of the displacements with its inertia."""

    def __init__(self, displacements, accelerations):
        self.displacements, self.accelerations = displacements, accelerations


class Result:
    """Combined values of a result.

    "values" is the largest absolute value of each component. "combinations" has all the combinations of the directions, and "minimum" and "maximum" are their limits. "inertial" and "anchor" are
    the parts of the accelerations and of the relative motion of the supports. "directional" has one value for each direction. "modal" has, for each direction, the responses [mode, component]
    of each group of supports that moves together.
    """


class ResponseSpectrumAnalysis:
    """Largest responses of a structure under seismic motions given by their response spectra, from its modes.

    The response of the mode i in the direction k is Gamma_ik R(phi_i) Sa_k(f_i, z_i) / w_i^2. Any linear result can be used, and it is computed for each mode before the combination, because
    the results of the combined displacements are wrong. The results that are not linear, like the von Mises stress, give an error.

    The inertia that the modes do not carry is added as a static state with the acceleration of the spectrum at high frequencies ("zero_period_acceleration", by default the one of the last mode).

    The settings are in GetDefaultParameters. Each one of "directions" has:
        "direction" : a vector, or the name of a direction of ModalBasis
        "spectrum"  : see CreateSpectrum
        "scale"     : factor of the spectrum
        "sign_mode" : the results take the sign of this mode (1 is the first one), or the one of the mode with the largest effective mass if it is -1. Only with the rule "newmark". Then the components
                      of a combination, e.g. an axial force and a moment, can be used together.
        "zero_period_acceleration" : 0 uses the spectrum
        "supports"  : groups of supports with different motions. Each one has "model_part_name", with its nodes, "spectrum", "scale" and "anchor_displacement", its relative static displacement.
                      With "correlated_supports" their responses are added with their signs, mode by mode; if not, they are independent.

    Order: correlated supports, modes, independent supports, directions. With one support the missing mass and the rigid part (rule of Gupta) are in phase, so they are added before the
    quadratic sum with the dynamic part.
    """

    def __init__(self, basis, settings, model=None):
        settings.RecursivelyValidateAndAssignDefaults(self.GetDefaultParameters())
        self.basis, self.settings, self.model = basis, settings, model
        modal = settings["modal_combination"]
        self.rule = modal["type"].GetString()
        cut_off = modal["cut_off_frequency"].GetDouble()
        frequencies = basis.frequencies
        if (frequencies <= 1.0e-6 * frequencies.max()).any(): raise Exception("The structure has rigid modes, so the response spectrum method cannot be used.")
        self.active = np.flatnonzero(frequencies <= cut_off) if cut_off > 0.0 else np.arange(basis.number_of_modes)
        if len(self.active) == 0: raise Exception("There are not modes with a frequency below the cut-off frequency.")
        self.frequencies = frequencies[self.active]
        self.angular_frequencies = basis.angular_frequencies[self.active]
        self.modes = basis.modes[self.active]
        damping = settings["modal_damping"]
        if damping["values"].size() > 0:
            self.damping = np.array(damping["values"].GetVector())
            if len(self.damping) < len(self.active): raise Exception("There are {} damping ratios for {} modes.".format(len(self.damping), len(self.active)))
            self.damping = self.damping[self.active]
        else:
            self.damping = np.full(len(self.active), damping["constant"].GetDouble())
        self.direction_rule = settings["directional_combination"]["type"].GetString()
        self.cases = [self._CreateDirection(settings["directions"][i]) for i in range(settings["directions"].size())]
        if not self.cases: raise Exception('There are not "directions".')
        if self.direction_rule != "newmark" and any(case["sign_mode"] is not None for case in self.cases):
            raise Exception('The results with sign need the rule "newmark" for the directions, because the quadratic sum has no sign.')

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "modal_combination"       : {
                "type" : "CQC", "missing_mass_correction" : true, "cut_off_frequency" : 0.0, "duration" : 10.0, "gupta_frequencies" : []
            },
            "directional_combination" : {"type" : "quadratic", "factor" : 0.3},
            "directions"              : [],
            "modal_damping"           : {"constant" : 0.05, "values" : []}
        }""")

    def _GetMotion(self, settings, get):
        if settings.IsString(): return get(settings.GetString())
        return sum(component * get(name) for name, component in zip("XYZ", settings.GetVector()) if component != 0.0)

    def _CreateDirection(self, settings):
        settings.ValidateAndAssignDefaults(KM.Parameters("""{
            "direction" : [1.0, 0.0, 0.0], "spectrum" : {}, "scale" : 1.0, "zero_period_acceleration" : 0.0, "sign_mode" : 0, "supports" : [], "correlated_supports" : false
        }""") if not settings.Has("direction") or not settings["direction"].IsString() else KM.Parameters("""{
            "direction" : "X", "spectrum" : {}, "scale" : 1.0, "zero_period_acceleration" : 0.0, "sign_mode" : 0, "supports" : [], "correlated_supports" : false
        }"""))
        direction = settings["direction"]
        mass = self.basis.generalised_masses[self.active]
        supports = []
        names = []
        if settings["supports"].size() == 0:
            supports.append((self._GetMotion(direction, self.basis.GetUnitMotion), settings["spectrum"], settings["scale"].GetDouble(), 0.0))
        for i in range(settings["supports"].size()):
            support = settings["supports"][i]
            support.ValidateAndAssignDefaults(KM.Parameters("""{"model_part_name" : "", "spectrum" : {}, "scale" : 1.0, "anchor_displacement" : 0.0}"""))
            names.append(support["model_part_name"].GetString())
            nodes = {node.Id for node in self.model[names[-1]].Nodes}
            spectrum = support["spectrum"] if support["spectrum"].Has("type") else settings["spectrum"]
            supports.append((self._GetMotion(direction, lambda name: self.basis.GetSupportMotion(nodes, name)), spectrum, settings["scale"].GetDouble() * support["scale"].GetDouble(), support["anchor_displacement"].GetDouble()))

        case = {"supports" : [], "correlated" : settings["correlated_supports"].GetBool(), "several" : len(names) > 0, "sign_mode" : None}
        for motion, spectrum_settings, scale, anchor in supports:
            spectrum = CreateSpectrum(spectrum_settings.Clone())
            participation = self.basis.modes_mass[self.active] @ motion / mass
            accelerations = scale * spectrum(self.frequencies, self.damping)
            rigid = settings["zero_period_acceleration"].GetDouble()
            if rigid == 0.0: rigid = accelerations[-1]
            case["supports"].append({"motion" : motion, "spectrum" : spectrum, "scale" : scale, "participation" : participation, "accelerations" : accelerations, "anchor" : anchor, "zero_period" : rigid})
        mode = settings["sign_mode"].GetInt()
        if mode > 0:
            if mode - 1 not in self.active: raise Exception("The mode {} does not exist or it is above the cut-off frequency.".format(mode))
            case["sign_mode"] = int(np.flatnonzero(self.active == mode - 1)[0])
        elif mode < 0:
            case["sign_mode"] = int(np.argmax(sum(support["participation"] for support in case["supports"])**2 * mass))
        return case

    # Static states

    def _GetFields(self):
        """The modes, and then for each support its missing inertia and its motion"""
        displacements = [mode for mode in self.modes]
        accelerations = [-w**2 * mode for w, mode in zip(self.angular_frequencies, self.modes)]
        for case in self.cases:
            for support in case["supports"]:
                # The absolute acceleration of the part that follows the support is the one of the ground
                residual = support["motion"] - support["participation"] @ self.modes
                inertia = np.where(np.array(self.basis.utility.GetFixedDofs()) > 0.5, 0.0, self.basis.MultiplyMass(residual))
                displacements.append(-self.basis.SolveStatic(inertia))
                accelerations.append(residual)
                displacements.append(support["motion"])
                accelerations.append(np.zeros(len(residual)))
        return _Fields(np.array(displacements), np.array(accelerations))

    def _GetScales(self, displacements):
        """Factors of the states to have small displacements, because the elements with large rotations are only linear with them"""
        coordinates = np.array([[node.X0, node.Y0, node.Z0] for node in self.basis.model_part.Nodes])
        scales = np.abs(displacements).max(axis=1) / (1.0e-6 * np.linalg.norm(np.ptp(coordinates, axis=0)))
        scales[scales == 0.0] = 1.0
        return scales

    def CalculateResponses(self, name, model_part=None):
        """Values of a result in all the states, and the description of each component: (node, variable) or (element, integration point, component)"""
        if not hasattr(self, "fields"): self.fields = self._GetFields()
        fields, utility = self.fields, self.basis.utility
        nodal = {"DISPLACEMENT" : "DISPLACEMENT_", "ROTATION" : "ROTATION_", "ACCELERATION" : "DISPLACEMENT_", "ANGULAR_ACCELERATION" : "ROTATION_", "REACTION" : "DISPLACEMENT_", "REACTION_MOMENT" : "ROTATION_"}
        if name in nodal:
            names, ids = utility.GetDofVariableNames(), utility.GetDofNodeIds()
            is_reaction = name.startswith("REACTION")
            fixed = np.array(utility.GetFixedDofs()) > 0.5
            nodes = None if model_part is None else {node.Id for node in model_part.Nodes}
            indices = [i for i, variable in enumerate(names) if variable.startswith(nodal[name]) and (fixed[i] or not is_reaction) and (nodes is None or ids[i] in nodes)]
            layout = [(ids[i], name + "_" + names[i][-1]) for i in indices]
            if is_reaction:
                values = np.array([self.basis.MultiplyStiffness(u) + self.basis.MultiplyMass(a) for u, a in zip(fields.displacements, fields.accelerations)])
            else:
                values = fields.accelerations if name.endswith("ACCELERATION") else fields.displacements
            return values[:, indices], layout

        model_part = self.basis.model_part if model_part is None else model_part
        variable = KM.KratosGlobals.GetVariable(name)
        get = lambda: np.array(SMA.ElementResultsUtilities.GetResults(model_part, variable))
        saved = utility.GetSolution()
        try:
            scales = self._GetScales(fields.displacements)
            values = []
            for displacement, scale in zip(fields.displacements, scales):
                utility.SetSolution(KM.Vector(displacement / scale))
                values.append(scale * get())
            values = np.array(values)
            layout = [tuple(entry) for entry in SMA.ElementResultsUtilities.GetResultsLayout(model_part, variable)]
            if len(layout) == 0: raise Exception("The elements of {} do not give {}.".format(model_part.FullName(), name))
            # Another state with the signs changed, to know if the result is linear
            factors = (-1.0)**np.arange(len(values)) / (scales * (1.0 + np.arange(len(values))))
            utility.SetSolution(KM.Vector(factors @ fields.displacements))
            limit = 1.0e-5 * (np.abs(factors)[:, None] * np.abs(values)).sum(axis=0).max()
            if np.abs(get() - factors @ values).max() > limit:
                raise Exception("{} is not a linear result, so it cannot be combined. Use its components, e.g. the stresses or the forces.".format(name))
        finally:
            utility.SetSolution(saved)
        return values, layout

    def CalculateSectionForces(self, section):
        """Combined forces and moments in a SectionForcesUtility. The components are (F_X, F_Y, F_Z, M_X, M_Y, M_Z)."""
        if not hasattr(self, "fields"): self.fields = self._GetFields()
        values = np.array(section.CalculateFields(self.basis.utility, KM.Matrix(self.fields.displacements), KM.Matrix(self.fields.accelerations)))
        return self.Combine(values, [("SECTION", name) for name in ("F_X", "F_Y", "F_Z", "M_X", "M_Y", "M_Z")])

    # Combination

    def Calculate(self, name, model_part=None):
        """Combined values of a result: a nodal one (DISPLACEMENT, ROTATION, absolute ACCELERATION, REACTION and REACTION_MOMENT), or any linear one of the elements"""
        return self.Combine(*self.CalculateResponses(name, model_part))

    def _CombineModes(self, responses, support, missing):
        factors = None
        modal = self.settings["modal_combination"]
        if self.rule == "GUPTA":
            if modal["gupta_frequencies"].size() == 2:
                first, second = modal["gupta_frequencies"].GetVector()
            else:
                first, second = CalculateGuptaFrequencies(support["spectrum"], np.mean(self.damping))
            factors = modal_combination.CalculateRigidFactors(self.frequencies, first, second)
        dynamic, rigid = modal_combination.CombineModes(responses, self.angular_frequencies, self.damping, self.rule, modal["duration"].GetDouble(), factors)
        return dynamic, rigid + missing

    def Combine(self, values, layout=None):
        """Combination of the values of a result in the states of this analysis, an array [state, component]"""
        number_of_modes = len(self.active)
        modes, others = values[:number_of_modes], values[number_of_modes:]
        use_missing = self.settings["modal_combination"]["missing_mass_correction"].GetBool()
        total, inertial, anchors, modal = [], [], [], []
        position = 0
        for case in self.cases:
            responses, missing, anchor = [], [], []
            for support in case["supports"]:
                factors = support["participation"] * support["accelerations"] / self.angular_frequencies**2
                responses.append(factors[:, None] * modes)
                missing.append((support["zero_period"] if use_missing else 0.0) * others[position])
                anchor.append(support["anchor"] * others[position + 1])
                position += 2
            # The dynamic response has the sign of a positive ground acceleration
            responses = [-response for response in responses]
            modal.append(responses)
            if case["correlated"] and case["several"]:
                groups = [(sum(responses), case["supports"][0], sum(missing))]
                anchor = [sum(anchor)]
            else:
                groups = list(zip(responses, case["supports"], missing))
            square = 0.0
            for group_responses, support, group_missing in groups:
                dynamic, rigid = self._CombineModes(group_responses, support, group_missing)
                square = square + dynamic**2 + rigid**2
            anchor_square = sum(value**2 for value in anchor)
            sign = 1.0
            if case["sign_mode"] is not None:
                sign = np.where(sum(response[case["sign_mode"]] for response in responses) < 0.0, -1.0, 1.0)
            inertial.append(sign * np.sqrt(square))
            anchors.append(sign * np.sqrt(anchor_square))
            total.append(sign * np.sqrt(square + anchor_square))

        factor = self.settings["directional_combination"]["factor"].GetDouble()
        combine = lambda parts: modal_combination.CombineDirections(parts, self.direction_rule, factor)
        result = Result()
        result.layout = layout
        result.combinations = combine(total)
        result.maximum, result.minimum = result.combinations.max(axis=0), result.combinations.min(axis=0)
        result.values = np.abs(result.combinations).max(axis=0)
        result.inertial, result.anchor = np.abs(combine(inertial)).max(axis=0), np.abs(combine(anchors)).max(axis=0)
        result.directional, result.modal = np.array(total), modal
        return result

    def CalculateSimultaneousValues(self, values):
        """Sets of values that can happen at the same time, for the design with several components.

        The states have the last dimension of the components of a point, [state, ..., component]. With a quadratic combination the possible values are in an ellipsoid. This gives the points where each
        component is the largest or the smallest one, in an array [set, ..., component], with two sets for each component. See C. Menun, A. Der Kiureghian, J. Struct. Eng. 126 (2000) 468-476.
        """
        if self.direction_rule != "quadratic" or self.rule not in ("CQC", "SRSS"): raise Exception('The simultaneous values need the rules "CQC" or "SRSS" for the modes and "quadratic" for the directions.')
        number_of_modes = len(self.active)
        use_missing = self.settings["modal_combination"]["missing_mass_correction"].GetBool()
        correlation = modal_combination.CalculateCQCCorrelation(self.angular_frequencies, self.damping) if self.rule == "CQC" else np.eye(number_of_modes)
        size = values.shape[-1]
        covariance = np.zeros(values.shape[1:] + (size,))
        position = number_of_modes
        for case in self.cases:
            groups = []
            for support in case["supports"]:
                factors = -support["participation"] * support["accelerations"] / self.angular_frequencies**2
                groups.append([np.tensordot(np.diag(factors), values[:number_of_modes], axes=1), (support["zero_period"] if use_missing else 0.0) * values[position], support["anchor"] * values[position + 1]])
                position += 2
            if case["correlated"]: groups = [[sum(parts) for parts in zip(*groups)]]
            for responses, missing, anchor in groups:
                covariance += np.einsum("i...a,i...b->...ab", responses, np.tensordot(correlation, responses, axes=1))
                covariance += np.einsum("...a,...b->...ab", missing, missing) + np.einsum("...a,...b->...ab", anchor, anchor)
        largest = np.sqrt(np.maximum(np.einsum("...aa->...a", covariance), 0.0))
        sets = []
        for a in range(size):
            scale = np.where(largest[..., a] > 1.0e-12 * max(largest.max(), 1.0e-300), largest[..., a], np.inf)
            point = covariance[..., a] / scale[..., None]
            sets += [point, -point]
        return np.array(sets)

    def CalculateShellForces(self, utility, displacements):
        """Forces of a ReinforcementDesignUtility without stored cases, with the rows of its GetUnitCase, in each one of the displacements"""
        saved = self.basis.utility.GetSolution()
        forces = []
        try:
            for displacement, scale in zip(displacements, self._GetScales(displacements)):
                self.basis.utility.SetSolution(KM.Vector(displacement / scale))
                utility.StoreUnitCase()
                forces.append(scale * np.array(utility.GetUnitCase(len(forces))))
        finally:
            self.basis.utility.SetSolution(saved)
        return np.array(forces)

    def AddToReinforcementDesign(self, utility, permanent_forces=None):
        """Adds the seismic combinations to a ReinforcementDesignUtility without stored cases. "permanent_forces" are the ones of the permanent loads, from CalculateShellForces. Returns the forces of all the states."""
        if not hasattr(self, "fields"): self.fields = self._GetFields()
        forces = self.CalculateShellForces(utility, self.fields.displacements)
        permanent = np.zeros(forces[0].shape) if permanent_forces is None else np.asarray(permanent_forces)
        for values in self.CalculateSimultaneousValues(forces):
            utility.AddForces(KM.Matrix(permanent + values))
        return forces
