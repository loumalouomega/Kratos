"""Response of a soil with horizontal layers to the waves that go up from the bedrock, with the equivalent linear method"""
import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.seismic.accelerogram import Accelerogram
from KratosMultiphysics.StructuralMechanicsApplication.seismic.free_field import ElasticSoil, ElasticSoilColumn


class SoilCurves:
    """Ratio of the secant shear modulus G / G_0, and damping ratio, for the amplitude of the shear strain (not in percentage). Between the points they are linear in the logarithm of the strain"""

    def __init__(self, strains, modulus_ratios, damping_ratios):
        self.strains, self.modulus_ratios, self.damping_ratios = (np.array(values, dtype=float) for values in (strains, modulus_ratios, damping_ratios))
        if not len(self.strains) == len(self.modulus_ratios) == len(self.damping_ratios) >= 2: raise ValueError("The curves must have the same number of points, two or more.")
        if self.strains[0] <= 0.0 or np.any(np.diff(self.strains) <= 0.0): raise ValueError("The strains of the curves must be positive, in ascending order.")
        if np.any(self.modulus_ratios <= 0.0) or np.any(self.modulus_ratios > 1.0): raise ValueError("The modulus ratios must be between 0 and 1.")
        if np.any(self.damping_ratios < 0.0) or np.any(self.damping_ratios >= 0.7): raise ValueError("The damping ratios must be between 0 and 0.7. They are not percentages.")

    def __call__(self, strain):
        x = np.log(np.maximum(strain, 1.0e-12))
        return np.interp(x, np.log(self.strains), self.modulus_ratios), np.interp(x, np.log(self.strains), self.damping_ratios)

    @staticmethod
    def _default_strains():
        return np.logspace(-6.0, -1.0, 51)

    @classmethod
    def Darendeli(cls, plasticity_index, mean_stress, over_consolidation_ratio=1.0, frequency=1.0, cycles=10.0, strains=None):
        """M.B. Darendeli, Development of a new family of normalized modulus reduction and material damping curves, PhD thesis, University of Texas at Austin, 2001. The plasticity index is in percentage, and the mean effective
        stress in Pa"""
        strains = cls._default_strains() if strains is None else np.asarray(strains, dtype=float)
        pressure, g = mean_stress / 101325.0, 100.0 * strains
        reference = (0.0352 + 0.0010 * plasticity_index * over_consolidation_ratio**0.3246) * pressure**0.3483
        a = 0.9190
        ratios = 1.0 / (1.0 + (g / reference)**a)
        x = g / reference
        # Masing damping of the hyperbola with the exponent 1, and its correction
        masing = 100.0 / math.pi * np.where(x < 1.0e-3, 2.0 * x / 3.0, 4.0 * (1.0 + 1.0 / np.maximum(x, 1.0e-3)) * (1.0 - np.log1p(x) / np.maximum(x, 1.0e-3)) - 2.0)
        c = (-1.1143 * a**2 + 1.8618 * a + 0.2523, 0.0805 * a**2 - 0.0710 * a - 0.0095, -0.0005 * a**2 + 0.0002 * a + 0.0003)
        masing = c[0] * masing + c[1] * masing**2 + c[2] * masing**3
        minimum = (0.8005 + 0.0129 * plasticity_index * over_consolidation_ratio**-0.1069) * pressure**-0.2889 * (1.0 + 0.2919 * math.log(frequency))
        # Over 2 %, out of the tests, the equation of the damping decreases
        return cls(strains, ratios, np.maximum.accumulate(0.01 * ((0.6329 - 0.0057 * math.log(cycles)) * ratios**0.1 * masing + minimum)))

    @classmethod
    def IshibashiZhang(cls, plasticity_index, mean_stress, strains=None):
        """I. Ishibashi, X. Zhang, Unified dynamic shear moduli and damping ratios of sand and clay, Soils and Foundations 33, 1993. The plasticity index is in percentage, and the mean effective stress in Pa"""
        strains = cls._default_strains() if strains is None else np.asarray(strains, dtype=float)
        index = plasticity_index
        if index <= 0.0: n = 0.0
        elif index <= 15.0: n = 3.37e-6 * index**1.404
        elif index <= 70.0: n = 7.0e-7 * index**1.976
        else: n = 2.7e-5 * index**1.115
        decay = math.exp(-0.0145 * index**1.3) if index > 0.0 else 1.0
        factor = 0.5 * (1.0 + np.tanh(np.log(((0.000102 + n) / strains)**0.492)))
        exponent = 0.272 * (1.0 - np.tanh(np.log((0.000556 / strains)**0.4))) * decay
        ratios = np.minimum(factor * (0.001 * mean_stress)**exponent, 1.0)
        return cls(strains, ratios, 0.333 * 0.5 * (1.0 + decay) * (0.586 * ratios**2 - 1.547 * ratios + 1.0))

    @classmethod
    def Hyperbolic(cls, reference_strain, exponent=1.0, minimum_damping=0.0, masing_factor=1.0, strains=None):
        """G / G_0 = 1 / (1 + (g / g_r)^n), as in the Iwan laws of ConstitutiveLawsApplication, and the damping of the cycles of Masing multiplied by a factor"""
        strains = cls._default_strains() if strains is None else np.asarray(strains, dtype=float)
        ratios = 1.0 / (1.0 + (strains / reference_strain)**exponent)
        # Loop area / (4 pi elastic energy) = 2 / pi (2 int(tau) / (tau g) - 1)
        t = (np.arange(400) + 0.5) / 400
        energy = np.array([np.mean(t * g / (1.0 + (t * g / reference_strain)**exponent)) * g for g in strains])
        damping = 2.0 / math.pi * (2.0 * energy / (ratios * strains**2) - 1.0)
        return cls(strains, ratios, minimum_damping + masing_factor * np.maximum(damping, 0.0))

    @classmethod
    def FromParameters(cls, settings):
        """{"type" : "table", "strains" : [], "modulus_ratios" : [], "damping_ratios" : []}, or the name and the arguments of one of the functions of this class"""
        names = {"table" : cls, "darendeli" : cls.Darendeli, "ishibashi_zhang" : cls.IshibashiZhang, "hyperbolic" : cls.Hyperbolic}
        kind = settings["type"].GetString()
        if kind not in names: raise Exception("The type of the curves must be one of {}, and not \"{}\".".format(list(names), kind))
        return names[kind](**{key : value.GetVector() if value.IsVector() or value.IsArray() else value.GetDouble() for key, value in settings.items() if key != "type"})


class SoilLayer:
    """"soil" is an ElasticSoil with the moduli for small strains. Without curves the layer is linear, with "damping". With "blow_count", the corrected N of the penetration test, its water pressure grows with the cycles"""

    def __init__(self, thickness, soil, curves=None, damping=0.0, blow_count=None):
        if thickness <= 0.0: raise ValueError("The thickness of a layer must be positive.")
        if not 0.0 <= damping < 0.7: raise ValueError("The damping ratio of a layer must be between 0 and 0.7. It is not a percentage.")
        self.thickness, self.soil, self.curves, self.damping, self.blow_count = thickness, soil, curves, damping, blow_count


def CalculateHalfCycles(strains):
    """Amplitudes of the half cycles, which are the extreme values between two zeros"""
    strains = np.asarray(strains)
    signs = np.sign(strains)
    nonzero = np.nonzero(signs)[0]
    if len(nonzero) == 0: return np.zeros(0)
    starts = nonzero[np.append(True, np.diff(signs[nonzero]) != 0)]
    return np.maximum.reduceat(np.abs(strains), starts)


def CalculateWaterPressureRatio(half_cycles, blow_count):
    """Ratio of the excess of water pressure, r_u, in a sand under half cycles of shear strain. P.M. Byrne, A cyclic shear-volume coupling and pore pressure model for sand, Second International Conference on Recent Advances in
    Geotechnical Earthquake Engineering and Soil Dynamics, St. Louis, 1991. The relation between the volumetric strain and the pressure is the one of the manual of DEFI_SOL_EQUI, R4.05.06"""
    c_1 = 8.7 / blow_count**1.25
    c_2 = 0.4 / c_1
    volume = 0.0
    for strain in half_cycles:
        if strain > 0.0: volume += 0.5 * strain * c_1 * math.exp(-c_2 * volume / strain)
    return 1.0 - math.exp(-(10.0 * blow_count + 160.0) * volume)


def CalculatePeakFactor(angular_frequencies, density, duration):
    """Mean of the largest value divided by the standard deviation, A.G. Davenport, Note on the distribution of the largest value of a random function with application to gust loading, Proc. Inst. Civ. Eng. 28, 1964"""
    w = np.asarray(angular_frequencies)
    moments = [np.trapezoid(density * w**n, w) for n in (0, 2)]
    if moments[0] <= 0.0: return 0.0
    crossings = max(math.sqrt(moments[1] / moments[0]) / (2.0 * math.pi) * duration, 2.0)
    root = math.sqrt(2.0 * math.log(crossings))
    return root + 0.5772 / root


class EquivalentLinearColumn:
    """Layers over an elastic half-space, in the frequency domain. Each layer has a constant shear modulus and damping in all the motion, for the effective strain, a part of its largest one. P.B. Schnabel, J. Lysmer, H.B. Seed,
    SHAKE: a computer program for earthquake response analysis of horizontally layered sites, report EERC 72-12, University of California, Berkeley, 1972.

    The layers are from the surface to the bedrock. The strain of a layer is the one of its middle, so divide the thick ones ("maximum_thickness").
    "bedrock" is an ElasticSoil, or None if it is rigid.

    The places of the motions are the depth of a point and "kind": "within", the real motion, or "outcrop", two times the waves that go up, which is the motion in the surface of the ground if the layers over the point did
    not exist.
    """

    def __init__(self, layers, bedrock, bedrock_damping=0.0, maximum_thickness=None, effective_strain_ratio=0.65, modulus_type="lysmer", kept_parameter="poisson_ratio", water_pressure_factor=1.0):
        self.layers = []
        for layer in layers:
            number = 1 if maximum_thickness is None else int(math.ceil(layer.thickness / maximum_thickness - 1.0e-9))
            self.layers += [SoilLayer(layer.thickness / number, layer.soil, layer.curves, layer.damping, layer.blow_count) for _ in range(number)]
        if not self.layers: raise ValueError("The column does not have layers.")
        if modulus_type not in ("lysmer", "viscous"): raise ValueError("The type of the complex modulus must be \"lysmer\" or \"viscous\".")
        if kept_parameter not in ("poisson_ratio", "bulk_modulus", "pressure_velocity"): raise ValueError("The elastic parameter that does not change must be \"poisson_ratio\", \"bulk_modulus\" or \"pressure_velocity\".")
        self.bedrock, self.bedrock_damping, self.effective_strain_ratio = bedrock, bedrock_damping, effective_strain_ratio
        self.modulus_type, self.kept_parameter, self.water_pressure_factor = modulus_type, kept_parameter, water_pressure_factor
        self.thicknesses = np.array([layer.thickness for layer in self.layers])
        self.densities = np.array([layer.soil.density for layer in self.layers])
        self.initial_moduli = np.array([layer.soil.mu for layer in self.layers])
        self.depths = np.append(0.0, np.cumsum(self.thicknesses)) # Of the interfaces
        self.Reset()

    def Reset(self):
        self.moduli = self.initial_moduli.copy()
        self.dampings = np.array([layer.damping if layer.curves is None else float(layer.curves(1.0e-6)[1]) for layer in self.layers])
        self.water_pressure_ratios, self.strains = np.zeros(len(self.layers)), np.zeros(len(self.layers))
        self.number_of_iterations, self.is_converged = 0, False

    def _complex(self, modulus, damping):
        if self.modulus_type == "viscous": return modulus * (1.0 + 2.0j * damping)
        # The modulus of the complex number is G, so the amplitude does not depend on the damping. J. Lysmer
        return modulus * (1.0 - 2.0 * damping**2 + 2.0j * damping * math.sqrt(1.0 - damping**2))

    def _calculate_waves(self, w):
        """Waves that go up (A) and down (B) at the top of each layer and of the bedrock, for a unit displacement of the surface, and the wave numbers"""
        size = len(self.layers)
        up, down, k = np.empty((size + 1, len(w)), dtype=complex), np.empty((size + 1, len(w)), dtype=complex), np.empty((size + 1, len(w)), dtype=complex)
        moduli = [self._complex(g, d) for g, d in zip(self.moduli, self.dampings)] + ([] if self.bedrock is None else [self._complex(self.bedrock.mu, self.bedrock_damping)])
        densities = list(self.densities) + ([] if self.bedrock is None else [self.bedrock.density])
        velocities = [np.sqrt(modulus / density) for modulus, density in zip(moduli, densities)]
        up[0] = down[0] = 0.5
        for i in range(size):
            k[i] = w / velocities[i]
            phase = np.exp(1.0j * k[i] * self.thicknesses[i])
            # If the bedrock is rigid, these are the waves of the last layer at its bottom
            ratio = 1.0 if i == size - 1 and self.bedrock is None else densities[i] * velocities[i] / (densities[i + 1] * velocities[i + 1])
            up[i + 1] = 0.5 * (up[i] * (1.0 + ratio) * phase + down[i] * (1.0 - ratio) / phase)
            down[i + 1] = 0.5 * (up[i] * (1.0 - ratio) * phase + down[i] * (1.0 + ratio) / phase)
        k[size] = 0.0 if self.bedrock is None else w / velocities[size]
        return up, down, k

    def _locate(self, depth):
        """Layer and distance to its top. In an interface it is the layer under it, as the outcrop motion needs"""
        index = int(np.searchsorted(self.depths, depth + 1.0e-9 * self.depths[-1])) - 1
        if index < 0: raise ValueError("The depth {} is not in the ground.".format(depth))
        return index, max(0.0, depth - self.depths[index])

    def _evaluate(self, waves, place):
        depth, kind = place
        if kind not in ("within", "outcrop"): raise ValueError("The kind of the motion must be \"within\" or \"outcrop\", and not \"{}\".".format(kind))
        up, down, k = waves
        index, z = self._locate(depth)
        phase = np.exp(1.0j * k[index] * z)
        if kind == "outcrop":
            if index == len(self.layers) and self.bedrock is None: raise ValueError("A rigid bedrock does not have an outcrop motion different from the one of the base. Use \"within\".")
            return 2.0 * up[index] * phase
        return up[index] * phase + down[index] / phase

    def CalculateTransferFunction(self, frequencies, output=(0.0, "within"), input=None):
        """Complex ratio of two motions, with the frequencies in Hz. By default the input is the bedrock: its outcrop motion, or the one of the base if it is rigid"""
        waves = self._calculate_waves(2.0 * math.pi * np.asarray(frequencies, dtype=float))
        return self._evaluate(waves, output) / self._evaluate(waves, self._get_input(input))

    def _get_input(self, place):
        return place if place is not None else (self.depths[-1], "within" if self.bedrock is None else "outcrop")

    def _calculate_strain_functions(self, w, place):
        """Shear strain in the middle of each layer for a unit acceleration in the input"""
        waves = self._calculate_waves(w)
        reference = self._evaluate(waves, self._get_input(place))
        up, down, k = waves
        result = np.zeros((len(self.layers), len(w)), dtype=complex)
        for i, thickness in enumerate(self.thicknesses):
            phase = np.exp(0.5j * k[i] * thickness)
            result[i, 1:] = (1.0j * k[i] * (up[i] * phase - down[i] / phase) / reference)[1:] / -w[1:]**2
        return result

    def _get_materials(self, effective_strains, half_cycles):
        """Shear modulus, damping and ratio of water pressure of each layer for its strain"""
        moduli, dampings, ratios = self.initial_moduli.copy(), self.dampings.copy(), np.zeros(len(self.layers))
        for i, layer in enumerate(self.layers):
            if layer.curves is not None:
                ratio, dampings[i] = layer.curves(effective_strains[i])
                moduli[i] *= ratio
            if layer.blow_count is not None:
                ratios[i] = CalculateWaterPressureRatio(half_cycles(i), layer.blow_count)
                moduli[i] *= math.sqrt(max(1.0 - self.water_pressure_factor * ratios[i], 1.0e-4))
        return moduli, dampings, ratios

    def _iterate(self, calculate_strains, tolerance, maximum_iterations):
        """"calculate_strains" gives the largest strains for the current materials, and a function with the half cycles of each layer. The iteration is for the logarithm of the strains, with the acceleration of D.G. Anderson, Iterative
        procedures for nonlinear integral equations, J. ACM 12, 1965, because with strong motions the direct one is slow"""
        self.is_converged = False
        positions, residuals, last = [], [], None
        for self.number_of_iterations in range(1, maximum_iterations + 1):
            self.strains, half_cycles = calculate_strains()
            self.stresses = self.moduli * self.strains
            effective = self.effective_strain_ratio * self.strains
            moduli, dampings, water_pressure_ratios = self._get_materials(effective, half_cycles)
            change = max(np.max(np.abs(moduli / self.moduli - 1.0)), np.max(np.abs(dampings - self.dampings) / np.maximum(dampings, 0.01)))
            self.water_pressure_ratios = water_pressure_ratios
            if change < tolerance:
                self.is_converged = True
                break
            new = np.log(np.maximum(effective, 1.0e-12))
            if last is not None:
                positions, residuals = (positions + [new])[-4:], (residuals + [new - last])[-4:]
                if len(residuals) > 1:
                    differences = np.diff(residuals, axis=0).T
                    factors = np.linalg.lstsq(differences, residuals[-1], rcond=1.0e-8)[0]
                    accelerated = new - np.diff(positions, axis=0).T @ factors
                    # Never far from the direct iteration
                    new = new + np.clip(accelerated - new, -1.0, 1.0)
            last = new
            self.moduli, self.dampings, _ = self._get_materials(np.exp(new), half_cycles)
        if not self.is_converged: KM.Logger.PrintWarning("EquivalentLinearColumn", "The moduli of the layers have not converged in {} iterations.".format(maximum_iterations))
        return self.is_converged

    def Run(self, record, input=None, tolerance=0.01, maximum_iterations=30, maximum_frequency=None, quiet_time=None):
        """Iterates until the modulus and the damping of each layer are the ones of its strain. "input" is the place of the record. The results are in "moduli", "dampings", "strains" (the largest ones), "stresses" and
        "water_pressure_ratios", and CalculateMotion gives the motions.

        The waves of the frequencies larger than "maximum_frequency" are not used. It is necessary when the input is in the surface, because there the damping amplifies the noise of the high frequencies in the deep layers."""
        self.record, self.input = record, input
        quiet_time = max(0.25 * record.duration, 5.0) if quiet_time is None else quiet_time
        self._number = 2**int(math.ceil(math.log2(len(record.acceleration) + quiet_time / record.time_step)))
        self._w = 2.0 * math.pi * np.fft.rfftfreq(self._number, record.time_step)
        self._spectrum = np.fft.rfft(record.acceleration, self._number)
        if maximum_frequency is not None: self._spectrum[self._w > 2.0 * math.pi * maximum_frequency] = 0.0

        def calculate_strains():
            histories = np.fft.irfft(self._calculate_strain_functions(self._w, input) * self._spectrum, self._number, axis=1)
            self.strain_histories = histories[:, :len(record.acceleration)]
            return np.abs(histories).max(axis=1), lambda i: CalculateHalfCycles(histories[i])
        return self._iterate(calculate_strains, tolerance, maximum_iterations)

    def RunDensity(self, angular_frequencies, density, duration, input=None, tolerance=0.01, maximum_iterations=30):
        """The same iteration without a record. The acceleration is a random process with a one-sided power density S(w), and the largest strain is its standard deviation multiplied by the peak factor. The water pressure has the cycles
        of this process with the effective strain"""
        w = np.asarray(angular_frequencies, dtype=float)
        if w[0] != 0.0: raise ValueError("The first frequency must be zero.")
        self._w, self._density, self._duration, self.input = w, np.asarray(density, dtype=float), duration, input

        def calculate_strains():
            densities = np.abs(self._calculate_strain_functions(w, input))**2 * self._density
            strains = np.sqrt(np.trapezoid(densities, w, axis=1)) * np.array([CalculatePeakFactor(w, item, duration) for item in densities])

            def half_cycles(i):
                rate = math.sqrt(np.trapezoid(densities[i] * w**2, w) / np.trapezoid(densities[i], w)) / math.pi
                return [self.effective_strain_ratio * strains[i]] * max(1, int(rate * duration))
            return strains, half_cycles
        return self._iterate(calculate_strains, tolerance, maximum_iterations)

    def CalculateMotion(self, depth=0.0, kind="within"):
        """Accelerogram in a depth, after Run"""
        waves = self._calculate_waves(self._w)
        values = np.fft.irfft(self._evaluate(waves, (depth, kind)) / self._evaluate(waves, self._get_input(self.input)) * self._spectrum, self._number)
        return Accelerogram(self.record.time_step, values[:len(self.record.acceleration)], self.record.gravity)

    def CalculateDensity(self, depth=0.0, kind="within"):
        """Power density of the acceleration in a depth, after RunDensity"""
        waves = self._calculate_waves(self._w)
        return np.abs(self._evaluate(waves, (depth, kind)) / self._evaluate(waves, self._get_input(self.input)))**2 * self._density

    def CalculatePeakAcceleration(self, depth=0.0, kind="within"):
        """After RunDensity"""
        density = self.CalculateDensity(depth, kind)
        return math.sqrt(np.trapezoid(density, self._w)) * CalculatePeakFactor(self._w, density, self._duration)

    def GetSoils(self):
        """ElasticSoil of each layer with the final shear modulus. "kept_parameter" gives the other elastic constant. In saturated soils keep the bulk modulus"""
        soils = []
        for layer, modulus in zip(self.layers, self.moduli):
            soil = layer.soil
            if self.kept_parameter == "poisson_ratio": poisson = soil.poisson_ratio
            else:
                bulk = soil.young_modulus / (3.0 * (1.0 - 2.0 * soil.poisson_ratio))
                if self.kept_parameter == "pressure_velocity": bulk += 4.0 / 3.0 * (soil.mu - modulus)
                poisson = (3.0 * bulk - 2.0 * modulus) / (2.0 * (3.0 * bulk + modulus))
            fluid_modulus = soil.lame + 2.0 * soil.mu - soil.young_modulus * (1.0 - soil.poisson_ratio) / ((1.0 + soil.poisson_ratio) * (1.0 - 2.0 * soil.poisson_ratio))
            soils.append(ElasticSoil(soil.density, 2.0 * modulus * (1.0 + poisson), poisson, fluid_modulus if fluid_modulus > 1.0e-9 * soil.lame else 0.0))
        return soils

    def CalculateRayleighCoefficients(self, first_frequency, second_frequency):
        """Of each layer, with its damping in two frequencies, for example the first natural one and the main one of the motion"""
        w_1, w_2 = 2.0 * math.pi * first_frequency, 2.0 * math.pi * second_frequency
        return 2.0 * self.dampings * w_1 * w_2 / (w_1 + w_2), 2.0 * self.dampings / (w_1 + w_2)

    def CreateProperties(self, model_part, rayleigh_frequencies, first_id=None):
        """One Properties for each layer, with the elastic constants, the density and the Rayleigh damping"""
        root = model_part.GetRootModelPart()
        if first_id is None: first_id = 1 + max([0] + [properties.Id for properties in root.Properties])
        alphas, betas = self.CalculateRayleighCoefficients(*rayleigh_frequencies)
        result = []
        for i, (soil, alpha, beta) in enumerate(zip(self.GetSoils(), alphas, betas)):
            properties = root.CreateNewProperties(first_id + i)
            self._set_properties(properties, soil, alpha, beta)
            result.append(properties)
        return result

    @staticmethod
    def _set_properties(properties, soil, alpha, beta):
        for variable, value in ((KM.DENSITY, soil.density), (KM.YOUNG_MODULUS, soil.young_modulus), (KM.POISSON_RATIO, soil.poisson_ratio), (SMA.RAYLEIGH_ALPHA, alpha), (SMA.RAYLEIGH_BETA, beta)):
            properties[variable] = float(value)

    def ApplyToModelPart(self, model_part, surface_level, rayleigh_frequencies, axis=1):
        """Gives the materials of the layers to the elements and the conditions, for the level of their centers. The elements keep the rest of their properties, as the law and the thickness. It must be before the initialisation of the
        elements, and the conditions of the lateral absorbing boundaries must be in the model part or be created later. The ones that are under the layers do not change"""
        root, soils = model_part.GetRootModelPart(), self.GetSoils()
        alphas, betas = self.CalculateRayleighCoefficients(*rayleigh_frequencies)
        next_id, created = 1 + max([0] + [properties.Id for properties in root.Properties]), {}
        for entity in list(model_part.Elements) + list(model_part.Conditions):
            nodes = entity.GetNodes()
            depth = surface_level - sum((node.X0, node.Y0, node.Z0)[axis] for node in nodes) / len(nodes)
            if not -1.0e-9 <= depth / self.depths[-1] < 1.0 - 1.0e-9: continue
            layer, _ = self._locate(max(depth, 0.0))
            key = (entity.Properties.Id, layer)
            if key not in created:
                properties = KM.Properties(entity.Properties)
                properties.Id = next_id
                next_id += 1
                self._set_properties(properties, soils[layer], alphas[layer], betas[layer])
                root.AddProperties(properties)
                created[key] = properties
            entity.Properties = created[key]
        return len(created)

    def CreateElasticColumn(self, surface_level, rayleigh_frequencies, axis=1, use_lumped_mass=False, divisions=1):
        """ElasticSoilColumn with the final materials, whose motion can go to the boundaries of a model"""
        if self.bedrock is None: raise Exception("The column for the boundaries of a model needs an elastic bedrock.")
        alphas, betas = self.CalculateRayleighCoefficients(*rayleigh_frequencies)
        fine = np.append(0.0, np.cumsum(np.repeat(self.thicknesses / divisions, divisions)))
        repeat = lambda values: [value for value in values[::-1] for _ in range(divisions)]
        return ElasticSoilColumn((surface_level - fine)[::-1], repeat(self.GetSoils()), self.bedrock, axis, use_lumped_mass, repeat(list(alphas)), repeat(list(betas)))

    @classmethod
    def FromParameters(cls, settings):
        """"layers" is a list, from the surface, with "thickness", the elastic parameters of ElasticSoil, and the optional "curves" (see SoilCurves), "damping" and "blow_count". The rest are the arguments of this class"""
        soil_names = ("density", "shear_velocity", "pressure_velocity", "young_modulus", "poisson_ratio", "fluid_modulus")

        def create_soil(item):
            values = KM.Parameters("{}")
            for name in soil_names:
                if item.Has(name): values.AddValue(name, item[name])
            return ElasticSoil.FromParameters(values)
        layers, arguments = [], {}
        for item in settings["layers"].values():
            unknown = set(item.keys()) - set(soil_names) - {"thickness", "curves", "damping", "blow_count"}
            if unknown: raise Exception("A layer of soil cannot have {}.".format(sorted(unknown)))
            layers.append(SoilLayer(item["thickness"].GetDouble(), create_soil(item), SoilCurves.FromParameters(item["curves"]) if item.Has("curves") else None,
                item["damping"].GetDouble() if item.Has("damping") else 0.0, item["blow_count"].GetDouble() if item.Has("blow_count") else None))
        for key, value in settings.items():
            if key not in ("layers", "bedrock"): arguments[key] = value.GetString() if value.IsString() else value.GetDouble()
        return cls(layers, create_soil(settings["bedrock"]) if settings.Has("bedrock") else None, **arguments)
