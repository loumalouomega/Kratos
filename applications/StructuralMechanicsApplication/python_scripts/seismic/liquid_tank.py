"""Pressures of the liquid in vertical cylindrical tanks with an earthquake, for an incompressible liquid without viscosity and small waves.

EN 1998-4:2006, annex A. M.A. Haroun, G.W. Housner, Seismic design of liquid storage tanks, J. Technical Councils ASCE 107(1), 1981.
The tank is anchored, and its bottom is flat and rigid.
"""

import math

import numpy as np

_angles = np.pi * (np.arange(2000) + 0.5) / 2000


def _scaled_bessel_i(order, x):
    """exp(-x) I_n(x), from its integral. The rule has exponential convergence"""
    return np.mean(np.exp(np.multiply.outer(np.asarray(x, dtype=float), np.cos(_angles) - 1.0)) * np.cos(order * _angles), axis=-1)


def _bessel_j1(x):
    return np.mean(np.cos(_angles - np.multiply.outer(np.asarray(x, dtype=float), np.sin(_angles))), axis=-1)


def _bessel_j1_derivative(x):
    """J1' = J0 - J1 / x"""
    return np.mean(np.cos(np.multiply.outer(np.asarray(x, dtype=float), np.sin(_angles))), axis=-1) - _bessel_j1(x) / x


def _find_wave_numbers(number):
    """Zeros of J1': 1.841, 5.331, 8.536..."""
    result = []
    for n in range(number):
        # They are near (n + 1/4) pi, for n = 1, 2...
        low, high = (1.0, 3.0) if n == 0 else ((n + 1 - 0.4) * math.pi, (n + 1 + 0.1) * math.pi)
        sign = math.copysign(1.0, _bessel_j1_derivative(low))
        for _ in range(60):
            middle = 0.5 * (low + high)
            if _bessel_j1_derivative(middle) * sign > 0.0: low = middle
            else: high = middle
        result.append(0.5 * (low + high))
    return np.array(result)


class LiquidTank:
    """radius and height of the liquid, its density and the gravity.

    The coordinates are r, from the axis, and z, from the bottom. The pressures are for an unit acceleration and in the vertical plane of the earthquake: the ones of the horizontal motion are multiplied by cos(theta).
    """

    def __init__(self, radius, height, density, gravity=9.81, number_of_terms=200, number_of_convective_modes=1):
        if min(radius, height, density, gravity) <= 0.0: raise ValueError("The radius, the height, the density and the gravity must be positive.")
        self.radius, self.height, self.density, self.gravity = radius, height, density, gravity
        self.wave_numbers = _find_wave_numbers(number_of_convective_modes)
        self.k = (2.0 * np.arange(number_of_terms) + 1.0) * math.pi / (2.0 * height)
        x = self.k * radius
        self.i1 = _scaled_bessel_i(1, x)
        # I1(x) / I1'(x)
        self.ratios = self.i1 / (_scaled_bessel_i(0, x) - self.i1 / x)
        self.mass = density * math.pi * radius**2 * height

    def _sum(self, coefficients, r, z):
        """Solution of the Laplace equation with zero pressure in the surface, whose normal acceleration in the wall has the coefficients of cos(k z)"""
        r, z = np.broadcast_arrays(np.asarray(r, dtype=float), np.asarray(z, dtype=float))
        x = np.multiply.outer(np.minimum(r, self.radius), self.k)
        quotient = np.ones(x.shape)
        inside = r < self.radius * (1.0 - 1.0e-9)
        if np.any(inside): quotient[inside] = _scaled_bessel_i(1, x[inside]) / self.i1 * np.exp(x[inside] - self.k * self.radius)
        return np.where(z <= self.height, self.density * np.sum(coefficients * self.ratios / self.k * quotient * np.cos(np.multiply.outer(z, self.k)), axis=-1), 0.0)

    def _get_coefficients(self, shape):
        """Of the shape of the motion of the wall, which is 1, or a function of z"""
        signs = (-1.0)**np.arange(len(self.k))
        if shape is None: return 2.0 / self.height * signs / self.k
        # Linear between the points, with exact integrals
        z = np.linspace(0.0, self.height, 401)
        values = np.array([float(shape(value)) for value in z])
        slopes = np.diff(values) / np.diff(z)
        kz = np.multiply.outer(self.k, z)
        integral = values[-1] * np.sin(kz[:, -1]) / self.k + np.sum(slopes * np.diff(np.cos(kz), axis=1), axis=1) / self.k**2
        return 2.0 / self.height * integral

    def CalculateImpulsivePressure(self, r, z, shape=None):
        """The wall moves with the ground, or with the relative motion "shape"(z)"""
        return self._sum(self._get_coefficients(shape), r, z)

    def CalculateParticipation(self, shape, wall_mass=0.0):
        """Factor between the generalised coordinate of the shape of the wall and the response of an oscillator. wall_mass: by unit of area"""
        z = self.height * (np.arange(2000) + 0.5) / 2000
        values = np.array([float(shape(value)) for value in z])
        rigid, flexible = self.CalculateImpulsivePressure(self.radius, z), self.CalculateImpulsivePressure(self.radius, z, shape)
        return float(np.sum((rigid + wall_mass) * values) / np.sum((flexible + wall_mass * values) * values))

    def CalculateConvectivePressure(self, r, z, mode=0):
        number = self.wave_numbers[mode]
        r, z = np.broadcast_arrays(np.asarray(r, dtype=float), np.asarray(z, dtype=float))
        a, b = number * z / self.radius, number * self.height / self.radius
        # cosh(a) / cosh(b) without overflow
        vertical = np.exp(a - b) * (1.0 + np.exp(-2.0 * a)) / (1.0 + math.exp(-2.0 * b))
        radial = _bessel_j1(number * np.minimum(r / self.radius, 1.0)) / _bessel_j1(number)
        return np.where(z <= self.height, 2.0 / (number**2 - 1.0) * self.density * self.radius * vertical * radial, 0.0)

    def GetConvectiveFrequency(self, mode=0):
        number = self.wave_numbers[mode]
        return math.sqrt(self.gravity * number / self.radius * math.tanh(number * self.height / self.radius)) / (2.0 * math.pi)

    def CalculateBreathingPressure(self, z):
        """Of the vertical earthquake in a flexible wall with its lower edge fixed"""
        slenderness = self.height / self.radius
        factor = 1.0 if slenderness < 0.8 else 1.078 + 0.274 * math.log(slenderness)
        return np.where(np.asarray(z) <= self.height, 0.815 * factor * self.density * self.height * np.cos(0.5 * math.pi * np.asarray(z) / self.height), 0.0)

    def CalculateWaveHeight(self, convective_accelerations):
        """Largest one over the surface of the liquid, in the wall, from the accelerations of each mode: EN 1998-4 (A.15) has 0.84 for the first one"""
        heights = [self.radius * 2.0 / (number**2 - 1.0) * value / self.gravity for number, value in zip(self.wave_numbers, np.atleast_1d(convective_accelerations))]
        return math.sqrt(sum(value**2 for value in heights))

    def GetImpulsiveMass(self):
        """Mass, and heights of its force: only with the pressure of the wall, and also with the one of the bottom"""
        signs = (-1.0)**np.arange(len(self.k))
        coefficients = math.pi * self.radius * self.density * self._get_coefficients(None) * self.ratios / self.k
        mass = np.sum(coefficients * signs / self.k)
        moment = np.sum(coefficients * (self.height * signs / self.k - 1.0 / self.k**2))
        # int_0^R r^2 I1(k r) dr = R^2 I2(k R) / k, and I2 / I1 = I1' / I1 - 1 / x
        x = self.k * self.radius
        bottom = np.sum(coefficients * self.radius * (1.0 / self.ratios - 1.0 / x) / self.k)
        return float(mass), float(moment / mass), float((moment + bottom) / mass)

    def GetConvectiveMass(self, mode=0):
        number = self.wave_numbers[mode]
        b = number * self.height / self.radius
        mass = self.mass * 2.0 * math.tanh(b) / (b * (number**2 - 1.0))
        inverse = 1.0 / math.cosh(b) if b < 700.0 else 0.0
        height = self.height * (1.0 - (1.0 - inverse) / (b * math.tanh(b)))
        # int_0^R r^2 J1(number r / R) dr, with J1' = 0, is R^3 J1(number) / number^2
        bottom = self.mass * 2.0 * self.height * inverse / (b**2 * (number**2 - 1.0))
        return mass, height, height + bottom / mass
