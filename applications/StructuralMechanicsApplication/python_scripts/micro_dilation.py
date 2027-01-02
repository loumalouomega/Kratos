"""Width of the shear bands of a material with the regularisation of MicroDilationElement, and the coefficient for a given width.

In a band with normal 1 the increments of the strain 11 (e) and of the shear strain 12 (g) fulfil

    H_1111 e + H_1112 g - c e'' = constant,    H_1211 e + H_1212 g = constant    ->    c e'' = -A e,    A = (H_1211 H_1112 - H_1111 H_1212) / H_1212

where H is the tangent of the law in the axes of the band, which is always normal to the plane XY. With A > 0 the solutions are waves of length L = 2 pi sqrt(c / A). The band is one of them: c = A (L / 2 pi)^2. With the largest A of all the directions, L is the smallest width.
This is the relation of Fernandes et al. (2008), with c = 3 a1. If H_1212 is not positive in the band, the shear strain localises alone and the regularisation does not act.
"""
import numpy as np


def _rotate(tangents, angles):
    """H_1111, H_1112, H_1211 and H_1212 for each tangent and each angle of the normal with the axis X"""
    tangents = np.asarray(tangents, dtype=float)
    if tangents.ndim == 2:
        tangents = tangents[np.newaxis]
    size = tangents.shape[-1]
    if size not in (3, 4, 6):
        raise ValueError(f"The tangent has {size} strains, and it must have 3, 4 (plane problems) or 6")
    shear = {3: 2, 4: 3, 6: 3}[size]
    c, s = np.cos(angles), np.sin(angles)
    # Strains of e = n x n, and of the engineering shear strain 1. The stresses are the products with the same vectors
    normal, tangential = np.zeros((len(angles), size)), np.zeros((len(angles), size))
    normal[:, 0], normal[:, 1], normal[:, shear] = c * c, s * s, 2.0 * c * s
    tangential[:, 0], tangential[:, 1], tangential[:, shear] = -c * s, c * s, c * c - s * s
    # The same vectors project the stresses: n . sigma . n and n . sigma . t
    product = lambda a, b: np.einsum("ai,pij,aj->pa", a, tangents, b)
    return product(normal, normal), product(normal, tangential), product(tangential, normal), product(tangential, tangential)


def CalculateBandModulus(tangents, number_of_angles=180):
    """The largest A of each tangent, its angle (radians, of the normal of the band), and if the material is unstable in a direction where the shear strain localises alone. A is not positive if there are not bands"""
    angles = np.arange(number_of_angles) * np.pi / number_of_angles
    h11, h12, h21, h22 = _rotate(tangents, angles)
    scale = np.abs(h11).max(axis=1, keepdims=True)
    has_shear_stiffness = h22 > 1.0e-9 * scale
    values = np.where(has_shear_stiffness, (h12 * h21 - h11 * h22) / np.where(has_shear_stiffness, h22, 1.0), -np.inf)
    best = values.argmax(axis=1)
    return values[np.arange(len(values)), best], angles[best], np.logical_not(has_shear_stiffness).any(axis=1)


def CalculateGradientCoefficient(tangent, band_width, number_of_angles=180):
    """c for the width of the band. Zero if the material does not have bands with this tangent"""
    modulus, _, _ = CalculateBandModulus(tangent, number_of_angles)
    return max(0.0, float(modulus[0])) * (band_width / (2.0 * np.pi))**2


def CalculateBandWidth(tangent, gradient_coefficient, number_of_angles=180):
    """Width of the band, infinite if the material does not have bands with this tangent"""
    modulus, _, _ = CalculateBandModulus(tangent, number_of_angles)
    return 2.0 * np.pi * np.sqrt(gradient_coefficient / modulus[0]) if modulus[0] > 0.0 else np.inf
