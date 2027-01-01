import numpy as np

"""Parameters of ReinforcedConcretePlateConstitutiveLaw from the data of the section, or from curves that are computed or measured."""


def IdentifyFromSection(thickness, concrete_young_modulus, poisson_ratio, tensile_strength, steel_young_modulus, steel_area_per_face, lever_arm):
    """The stiffness and the strength of the section, before and after the concrete in tension cracks.

    steel_area_per_face is the area per unit of length in each face and in one direction. The law is isotropic before yielding, so with different areas in both directions
    use the average. lever_arm is the distance between the steel of both faces. The results do not have tension stiffening: with it, use IdentifyFromCurves.
    """
    ratio = steel_young_modulus / concrete_young_modulus
    h, area, distance = thickness, steel_area_per_face, 0.5 * lever_arm
    # Only the part that the concrete does not already have in the place of the steel
    membrane = concrete_young_modulus * (h + 2.0 * (ratio - 1.0) * area)
    bending = concrete_young_modulus * (h**3 / 12.0 + 2.0 * (ratio - 1.0) * area * distance**2)
    # Depth of the compression when the concrete in tension is cracked: b x^2 / 2 + (n - 1) A (x - c) = n A (h - c - x). If the steel near the compression is in tension, n is also used there
    cover = 0.5 * h - distance
    for factor in (ratio - 1.0, ratio):
        b, c = (factor + ratio) * area, -(factor * area * cover + ratio * area * (h - cover))
        depth = -b + np.sqrt(b * b - 2.0 * c)
        if depth >= cover: break
    cracked = concrete_young_modulus * (depth**3 / 3.0 + factor * area * (depth - cover)**2 + ratio * area * (h - cover - depth)**2)
    return {
        "THICKNESS" : h,
        "YOUNG_MODULUS" : membrane / h,
        "BENDING_YOUNG_MODULUS" : 12.0 * bending / h**3,
        "POISSON_RATIO" : poisson_ratio,
        "CRACKING_FORCE" : tensile_strength / concrete_young_modulus * membrane,
        "CRACKING_MOMENT" : tensile_strength / concrete_young_modulus * bending / (0.5 * h),
        "CRACKED_TENSION_RATIO" : 2.0 * steel_young_modulus * area / membrane,
        "CRACKED_BENDING_RATIO" : cracked / bending}


def FitBilinearCurve(strains, forces):
    """Returns the initial slope, the force at the change of the slope, and the quotient of both slopes, with least squares. The curve starts in zero, without yielding"""
    strains, forces = np.asarray(strains, dtype=float), np.asarray(forces, dtype=float)
    if len(strains) < 4 or np.any(np.diff(strains) <= 0.0) or strains[0] < 0.0:
        raise Exception("The curve needs at least 4 points with positive and increasing strains.")

    def fit(limit):
        basis = np.column_stack((np.minimum(strains, limit), np.maximum(strains - limit, 0.0)))
        slopes = np.linalg.lstsq(basis, forces, rcond=None)[0]
        return slopes, np.sum((basis @ slopes - forces)**2)
    # The error has several local minima, so first all the curve is explored
    start, end = strains[strains > 0.0][0], strains[-2]
    for _ in range(12):
        limits = np.linspace(start, end, 41)
        i = int(np.argmin([fit(limit)[1] for limit in limits]))
        start, end = limits[max(i - 1, 0)], limits[min(i + 1, 40)]
    slopes, _ = fit(limits[i])
    if not 0.0 < slopes[1] < slopes[0]:
        raise Exception("The second slope of the curve must be positive and smaller than the first one. The slopes are {} and {}.".format(*slopes))
    return slopes[0], slopes[0] * limits[i], slopes[1] / slopes[0]


def IdentifyFromCurves(thickness, poisson_ratio, membrane_strains, membrane_forces, curvatures, moments):
    """From the curves of tension and bending in one direction, with free lateral strain and before the yielding of the steel"""
    membrane, cracking_force, tension_ratio = FitBilinearCurve(membrane_strains, membrane_forces)
    bending, cracking_moment, bending_ratio = FitBilinearCurve(curvatures, moments)
    return {
        "THICKNESS" : thickness,
        "YOUNG_MODULUS" : membrane / thickness,
        "BENDING_YOUNG_MODULUS" : 12.0 * bending / thickness**3,
        "POISSON_RATIO" : poisson_ratio,
        "CRACKING_FORCE" : cracking_force,
        "CRACKING_MOMENT" : cracking_moment,
        "CRACKED_TENSION_RATIO" : tension_ratio,
        "CRACKED_BENDING_RATIO" : bending_ratio}
