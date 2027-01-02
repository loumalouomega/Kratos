import math

import numpy as np

import KratosMultiphysics as KM


def CalculateSurfaceStiffness(length_y, length_z, shear_modulus, poisson_ratio):
    """Static stiffnesses of a rigid rectangular plate on an elastic half-space, by the formulas of A. Pais, E. Kausel, Approximate formulas for dynamic stiffnesses of rigid foundations, Soil Dynamics and Earthquake Engineering 7, 1988

    They are returned with the names of the settings of the component "footing" of DiscreteLaw"""
    if min(length_y, length_z, shear_modulus) <= 0.0 or not 0.0 <= poisson_ratio <= 0.5: raise ValueError("The lengths and the shear modulus must be positive, and the Poisson ratio must be between 0 and 0.5")
    b, ratio = 0.5 * min(length_y, length_z), max(length_y, length_z) / min(length_y, length_z)
    translation, rotation = shear_modulus * b / (2.0 - poisson_ratio), shear_modulus * b**3 / (1.0 - poisson_ratio)
    long = translation * (6.8 * ratio**0.65 + 2.4)
    short = translation * (6.8 * ratio**0.65 + 0.8 * ratio + 1.6)
    # Around the axis of the long side, and around the one of the short side
    weak = rotation * (3.2 * ratio + 0.8)
    strong = rotation * (3.73 * ratio**2.4 + 0.27)
    is_y_long = length_y >= length_z
    return {"length_y" : length_y, "length_z" : length_z, "vertical_stiffness" : shear_modulus * b / (1.0 - poisson_ratio) * (3.1 * ratio**0.75 + 1.6), "horizontal_stiffness" : [long, short] if is_y_long else [short, long],
        "rotational_stiffness" : [weak, strong] if is_y_long else [strong, weak], "torsional_stiffness" : shear_modulus * b**3 * (4.25 * ratio**2.45 + 4.06)}


def CalculateUpliftMoment(compression, length, stiffness, rotation):
    """Moment of a footing on springs without tension, with a constant compression"""
    limit = compression * length / (6.0 * stiffness)
    if abs(rotation) <= limit: return stiffness * rotation
    return math.copysign(0.5 * compression * length * (1.0 - 2.0 / 3.0 * math.sqrt(limit / abs(rotation))), rotation)


def GetResults(element, process_info, length_y, length_z):
    """Permanent displacements of the footing, its contact ratio and its compression, for an element whose law has the component "footing" in the first place"""
    law = element.CalculateOnIntegrationPoints(KM.CONSTITUTIVE_LAW, process_info)[0]
    state = np.array(law.GetValue(KM.KratosGlobals.GetVariable("INTERNAL_VARIABLES")))[12:18]
    force = np.array(element.CalculateOnIntegrationPoints(KM.FORCE, process_info)[0])
    moment = np.array(element.CalculateOnIntegrationPoints(KM.MOMENT, process_info)[0])
    compression, ratio = -force[0], 0.0
    if compression > 0.0:
        ratio = 1.0
        for value, length in ((moment[1], length_z), (moment[2], length_y)): ratio *= max(0.0, min(1.0, 1.5 * (1.0 - 2.0 * abs(value) / (length * compression))))
    return {"compression" : compression, "contact_ratio" : ratio, "settlement" : state[0], "slip" : state[1:3], "rotation" : state[3:5]}
