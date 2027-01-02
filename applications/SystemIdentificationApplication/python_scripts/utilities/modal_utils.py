import typing

import numpy

import KratosMultiphysics as Kratos
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis
from KratosMultiphysics.StructuralMechanicsApplication.modal_correlation import CalculateMAC, PairModes

def CalculateSensorModes(list_of_sensors: 'list[KratosSI.Sensors.Sensor]', modal_basis: ModalBasis) -> numpy.ndarray:
    """Values of the sensors in each mode.

    The sensors can be of any type. They must belong to the model part of the modal basis. The displacements of the model part
    do not change.

    Returns:
        numpy.ndarray: One row per mode and one column per sensor.
    """
    utility, model_part = modal_basis.utility, modal_basis.model_part
    solution = utility.GetSolution()
    result = numpy.zeros((modal_basis.number_of_modes, len(list_of_sensors)))
    size = max(numpy.ptp([[node.X0, node.Y0, node.Z0] for node in model_part.Nodes], axis=0).max(), 1e-300)
    try:
        for i, mode in enumerate(modal_basis.modes):
            # Small displacements, because some elements are not linear
            factor = 1e-6 * size / numpy.abs(mode).max()
            utility.SetSolution(Kratos.Vector(factor * mode))
            result[i] = [sensor.CalculateValue(model_part) / factor for sensor in list_of_sensors]
    finally:
        utility.SetSolution(solution)
    return result

def CheckEigenvalueGaps(eigenvalues: numpy.ndarray, mode_indices: 'typing.Iterable[int]', minimum_gap: float) -> None:
    """The derivatives of repeated eigenvalues do not exist, because the modes are not unique."""
    for i in mode_indices:
        for j in (i - 1, i + 1):
            if 0 <= j < len(eigenvalues) and abs(eigenvalues[j] - eigenvalues[i]) <= minimum_gap * abs(eigenvalues[i]):
                raise RuntimeError(f"The modes {min(i, j) + 1} and {max(i, j) + 1} have the same eigenvalue, {eigenvalues[i]}. Repeated eigenvalues do not have derivatives. "
                                   "Use another mode, or remove the symmetry of the model.")

def FindModes(modal_basis: ModalBasis, number_of_measured_modes: int, mode_numbers: 'list[int]' = [], list_of_sensors: 'list[KratosSI.Sensors.Sensor]' = [],
              measured_shapes: 'numpy.ndarray | None' = None, minimum_mac: float = 0.6) -> 'list[int]':
    """Index of the computed mode of each measured one: from the shapes if they are given, from "mode_numbers" (from 1), or the first ones."""
    if measured_shapes is not None:
        mac = CalculateMAC(measured_shapes, CalculateSensorModes(list_of_sensors, modal_basis))
        pairs = dict(PairModes(mac, minimum_mac))
        missing = [i for i in range(number_of_measured_modes) if i not in pairs]
        if missing:
            raise RuntimeError("There are no computed modes for the measured ones " + ", ".join(f"{i + 1} (largest MAC {mac[i].max():.3f})" for i in missing) + f". The minimum MAC is {minimum_mac}. Compute more modes.")
        return [pairs[i] for i in range(number_of_measured_modes)]
    indices = [number - 1 for number in mode_numbers] if mode_numbers else list(range(number_of_measured_modes))
    if len(indices) != number_of_measured_modes:
        raise RuntimeError(f"There are {number_of_measured_modes} measured frequencies and {len(indices)} mode numbers.")
    if min(indices) < 0 or max(indices) >= modal_basis.number_of_modes:
        raise RuntimeError(f"The mode {max(indices) + 1} is needed and the eigenvalue analysis has only {modal_basis.number_of_modes} modes.")
    return indices

def CalculateFrequencySensitivities(modal_basis: ModalBasis, mode_indices: 'list[int]', elements: Kratos.ElementsArray, variable: Kratos.DoubleVariable,
                                    relative_perturbation: float = 1e-4, minimum_gap: float = 1e-6) -> numpy.ndarray:
    """Derivatives of the frequencies, in Hz, with respect to a property of each element.

    Returns:
        numpy.ndarray: One row per mode of mode_indices, and one column per element.
    """
    CheckEigenvalueGaps(modal_basis.eigenvalues, mode_indices, minimum_gap)
    eigenvalues = modal_basis.eigenvalues[mode_indices]
    if numpy.any(eigenvalues <= 0.0):
        raise RuntimeError("The frequencies of the rigid modes do not have derivatives.")
    modes = Kratos.Matrix(modal_basis.modes[mode_indices])
    products = numpy.array(modal_basis.utility.CalculatePropertySensitivities(elements, variable, modes, modes, Kratos.Vector(eigenvalues), relative_perturbation))
    # d(w^2) = phi^T (dK - w^2 dM) phi / m,  and  f = w / (2 pi)
    return products / (modal_basis.generalised_masses[mode_indices] * 4.0 * numpy.pi * numpy.sqrt(eigenvalues))[:, None]
