import numpy as np

# Importing the Kratos Library
import KratosMultiphysics as KM


def SetModalDamping(builder_and_solver, basis, damping_ratios, rayleigh_alpha=0.0, rayleigh_beta=0.0):
    """Gives a damping ratio to each mode of a ModalBasis in a transient analysis with a ModalDampingBuilderAndSolver.

    The ratios are a number for all the modes, or a list with one for each of them. The rest of the motion, rigid motions
    included, does not have any damping, or only the Rayleigh damping of the analysis, alpha M + beta K, if it is given here.
    That one is subtracted from the modes, so that their ratios are always the ones of the arguments:

        C = alpha M + beta K + sum_i (2 z_i w_i - alpha - beta w_i^2) / m_i (M phi_i) (M phi_i)^T
    """
    ratios = np.broadcast_to(np.asarray(damping_ratios, dtype=float), (basis.number_of_modes,))
    frequencies = basis.angular_frequencies
    coefficients = (2.0 * ratios * frequencies - rayleigh_alpha - rayleigh_beta * frequencies**2) / basis.generalised_masses
    builder_and_solver.SetModes(basis.utility, KM.Matrix(basis.modes), KM.Vector(coefficients))
