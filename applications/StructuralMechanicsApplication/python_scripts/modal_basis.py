# System imports
import math

import numpy as np

# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


class ModalBasis:
    """Modes of a structure and the quantities that are computed from them.

    The vectors have one component per dof of the model part, and "modes" has one mode per row.
    With the modes phi_i, the angular frequencies w_i and the rigid unit motion r of a direction:

        generalised mass        m_i = phi_i^T M phi_i
        participation factor    Gamma_i = phi_i^T M r / m_i
        effective mass          M_i = (phi_i^T M r)^2 / m_i

    See R.W. Clough, J. Penzien, Dynamics of Structures, 1993, and Kratos/roadmap.md. The mass of the supports that does not
    take part in any mode is given by GetSupportMass, so the effective masses of all the modes plus it are the total mass.
    """

    directions = {"X" : 0, "Y" : 1, "Z" : 2, "ROTATION_X" : 3, "ROTATION_Y" : 4, "ROTATION_Z" : 5}

    def __init__(self, model_part, linear_solver=None, center=(0.0, 0.0, 0.0)):
        """The eigenvalue analysis of the model part has to be done before."""
        utility = SMA.ModalBasisUtility(model_part) if linear_solver is None else SMA.ModalBasisUtility(model_part, linear_solver)
        eigenvalues = np.array(model_part.ProcessInfo[SMA.EIGENVALUE_VECTOR])
        self._Initialize(utility, eigenvalues, np.array(utility.GetModes()), center)
        self.model_part = model_part

    def _Initialize(self, utility, eigenvalues, modes, center):
        self.utility = utility
        self.center = tuple(center)
        order = np.argsort(eigenvalues, kind="stable")
        self.eigenvalues = np.array(eigenvalues)[order]
        self.modes = np.array(modes)[order]
        # Modes multiplied by the mass matrix, used in all the products
        self.modes_mass = np.array([self.MultiplyMass(mode) for mode in self.modes]).reshape(self.modes.shape)
        self.generalised_masses = np.einsum("ij,ij->i", self.modes, self.modes_mass)
        if (self.generalised_masses <= 0.0).any():
            raise Exception("The mode {} has no mass.".format(int(np.argmax(self.generalised_masses <= 0.0)) + 1))

    # Matrix operations

    def MultiplyMass(self, vector):
        return np.array(self.utility.MultiplyMass(KM.Vector(np.asarray(vector, dtype=float))))

    def MultiplyStiffness(self, vector):
        return np.array(self.utility.MultiplyStiffness(KM.Vector(np.asarray(vector, dtype=float))))

    def SolveStatic(self, force):
        return np.array(self.utility.SolveStatic(KM.Vector(np.asarray(force, dtype=float))))

    # Frequencies

    @property
    def number_of_modes(self):
        return len(self.eigenvalues)

    @property
    def angular_frequencies(self):
        """The rigid modes can have negative eigenvalues of the size of the rounding errors."""
        return np.sqrt(np.maximum(self.eigenvalues, 0.0))

    @property
    def frequencies(self):
        return self.angular_frequencies / (2.0 * math.pi)

    # Unit motions

    def GetUnitMotion(self, direction):
        """Rigid motion of the structure. The direction is a key of "directions" or a vector with the motion of all the dofs."""
        if isinstance(direction, str):
            if direction not in self.directions:
                raise Exception('Unknown direction "{}". The options are {}.'.format(direction, list(self.directions)))
            center = KM.Array3([float(x) for x in self.center])
            return np.array(self.utility.CalculateRigidBodyMotion(self.directions[direction], center))
        return np.asarray(direction, dtype=float)

    def GetSupportMotion(self, node_ids, direction):
        """Static displacements when only a group of supports has the rigid motion, and the other ones do not move."""
        if not isinstance(node_ids, (set, frozenset)):
            node_ids = set(node_ids)
        motion = self.GetUnitMotion(direction)
        mask = np.array([node_id in node_ids for node_id in self.utility.GetDofNodeIds()])
        return np.array(self.utility.SolveSupportMotion(KM.Vector(np.where(mask, motion, 0.0))))

    # Participation

    def GetParticipationFactors(self, direction):
        return self.modes_mass @ self.GetUnitMotion(direction) / self.generalised_masses

    def GetParticipationFactorsFromReactions(self, direction):
        """The same factors, from the reactions of the modes. Only valid for rigid motions or motions of the supports."""
        motion = self.GetUnitMotion(direction)
        fixed = np.array(self.utility.GetFixedDofs()) > 0.5
        factors = []
        for eigenvalue, mode, mode_mass, mass in zip(self.eigenvalues, self.modes, self.modes_mass, self.generalised_masses):
            reactions = self.MultiplyStiffness(mode) - eigenvalue * mode_mass
            factors.append(-(reactions[fixed] @ motion[fixed]) / (eigenvalue * mass))
        return np.array(factors)

    def GetEffectiveMasses(self, direction):
        return self.GetParticipationFactors(direction)**2 * self.generalised_masses

    def GetTotalMass(self, direction):
        """Mass of the structure in a direction, with the mass of the supports. In the rotations it is the moment of inertia."""
        motion = self.GetUnitMotion(direction)
        return motion @ self.MultiplyMass(motion)

    def GetModalMass(self, direction):
        """Sum of the effective masses of all the modes of the model, also the ones that have not been computed."""
        inertia = self.MultiplyMass(self.GetUnitMotion(direction))
        return inertia @ np.array(self.utility.SolveMass(KM.Vector(inertia)))

    def GetSupportMass(self, direction):
        """Mass that moves with the supports and does not appear in any mode."""
        return self.GetTotalMass(direction) - self.GetModalMass(direction)

    # Static modes

    def GetStaticMode(self, direction):
        """Static displacements for a unit acceleration."""
        return self.SolveStatic(self.MultiplyMass(self.GetUnitMotion(direction)))

    def GetAttachmentMode(self, node_id, variable):
        """Static displacements for a unit force in one dof, e.g. KM.DISPLACEMENT_X."""
        force = np.zeros(self.modes.shape[1])
        force[self.utility.GetDofIndex(node_id, variable)] = 1.0
        return self.SolveStatic(force)

    def GetResidualInertia(self, direction, number_of_modes=None):
        """Inertia forces for a unit acceleration that are not carried by the first modes. They are zero in the supports."""
        n = self.number_of_modes if number_of_modes is None else number_of_modes
        inertia = self.MultiplyMass(self.GetUnitMotion(direction)) - self.GetParticipationFactors(direction)[:n] @ self.modes_mass[:n]
        return np.where(np.array(self.utility.GetFixedDofs()) > 0.5, 0.0, inertia)

    def GetResidualStaticMode(self, direction, number_of_modes=None):
        """Static displacements caused by the inertia that is not carried by the first modes (missing mass correction)."""
        return self.SolveStatic(self.GetResidualInertia(direction, number_of_modes))

    def AddStaticModes(self, vectors, tolerance=1.0e-8):
        """Returns a basis with these modes and other vectors, for example the ones of GetAttachmentMode, which is needed for local forces.

        The new modes are the solution of the eigenvalue problem in the space of all of them, so they also are orthogonal with respect to the mass and the stiffness. The vectors that are a combination of
        the other ones are not used. See R.R. Craig, A.J. Kurdila, Fundamentals of Structural Dynamics, 2006.
        """
        space = [mode / math.sqrt(mass) for mode, mass in zip(self.modes, self.generalised_masses)]
        for vector in vectors:
            vector = np.array(vector, dtype=float)
            norm = math.sqrt(max(vector @ self.MultiplyMass(vector), 0.0))
            if norm == 0.0: continue
            vector /= norm
            for _ in range(2): # The second time removes the rounding errors
                mass_vector = self.MultiplyMass(vector)
                vector -= sum((mode @ mass_vector) * mode for mode in space)
            norm = math.sqrt(max(vector @ self.MultiplyMass(vector), 0.0))
            if norm > tolerance: space.append(vector / norm)
        space = np.array(space)
        stiffness = space @ np.array([self.MultiplyStiffness(vector) for vector in space]).T
        eigenvalues, combinations = np.linalg.eigh(0.5 * (stiffness + stiffness.T))
        basis = self.__class__.__new__(self.__class__)
        basis._Initialize(self.utility, eigenvalues, combinations.T @ space, self.center)
        basis.model_part = self.model_part
        return basis

    # Checks of the modes

    def CheckMissingModes(self, relative_shift=1.0e-3):
        """Returns how many modes with a lower frequency than the last one are missing, from the number of negative pivots.

        The eigenvalues closer than relative_shift to the last one are not checked, because the modes of its group can be incomplete.
        """
        if self.number_of_modes == 0:
            return 0
        shift = self.eigenvalues[-1] * (1.0 - relative_shift)
        while np.any(np.abs(self.eigenvalues - shift) < 0.1 * relative_shift * self.eigenvalues[-1]):
            shift -= 0.5 * relative_shift * self.eigenvalues[-1]
        return self.utility.CountEigenvaluesBelow(float(shift)) - int(np.sum(self.eigenvalues < shift))

    def GetGroups(self, relative_tolerance=1.0e-6):
        """Lists of modes with the same frequency. The effective mass of a group does not depend on the eigenvalue solver."""
        groups = []
        for i, value in enumerate(self.eigenvalues):
            if i > 0 and abs(value - self.eigenvalues[i - 1]) <= relative_tolerance * max(abs(value), abs(self.eigenvalues[-1]) * 1.0e-9):
                groups[-1].append(i)
            else:
                groups.append([i])
        return groups

    # Output

    def GetTable(self, directions=("X", "Y", "Z")):
        """Table with the frequencies and the fractions of effective mass."""
        directions = [direction for direction in directions if self.GetTotalMass(direction) > 0.0]
        totals = {direction : self.GetTotalMass(direction) for direction in directions}
        fractions = {direction : self.GetEffectiveMasses(direction) / totals[direction] for direction in directions}
        lines = ["{:>5s} {:>14s} {:>14s}".format("Mode", "Frequency", "Period") + "".join("{:>12s}{:>10s}".format("M_" + d, "Sum") for d in directions)]
        for i, frequency in enumerate(self.frequencies):
            period = 1.0 / frequency if frequency > 0.0 else math.inf
            lines.append("{:5d} {:14.6g} {:14.6g}".format(i + 1, frequency, period)
                + "".join("{:12.4%}{:10.2%}".format(fractions[d][i], fractions[d][:i + 1].sum()) for d in directions))
        lines.append("{:<35s}".format("Mass of the supports") + "".join("{:12.4%}{:10s}".format(self.GetSupportMass(d) / totals[d], "") for d in directions))
        return "\n".join(lines)

    def Save(self, file_name):
        """Saves the modes in the compressed format of numpy."""
        ids, names, coordinates = self._GetMesh(self.utility)
        with open(file_name, "wb") as file:
            np.savez_compressed(file, eigenvalues=self.eigenvalues, modes=self.modes, center=np.array(self.center),
                node_ids=ids, variables=names, fixed_dofs=np.array(self.utility.GetFixedDofs()), motions=coordinates)

    @classmethod
    def Load(cls, file_name, model_part, linear_solver=None):
        """Reads the modes. The model part must be the one that was used to compute them."""
        utility = SMA.ModalBasisUtility(model_part) if linear_solver is None else SMA.ModalBasisUtility(model_part, linear_solver)
        ids, names, coordinates = cls._GetMesh(utility)
        with np.load(file_name, allow_pickle=False) as data:
            if not np.array_equal(ids, data["node_ids"]) or not np.array_equal(names, data["variables"]):
                raise Exception('The modes of "{}" belong to another mesh: the dofs are not the same.'.format(file_name))
            if not np.array_equal(np.array(utility.GetFixedDofs()), data["fixed_dofs"]):
                raise Exception('The modes of "{}" were computed with other supports.'.format(file_name))
            if not np.allclose(coordinates, data["motions"], rtol=1.0e-12, atol=1.0e-12 * np.abs(coordinates).max(initial=1.0)):
                raise Exception('The modes of "{}" belong to another mesh: the coordinates have changed.'.format(file_name))
            basis = cls.__new__(cls)
            basis._Initialize(utility, data["eigenvalues"], data["modes"], data["center"])
            basis.model_part = model_part
        return basis

    @staticmethod
    def _GetMesh(utility):
        """The displacements of the rigid rotations identify the coordinates of the nodes."""
        origin = KM.Array3([0.0, 0.0, 0.0])
        rotations = np.array([np.array(utility.CalculateRigidBodyMotion(i, origin)) for i in range(3, 6)])
        return np.array(utility.GetDofNodeIds()), np.array(utility.GetDofVariableNames()), rotations
