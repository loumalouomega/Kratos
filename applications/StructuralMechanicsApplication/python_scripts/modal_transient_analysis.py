import math

import numpy as np

# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


class ModalTransientAnalysis:
    """Transient response of a structure on a basis of modes, with local nonlinear forces: shocks with friction, dampers...

    It calculates the generalised coordinates, and the fields of the dofs are only built when they are needed. With accelerations of the base, the motion is relative to the base. See
    SMA.ModalTransientAnalysis for the integrators and the laws of the connections, and Kratos/roadmap.md.

    basis    -- ModalBasis
    damping  -- damping ratio, or a list with the one of each mode (the last one is for the remaining modes), or a dictionary {"alpha" : a, "beta" : b} for C = a M + b K

    The local forces need the static modes of the points with connections, see AddConnectionModes. They must be added before the other methods, because they change the basis.
    """

    components = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z)

    def __init__(self, basis, damping=0.0):
        self.damping = damping
        self.names = []
        self._SetBasis(basis)

    def _SetBasis(self, basis):
        if self.names or getattr(self, "has_loads", False): raise Exception("The modes cannot be added after the loads and the connections.")
        self.basis = basis
        self.has_loads = False
        masses, stiffnesses = basis.generalised_masses, basis.generalised_masses * np.where(np.abs(basis.eigenvalues) < 1.0e-12 * np.abs(basis.eigenvalues).max(), 0.0, basis.eigenvalues)
        frequencies = np.sqrt(np.maximum(stiffnesses / masses, 0.0))
        if isinstance(self.damping, dict): dampings = self.damping.get("alpha", 0.0) * masses + self.damping.get("beta", 0.0) * stiffnesses
        else:
            ratios = np.atleast_1d(np.array(self.damping, dtype=float))
            ratios = np.append(ratios, np.full(max(0, len(masses) - len(ratios)), ratios[-1]))[:len(masses)]
            dampings = 2.0 * ratios * frequencies * masses
        self.masses, self.stiffnesses, self.dampings = masses, stiffnesses, dampings
        self.solver = SMA.ModalTransientAnalysis(KM.Vector(masses), KM.Vector(stiffnesses), KM.Vector(dampings))
        try: ids, names = basis.utility.GetDofNodeIds(), basis.utility.GetDofVariableNames()
        except AttributeError: ids, names = [], []
        self.positions = {key : i for i, key in enumerate(zip(ids, names))}

    # Basis

    def GetPosition(self, node_id, variable):
        """Index of a dof in the vectors. None if the node does not have it, as the displacement Z in 2D."""
        return self.positions.get((node_id, variable.Name()))

    def AddStaticModes(self, points):
        """The static modes of unit forces. points has node ids or pairs (node id, direction), where the direction is a vector. Without it, they are the forces in X, Y and Z."""
        vectors = []
        fixed = np.array(self.basis.utility.GetFixedDofs()) > 0.5
        for point in points:
            node_id, directions = point if isinstance(point, (tuple, list)) else (point, None)
            for direction in (np.eye(3) if directions is None else [directions]):
                force = np.zeros(self.basis.modes.shape[1])
                for variable, value in zip(self.components, direction):
                    position = self.GetPosition(node_id, variable)
                    if position is not None: force[position] = value
                force[fixed] = 0.0
                if np.any(force): vectors.append(self.basis.SolveStatic(force))
        self._SetBasis(self.basis.AddStaticModes(vectors))

    # Loads

    def AddLoad(self, force, times, values):
        """A vector with the forces of the dofs, multiplied by a function of time."""
        self.has_loads = True
        self.solver.AddLoad(KM.Vector(self.basis.modes @ np.asarray(force, dtype=float)), KM.Vector(np.array(times, dtype=float)), KM.Vector(np.array(values, dtype=float)))

    def AddNodalLoad(self, node_id, direction, times, values):
        force = np.zeros(self.basis.modes.shape[1])
        for variable, value in zip(self.components, direction):
            position = self.GetPosition(node_id, variable)
            if position is not None: force[position] = value
            elif value != 0.0: raise Exception("The node {} does not have the dof {}.".format(node_id, variable.Name()))
        self.AddLoad(force, times, values)

    def AddBaseAcceleration(self, direction, times, values):
        """direction is "X", "Y", "Z"... or the static motion of the structure for a unit motion of some of the supports, see ModalBasis.GetSupportMotion."""
        self.has_loads = True
        forces = -self.basis.GetParticipationFactors(direction) * self.masses
        self.solver.AddLoad(KM.Vector(forces), KM.Vector(np.array(times, dtype=float)), KM.Vector(np.array(values, dtype=float)))

    # Connections

    @staticmethod
    def CreateAxes(axis, second_axis=None):
        """Three rows with the local axes. The first one is the axis, and the second one is perpendicular to it, in the plane of second_axis."""
        first = np.array(axis, dtype=float) / np.linalg.norm(axis)
        reference = np.eye(3)[np.argmin(np.abs(first))] if second_axis is None else np.array(second_axis, dtype=float)
        second = reference - (reference @ first) * first
        if np.linalg.norm(second) < 1.0e-10 * np.linalg.norm(reference): raise Exception("The two axes of the connection are parallel.")
        second /= np.linalg.norm(second)
        return np.array([first, second, np.cross(first, second)])

    def GetNodeModes(self, node_id):
        """Three rows with the displacements X, Y and Z of a node in each mode."""
        positions = [self.GetPosition(node_id, variable) for variable in self.components]
        if all(position is None for position in positions): raise Exception("The node {} does not have displacements.".format(node_id))
        return np.array([np.zeros(len(self.masses)) if position is None else self.basis.modes[:, position] for position in positions])

    def AddConnection(self, name, node_ids, axis, settings, second_axis=None):
        """A force between two nodes, which depends on the displacement of the second one relative to the first one, or between the ground and one node.

        The axis is the normal of the plane of a shock, the one of the hole of a shock with the shape of a circle, or the one of a spring or damper. In a shock with friction, "tangential_damping" : "critical"
        gives the critical damping of the structure when it sticks.
        """
        settings = settings.Clone()
        axes = self.CreateAxes(axis, second_axis)
        if settings.Has("shape") and settings["shape"].GetString() == "circle": axes = axes[[1, 2, 0]]
        node_ids = [node_ids] if isinstance(node_ids, int) else list(node_ids)
        if len(node_ids) not in (1, 2): raise Exception('The connection "{}" needs one or two nodes.'.format(name))
        modes = axes @ self.GetNodeModes(node_ids[-1])
        if len(node_ids) == 2: modes -= axes @ self.GetNodeModes(node_ids[0])
        if settings.Has("tangential_damping") and settings["tangential_damping"].IsString():
            if settings["tangential_damping"].GetString() != "critical": raise Exception('"tangential_damping" must be a number or "critical".')
            settings.RemoveValue("tangential_damping")
            settings.AddDouble("tangential_damping", self.CalculateCriticalDamping(modes[1:], settings["tangential_stiffness"].GetDouble()))
        index = self.solver.AddConnection(KM.Matrix(modes), settings)
        self.names.append(name)
        return index

    def CalculateCriticalDamping(self, tangential_modes, stiffness):
        """2 sqrt((k + k_t) m) - c, for the mode with the largest displacement in the tangential directions, with a unit displacement of the point."""
        squares = np.max(tangential_modes**2, axis=0) / self.masses
        i = np.argmax(squares)
        if squares[i] == 0.0: return 0.0
        scale = 1.0 / np.max(tangential_modes[:, i]**2)
        mass, mode_stiffness, damping = self.masses[i] * scale, self.stiffnesses[i] * scale, self.dampings[i] * scale
        return max(0.0, 2.0 * math.sqrt((mode_stiffness + stiffness) * mass) - damping)

    # Solution

    def SetInitialConditions(self, displacement, velocity):
        """Fields of the dofs. Their part in the basis is the projection with the mass."""
        self.solver.SetInitialConditions(*(KM.Vector(self.basis.modes_mass @ np.asarray(field, dtype=float) / self.masses) for field in (displacement, velocity)))

    def Solve(self, times, settings=None):
        """Without connections the integrator is the exact one, and with them the one of Runge-Kutta."""
        settings = KM.Parameters("{}") if settings is None else settings.Clone()
        if not settings.Has("integrator"): settings.AddString("integrator", "runge_kutta" if self.names else "exact")
        self.times = np.array(times, dtype=float)
        self.solver.Solve(KM.Vector(self.times), settings)
        self.coordinates = {"displacement" : np.array(self.solver.GetDisplacements()), "velocity" : np.array(self.solver.GetVelocities()), "acceleration" : np.array(self.solver.GetAccelerations())}

    # Results

    def GetHistory(self, node_id, variable, kind="displacement"):
        """Displacement, velocity or acceleration of a dof in all the times."""
        return self.coordinates[kind] @ self.basis.modes[:, self.GetPosition(node_id, variable)]

    def GetField(self, index, kind="displacement"):
        """All the dofs in one of the times."""
        return self.coordinates[kind][index] @ self.basis.modes

    def GetPeaks(self, kind="displacement"):
        """The largest absolute value of each dof."""
        result = np.zeros(self.basis.modes.shape[1])
        for first in range(0, len(self.times), 256): np.maximum(result, np.abs(self.coordinates[kind][first:first + 256] @ self.basis.modes).max(axis=0), out=result)
        return result

    def SetSolution(self, index):
        """Copies the displacements of one of the times to the nodes, so the elements can calculate their results."""
        self.basis.utility.SetSolution(KM.Vector(self.GetField(index)))

    def _GetIndex(self, name):
        if name not in self.names: raise Exception('There is no connection "{}". The available ones are {}.'.format(name, self.names))
        return self.names.index(name)

    def GetConnectionForces(self, name):
        """Force on the (second) node in the local axes. A row for each time."""
        return np.array(self.solver.GetConnectionForces(self._GetIndex(name)))

    def GetConnectionDisplacements(self, name):
        return np.array(self.solver.GetConnectionDisplacements(self._GetIndex(name)))

    def GetImpulseAndWork(self, name):
        """Impulse of the normal force and dissipated work of the friction or of the damper, from the start. The worn volume (Archard) is the work divided by the friction coefficient and multiplied by the wear coefficient."""
        return np.array(self.solver.GetConnectionIntegrals(self._GetIndex(name)))

    def GetEvents(self, name):
        """List of dictionaries with the contacts of a shock."""
        return [dict(zip(("start", "duration", "impulse", "maximum_force", "friction_work"), (float(x) for x in row))) for row in np.array(self.solver.GetConnectionEvents(self._GetIndex(name))).reshape(-1, 5)]
