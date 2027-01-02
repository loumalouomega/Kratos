import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.complex_modes import ComplexModes


def _next_id(entities):
    return max((entity.Id for entity in entities), default=0) + 1


class CampbellDiagram:
    """Frequencies of a rotor as functions of the speed. Each column is one mode, which is followed by its shape

    - speeds: angular velocities, in radians per unit of time
    - frequencies, damping_ratios, whirls: one row for each speed. A whirl of 1 is a circular orbit in the direction of the rotation (forward), -1 the opposite one (backward), and 0 a plane motion or one that is not lateral
    - eigenvalues: complex values l of the motion exp(l t)
    """

    def __init__(self, speeds, eigenvalues, whirls):
        self.speeds, self.eigenvalues, self.whirls = np.asarray(speeds), np.asarray(eigenvalues), np.asarray(whirls)

    @property
    def frequencies(self):
        """Damped frequencies, in Hz"""
        return self.eigenvalues.imag / (2.0 * math.pi)

    @property
    def damping_ratios(self):
        return -self.eigenvalues.real / np.abs(self.eigenvalues)

    def GetTable(self):
        lines = ["{:>14s}".format("Speed") + "".join("{:>18s}".format("Mode {}".format(i + 1)) for i in range(self.eigenvalues.shape[1]))]
        for speed, frequencies, whirls in zip(self.speeds, self.frequencies, self.whirls):
            lines.append("{:14.6g}".format(speed) + "".join("{:>16.6g} {}".format(frequency, "F" if whirl > 0.01 else "B" if whirl < -0.01 else "-") for frequency, whirl in zip(frequencies, whirls)))
        return "\n".join(lines)


class RotorModel:
    """Shaft that turns with a constant speed, in the fixed frame:  M q'' + (C + W G) q' + (K - W C_r R) q = f

    G has the gyroscopic moments and C_r R the damping of the parts that turn, which is not stable over some speed. All the parts that turn must have the same properties in all the directions normal to the axis.

    The model part has the elements of the shaft (any beam in 3D), its supports and its degrees of freedom. The methods Add* create the rest of them. After that it can also be used in an analysis in the time, see rotor_process.

    G. Genta, Dynamics of Rotating Systems, 2005. M.I. Friswell, J.E.T. Penny, S.D. Garvey, A.W. Lees, Dynamics of Rotating Machines, 2010.
    """

    def __init__(self, model_part, axis=(1.0, 0.0, 0.0), conditions_model_part_name="gyroscopic"):
        self.model_part = model_part
        self.axis = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
        reference = np.zeros(3)
        reference[1 if abs(self.axis[1]) < 0.9 else 2] = 1.0
        self.first = reference - (reference @ self.axis) * self.axis
        self.first /= np.linalg.norm(self.first)
        self.second = np.cross(self.axis, self.first)
        self.conditions = model_part.GetSubModelPart(conditions_model_part_name) if model_part.HasSubModelPart(conditions_model_part_name) else model_part.CreateSubModelPart(conditions_model_part_name)
        self.bearings, self._rotating = [], []
        self.speed = 0.0

    # Construction

    def AddShaft(self, model_part=None, damping_factor=0.0):
        """Gyroscopic moments of the beams of a model part. "damping_factor" is the viscous damping of the material of the shaft, C_r = factor K. It is not in the elements, and only in the frequencies and the harmonic responses"""
        model_part = self.model_part if model_part is None else model_part
        root, number = self.model_part.GetRootModelPart(), 0
        for element in list(model_part.Elements):
            nodes = [node.Id for node in element.GetGeometry()]
            if len(nodes) != 2 or not element.Properties.Has(SMA.I22): continue
            first, second = element.GetGeometry()[0], element.GetGeometry()[1]
            direction = np.array([second.X0 - first.X0, second.Y0 - first.Y0, second.Z0 - first.Z0])
            if np.linalg.norm(np.cross(direction, self.axis)) > 1.0e-6 * np.linalg.norm(direction): raise Exception("The element {} does not have the direction of the axis.".format(element.Id))
            self._AddNodes(nodes)
            self.conditions.CreateNewCondition("GyroscopicCondition3D2N", _next_id(root.Conditions), nodes, element.Properties)
            number += 1
        if number == 0: raise Exception("{} does not have beams.".format(model_part.FullName()))
        if damping_factor != 0.0: self._rotating.append((model_part, damping_factor))

    def AddDisc(self, node_id, mass, diametral_inertia, polar_inertia):
        """Rigid disc in a node, with its mass and its gyroscopic moment"""
        rotation = np.array([self.axis, self.first, self.second])
        matrix = np.zeros((6, 6))
        matrix[:3, :3] = mass * np.eye(3)
        matrix[3:, 3:] = rotation.T @ np.diag([polar_inertia, diametral_inertia, diametral_inertia]) @ rotation
        root = self.model_part.GetRootModelPart()
        properties = root.CreateNewProperties(_next_id(root.Properties))
        properties.SetValue(SMA.DISCRETE_MASS_MATRIX, KM.Matrix(matrix))
        properties.SetValue(SMA.DISCRETE_STIFFNESS_MATRIX, KM.Matrix(6, 6, 0.0))
        element = self.model_part.CreateNewElement("DiscreteElement3D1N", _next_id(root.Elements), [node_id], properties)
        element.Initialize(self.model_part.ProcessInfo)
        self._AddNodes([node_id])
        condition = self.conditions.CreateNewCondition("GyroscopicCondition3D1N", _next_id(root.Conditions), [node_id], properties)
        condition.SetValue(SMA.MASS_MOMENT_OF_INERTIA, polar_inertia)
        return element

    def AddBearing(self, node_id, stiffness=None, damping=None, table=None):
        """Bearing between a node and the ground

        stiffness, damping: matrices 2 x 2 in two directions normal to the axis (the attributes "first" and "second" of the rotor: Y and Z if the axis is X). They can be not symmetric, as in the bearings with oil
        table: if they change with the speed, rows [speed, kyy, kyz, kzy, kzz, cyy, cyz, czy, czz]. The values are interpolated, and constant out of the table
        """
        if table is None: table = [[0.0, *np.asarray(stiffness, dtype=float).ravel(), *(np.zeros(4) if damping is None else np.asarray(damping, dtype=float).ravel())]]
        table = np.asarray(table, dtype=float)
        if table.ndim != 2 or table.shape[1] != 9 or np.any(np.diff(table[:, 0]) <= 0.0): raise Exception("The table of a bearing needs 9 columns and increasing speeds.")
        root = self.model_part.GetRootModelPart()
        properties = root.CreateNewProperties(_next_id(root.Properties))
        properties.SetValue(SMA.DISCRETE_STIFFNESS_MATRIX, KM.Matrix(6, 6, 0.0))
        element = self.model_part.CreateNewElement("DiscreteElement3D1N", _next_id(root.Elements), [node_id], properties)
        self.bearings.append((properties, table))
        self._UpdateBearings()
        element.Initialize(self.model_part.ProcessInfo)
        return element

    def _AddNodes(self, node_ids):
        self.conditions.AddNodes([node_id for node_id in node_ids if not self.conditions.HasNode(node_id)])

    def _UpdateBearings(self):
        directions = np.zeros((6, 2))
        directions[:3, 0], directions[:3, 1] = self.first, self.second
        for properties, table in self.bearings:
            values = np.array([np.interp(abs(self.speed), table[:, 0], column) for column in table[:, 1:].T])
            for variable, matrix in ((SMA.DISCRETE_STIFFNESS_MATRIX, values[:4]), (SMA.DISCRETE_DAMPING_MATRIX, values[4:])):
                properties.SetValue(variable, KM.Matrix(directions @ matrix.reshape(2, 2) @ directions.T))

    def SetSpeed(self, speed, acceleration=0.0):
        """Angular velocity, in radians per unit of time, and angular acceleration"""
        self.speed = speed
        KM.VariableUtils().SetNonHistoricalVariable(KM.ANGULAR_VELOCITY, KM.Array3(speed * self.axis), self.conditions.Conditions)
        KM.VariableUtils().SetNonHistoricalVariable(KM.ANGULAR_ACCELERATION, KM.Array3(acceleration * self.axis), self.conditions.Conditions)
        self._UpdateBearings()

    # Analyses

    def GetMatrices(self, speed):
        """ModalBasisUtility and the stiffness, damping and mass matrices for a speed"""
        self.SetSpeed(speed)
        utility = SMA.ModalBasisUtility(self.model_part)
        stiffness, damping, mass = (utility.AssembleMatrix(self.model_part, name) for name in ("stiffness", "damping", "mass"))
        for model_part, factor in self._rotating:
            rotating = utility.AssembleMatrix(model_part, "stiffness")
            damping = SMA.ModalBasisUtility.CombineMatrices([damping, rotating], [1.0, factor])
            if speed != 0.0:
                circulatory = SMA.RotorDynamicsUtility.CalculateCirculatoryMatrix(rotating, utility.GetDofNodeIds(), utility.GetDofVariableNames(), KM.Array3(self.axis))
                stiffness = SMA.ModalBasisUtility.CombineMatrices([stiffness, circulatory], [1.0, factor * speed])
        return utility, stiffness, damping, mass

    def CalculateModes(self, speed, number_of_modes, shift_frequency=0.0):
        """ComplexModes for a speed. If a mode has a positive real part the rotor is not stable"""
        utility, stiffness, damping, mass = self.GetMatrices(speed)
        return ComplexModes.Compute(utility, number_of_modes, shift_frequency, damping, stiffness, mass)

    def CalculateWhirl(self, modes):
        """Direction of the orbits of some ComplexModes: 1 forward, -1 backward"""
        return np.array([self._CalculateWhirl(modes, mode) for mode in modes.modes])

    def _Turn(self, utility, vector):
        """axis x u in all the nodes"""
        ids, names = utility.GetDofNodeIds(), utility.GetDofVariableNames()
        position = {key : i for i, key in enumerate(zip(ids, names))}
        result = np.zeros_like(vector)
        for i, (node_id, name) in enumerate(zip(ids, names)):
            kind, component = name[:-1], "XYZ".find(name[-1])
            if kind not in ("DISPLACEMENT_", "ROTATION_"): continue
            j, k = (component + 1) % 3, (component + 2) % 3
            for sign, a, b in ((1.0, j, k), (-1.0, k, j)):
                index = position.get((node_id, kind + "XYZ"[b]))
                if index is not None: result[i] += sign * self.axis[a] * vector[index]
        return result

    def _CalculateWhirl(self, modes, mode):
        product = np.conj(modes.MultiplyMass(mode))
        return (product @ self._Turn(modes.utility, mode)).imag / (product @ mode).real

    def CalculateCampbell(self, speeds, number_of_modes, additional_modes=4):
        """CampbellDiagram. The modes are sorted in the first speed. If they change a lot between two speeds, use more speeds"""
        rows, whirls, previous = [], [], None
        for speed in speeds:
            modes = self.CalculateModes(speed, number_of_modes + additional_modes)
            oscillates = [i for i, value in enumerate(modes.eigenvalues) if value.imag > 0.0]
            values, vectors = modes.eigenvalues[oscillates], modes.modes[oscillates]
            whirl = np.array([self._CalculateWhirl(modes, vector) for vector in vectors])
            if previous is None:
                order = np.arange(min(number_of_modes, len(values)))
                # Without rotation the modes of both directions are equal, and the first column must be the backward one
                if len(rows) == 0: order = self._SeparateDirections(modes, values, vectors, whirl, order)
                values, vectors, whirl = (array[order] for array in (values, vectors, whirl))
            else:
                products = np.array([np.conj(modes.MultiplyMass(vector)) for vector in vectors])
                norms = np.einsum("ij,ij->i", products, vectors).real
                mac = np.abs(products @ previous[0].T)**2 / np.outer(norms, previous[1])
                # The frequency separates the modes of equal shape
                distance = np.abs(values[:, None] - previous[2][None, :]) / np.abs(previous[2])[None, :]
                score, order = mac - distance, np.full(previous[2].size, -1)
                for _ in range(min(score.shape)):
                    i, j = np.unravel_index(np.argmax(score), score.shape)
                    order[j] = i
                    score[i, :], score[:, j] = -np.inf, -np.inf
                values, vectors, whirl = values[order], vectors[order], whirl[order]
            products = np.array([np.conj(modes.MultiplyMass(vector)) for vector in vectors])
            previous = (vectors, np.einsum("ij,ij->i", products, vectors).real, values)
            rows.append(values)
            whirls.append(whirl)
        return CampbellDiagram(speeds, rows, whirls)

    def _SeparateDirections(self, modes, values, vectors, whirl, order):
        """In each pair of equal frequencies, combines the modes to have the backward and the forward ones"""
        for i in range(len(values) - 1):
            if abs(values[i + 1] - values[i]) > 1.0e-6 * abs(values[i]) or (i > 0 and abs(values[i] - values[i - 1]) <= 1.0e-6 * abs(values[i])): continue
            pair = vectors[[i, i + 1]]
            mass = np.conj(pair) @ np.array([modes.MultiplyMass(vector) for vector in pair]).T
            turn = np.conj(pair) @ np.array([modes.MultiplyMass(self._Turn(modes.utility, vector)) for vector in pair]).T
            directions, combination = np.linalg.eig(np.linalg.solve(mass, turn))
            combination = combination[:, np.argsort(directions.imag)]
            vectors[[i, i + 1]] = combination.T @ pair
            whirl[[i, i + 1]] = np.sort(directions.imag)
        return order

    def FindCriticalSpeeds(self, maximum_speed, order=1.0, number_of_speeds=21, number_of_modes=8, tolerance=1.0e-8):
        """Speeds W where a damped frequency is W times "order", with their whirl. The unbalance, of order 1, only excites the forward ones if the bearings are equal in all the directions"""
        diagram = self.CalculateCampbell(np.linspace(0.0, maximum_speed, number_of_speeds), number_of_modes)
        differences = diagram.eigenvalues.imag - order * diagram.speeds[:, None]
        results = []
        for row in range(number_of_speeds - 1):
            for column in range(differences.shape[1]):
                lower, upper = differences[row, column], differences[row + 1, column]
                if lower * upper > 0.0 or upper == 0.0 and row < number_of_speeds - 2: continue
                speeds, values = list(diagram.speeds[[row, row + 1]]), [lower, upper]
                whirl = diagram.whirls[row, column]
                for _ in range(50):
                    speed = speeds[0] - values[0] * (speeds[1] - speeds[0]) / (values[1] - values[0])
                    modes = self.CalculateModes(speed, number_of_modes + 4)
                    whirls = self.CalculateWhirl(modes)
                    # The one of the same branch: near to the line between both speeds, and with the same direction
                    expected = np.interp(speed, diagram.speeds[[row, row + 1]], diagram.eigenvalues.imag[[row, row + 1], column])
                    options = np.abs(modes.eigenvalues.imag - expected) + np.abs(whirls - whirl) * max(expected, 1.0e-300) + np.where(modes.eigenvalues.imag > 0.0, 0.0, np.inf)
                    index = int(np.argmin(options))
                    value = modes.eigenvalues[index].imag - order * speed
                    if abs(value) <= tolerance * speed or speeds[1] - speeds[0] <= tolerance * speed: break
                    side = 0 if value * values[0] > 0.0 else 1
                    speeds[side], values[side] = speed, value
                    values[1 - side] *= 0.5 if _ > 1 else 1.0 # Illinois
                results.append((float(speed), float(whirls[index])))
        return sorted(results)

    def FindStabilityLimit(self, maximum_speed, number_of_speeds=21, number_of_modes=8, tolerance=1.0e-6):
        """First speed where a mode has a positive real part, with its frequency in Hz. None if there is not any"""
        def evaluate(speed):
            modes = self.CalculateModes(speed, number_of_modes)
            index = int(np.argmax(modes.eigenvalues.real))
            return modes.eigenvalues[index].real / max(abs(modes.eigenvalues[index]), 1.0e-300), modes.eigenvalues[index].imag / (2.0 * math.pi)
        previous = None
        for speed in np.linspace(maximum_speed / (number_of_speeds - 1), maximum_speed, number_of_speeds - 1):
            growth, frequency = evaluate(speed)
            if growth > 1.0e-10: break
            previous = speed
        else:
            return None
        lower, upper = previous if previous is not None else 0.0, speed
        while upper - lower > tolerance * upper:
            middle = 0.5 * (lower + upper)
            growth, value = evaluate(middle)
            if growth > 1.0e-10: upper, frequency = middle, value
            else: lower = middle
        return float(upper), float(frequency)

    def CalculateUnbalanceResponse(self, speeds, unbalances):
        """Steady motion with some unbalances, a list of (node, mass times eccentricity, angle in radians). One complex row for each speed: the displacements are the real part of row exp(i W t)

        In the instant zero, with the angle zero, the mass is in the direction "first". Use GetOrbit for the orbits of the nodes.
        """
        import KratosMultiphysics.LinearSolversApplication as LinearSolvers
        results = []
        for speed in speeds:
            utility, *matrices = self.GetMatrices(speed)
            position = {key : i for i, key in enumerate(zip(utility.GetDofNodeIds(), utility.GetDofVariableNames()))}
            force = np.zeros(utility.GetNumberOfDofs(), dtype=complex)
            for node_id, unbalance, angle in unbalances:
                value = unbalance * speed**2 * np.exp(1.0j * angle) * (self.first - 1.0j * self.second)
                for axis in range(3):
                    if (node_id, "DISPLACEMENT_" + "XYZ"[axis]) in position: force[position[node_id, "DISPLACEMENT_" + "XYZ"[axis]]] += value[axis]
            system = LinearSolvers.ComplexMatrixCombination([utility.Condense(matrix) for matrix in matrices])
            if not system.Factorize([1.0, 1.0j * speed, -speed**2]): raise Exception("The matrix is singular for the speed {}.".format(speed))
            condensed = np.array(utility.CondenseVector(KM.Vector(force.real))) + 1.0j * np.array(utility.CondenseVector(KM.Vector(force.imag)))
            solution = np.array(system.Solve(condensed))
            results.append(np.array(utility.ExpandVector(KM.Vector(solution.real))) + 1.0j * np.array(utility.ExpandVector(KM.Vector(solution.imag))))
        self._position = position
        return np.array(results)

    def GetOrbit(self, response, node_id):
        """Amplitudes of the forward and the backward circular motions of a node. The half axes of the ellipse are their sum and their difference"""
        values = np.stack([response[..., self._position[node_id, "DISPLACEMENT_" + axis]] if (node_id, "DISPLACEMENT_" + axis) in self._position else np.zeros(response.shape[:-1]) for axis in "XYZ"], axis=-1)
        first, second = values @ self.first, values @ self.second
        return np.abs(first + 1.0j * second) / 2.0, np.abs(first - 1.0j * second) / 2.0


def CalculateRotatingFrameModes(model_part, conditions_model_part, speed, number_of_modes, axis=(0.0, 0.0, 1.0), center=(0.0, 0.0, 0.0), solve_static=None, shift_frequency=0.0):
    """ComplexModes of a solid that turns, seen from a frame that turns with it. The body can have any shape, and its supports turn too

    The conditions are the ones of RotatingBodyLoadUtility.CreateConditions, with the softening of the centrifugal force and the Coriolis forces. "solve_static" is a function that solves the static problem with the centrifugal force, with large displacements,
    so that the stiffness has the initial stresses. Without it they are not considered.

    A motion of frequency f in the fixed frame, forward or backward, has the frequency | f -+ W / (2 pi) | here.
    """
    axis = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    SMA.RotatingBodyLoadUtility.SetRotation(conditions_model_part, KM.Array3(speed * axis), KM.Array3([0.0, 0.0, 0.0]), KM.Array3(list(center)))
    if solve_static is not None: solve_static()
    return ComplexModes.Compute(model_part, number_of_modes, shift_frequency)
